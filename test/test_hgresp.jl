# Post-processing of the OpenFAST responses to input wave trains: src/HyperGroupsResponse.jl
# (set_files, set_keys, train_response, set_stats, newwave, long_gev, gee_metrics, wave_metrics,
# metric_correlations) and case_set_responses, set_gees, cwe_metrics, long_cwe_peaks, write_correlations of
# src/func/hgresp_io.jl, on synthetic OpenFAST outputs and databases.
module TestHGResp

using Test, DataFrames, Statistics, Distributions, DelimitedFiles

include(joinpath(@__DIR__, "..", "src", "HyperGroupsResponse.jl"))
using .HyperGroupsResponse
const HGR = HyperGroupsResponse
using SQLite
include(joinpath(@__DIR__, "..", "src", "func", "SQLiteQueries.jl"))
include(joinpath(@__DIR__, "..", "src", "func", "hgresp_io.jl"))

# Synthetic OpenFAST output (columns as outD_: time, surge, heave, pitch, Wave1Elev,
# Wave1Elev1, FAIRTEN1, FAIRTEN2): a focused wave group at t = 128 s on 256 s at 8 Hz, its
# nonlinear elevation with a bound 2nd-order part, and a tension with a peak at `tF` plus an
# early spike of `spike` kN at t = 10 s
function train(; A = 3.0, tF = 140.0, F = 1200.0, spike = 0.0, bound = 0.15)
    t = collect(0:0.125:256 - 0.125)
    f = range(0.06, 0.14, length = 33)
    η¹ = sum(A/length(f) * cos.(2π * fi .* (t .- 128)) for fi ∈ f)
    η = η¹ .+ bound .* (η¹ .^ 2 .- mean(η¹ .^ 2))
    T = 611.389 .+ (F - 611.389) .* exp.(-((t .- tF) ./ 5) .^ 2) .+ spike .* (abs.(t .- 10) .< 0.01)
    return [t zeros(length(t), 3) η η¹ T T]
end

function write_outD(path, M)
    open(path, "w") do io
        for _ ∈ 1:5
            println(io, "# header")
        end
        writedlm(io, M, ' ')
    end
end

const JP = (7.5, 11.8, 2.9, 1/(17/32), 32.0, 100.0, 9.81)   # Hₛᴿ, Tₚᴿ, γ, Tᶜᵘᵗ, Tₑ, d, g
const Fref = 611.389

@testset "HyperGroupsResponse" begin
    dir = mktempdir()

    @testset "set_files" begin
        for i ∈ (2, 1, 10, 3:9...)
            write_outD(joinpath(dir, "outD_DHG$i"), train())
        end
        for (r, l) ∈ ((10, 2), (2, 11), (2, 3))
            write_outD(joinpath(dir, "outD_EV$(r)_$(l)_ReFoGWs_P1"), train())
        end
        f = set_files(dir, "dhg")
        @test basename.(f) == ["outD_DHG$i" for i ∈ 1:10]        # numeric order
        @test set_keys(f, "dhg") == [(i,) for i ∈ 1:10]
        fp = set_files(dir, "refogws_p1")                        # by (run, local), numerically
        @test basename.(fp) == ["outD_EV2_3_ReFoGWs_P1", "outD_EV2_11_ReFoGWs_P1", "outD_EV10_2_ReFoGWs_P1"]
        @test set_keys(fp, "refogws_p1") == [(2, 3), (2, 11), (10, 2)]
        @test_throws ErrorException set_files(dir, "refogws")    # none (P1 files do not match)
        @test_throws ErrorException set_files(dir, "cwe_iso")    # none yet
        for (r, l) ∈ ((7, 1), (2, 3))
            write_outD(joinpath(dir, "outD_EV$(r)_$(l)_cwe_iso"), train())
        end
        fe = set_files(dir, "cwe_iso")                           # the exact CWEs (ofpipe variant event)
        @test basename.(fe) == ["outD_EV2_3_cwe_iso", "outD_EV7_1_cwe_iso"] && set_keys(fe, "cwe_iso") == [(2, 3), (7, 1)]
        @test length(set_files(dir, "refogws_p1")) == 3          # not mixed up with the reconstructions
        rm(joinpath(dir, "outD_DHG4"))
        @test_throws ErrorException set_files(dir, "dhg")        # gap
    end

    @testset "train_response" begin
        nS, _ = train_response(train(F = 1300.0, tF = 150.0, spike = 2000.0), JP; Fref)
        @test nS.F_max ≈ 611.389 + 2000 && nS.t_Fmax == 10.0      # over the whole record, wherever it is
        M = train(F = 1300.0, tF = 150.0)
        nln, lin = train_response(M, JP; Fref)
        @test nln.F_max ≈ 1300.0 && nln.t_Fmax == 150.0 && lin.t_Fmax == 150.0
        @test nln.Fi_nrm ≈ 1300.0/Fref - 1 && lin.Fi_nrm == nln.Fi_nrm
        t, η, η¹ = M[:, 1], M[:, 5], M[:, 6]
        @test lin.Hmax_nrm * JP[1] ≈ HGR.max_wave_height(η¹, t)[3]
        @test nln.Hmax_nrm * JP[1] ≈ HGR.max_wave_height(η, t)[3]
        H13 = HGR.Hs13(η¹; threshold_factor = 0.05)[1]
        @test lin.E_JS ≈ JP[1]^2/16 && lin.E_nrm * lin.E_JS ≈ H13^2/16           # JONSWAP reference
        @test lin.H13_nrm ≈ H13/JP[1] && lin.Hs_ref == JP[1] && lin.Tp_ref == JP[2] && lin.Fi_ref == Fref
        @test nln.E2m > 0 && nln.E2p > 0 && nln.E2m == lin.E2m
        _, lin0 = train_response(train(bound = 0.0), JP; Fref)
        @test lin0.E2m == 0 && lin0.E2p == 0                                     # no 2nd order
        @test nln.wdot > 0 && lin.Smax ≈ lin.Smax_nrm * lin.Smax_JS
        _, lin7 = train_response(hcat(M[:, 1:6], M[:, 7] .+ 100, M[:, 8]), JP; Fref, resp_col = 7)
        @test lin7.F_max ≈ 1400.0                                               # FAIRTEN1 for FOWT 4
        @test lin.GF_siweh ≈ HGR.siweh_groupiness(η¹, t, JP[2])[1] && nln.GF_siweh ≈ HGR.siweh_groupiness(η, t, JP[2])[1]
        @test lin.GF_siweh > 0.5                                                # one focused group: strongly grouped
    end

    @testset "gee_metrics" begin
        g = gee_metrics([0.8], [0.3], [0.1])
        @test g.Gmax ≈ 0.8 && isnan(g.s_min)                                   # one GEE
        g = gee_metrics([1.0, 0.5], [0.2, 0.2], [0.0, 5.0])
        @test g.Gmax ≈ 1.0 && g.s_min ≈ 12.5                                   # far apart
        @test gee_metrics([1.0, 0.5], [0.2, 0.2], [0.0, 0.0]).Gmax ≈ 1.5        # on top of each other
        g = gee_metrics([0.7, 0.7], [0.25, 0.25], [0.2, -0.1])                  # equal pair at s = 0.6 < 1/√2:
        @test g.Gmax ≈ 2 * 0.7 * exp(-0.6^2)                                    # one maximum, midway
        @test g.s_min ≈ 0.6
        @test gee_metrics([0.7, 0.7], [0.25, 0.25], [0.3, -0.1]).Gmax > 2 * 0.7 * exp(-0.8^2)   # s = 0.8: two maxima
        g = gee_metrics([0.5, 1.0, 0.6], [0.2, 0.3, 0.25], [1.0, 0.0, -0.6])   # order of the centres
        @test g.s_min ≈ min(0.6/0.55, 1.0/0.5)
        @test all(isnan, gee_metrics(Float64[], Float64[], Float64[]))
        @test_throws ArgumentError gee_metrics([1.0], [0.2, 0.3], [0.0])
    end

    @testset "wave_metrics and metric_correlations" begin
        lin = DataFrame(Fi_nrm = [1.0, 2.0, 3.0, 4.0], E_nrm = [1.0, 1.5, 2.5, 3.0], Smax_nrm = [1.0, 2.0, 1.0, 2.0],
                        Smax_JS = fill(0.2, 4), Hmax_nrm = [1.5, 1.6, 1.7, missing], H13_nrm = [1.0, 1.1, 1.2, 1.3])
        gees = [([1.0], [0.3], [0.0]), ([1.0, 1.0], [0.3, 0.3], [0.0, 0.3]), nothing, ([1.0, 1.0], [0.3, 0.3], [0.0, 0.6])]
        M = wave_metrics(lin; gees)
        @test names(M) == ["E_nrm", "Smax", "Hmax_nrm", "H13_nrm", "Gmax", "s_min"]   # no GF_siweh column in lin
        @test M.Smax ≈ [0.2, 0.4, 0.2, 0.4] && isnan(M.Hmax_nrm[4]) && isnan(M.Gmax[3]) && isnan(M.s_min[1])
        @test M.s_min[[2, 4]] ≈ [0.5, 1.0]
        @test names(wave_metrics(lin)) == ["E_nrm", "Smax", "Hmax_nrm", "H13_nrm"]
        @test_throws ArgumentError wave_metrics(lin; gees = gees[1:3])
        C = metric_correlations(lin.Fi_nrm, M)
        @test C.metric == ["E_nrm", "Smax", "Hmax_nrm", "H13_nrm", "Gmax"]   # s_min has 2 values only
        @test C.n == [4, 4, 3, 4, 3]
        @test C.spearman[1] ≈ 1 && C.pearson[1] ≈ cor(lin.E_nrm, lin.Fi_nrm) && C.pearson[4] ≈ 1
        @test C.pearson[3] ≈ 1                                                   # over the rows with a value
    end

    @testset "set_gees and cwe_metrics" begin
        d = mktempdir()
        # ERGEEs: two events, pass 1 and 2
        init(f, p) = (r = f(p); r isa SQLite.DB && close(r); p)
        edb = init(init_ergees_db, joinpath(d, "ERGEEs_test.db"))
        db = SQLite.DB(edb)
        for (r, l, p, n, A, Td, tcd) ∈ ((1, 2, 1, 1, 0.9, 0.3, -0.1), (1, 2, 1, 2, 0.5, 0.2, 0.5), (1, 2, 2, 1, 0.3, 0.2, -1.0),
                                        (4, 1, 1, 1, 0.8, 0.25, 0.0))
            DBInterface.execute(db, "INSERT INTO gee_pars VALUES (?, ?, ?, ?, ?, 1.0, ?, 1.0, ?, 1.0, 0.0)", (r, l, p, n, A, Td, tcd))
        end
        close(db)
        G = ergees_gees(edb)
        @test G[(1, 2)] == ([0.9, 0.5], [0.3, 0.2], [-0.1, 0.5]) && length(G) == 2
        @test ergees_gees(edb; passes = (1, 2))[(1, 2)][1] == [0.9, 0.5, 0.3]
        lin = DataFrame(run_id = [4, 1, 9], local_id = [1, 2, 9])
        @test set_gees("refogws_p1", lin; ergees_db = edb) == [G[(4, 1)], G[(1, 2)], nothing]
        @test length(set_gees("refogws", lin; ergees_db = edb)[2][1]) == 3
        @test set_gees("cwe_iso", lin; ergees_db = edb) == set_gees("refogws_p1", lin; ergees_db = edb)   # pass 1, as cwe_metrics
        @test (@test_logs (:warn,) set_gees("refogws", lin)) === nothing

        # DHG database: table gees of DHGenerator, keyed by run_id = dhg_id
        ddb = joinpath(d, "DHG_test.db")
        db = SQLite.DB(ddb)
        DBInterface.execute(db, "CREATE TABLE gees (run_id INTEGER, n INTEGER, tcr REAL, Tr REAL, A REAL, Omn REAL, phin REAL)")
        for (r, n, tcr, A) ∈ ((1, 1, 0.0, 1.0), (1, 2, 0.5, 0.6), (2, 1, -0.2, 0.8))
            DBInterface.execute(db, "INSERT INTO gees VALUES (?, ?, ?, 0.3, ?, 1.0, 0.0)", (r, n, tcr, A))
        end
        close(db)
        L = DataFrame(case_id = ["LXX", "LXX"], dhg_id = [2, 1])
        g = set_gees("dhg", L; dhg_db = ddb)
        @test g[1] == ([0.8], [0.3], [-0.2]) && g[2] == ([1.0, 0.6], [0.3, 0.3], [0.0, 0.5])
        @test (@test_logs (:warn,) set_gees("dhg_e99", L[1:1, :]; dhg_db = ddb)) === nothing   # not the same set

        # CWE reference: params_lin joined to resp_extremes
        cdb = init(init_cwes_db, joinpath(d, "CWEs_test.db"))
        odb = init(init_ofastresp_db, joinpath(d, "OFastResp_test.db"))
        db, db2 = SQLite.DB(cdb), SQLite.DB(odb)
        for (r, l, Hmax, E, F) ∈ ((1, 2, 14.0, 1.8, 1300.0), (4, 1, 12.0, 1.2, 1100.0), (5, 5, 10.0, 1.0, 1000.0))
            (r, l) == (5, 5) || DBInterface.execute(db, """INSERT INTO params_lin VALUES ('MaxFair', ?, ?, ?, 7.0, 0.4, 1.0, 80.0, -1.5,
                                                    ?, 1.5, 7.0, 12.0, 3.0625, 0.3, 4, 2, 2)""", (r, l, Hmax, E))
            DBInterface.execute(db2, "INSERT INTO resp_extremes VALUES ('MaxFair', ?, ?, 100.0, ?)", (r, l, F))
        end
        DBInterface.execute(db2, "INSERT INTO resp_extremes VALUES ('MaxPitch', 1, 2, 100.0, 5.0)")
        close(db); close(db2)
        k, Fi, M = cwe_metrics(cdb, edb, odb; CET = "MaxFair", Fref = 500.0)
        @test k == [(1, 2), (4, 1)] && Fi ≈ [1.6, 1.2]                          # skipped event (5, 5) left out
        @test M.Hmax_nrm ≈ [2.0, 12/7] && M.H13_nrm ≈ [1.0, 1.0] && M.E_nrm ≈ [1.8, 1.2] && M.Smax ≈ [0.45, 0.45]
        @test M.Gmax[2] ≈ 0.8 && M.GF_siweh == [0.4, 0.4]
        k0, Fi0, M0 = cwe_metrics(cdb, nothing, odb; CET = "MaxFair", Fref = 500.0)   # no ERGEEs (validation)
        @test k0 == k && Fi0 ≈ Fi && names(M0) == ["E_nrm", "Smax", "Hmax_nrm", "H13_nrm", "GF_siweh"]
        @test M0.E_nrm == M.E_nrm

        # Long-run peaks of the validation pairs: resp_extremes without the skipped events
        kp, Fp = long_cwe_peaks(odb, cdb; CET = "MaxFair", Fref = 500.0)   # none skipped yet
        @test kp == [(1, 2), (4, 1), (5, 5)] && Fp ≈ [1.6, 1.2, 1.0]
        db = SQLite.DB(cdb)
        st = lin_elev_stmt(db, "skipped")
        add_lin_elev!(st, "MaxFair", 5, 5, 0.0, 1.0, [0.0, 1.0], zeros(2), zeros(2), zeros(2), zeros(2), zeros(2))
        add_lin_elev!(st, "MaxPitch", 1, 2, 0.0, 1.0, [0.0, 1.0], zeros(2), zeros(2), zeros(2), zeros(2), zeros(2))
        close(db)
        kp, Fp = long_cwe_peaks(odb, cdb; CET = "MaxFair", Fref = 500.0)
        @test kp == [(1, 2), (4, 1)] && Fp ≈ [1.6, 1.2]                         # (5, 5) skipped; MaxPitch not read
        @test_throws ErrorException long_cwe_peaks(joinpath(d, "none.db"), cdb; CET = "MaxFair", Fref = 500.0)

        # Written to resp_correlations
        post = joinpath(d, "DHGs_post.db")
        rows = write_correlations(post, (1, "LXX"), "cwe", Fi, M)
        @test nrow(rows) == 0                                                    # fewer than 3 CWEs: none
        k3 = [Fi; 2.0]; M3 = vcat(M, M[1:1, :]); M3.E_nrm[3] = 2.5
        rows = write_correlations(post, (1, "LXX"), "cwe", k3, M3)
        @test "E_nrm" ∈ rows.metric && read_resp_correlations(post).n[1] == 3

        # ReFoGWs_P1 metrics of the kept events (StatsERGEEs rp1): the responses of the kept events
        # only, their pass-1 GEEs; a kept event without a response stops the run
        rdb = joinpath(d, "HyperGroupsResp_test.db"); init_hypergroupsresp_db(rdb)
        kdb = joinpath(d, "CleanDsets_test.db"); init_clean_db(kdb)
        db, db2 = SQLite.DB(rdb), SQLite.DB(kdb)
        for (r, l, E, kept) ∈ ((4, 1, 1.2, 1), (1, 2, 1.8, 1), (7, 7, 0.9, 0))
            DBInterface.execute(db, """INSERT INTO refogws_p1_lin_resp (run_id, local_id, E_nrm, Smax_nrm, Smax_JS,
                                       Hmax_nrm, H13_nrm, GF_siweh) VALUES (?, ?, ?, 2.0, 0.2, 1.5, 1.1, 1.3)""", (r, l, E))
            DBInterface.execute(db2, "INSERT INTO event_flags VALUES (?, ?, 1000.0, 950.0, 0.95, ?, ?)",
                                (r, l, kept, kept == 1 ? "kept" : "below_threshold"))
        end
        close(db); close(db2)
        k, M = recon_p1_metrics(rdb, edb, kdb)
        @test k == [(1, 2), (4, 1)] && M.E_nrm == [1.8, 1.2]                    # the dropped event left out
        @test M.Smax ≈ [0.4, 0.4] && M.GF_siweh == [1.3, 1.3] && M.Gmax[2] ≈ 0.8   # pass 1 only
        @test M.Gmax[1] ≈ gee_metrics([0.9, 0.5], [0.3, 0.2], [-0.1, 0.5]).Gmax
        db2 = SQLite.DB(kdb)
        DBInterface.execute(db2, "INSERT INTO event_flags VALUES (8, 8, 1000.0, 950.0, 0.95, 1, 'kept')")
        close(db2)
        @test_throws ErrorException recon_p1_metrics(rdb, edb, kdb)             # kept, no response
        @test_throws ErrorException recon_p1_metrics(joinpath(d, "none.db"), edb, kdb)
    end

    @testset "set_responses" begin
        for (i, F) ∈ enumerate((900.0, 1000.0, 1100.0))
            write_outD(joinpath(dir, "outD_EV1_$(i)_ReFoGWs"), train(F = F))
        end
        nln, lin = set_responses(set_files(dir, "refogws"), JP; Fref)
        @test nrow(nln) == nrow(lin) == 3 && lin.F_max ≈ [900.0, 1000.0, 1100.0]
        @test all(c ∈ names(lin) for c ∈ ("t_Fmax", "F_max", "Fi_nrm", "E_nrm", "Smax_nrm", "wdot", "E2m", "E_JS", "Smax_JS", "Cs_JS"))
    end

    @testset "case_set_responses: keys from the file names" begin
        db = joinpath(mktempdir(), "HyperGroupsResp_test.db")
        init_hypergroupsresp_db(db)
        write_outD(joinpath(dir, "outD_EV12_2_ReFoGWs"), train(F = 1200.0))
        nln, lin, files = case_set_responses(db, dir, "refogws", "LXX", JP; Fref)
        @test (lin.run_id, lin.local_id) == ([1, 1, 1, 12], [1, 2, 3, 2])
        @test lin.F_max ≈ [900.0, 1000.0, 1100.0, 1200.0]
        r = read_hgresp(db, "refogws_lin_resp")
        @test (r.run_id, r.local_id) == ([1, 1, 1, 12], [1, 2, 3, 2])
        d2 = mktempdir()
        for i ∈ 1:3
            write_outD(joinpath(d2, "outD_DHG$i"), train())
        end
        nln, lin, _ = case_set_responses(db, d2, "dhg", "LXX", JP; Fref)
        @test lin.dhg_id == 1:3 && all(==("LXX"), lin.case_id)
    end

    @testset "set_stats" begin
        E = collect(range(0.5, 3.0, length = 200))
        Fi = 0.8 .* E .^ 0.9 .* exp.(0.05 .* sin.(1:200))
        lin = DataFrame(Fi_nrm = Fi, E_nrm = E, Smax_nrm = fill(1.0, 200), Smax_JS = collect(range(0.2, 0.6, length = 200)),
                        wdot = fill(0.4 * 9.81, 200))
        st = set_stats(lin; Fthr = 1.2)
        @test isapprox(st.a, 0.8; rtol = 0.02) && isapprox(st.b, 0.9; rtol = 0.02)
        @test st.Ethr ≈ (1.2/st.a)^(1/st.b)
        c = st.counts
        @test c.gt_E1_99th == count(E .≥ st.Ethr) && c.gt_F99th == count(Fi .≥ 1.2)
        @test c.false_pos == count((E .≥ st.Ethr) .& (Fi .≤ 1.2)) && c.false_neg == count((E .≤ st.Ethr) .& (Fi .≥ 1.2))
        @test st.breaking.SB_Smax == count(lin.Smax_JS .≤ 0.3) && st.breaking.PB_Smax == count(lin.Smax_JS .≤ 0.5)
        @test st.breaking.SB_wdot == 0 && st.breaking.PB_wdot == 200
        @test st.gev.quants[2] < st.gev.quants[1] < st.gev.quants[3]          # Q1st < Q2 < Q99th
        @test st.gev_f99 !== nothing && minimum(st.gev_f99.x) ≥ 1.2           # post-hoc screened
        @test set_stats(lin; Fthr = 100.0).gev_f99 === nothing                 # too few above
        # GPD of the trains over the threshold, at the threshold
        G = st.gpd_f99
        @test G !== nothing && G.pars[3] == 1.2 && G.n == count(Fi .≥ 1.2) && minimum(G.x) ≥ 1.2
        @test G.dist isa GeneralizedPareto && G.quants[2] < G.quants[1] < G.quants[3]
        @test set_stats(lin; Fthr = 100.0).gpd_f99 === nothing
    end

    @testset "newwave and long_gev" begin
        nw = newwave(JP; Nr = 20, Lr = 7851.625, fₛ = 8)
        f, S = HGR.spectrum(JP[1], JP[2], JP[3], JP[4], JP[5], Int(floor(2^8 * (1/JP[4] - 1/JP[5])) + 1))
        @test nw.Tz ≈ sqrt(sum(S)/sum(f.^2 .* S))              # √(m₀/m₂) of the spectrum
        @test 0.7 < nw.Tz/JP[2] < 0.9                         # ≈ 0.785Tₚ, not 4.8Tₚ (m₂ ≈ 0.043ωₚ²m₀)
        @test nw.Nwaves ≈ 20 * 7851.625 / nw.Tz && nw.Hrem ≈ JP[1] * sqrt(log(nw.Nwaves)/2)
        @test isapprox(maximum(nw.η), nw.Hrem/2; rtol = 1e-2) && nw.Hmax < nw.Hrem && nw.Hmax_nrm ≈ nw.Hmax/JP[1]   # crest = Hrem/2
        @test length(nw.η) == length(nw.t) && nw.Nr == 20
        G = long_gev((xi = 0.1, sigma = 0.3, mu = 1.0, p99th = 2.5, NMSE = 0.0, AIC = 1.0, BIC = 2.0, KS_stat = 0.1), [1.0, 1.2])
        @test G.quants[1] ≈ median(GeneralizedExtremeValue(1.0, 0.3, 0.1)) && G.quants[3] == 2.5 && G.x == [1.0, 1.2]
        P = long_gpd((u = 0.9, xi = -0.1, sigma = 0.3, p99th = 2.0, NMSE = 0.01, AIC = 1.0, BIC = 2.0, KS_stat = 0.1, n = 2),
                     [1.0, 1.2])
        @test P.pars == (-0.1, 0.3, 0.9) && P.quants[1] ≈ median(GeneralizedPareto(0.9, 0.3, -0.1)) && P.quants[3] == 2.0
        @test P.n == 2 && P.x == [1.0, 1.2]
        # The comparison figures of one family: the five names
        S = (dist = GeneralizedPareto(0.9, 0.25, 0.0), quants = (1.07, 0.9, 2.0), x = [0.95, 1.1, 1.4])
        F = HyperGroupsResponse.cmpr_figures(P, S, 0.9; name = "LXX_cmpr_gpd", fam = "GPD")
        @test first.(F) == ["LXX_cmpr_gpd_" * k for k ∈ ("hist", "pdfs", "quants", "exceed", "multi")]
    end
end

end # module
