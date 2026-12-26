# Database layer: src/func/SQLiteQueries.jl (SQLiteSchemas, SQLitePopulate, SQLiteQuery),
# and the CET registry src/func/cet.jl whose labels key the OFastResp tables.
module TestDatabase

using Test, SQLite, DataFrames
using Statistics, StatsBase, DSP, LaTeXStrings   # func/openfast.jl (resp_channel_stats)

include(joinpath(@__DIR__, "..", "src", "func", "SQLiteQueries.jl"))
include(joinpath(@__DIR__, "..", "src", "func", "cet.jl"))
include(joinpath(@__DIR__, "..", "src", "func", "openfast.jl"))

const INITS = [init_reevent_db, init_ofastresp_db, init_hypergroupsresp_db, init_cwes_db, init_ergees_db, init_decomp_db,
               init_clean_db, init_allclean_db, init_ergees_stats_db, init_dhgs_post_db, init_calibdata_db]
const SNAPSHOT = joinpath(@__DIR__, "data", "schemas.txt")

# Create a fresh database with `init` in `dir` and return its path
function fresh(dir, init)
    p = joinpath(dir, string(nameof(init)) * ".db")
    isfile(p) && rm(p)
    r = init(p)
    r isa SQLite.DB && close(r)
    return p
end

query(p, sql) = (db = SQLite.DB(p); df = DBInterface.execute(db, sql) |> DataFrame; close(db); df)
nrows(p, table) = query(p, "SELECT COUNT(*) AS n FROM $table").n[1]

function schema_text(dir)
    io = IOBuffer()
    for init in INITS
        p = fresh(dir, init)
        println(io, "## ", nameof(init))
        for row in eachrow(query(p, "SELECT name, sql FROM sqlite_master ORDER BY name"))
            println(io, row.sql)
        end
    end
    return String(take!(io))
end

@testset "database" begin
mktempdir() do dir

    @testset "schemas match the snapshot" begin
        current = schema_text(dir)
        if get(ENV, "WAVEGEM_UPDATE_SNAPSHOTS", "0") == "1" || !isfile(SNAPSHOT)
            mkpath(dirname(SNAPSHOT))
            write(SNAPSHOT, current)
            @info "Schema snapshot written to $SNAPSHOT"
        end
        @test current == read(SNAPSHOT, String)
    end

    @testset "init_*_db keeps existing rows" begin
        p = fresh(dir, init_ergees_stats_db)
        add_TDist(p, ("Om", 1.0, 0.5, 3.0, 0.0, 0.0, 0.0, 0.0))
        init_ergees_stats_db(p)
        @test nrows(p, "TDist") == 1
    end

    @testset "OFastResp: writers and readers" begin
        p = fresh(dir, init_ofastresp_db)
        src = ("JONSWAP", "nln", "W1E", "lin")
        add_inp_sea_state(p, src, fill(5.0, 4), [5.0, 5.1, 5.05, 4.8], fill(4.9, 4),
                          8.0, 3.3, 8.1, 3.0, fill(0.05, 4), fill(1.56, 4),
                          [3.3, 2.1, 2.2, 2.0], [0.40, 0.45, 0.44, 0.43])
        @test read_sea_state(p, "lin") == (4.8, 8.1, 3.0)        # fitted Tp and γ
        @test read_sea_state(p, "JONSWAP") == (5.0, 8.0, 3.3)    # nominal Tp and γ
        @test_throws ErrorException read_sea_state(p, "none")
        @test query(p, "SELECT Qp, nu FROM inp_sea_state WHERE source = 'nln'") |> Matrix == [2.1 0.45]

        db = SQLite.DB(p)
        add_resp_extremes(db, "MaxFair", 3, [10.0, 20.0], [1.5, 2.5])
        add_resp_extremes(db, "MaxFair", 3, [10.0, 20.0], [1.5, 2.6])   # same keys: replaced
        @test add_resp_extremes(db, "MaxFair", 4, Float64[], Float64[]) === nothing
        @test_throws DimensionMismatch add_resp_extremes(db, "MaxFair", 5, [1.0], [1.0, 2.0])
        add_resp_extremes(db, "MaxFair", 6, [5.0, 6.0, 7.0], [1.0, 2.0, 3.0])
        add_resp_extremes(db, "MaxFair", 6, [5.5], [1.1])       # rerun with fewer events: no stale rows
        add_resp_extremes(db, "MaxFair", 7, [8.0], [4.0])
        add_resp_extremes(db, "MaxFair", 7, Float64[], Float64[])   # rerun with none: the run's rows go
        add_resp_extremes(db, "MaxPitch", 3, [12.0], [0.1])     # another CET, same run: kept apart
        close(db)
        ext = read_extremes(p, "MaxFair", 3)
        @test ext.cwe_id == [1, 2] && ext.value == [1.5, 2.6]
        ext6 = read_extremes(p, "MaxFair", 6)
        @test ext6.cwe_id == [1] && ext6.t == [5.5] && ext6.value == [1.1]
        @test isempty(read_extremes(p, "MaxFair", 7).cwe_id)
        extp = read_extremes(p, "MaxPitch", 3)
        @test extp.cwe_id == [1] && extp.value == [0.1]
        @test isempty(read_extremes(p, "MaxHeave", 3).cwe_id)

        stats = (20, 7680.0, 5000, 50, 30, 0.03, 0.01, 0.6, 0.0002)
        add_ext_resp_stats(p, "MaxFair", "Weibull", 1020.8, 2, stats)
        add_ext_resp_stats(p, "MaxFair", "Empirical", 1018.0, 2, stats)   # same CET: replaced
        r = query(p, "SELECT CET, thr_source, threshold, Np_diff, Ncwe FROM ext_resp_stats")
        @test nrow(r) == 1 && r.thr_source == ["Empirical"] && r.threshold == [1018.0] &&
              r.Np_diff == [2] && r.Ncwe == [30]

        @test_throws ArgumentError add_thres_peaks_dist(p, ("1", "nln", 1.0))
        add_thres_peaks_dist(p, ("MaxFair", "Weibull", 1.2, 1.5, 0.3, 0.1, 1000.0, missing, 950.0,
                                 1.1, 0.4, missing, 0.01, -20.0))
        add_thres_peaks_dist(p, ("MaxHeave", "Weibull", 1.4, 1.6, 0.3, 0.2, 0.13, 0.136, missing,
                                 1.2, 0.5, missing, 0.02, -10.0))
        r = query(p, "SELECT CET, threshold, resp_mean, init_ref FROM thres_peaks_dist ORDER BY CET")
        @test r.CET == ["MaxFair", "MaxHeave"] && r.threshold == [1000.0, 0.13]
        @test isequal(r.resp_mean, [missing, 0.136]) && isequal(r.init_ref, [950.0, missing])

        add_respstats(p, "LAE", 1, (["FAIRTEN2", "Surge"], [1.0 2 3 4 5 6 7; 9 9 9 9 9 9 9]))
        add_respstats(p, "LAE", 2, (["FAIRTEN2"], [1.0 2 3 7 5 6 7]))
        @test read_fairten2_rms(p) == [4.0, 7.0]

        # resp_stats rows as BatchPostOFast stores them: resp_channel_stats of outD_
        x = [1.0, 2.0, 3.0, 4.0, 10.0]
        S = resp_channel_stats([collect(0.0:4.0) x 2x])
        @test size(S) == (2, 7)
        @test S[1, :] == round.([mean(x), std(x), median(x), rms(x), skewness(x),
                                 kurtosis(x), maximum(x)], digits = 3)
        @test S[2, [1, 2, 3, 4, 7]] == round.([mean(2x), std(2x), median(2x), rms(2x), maximum(2x)], digits = 3)
        @test S[2, 5:6] == S[1, 5:6]   # skewness and kurtosis do not depend on scale
        add_respstats(p, "LAE", 3, (["Surge", "FAIRTEN2"], S))
        @test read_fairten2_rms(p) == [4.0, 7.0, S[2, 4]]

        # The runs with responses (Events.jl): every run of resp_stats, once, sorted, with or
        # without extremes (runs 1 and 2 have none in resp_extremes; 6 and 7 are not in resp_stats)
        add_respstats(p, "LAE", 10, (["FAIRTEN2"], [1.0 2 3 4 5 6 7]))
        @test read_resp_runs(p) == [1, 2, 3, 10]
        pe = joinpath(dir, "no_runs.db"); init_ofastresp_db(pe)
        @test read_resp_runs(pe) == Int[]

        # init_ofastresp_db closes its connection (was left open until 2026-12-13)
        @test init_ofastresp_db(joinpath(dir, "open.db")) === nothing
        tables = query(p, "SELECT name FROM sqlite_master WHERE type = 'table'").name
        @test !any(startswith.(tables, "dhg_"))   # moved to HyperGroupsResp (2026-12-13)
    end

    @testset "HyperGroupsResp: writers and readers" begin
        p = fresh(dir, init_hypergroupsresp_db)
        # One database per case: a nln/lin table pair per set of wave trains, and the NewWave
        tables = sort(query(p, "SELECT name FROM sqlite_master WHERE type = 'table'").name)
        @test tables == sort(["newwave"; "state_snapshots"; ["$(s)_$(e)_resp" for s ∈ ("dhg", "dhg_e99", "refogws", "refogws_p1", "cwe_iso") for e ∈ ("nln", "lin")]])
        vals(N) = DataFrame([Symbol(c) => collect(1.0:N) .* i for (i, c) ∈ enumerate(HGRESP_VALUE_COLS)])

        # Generated sets: keyed by (case_id, dhg_id)
        rows = hcat(DataFrame(case_id = fill("LAE", 3), dhg_id = 1:3), vals(3))
        add_hgresp(p, "dhg_nln_resp", rows)
        r = read_hgresp(p, "dhg_nln_resp")
        @test r.dhg_id == [1, 2, 3] && r.t_Fmax == [1.0, 2.0, 3.0] && r.Fi_nrm == [3.0, 6.0, 9.0]
        @test r.Cs_JS == 21 .* [1.0, 2.0, 3.0] && r.GF_siweh == 12 .* [1.0, 2.0, 3.0]
        add_hgresp(p, "dhg_nln_resp", rows[1:2, :]; clear = true)    # a rerun with fewer trains
        @test nrows(p, "dhg_nln_resp") == 2
        add_hgresp(p, "dhg_e99_lin_resp", rows)
        @test nrows(p, "dhg_e99_lin_resp") == 3
        @test_throws ErrorException add_hgresp(p, "ncdhg_lin_resp", rows)            # renamed dhg
        @test_throws ErrorException add_hgresp(p, "refogws_nln_resp", rows)          # wrong keys
        @test_throws ErrorException add_hgresp(p, "dhg_lin_resp", rows[:, Not(:E2m)]) # missing column

        # Reconstructions: keyed by the event
        k = DataFrame(run_id = [3, 1], local_id = [2, 5])
        add_hgresp(p, "refogws_p1_nln_resp", hcat(k, vals(2)))
        add_hgresp(p, "refogws_p1_nln_resp", hcat(k, vals(2)))
        r = read_hgresp(p, "refogws_p1_nln_resp")
        @test r.run_id == [1, 3] && r.local_id == [5, 2] && r.t_Fmax == [2.0, 1.0] && r.Fi_nrm == [6.0, 3.0]
        add_hgresp(p, "cwe_iso_lin_resp", hcat(k, vals(2)))            # the exact CWEs: keyed by the event too
        r = read_hgresp(p, "cwe_iso_lin_resp")
        @test r.run_id == [1, 3] && r.local_id == [5, 2]
        @test_throws ErrorException add_hgresp(p, "cwe_iso_nln_resp", rows)          # wrong keys

        # NewWave: one row per case, response NULL until its OpenFAST run exists
        nw = NamedTuple{Tuple(Symbol.(NEWWAVE_COLS))}(Tuple(Float64(i) for i ∈ eachindex(NEWWAVE_COLS)))
        add_newwave(p, "LAE", merge(nw, (F_max = missing, Fi_nrm = NaN)))
        r = read_newwave(p, "LAE")
        @test nrow(r) == 1 && r.Nr == [4] && ismissing(r.F_max[1]) && ismissing(r.Fi_nrm[1]) && r.Fi_ref == [19.0]
        add_newwave(p, "LAE", nw)
        @test nrows(p, "newwave") == 1 && read_newwave(p, "LAE").F_max == [17.0]
        @test read_newwave(p, "LAF") === nothing
        @test init_hypergroupsresp_db(joinpath(dir, "hg_open.db")) === nothing
    end

    @testset "OFastResp and ERGEEsStats: references of the long runs" begin
        p = fresh(dir, init_ofastresp_db)
        db = SQLite.DB(p)
        DBInterface.execute(db, "INSERT INTO inp_sea_state (source, Hm0, Tp, gamma) VALUES ('Wave1Elev1', 7.5, 11.8, 2.9)")
        DBInterface.execute(db, "INSERT INTO ext_resp_stats (CET, threshold, Nr, Lr) VALUES ('MaxFair', 1249.1, 20, 7851.625)")
        close(db)
        @test read_long_ref(p) == (Hs = 7.5, Tp = 11.8, gamma = 2.9, threshold = 1249.1, Nr = 20, Lr = 7851.625)
        @test_throws ErrorException read_long_ref(p; CET = "MaxPitch")
        q = fresh(dir, init_ergees_stats_db)
        add_gev_distr(q, ("Fi_moor", 0.1, 0.2, 1.0, 1.5, 0.01, 10.0, 12.0, 0.05))
        @test read_gev_distr(q, "Fi_moor") == (xi = 0.1, sigma = 0.2, mu = 1.0, p99th = 1.5, NMSE = 0.01, AIC = 10.0, BIC = 12.0, KS_stat = 0.05)
        @test read_gev_distr(q, "A") === nothing && read_gev_distr(joinpath(dir, "none.db"), "Fi_moor") === nothing
        add_gpd_distr(q, (variable = "Fi_moor", u = 0.8, xi = -0.1, sigma = 0.3, p99th = 1.9, NMSE = 0.01,
                          AIC = 5.0, BIC = 6.0, KS_stat = 0.04, n = 120))
        @test read_gpd_distr(q, "Fi_moor") == (u = 0.8, xi = -0.1, sigma = 0.3, p99th = 1.9, NMSE = 0.01, AIC = 5.0,
                                               BIC = 6.0, KS_stat = 0.04, n = 120)
        @test read_gpd_distr(q, "A") === nothing && read_gpd_distr(joinpath(dir, "none.db"), "Fi_moor") === nothing
        # An ERGEEsStats.db of before 2026-12-18 has no GPD_Distros
        q0 = joinpath(dir, "old_stats.db"); db0 = SQLite.DB(q0)
        DBInterface.execute(db0, "CREATE TABLE GEV_Distros (variable TEXT)"); close(db0)
        @test read_gpd_distr(q0, "Fi_moor") === nothing
    end

    @testset "ERGEEs: event results" begin
        p = fresh(dir, init_ergees_db)
        db = SQLite.DB(p)
        st = ergees_stmts(db)
        # As returned by ERGEEs.ergees_event and ERGEEs.ergees_norm
        res(N) = (tᶜ = [-20.0, 50.0, 5.0, 30.0][1:N], T = [25.0, 18.0, 6.0, 5.0][1:N],
                  A = [3.0, 1.5, 0.2, 0.1][1:N], ω̃ₙ = fill(0.63, N), ϕ̃ₙ = [0.1, -0.2, 0.3, 0.4][1:N])
        nrm(N; maxA = 0.75) = ((Om = 1.01, phi_tld = 0.5, DelT_norm = 20.0, N_1p = 2.0, N_2p = 1.0,
                                maxA = maxA, NMSE_u = 0.01, NMSE_u_1p = 0.02, N_iter_1p = 120, N_iter_2p = 0),
                               (pass = [1, 1, 2, 2][1:N], n = [1, 2, 1, 2][1:N], A = res(N).A ./ 4,
                                T = res(N).T ./ 10, T_d = res(N).T ./ 25, t_c = res(N).tᶜ ./ 10,
                                t_c_d = res(N).tᶜ ./ 25, Om_n = fill(1.0, N), phi_n = res(N).ϕ̃ₙ))
        add_ergees_event!(db, st, 1, 4, res(4), nrm(4))
        add_ergees_event!(db, st, 2, 1, res(3), nrm(3; maxA = missing))
        dim, _ = query_table(db, "gee_pars_dim"; cond = "run_id = 1 AND local_id = 4", order = "pass, n")
        @test dim.pass == [1, 1, 2, 2] && dim.t_c == [-20.0, 50.0, 5.0, 30.0] && dim.omega_n == fill(0.63, 4)
        gee, _ = query_table(db, "gee_pars"; cond = "run_id = 1", order = "pass, n")
        @test gee.t_c_d == [-20.0, 50.0, 5.0, 30.0] ./ 25
        c, _ = query_table(db, "cwe_pars"; order = "run_id")
        @test nrow(c) == 2 && c.NMSE_u_1p == [0.02, 0.02] && c.maxA[1] == 0.75 && ismissing(c.maxA[2])
        # Intervals (view): per event and pass, centres sorted in time
        iv, _ = query_table(db, "peak_intervals"; cond = "run_id = 1", order = "pass, n")
        @test iv.pass == [1, 2] && iv.n == [1, 1]
        @test iv.Delta_t_c ≈ [70.0, 25.0] ./ 10 && iv.Delta_t_c_d ≈ [70.0, 25.0] ./ 25
        @test nrow(query_table(db, "peak_intervals"; cond = "run_id = 2 AND pass = 2")[1]) == 0  # one GEE
        # A rerun of an event replaces all its rows (fewer GEEs: none left behind), not others'
        add_ergees_event!(db, st, 1, 4, res(2), nrm(2))
        @test nrow(query_table(db, "gee_pars"; cond = "run_id = 1")[1]) == 2
        @test nrow(query_table(db, "gee_pars_dim"; cond = "run_id = 1")[1]) == 2
        @test nrow(query_table(db, "peak_intervals"; cond = "run_id = 1")[1]) == 1
        @test nrow(query_table(db, "gee_pars"; cond = "run_id = 2")[1]) == 3
        @test nrow(query_table(db, "cwe_pars")[1]) == 2
        @test_throws DimensionMismatch add_ergees_event!(db, st, 3, 1, res(3), nrm(2))
        @test nrow(query_table(db, "cwe_pars"; cond = "run_id = 3")[1]) == 0
        close(db)
    end

    @testset "ERGEEs and ReEvent: datasets for the statistics" begin
        pe = fresh(dir, init_ergees_db)
        pr = fresh(dir, init_reevent_db)
        db = SQLite.DB(pe)
        st = ergees_stmts(db)
        # Three events; event (1,2): the dominant 1st-pass GEE (n = 1) is the later one in time;
        # event (2,1): no 1st-pass GEE (maxA NULL), left out of the event datasets
        cwe(maxA) = (Om = 1.0, phi_tld = 0.1, DelT_norm = 20.0, N_1p = 2.0, N_2p = 1.0, maxA = maxA,
                     NMSE_u = 0.01, NMSE_u_1p = 0.03, N_iter_1p = 10, N_iter_2p = 5)
        ev(pass, n, tc, A, T) = (res = (tᶜ = tc, T = T, A = A, ω̃ₙ = fill(0.6, length(tc)), ϕ̃ₙ = zeros(length(tc))),
                                 gee = (pass = pass, n = n, A = A ./ 4, T = T ./ 10, T_d = T ./ 25, t_c = tc ./ 10,
                                        t_c_d = tc ./ 25, Om_n = fill(1.0, length(tc)), phi_n = zeros(length(tc))))
        e = ev([1, 1, 2], [1, 2, 1], [0.0, -50.0, 20.0], [2.0, 1.0, 0.4], [20.0, 10.0, 5.0])
        add_ergees_event!(db, st, 1, 2, e.res, (cwe(0.5), e.gee))
        e = ev([1, 1], [1, 2], [-10.0, 40.0], [2.0, 0.5], [20.0, 5.0])
        add_ergees_event!(db, st, 1, 1, e.res, (cwe(0.6), e.gee))
        e = ev([2], [1], [0.0], [0.3], [4.0])
        add_ergees_event!(db, st, 2, 1, e.res, (cwe(missing), e.gee))

        # GEEs in physical units for ReEvent
        g = read_gees_dim(gees_dim_stmt(db), 1, 2)
        @test g.pass == [1, 1, 2] && g.t_c == [0.0, -50.0, 20.0] && g.A == [2.0, 1.0, 0.4]
        @test_throws KeyError read_gees_dim(gees_dim_stmt(db), 3, 1)
        close(db)

        # Reconstructions: time histories and errors of both
        rdb = SQLite.DB(pr)
        rst = reevent_stmts(rdb)
        stats(x) = (t_NMSE = x, t_CCR = 0.9, t_CS = 0.8, s_NMSE = 2x, s_CCR = 0.7, s_CS = 0.6)
        r(x) = (t = collect(0.0:0.5:2.0), η = fill(x, 5), ηᵣ = fill(2x, 5), η₁ₚ = fill(3x, 5),
                stats = stats(x), stats₁ₚ = stats(10x))
        for (k, x) ∈ (((1, 1), 0.1), ((1, 2), 0.2), ((2, 1), 0.3))
            add_reevent_event!(rdb, rst, k..., r(x))
        end
        add_reevent_event!(rdb, rst, 1, 1, r(0.1))     # a rerun replaces the rows
        @test nrows(pr, "recon_stats") == 6 && nrows(pr, "time_histories") == 3
        h = read_reevent_elev(rdb, 1, 2)
        @test h.time == 0.0:0.5:2.0 && h.event == fill(0.2, 5) && h.ReFoGWs_P1 ≈ fill(0.6, 5)
        @test_throws KeyError read_reevent_elev(rdb, 9, 9)
        @test_throws DimensionMismatch add_reevent_event!(rdb, rst, 3, 1, merge(r(0.1), (η₁ₚ = [1.0],)))
        close(rdb)

        # 1st pass: events (1,1), (1,2) in order; event (2,1) left out with a warning
        ds = @test_logs (:warn, r"1 event") read_ergees_datasets(pe, pr; pass = 1)
        @test ds.keys.run_id == [1, 1] && ds.keys.local_id == [1, 2]
        @test ds.CWE[:, 4] == [2.0, 2.0] && ds.CWE[:, 5] == [0.6, 0.5]
        @test size(ds.GEE) == (4, 7) && ds.GEE[:, 4] == [-1.0, 4.0, 0.0, -5.0]   # t_c, by event and n
        @test ds.Dt ≈ [50 2; 50 2] ./ [10 1; 10 1] && ds.Dt_ev == [1, 2]
        # Keys of the GEEs and intervals, in their row order
        @test ds.GEE_keys.local_id == [1, 1, 2, 2] && ds.GEE_keys.n == [1, 2, 1, 2] && all(ds.GEE_keys.run_id .== 1)
        @test ds.Dt_keys.local_id == [1, 2] && all(ds.Dt_keys.run_id .== 1)
        @test ds.recon[:, 1] == [0.03, 0.03] && ds.recon[:, 2] ≈ [1.0, 2.0]       # NMSE_u_1p; ReFoGWs_P1
        # 2nd pass: N_2p, NMSE_u, ReFoGWs; the 2nd-pass GEE of the left-out event is kept
        ds2 = read_ergees_datasets(pe, pr; pass = 2)
        @test ds2.CWE[:, 4] == [1.0, 1.0] && ds2.recon[:, 1] == [0.01, 0.01] && ds2.recon[:, 2] ≈ [0.1, 0.2]
        @test size(ds2.GEE, 1) == 2 && isempty(ds2.Dt)
        @test_throws ArgumentError read_ergees_datasets(pe, pr; pass = 12)
        @test_throws ArgumentError read_ergees_datasets(pe, joinpath(dir, "missing.db"); pass = 1)
        @test !isfile(joinpath(dir, "missing.db"))

        # Dominant GEE (pass 1, n = 1) and the interval to the GEE before it in time
        @test read_tcr_dom(pe) ≈ [-10.0, 0.0] ./ 25
        @test_throws ArgumentError read_tcr_dom(joinpath(dir, "missing.db"))   # no empty file left
        @test extract_preceding_intervals(pe) ≈ [50.0 / 25]       # only event (1,2)
        @test extract_preceding_intervals(joinpath(dir, "missing.db")) == Float64[]
        R = calculate_ratios(pe)
        @test size(R) == (2, 3) && R[:, 1] ≈ [2.0, 2.0] && R[:, 2] ≈ [0.25, 2.0] && R[:, 3] ≈ [0.25, 2.0]
    end

    @testset "CET registry: normalising periods" begin
        P = (102.388, 17.354, 26.253)   # FOWT 1: surge, heave, pitch
        @test cet_periods(1, P) == (102.388, 26.253)   # MaxFair: surge, pitch
        @test cet_periods(2, P) == (26.253, 26.253)    # MaxPitch
        @test cet_periods(3, P) == (17.354, 17.354)    # MaxHeave
        @test_throws ArgumentError cet_periods(4, P)
    end

    @testset "CWEs: time histories and parameters" begin
        p = fresh(dir, init_cwes_db)
        db = SQLite.DB(p)
        t = collect(-1.0:0.5:2.0)
        stmt = lin_elev_stmt(db, "time_histories")
        add_lin_elev!(stmt, "MaxFair", 1, 7, -0.5, 1.5, t, sin.(t), 2 .* t, t, t, t)
        # Time histories are stored as raw Float64 bytes and read back exactly
        sel = SQLite.Stmt(db, "SELECT time, lin AS elev FROM time_histories WHERE CET = ? AND run_id = ? AND local_id = ?")
        tt, e = read_lin_elev(sel, "MaxFair", 1, 7)
        @test tt == t && e == 2 .* t
        @test_throws KeyError read_lin_elev(sel, "MaxFair", 1, 8)
        @test_throws KeyError read_lin_elev(sel, "MaxPitch", 1, 7)
        @test_throws DimensionMismatch add_lin_elev!(stmt, "MaxFair", 1, 9, -0.5, 1.5, t, t[1:2], t, t, t, t)
        # The CWE limits must be samples of the stored time, in order
        @test_throws ArgumentError add_lin_elev!(stmt, "MaxFair", 1, 9, -0.4, 1.5, t, t, t, t, t, t)
        @test_throws ArgumentError add_lin_elev!(stmt, "MaxFair", 1, 9, 1.5, -0.5, t, t, t, t, t, t)
        bsel = SQLite.Stmt(db, "SELECT t_lb, t_ub FROM time_histories WHERE CET = ? AND run_id = ? AND local_id = ?")
        @test read_cwe_band(bsel, "MaxFair", 1, 7) == (-0.5, 1.5)
        @test_throws KeyError read_cwe_band(bsel, "MaxHeave", 1, 7)

        # The same (run_id, local_id) of another CET is a different event, kept alongside
        add_lin_elev!(stmt, "MaxPitch", 1, 7, -1.0, 2.0, t, t, -t, t, t, t)
        @test read_lin_elev(sel, "MaxFair", 1, 7)[2] == 2 .* t
        @test read_lin_elev(sel, "MaxPitch", 1, 7)[2] == -t

        # query_table on an open connection (left open) and on a path: event list of a run,
        # as in BatchERGEEs.jl
        add_lin_elev!(stmt, "MaxFair", 1, 3, -0.5, 1.5, t, t, t, t, t, t)
        add_lin_elev!(stmt, "MaxFair", 2, 1, -0.5, 1.5, t, t, t, t, t, t)
        evs, cols = query_table(db, "time_histories"; cols="local_id", cond="CET = ? AND run_id = ?",
                                params=("MaxFair", 1), order="local_id")
        @test evs.local_id == [3, 7]
        @test cols == ["CET", "run_id", "local_id", "t_lb", "t_ub", "time", "nln", "lin",
                       "minus_2nd", "plus_2nd", "third"]
        @test isopen(db)
        @test_throws ErrorException query_table(db, "time_histories"; cols="elev")   # unknown column
        @test_throws ErrorException query_table(db, "lin_elev")                     # unknown table

        norm_out = (0, 0, 0, 1.23456, 0.98765, 0, 0)
        JS_out = (5.0, 8.0, 0, 1.5, 0.2, 0, 0, 0)
        add_cwe_params!(db, "params_lin", "MaxFair", 1, 7, 10.12345, 6.0, 1.1, 2.2, 30.0, -1.0, norm_out, JS_out, (5, 2, 3))
        add_cwe_params!(db, "params_lin", "MaxPitch", 1, 7, 8.0, 6.0, 1.1, 2.2, 30.0, -1.0, norm_out, JS_out, (5, 2, 3))
        @test_throws ErrorException add_cwe_params!(db, "other", "MaxFair", 1, 7, 1, 1, 1, 1, 1, 1, norm_out, JS_out, (1, 1, 1))
        close(db)
        r = query(p, "SELECT Hmax, E_nrm, Smax_nrm, N_high FROM params_lin WHERE CET = 'MaxFair'")
        @test (r.Hmax[1], r.E_nrm[1], r.Smax_nrm[1], r.N_high[1]) == (10.123, 1.235, 0.988, 5)  # rounded to 3 digits
        @test nrows(p, "params_lin") == 2
        df, _ = query_table(p, "time_histories"; cols=["run_id", "local_id"], cond="CET = 'MaxFair'",
                            order="run_id, local_id")
        @test (df.run_id, df.local_id) == ([1, 1, 2], [3, 7, 1])
    end

    @testset "Decomp: one run in all four tables" begin
        p = fresh(dir, init_decomp_db)
        db = SQLite.DB(p)
        t = collect(0:0.125:1.0)
        comps = [sin.(t) cos.(t) -0.1 .* t t.^2 0.01 .* t]
        par(k) = (Hs = 1.0k, Tp = 10.0, Hmax = k ≤ 2 ? 2.0 : missing, om_inst = k ≤ 2 ? 0.6 : missing,
                  Nw = k ≤ 2 ? 5k : missing, Nwe = k ≤ 2 ? 2 : missing, E = 0.1,
                  mean = 0.0, std = 0.25, rms = 0.25, skew = 0.1, kurt = -0.2)
        pars = [par(k) for k in 1:5]
        f = collect(0:0.1:0.5)
        amp = reshape(collect(1.0:30.0), 6, 5)
        phi = -amp ./ 30
        prov = (tstart = 340.0, tend = 8191.75, n = length(t), dt = 0.125, Nfft = 17,
                fcut = 0.53125, Ti = 1.88, Te = 32.0, gamma = 3.3, gamma_fit = 3.1,
                welch_nseg = 4096, recon_err = 2e-5, git_commit = "abc", git_dirty = true,
                created = "2026-12-11T00:00:00")
        add_decomp_run!(db, 3, t, comps, pars, f, amp, phi, prov)

        # Time histories and spectra are stored as raw Float64 bytes and read back exactly
        e = read_decomp_elev(db, 3; cols = ("time", "lin", "third"))
        @test keys(e) == (:time, :lin, :third)
        @test e.time == t && e.lin == comps[:, 2] && e.third == comps[:, 5]
        @test read_decomp_elev(db, 3).lin == comps[:, 2]          # default: time and lin
        @test_throws KeyError read_decomp_elev(db, 4)
        @test_throws ErrorException read_decomp_elev(db, 3; cols = ("elev",))
        f2, amp2, phi2 = read_decomp_spectra(db, 3)
        @test (f2, amp2, phi2) == (f, amp, phi)
        @test_throws KeyError read_decomp_spectra(db, 4)

        cp_, _ = query_table(db, "comp_pars"; cols = ["component", "Hs", "Hmax", "om_inst", "Nw"], order = "Hs")
        @test cp_.component == ["nln", "lin", "minus_2nd", "plus_2nd", "third"]
        @test isequal(cp_.Nw, [5, 10, missing, missing, missing])   # NULL for bound components
        @test isequal(cp_.Hmax, [2.0, 2.0, missing, missing, missing])
        @test isequal(cp_.om_inst, [0.6, 0.6, missing, missing, missing])
        pv, _ = query_table(db, "provenance"; cols = ["n", "Nfft", "git_dirty", "git_commit"])
        @test (pv.n[1], pv.Nfft[1], pv.git_dirty[1], pv.git_commit[1]) == (9, 17, 1, "abc")

        # Rewriting a run replaces its rows
        add_decomp_run!(db, 3, t, 2 .* comps, pars, f, amp, phi, prov)
        @test read_decomp_elev(db, 3).lin == 2 .* comps[:, 2]
        @test nrows(p, "comp_pars") == 5 && nrows(p, "elev_decomp") == 1

        # Inconsistent input is refused before anything is written
        @test_throws DimensionMismatch add_decomp_run!(db, 5, t, comps[:, 1:4], pars, f, amp, phi, prov)
        @test_throws DimensionMismatch add_decomp_run!(db, 5, t, comps, pars, f, amp[:, 1:4], phi, prov)
        @test_throws ErrorException add_decomp_run!(db, 5, t, comps, pars, f, amp, phi, (tstart = 0.0,))
        @test nrows(p, "provenance") == 1

        # The runs and their settings, in run order (BatchPostOFast)
        add_decomp_run!(db, 1, t, comps, pars, f, amp, phi, merge(prov, (tstart = 334.0,)))
        rp = read_decomp_provenance(db)
        @test rp.run_id == [1, 3] && rp.tstart == [334.0, 340.0] && rp.tend == [8191.75, 8191.75]
        @test rp.fcut == [0.53125, 0.53125] && rp.gamma == [3.3, 3.3]
        close(db)
        @test nrow(read_decomp_provenance(SQLite.DB(fresh(dir, init_decomp_db)))) == 0
    end

    @testset "CleanDsets: per case and pooled" begin
        c = fresh(dir, init_clean_db)
        ev = DataFrame(run_id = [1, 1, 2], local_id = [1, 2, 1])
        gk = DataFrame(run_id = [1, 1, 1, 2], local_id = [1, 1, 2, 1], n = [1, 2, 1, 1])
        G = Float64.([1 2 3 4 5 6 7; 11 12 13 14 15 16 17; 21 22 23 24 25 26 27; 31 32 33 34 35 36 37])
        add_clean_rows(c, :CWE, ev, Float64.([1 2 3 4 5; 6 7 8 9 10; 11 12 13 14 15]), [true, false, true])
        add_clean_rows(c, :Fmoor, ev, [0.5, 0.6, 0.7], [true, false, true])
        add_clean_rows(c, :recon, ev, ones(3, 6), [true, false, true])
        add_clean_rows(c, :GEE, gk, G, [true, true, false, false])
        add_clean_rows(c, :Dt, gk[1:2, :], [1.0 2; 4 5], [true, false])
        add_clean_rows(c, :GEE, gk, G, [true, true, false, false])   # a rerun replaces the rows
        add_samples(c, (["A"], [1.0 2 3 4 5 6]))
        flags = DataFrame(run_id = [1, 1, 2], local_id = [1, 2, 1], F_cwe = [1300.0, 1300, 1400],
                          F_rec = [1250.0, 1000, missing], ratio = [1250 / 1300, 1000 / 1300, missing],
                          kept = [true, false, false], reason = ["above_threshold", "below_threshold", "no_response"])
        add_event_flags(c, flags)
        add_conditioning(c, (pass = 1, fcond = true, recon_set = "refogws_p1_nln_resp", threshold = 1249.1,
                             margin = 0.0, dt_floor = 0.6, iqr_k = 1.5))
        @test nrows(c, "GEE") == 4 && nrows(c, "event_flags") == 3
        @test ismissing(query(c, "SELECT F_rec FROM event_flags WHERE run_id = 2").F_rec[1])
        @test query(c, "SELECT threshold FROM conditioning").threshold == [1249.1]
        @test query(c, "SELECT iqr_k FROM conditioning").iqr_k == [1.5]

        # The readers return the kept rows, in key order; GEE columns A, T, Td, tc, tcd, Om_n, phi_n
        gee, cwe, dt, F = read_clean_dbs(c)
        @test gee == G[1:2, :] && cwe == Float64.([1 2 3 4 5; 11 12 13 14 15]) && dt == [1.0 2] && F == [0.5, 0.7]
        @test_throws ErrorException add_clean_rows(c, :GEE, gk, G[:, 1:6], trues(4))
        @test_throws ErrorException add_clean_rows(c, :GEE, ev, ones(3, 7), trues(3))     # no n
        @test_throws ErrorException add_clean_rows(c, :other, ev, ones(3, 7), trues(3))
        @test_throws ArgumentError read_clean_dbs(joinpath(dir, "missing.db"))
        # The CWE peaks of the long-run reference GEV: every event, kept or not (2026-12-15)
        @test read_cwe_peaks(c) == [0.5, 0.6, 0.7]
        @test_throws ArgumentError read_cwe_peaks(joinpath(dir, "missing.db"))

        # Pooled: every row under its case; pooling again replaces (was appended until 2026-12-14)
        a = fresh(dir, init_allclean_db)
        pool_clean_db(c, a, "LEH")
        pool_clean_db(c, a, "LEH")
        pool_clean_db(c, a, "LCH")
        @test nrows(a, "GEE") == 8 && nrows(a, "event_flags") == 6 && nrows(a, "conditioning") == 2
        all_gee, all_cwe, all_dt, all_F = read_combined_clean_db(a)
        @test all_gee == [gee; gee] && all_cwe == [cwe; cwe] && all_dt == [dt; dt] && all_F == [F; F]
        @test query(a, "SELECT DISTINCT case_id FROM GEE ORDER BY case_id").case_id == ["LCH", "LEH"]
        @test read_cwe_peaks(a) == [0.5, 0.6, 0.7, 0.5, 0.6, 0.7]   # LCH then LEH, all rows
    end

    @testset "ERGEEsStats: fits and quantiles" begin
        p = fresh(dir, init_ergees_stats_db)
        add_distributions(p, (["A", "T"], ["Weibull", "Gamma"], [1.0 2 NaN 0 0 0 0 0 0 0 0 0; 3 4 0 0 0 0 0 0 0 0 0 0]))
        d = read_distributions(p)
        @test d["A"].distribution == "Weibull" && d["A"].par2 == 2.0 && isnan(d["A"].mean)  # NULL → NaN
        @test d["A"].shift == 0.0 && d["T"].mean == 0.0
        # Shifted fits keep their shift, unrounded
        add_distributions(p, (["Dtcd"], ["Weibull"], [1.5 0.3 0 0 0 0 0 0 0 0 0 0]); shift = [0.28683])
        @test read_distributions(p)["Dtcd"].shift == 0.28683
        @test_throws AssertionError add_distributions(p, (["A"], ["Weibull"], [1.0 2 0 0 0 0 0 0 0 0 0 0]); shift = [0.0, 1.0])
        @test_throws ArgumentError read_distributions(joinpath(dir, "missing_stats.db"))
        # Gaussian mixtures
        add_mixture(p, (variable = "Dtcd", w1 = 0.6, mu1 = 0.5, sigma1 = 0.1, w2 = 0.4, mu2 = 0.9, sigma2 = 0.2,
                        x_crit = 0.63, loglik = 10.0, AIC = -8.0, BIC = -1.0, n = 100))
        mx, _ = query_table(p, "mixtures")
        @test nrow(mx) == 1 && mx.w2[1] == 0.4 && mx.n[1] == 100 && mx.x_crit[1] == 0.63
        add_TDist(p, ("Om", 1.0, 0.5, 3.0, 0.0, 0.0, 0.0, 0.0))
        @test read_TDist(p) == Dict("Om" => (1.0, 0.5, 3.0))
        # With the sample and its fences (tcd_dom)
        add_TDist(p, ("tcd_dom", -0.1, 0.12, 14.0, 0.0, 0.0, 0.0, 0.0); n = 423, n_all = 471, x_lb = -0.419, x_ub = 0.229)
        @test read_TDist(p)["tcd_dom"] == (-0.1, 0.12, 14.0)
        td, _ = query_table(p, "TDist"; cond = "variable = 'tcd_dom'")
        @test td.n[1] == 423 && td.n_all[1] == 471 && td.x_lb[1] == -0.419 && td.x_ub[1] == 0.229
        @test all(ismissing, query_table(p, "TDist"; cond = "variable = 'Om'")[1].x_lb)
        # Fences of each variable (missing: none applied); a rerun replaces the row
        add_fences(p, [(variable = "A", k = 1.5, n = 95, n_all = 100, x_lb = 0.1, x_ub = 1.4),
                       (variable = "N", k = missing, n = 50, n_all = 50, x_lb = missing, x_ub = missing)])
        add_fences(p, [(variable = "A", k = 1.5, n = 96, n_all = 100, x_lb = 0.1, x_ub = 1.5)])
        fc = read_fences(p)
        @test fc.variable == ["A", "N"] && fc.n == [96, 50] && fc.x_ub[1] == 1.5
        @test ismissing(fc.k[2]) && ismissing(fc.x_lb[2])
        @test_throws ArgumentError read_fences(joinpath(dir, "missing_stats.db"))
        add_gev_distr(p, ("Fi_norm", 0.1, 0.2, 0.3, 0.4, 0.0, 0.0, 0.0, 0.0))
        name, pars = read_GEV_distros(p)
        @test name == "Fi_norm" && pars == [0.1 0.2 0.3]
        # Shorter vectors are padded with NULL and the padding dropped on reading
        add_gev_quantiles(p, ([1.0, 2.0], [0.5, 0.1], [1.0], [0.4]))
        @test read_fmoor_quants(p) == ([1.0, 2.0], [0.5, 0.1], [1.0], [0.4])

        # Known issue: a second call appends instead of replacing
        add_gev_quantiles(p, ([1.0, 2.0], [0.5, 0.1], [1.0], [0.4]))
        @test_broken nrows(p, "Fmoor_quants") == 2
        # Known issue: with two fits, the name is the first row's but the parameters are all rows'
        add_gev_distr(p, ("Other", 9.0, 9.0, 9.0, 0.4, 0.0, 0.0, 0.0, 0.0))
        name, pars = read_GEV_distros(p)
        @test_broken length(name) == size(pars, 1)
    end

    @testset "DHGs_post: per-case rows" begin
        p = fresh(dir, init_dhgs_post_db)
        add_GEV_pars(p, "GEV_DHGs_Fi_norm", (1, "LAE"), ((0.1, 0.2, 0.3), (1.0, 2.0, 3.0), (0.0, 1.0, 2.0, 0.1)))
        add_GEV_pars(p, "GEV_DHGs_Fi_norm", (1, "LAE"), ((0.5, 0.2, 0.3), (1.0, 2.0, 3.0), (0.0, 1.0, 2.0, 0.1)))
        @test query(p, "SELECT xi FROM GEV_DHGs_Fi_norm").xi == [0.5]       # replaced
        @test_throws ErrorException add_GEV_pars(p, "other", (1, "LAE"), ((0.1, 0.2, 0.3), (1.0, 2.0, 3.0), (0.0, 1.0, 2.0, 0.1)))
        add_E1_power_law(p, (1, "LAE"), 1.0, 2.0, 3.0, 4.0, 5, 6, 7, 8)
        add_breaking(p, (1, "LAE"), 1, 2, 3, 4)
        add_long_stats(p, (1, "LAE"), 5.0, 8.0, 0.05, 1.2, 1000.0)
        @test all(nrows(p, t) == 1 for t in ("E1_power_law", "breaking", "long_stats"))
        add_GEV_pars(p, "GEV_DHGs_F99_Fi_norm", (1, "LAE"), ((0.1, 0.2, 0.3), (1.0, 2.0, 3.0), (0.0, 1.0, 2.0, 0.1)))
        @test nrows(p, "GEV_DHGs_F99_Fi_norm") == 1
        g = ((-0.1, 0.3, 0.9), (1.1, 0.9, 2.0), (0.01, 1.0, 2.0, 0.05), 120)
        add_GPD_pars(p, "GPD_long_Fi_norm", (1, "LAE"), g)
        add_GPD_pars(p, "GPD_DHGs_F99_Fi_norm", (1, "LAE"), g)
        add_GPD_pars(p, "GPD_DHGs_F99_Fi_norm", (1, "LAE"), ((0.2, 0.3, 0.9), g[2:end]...))
        @test query(p, "SELECT xi, u, n FROM GPD_DHGs_F99_Fi_norm") == DataFrame(xi = [0.2], u = [0.9], n = [120])   # replaced
        @test nrows(p, "GPD_long_Fi_norm") == 1
        @test_throws ErrorException add_GPD_pars(p, "GEV_long_Fi_norm", (1, "LAE"), g)
        # A case written under another case_no (a run on a subset of the cases) replaces its
        # row rather than adding one; the other cases stay (2026-12-18)
        gv = ((0.1, 0.2, 0.3), (1.0, 2.0, 3.0), (0.0, 1.0, 2.0, 0.1))
        for no ∈ (1, 2)
            add_GEV_pars(p, "GEV_DHGs_Fi_norm", (no, "LAF"), gv)
            add_GEV_pars(p, "GEV_DHGs_F99_Fi_norm", (no, "LAF"), gv)
            add_GEV_pars(p, "GEV_long_Fi_norm", (no, "LAF"), gv)
            add_GPD_pars(p, "GPD_long_Fi_norm", (no, "LAF"), g)
            add_GPD_pars(p, "GPD_DHGs_F99_Fi_norm", (no, "LAF"), g)
            add_E1_power_law(p, (no, "LAF"), 1.0, 2.0, 3.0, 4.0, 5, 6, 7, 8)
            add_breaking(p, (no, "LAF"), 1, 2, 3, 4)
            add_long_stats(p, (no, "LAF"), 5.0, 8.0, 0.05, 1.2, 1000.0)
        end
        for t ∈ ("GEV_DHGs_Fi_norm", "GEV_DHGs_F99_Fi_norm", "GEV_long_Fi_norm", "GPD_long_Fi_norm",
                 "GPD_DHGs_F99_Fi_norm", "E1_power_law", "breaking", "long_stats")
            @test query(p, "SELECT case_no, case_id FROM $t WHERE case_id = 'LAF'") == DataFrame(case_no = [2], case_id = ["LAF"])
        end
        @test query(p, "SELECT case_no FROM long_stats WHERE case_id = 'LAE'").case_no == [1]
        tables = query(p, "SELECT name FROM sqlite_master WHERE type = 'table'").name
        @test "NewWave" ∉ tables      # moved to newwave of HyperGroupsResp (2026-12-14)

        # Correlations of the wave metrics with the response: long format, per case and source
        rows = DataFrame(metric = ["E_nrm", "Gmax"], n = [200, 198], pearson = [0.83, 0.87], spearman = [0.8, NaN])
        add_resp_correlations(p, (1, "LAE"), "set", rows)
        add_resp_correlations(p, (1, "LAE"), "cwe", rows[1:1, :])
        add_resp_correlations(p, (2, "LAF"), "set", rows)
        add_resp_correlations(p, (1, "LAE"), "set", rows[2:2, :])       # a rerun replaces the case's rows
        r = read_resp_correlations(p; case_id = "LAE")
        @test (r.source, r.metric) == (["cwe", "set"], ["E_nrm", "Gmax"])
        @test r.n == [200, 198] && r.pearson == [0.83, 0.87] && ismissing(r.spearman[2])   # NaN stored as NULL
        @test nrow(read_resp_correlations(p)) == 4
    end

    @testset "CET registry (labels of the CET columns)" begin
        @test [c.label for c in CETS] == ["MaxFair", "MaxPitch", "MaxHeave"]
        @test [c.peak_fit for c in CETS] == ["Weibull", "Rayleigh", "Rayleigh"]
        @test all(c.thr_source ∈ ("Empirical", c.peak_fit) for c in CETS)
        @test_throws ArgumentError cet_info(0)
        @test_throws ArgumentError cet_info(4)
        ch = (FAIRTEN1 = [1.0], FAIRTEN2 = [2.0], Pitch = [3.0], Heave = [4.0])
        @test cet_response(1, 1; ch...) == [2.0]
        @test cet_response(1, 4; ch...) == [1.0]
        @test cet_response(2, 1; ch...) == [3.0]
        @test cet_response(3, 1; ch...) == [4.0]
        @test [c.demean for c in CETS] == [false, true, true]   # mean kept for tension only
    end

    @testset "Arrival rates without the transient" begin
        # Two joined runs of 10 samples, transient 3: indices 1–3 and 11–13 are left out
        @test count_after_transient([1, 3, 4, 10, 11, 13, 14, 20], 10, 3) == 4
        @test count_after_transient(Int[], 10, 3) == 0
        # LCF (2026-12-26): r_cwe from the counts, not from the rounded factors (0.001107, not 0.00111)
        r = cwe_rates(20, 7723.75, 21962, 224, 171)
        @test r == (r0 = 0.1422, P99th = 0.0102, Ccwe = 0.7634, rcwe = 0.001107)
    end

    @testset "CET response normalisation (mean removed for pitch and heave)" begin
        x = 0.136 .+ 0.13 .* sin.(range(0, 20π; length = 4001))[1:4000]   # whole periods
        μ, ref = resp_reference(x, true)
        @test μ ≈ 0.136 && ref ≈ 0.13 / √2                       # rms about the mean
        μ0, ref0 = resp_reference(x, false)
        @test μ0 == 0.0 && ref0 ≈ sqrt(0.136^2 + 0.13^2 / 2)     # plain rms, as for tension
        # Normalised value 0 at the peak threshold μ + ref; back to response units exactly
        @test resp_normalise(μ + ref, μ, ref) ≈ 0.0 atol = 1e-12
        x̅ = resp_normalise(x, μ, ref)
        @test resp_absolute(x̅, μ, ref) ≈ x
        @test resp_absolute(1.5, μ, ref) ≈ μ + 2.5ref               # threshold X₉₉ in absolute units
        # With μ = 0 the normalisation is the former peaks/rms − 1
        @test resp_normalise(x, 0.0, ref0) ≈ x ./ ref0 .- 1
    end

end
end

end # module
