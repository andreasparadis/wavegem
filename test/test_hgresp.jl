# Post-processing of the OpenFAST responses to input wave trains: src/HyperGroupsResponse.jl
# (set_files, set_keys, train_response, set_stats, newwave, long_gev) and case_set_responses of
# src/func/hgresp_io.jl, on synthetic OpenFAST outputs.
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
    end

    @testset "newwave and long_gev" begin
        nw = newwave(JP; Nr = 20, Lr = 7851.625, fₛ = 8)
        @test nw.Tz ≈ JP[2]/sqrt(0.043)                       # m₂ ≈ 0.043ωₚ²m₀ (docs/issues.md)
        @test nw.Nwaves ≈ 20 * 7851.625 / nw.Tz && nw.Hrem ≈ JP[1] * sqrt(log(nw.Nwaves)/2)
        @test isapprox(maximum(nw.η), nw.Hrem/2; rtol = 1e-2) && nw.Hmax < nw.Hrem && nw.Hmax_nrm ≈ nw.Hmax/JP[1]   # crest = Hrem/2
        @test length(nw.η) == length(nw.t) && nw.Nr == 20
        G = long_gev((xi = 0.1, sigma = 0.3, mu = 1.0, p99th = 2.5, NMSE = 0.0, AIC = 1.0, BIC = 2.0, KS_stat = 0.1), [1.0, 1.2])
        @test G.quants[1] ≈ median(GeneralizedExtremeValue(1.0, 0.3, 0.1)) && G.quants[3] == 2.5 && G.x == [1.0, 1.2]
    end
end

end # module
