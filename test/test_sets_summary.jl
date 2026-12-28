# Summary of the sets of input wave trains over the cases: src/SetsSummary.jl (set_table,
# power_law_fits, cwe_table, paired_recon, paired_summary, recon_correlations, the figures and generator_check), on
# synthetic post-database rows and response tables.
module TestSetsSummary

using Test, DataFrames, Statistics, Random

include(joinpath(@__DIR__, "..", "src", "SetsSummary.jl"))
using .SetsSummary

const ids = ["LAE", "LCG", "LEH"]
const T₀ₚ = 26.25

# Rows of a <Set>_post.db, as query_table returns them (ordered by case_no)
function post_rows(; long = true)
    n = length(ids)
    base = DataFrame(case_no = 1:n, case_id = ids)
    gev = hcat(base, DataFrame(xi = fill(0.1, n), sigma = fill(0.1, n), mu = [0.6, 0.8, 1.0], Q2 = [0.65, 0.85, 1.05]))
    # GPDs over F̅ⁱ₉₉ₜₕ: of the long runs (GPD_long_Fi_norm) and of the set (GPD_DHGs_F99_Fi_norm; LCG none)
    lg = hcat(base, DataFrame(xi = [-0.1, 0.0, 0.1], sigma = [0.2, 0.25, 0.3], Q2 = [0.8, 1.0, 1.3], n = [110, 150, 136]))
    f99 = hcat(base[[1, 3], :], DataFrame(xi = [-0.2, 0.15], sigma = [0.16, 0.33], Q2 = [0.75, 1.35], n = [40, 90]))
    power = hcat(base, DataFrame(a = [0.5, 0.7, 0.9], b = [0.8, 0.3, 0.4], E1_norm_99th = [1.5, 1.7, 1.3],
                                 Fi_norm_99th = [0.66, 0.78, 1.04], gt_E1_99th = [40, 0, 90],
                                 false_pos = [10, 0, 30], false_neg = [20, 60, 15], gt_F99th_long = [50, 80, 75]))
    ls = hcat(base, DataFrame(Hs = [4.58, 6.57, 7.69], Tp = [8.0, 10.04, 11.91], ess = [0.046, 0.042, 0.035],
                              Fi_norm_99th = [0.66, 0.78, 1.04], Fi_ref = fill(611.389, n)))
    return (gev = gev, long = long ? lg : lg[1:0, :], f99 = long ? f99 : f99[1:0, :], power = power, long_stats = ls)
end

@testset "SetsSummary" begin
    @testset "set_table" begin
        S = set_table(post_rows(), [100, 160, 150], [0.6, missing, 1.3]; T₀ₚ, Q2_set = [0.7, 0.9, 1.2],
                      Q2_cwe = [0.8, missing, 1.3])
        @test S.case_id == ids
        # ΔQ₂ and ΔF_NW on the empirical medians (2026-12-18); the GEV and GPD medians kept apart
        @test S.Q2 == [0.7, 0.9, 1.2] && isequal(S.Q2_long, [0.8, missing, 1.3])
        @test S.Q2_gev == [0.65, 0.85, 1.05] && S.Q2_gpd_long == [0.8, 1.0, 1.3]
        @test S.dQ2[1] ≈ -12.5 && ismissing(S.dQ2[2])
        @test S.sigma_long == [0.2, 0.25, 0.3] && S.n_long == [110, 150, 136]
        @test S.dsigma[1] ≈ -20.0 && ismissing(S.dsigma[2]) && S.dsigma[3] ≈ 10.0   # LCG: no GPD of the set
        @test S.dxi[1] ≈ -0.1 && ismissing(S.dxi[2]) && S.dxi[3] ≈ 0.05
        @test S.n_f99[1] == 40 && ismissing(S.n_f99[2])
        @test S.dNW[1] ≈ (0.6 - 0.8)/0.8 * 100 && ismissing(S.dNW[2]) && S.dNW[3] ≈ 0.0
        @test_throws ArgumentError set_table(post_rows(), [100, 160, 150], fill(missing, 3); T₀ₚ, Q2_set = [1.0])
        @test S.EL0 ≈ [50.0, 50.0, 50.0]
        @test S.ELt[1] ≈ 75.0 && ismissing(S.ELt[2]) && S.ELt[3] ≈ 60/90 * 100   # no train above E̅₉₉ₜₕ: missing
        @test S.W ≈ sqrt.(S.Hs) ./ (1 .- (S.Tp ./ T₀ₚ) .^ 2)
        # Without the GPD tables (a post DB of before 2026-12-18): the differences are missing
        S0 = set_table(post_rows(long = false), [100, 160, 150], fill(missing, 3); T₀ₚ)
        @test all(ismissing, S0.dsigma) && all(ismissing, S0.dxi) && all(ismissing, S0.dQ2) && all(ismissing, S0.dNW)
        # Tables in different case orders are refused
        p = post_rows(); p.gev.case_id .= reverse(ids)
        @test_throws ArgumentError set_table(p, [1, 2, 3], [0.0, 0.0, 0.0]; T₀ₚ)
        @test_throws ArgumentError set_table(post_rows(), [1, 2], [0.0, 0.0]; T₀ₚ)
    end

    @testset "power_law_fits" begin
        S = set_table(post_rows(), [100, 160, 150], fill(missing, 3); T₀ₚ)
        # Recover known coefficients: a linear in W·F̅ⁱ₉₉ₜₕ, b quadratic in ϵₛₛ
        S.a = 0.3 .* S.W .* S.Fthr .+ 0.1
        S.b = 200 .* S.ess .^ 2 .- 10 .* S.ess .+ 0.5
        f = power_law_fits(S)
        @test f.λ ≈ 0.3
        @test f.β ≈ 0.1
        @test f.b2 ≈ 200 rtol = 1e-6
        @test f.b1 ≈ -10 rtol = 1e-6
        @test f.b0 ≈ 0.5 rtol = 1e-6
    end

    @testset "cwe_table" begin
        ext = DataFrame(CET = fill("MaxFair", 2), Np_thr = [24313, 17477], Np_99th = [243, 175], Ncwe = [113, 137],
                        Nr = [20, 20], Lr = [7723.75, 7723.75], r0 = [0.1574, 0.1131], P99th = [0.01, 0.01],
                        Ccwe = [0.465, 0.7829], rcwe = [0.00073, 0.00089])
        C = cwe_table(ext, ["LAE", "LEH"])
        @test C.case_id == ["LAE", "LEH"]
        @test C.rcwe_3h ≈ 10800 .* ext.rcwe
        @test :CET ∉ propertynames(C)
    end

    @testset "paired_recon and paired_summary" begin
        k = DataFrame(case_id = ["LEH", "LEH", "LEH", "LAE"], run_id = [7, 11, 16, 1], local_id = [4, 3, 2, 1])
        p1 = hcat(k, DataFrame(t_Fmax = [25.125, 100.375, 83.25, 50.0], F_max = [1472.65, 1357.79, 1207.62, 900.0]))
        all = hcat(k[1:3, :], DataFrame(t_Fmax = [25.0, 100.375, 83.25], F_max = [1119.16, 1399.42, 1222.29]))
        flags = DataFrame(case_id = ["LEH", "LEH", "LEH"], run_id = [7, 11, 16], local_id = [4, 3, 2],
                          F_cwe = [1446.14, 1409.72, 1378.27], F_rec = [1472.65, 1357.79, 1207.62],
                          ratio = [1.0, 1.0, 1.0], kept = [1, 1, 0], reason = ["", "", "F_rec"])
        P = paired_recon(p1, all, flags)
        @test nrow(P) == 3                                  # the LAE event has no ReFoGWs run
        @test P.local_id == [4, 3, 2]                       # key order
        @test P.r_p1_all ≈ P.F_p1 ./ P.F_all
        @test P.r_p1_cwe[1] ≈ 1472.65/1446.14
        @test P.dt ≈ [0.125, 0.0, 0.0]
        @test P.kept == [1, 1, 0]
        PS = paired_summary(P)
        @test PS.case_id == ["LEH", "All"]
        @test PS.n == [3, 3]
        @test PS.n_off[1] == 1                              # EV_7_4: 1.316
        @test PS.r_med[1] ≈ round(median(P.r_p1_all), digits = 3)
        # An event without flags (no CleanDsets row) keeps missing F_cwe
        P2 = paired_recon(p1, all, flags[1:2, :])
        @test ismissing(P2.F_cwe[3]) && ismissing(P2.r_p1_cwe[3])
        @test nrow(paired_summary(P2)) == 2
    end

    @testset "recon_correlations" begin
        # Two cases at different tension levels; F_rec falls with t_NMSE within each case
        x = collect(1.0:5)
        one(c, F₀) = DataFrame(case_id = c, recon = "ReFoGWs", NMSE_u = x, t_NMSE = x, t_CCR = -x, t_CS = -x,
                               s_NMSE = x, s_CCR = -x, s_CS = -x, F_rec = F₀ .- 10x, F_cwe = fill(F₀, 5),
                               F_iso = [missing; fill(F₀ - 30, 4)])
        C = recon_correlations(vcat(one("LAE", 1000.0), one("LEH", 2000.0)))
        row(r, m, c) = only(eachrow(filter(q -> q.response == r && q.metric == m && q.case_id == c, C)))
        @test nrow(C) == 4 * 7 * 3                          # responses × metrics × (2 cases + All)
        @test row("F_rec", "t_NMSE", "LAE").pearson == -1.0
        @test row("F_rec", "t_NMSE", "All").pearson == -1.0  # standardised: the level of the case drops out
        @test row("F_rec", "t_CS", "All").spearman == 1.0
        @test row("F_rec/F_cwe", "t_NMSE", "LEH").spearman == -1.0
        @test row("F_rec/F_iso", "t_NMSE", "LAE").n == 4     # the event without F_iso left out
        # |F/F_iso − 1| of x = 2:5 is 10, 0, 10, 20 over F_iso
        @test row("abs(F_rec/F_iso-1)", "t_NMSE", "LAE").pearson ≈ round(cor(x[2:5], [10, 0, 10, 20]), digits = 3)
    end

    @testset "figures" begin
        Random.seed!(1)
        S = set_table(post_rows(), [20, 20, 20], [0.6, missing, 1.3]; T₀ₚ)
        lin = [DataFrame(Hmax_nrm = rand(20) .+ 1, H13_nrm = rand(20) .+ 1, Fi_nrm = rand(20), E_nrm = rand(20) .+ 0.5,
                         Smax_nrm = rand(20), Smax_JS = fill(0.1, 20)) for _ ∈ 1:3]
        nw = DataFrame(Fi_nrm = [0.6, missing, 1.3], Hmax_nrm = [1.7, missing, 1.7], H13_nrm = [1.0, missing, 1.1],
                       Smax = [0.3, missing, 0.31])
        names_of(f) = first.(f)
        @test names_of(box_figures(lin, S; nw)) == ["box_set1", "box_set2"]
        @test names_of(set_figures(S, power_law_fits(S))) == ["Dmed_ess", "efficiency", "pl_coeffs", "power_law"]
        @test names_of(set_figures(S)) == ["Dmed_ess", "efficiency", "pl_coeffs"]   # no fits (validation chain)
        @test compare_figure(["A" => S, "B" => S]) !== nothing
        S2 = copy(S); S2.case_id = reverse(S2.case_id)
        @test_throws ArgumentError compare_figure(["A" => S, "B" => S2])
        # The FOWTs side by side: different pairs allowed, missing correlations drawn as gaps
        Sf = copy(S); Sf.Tp_T0h = Sf.Tp ./ 17.35; Sf.r_set = [0.6, 0.7, 0.4]; Sf.r_cwe = [0.4, missing, 0.2]
        Sg = Sf[2:3, :]; Sg.Tp_T0h = Sg.Tp ./ 20.67
        @test fowts_figure(["1" => Sf, "4" => Sg]) !== nothing
        @test fowts_figure(["1" => Sf]) !== nothing
        k = DataFrame(case_id = repeat(ids, inner = 5), run_id = repeat(1:5, 3), local_id = ones(Int, 15))
        P = paired_recon(hcat(k, DataFrame(t_Fmax = rand(15), F_max = 1000 .+ 100rand(15))),
                         hcat(k, DataFrame(t_Fmax = rand(15), F_max = 1000 .+ 100rand(15))),
                         hcat(k, DataFrame(F_cwe = 1100 .+ 100rand(15), kept = ones(Int, 15))))
        @test names_of(paired_figures(P)) == ["paired_F", "paired_ratios", "paired_dt"]
        ext = DataFrame(Np_thr = [100, 90], Np_99th = [1, 1], Ncwe = [1, 1], Nr = [1, 1], Lr = [1.0, 1.0],
                        r0 = [0.1, 0.1], P99th = [0.01, 0.01], Ccwe = [0.5, 0.6], rcwe = [1e-3, 1e-3])
        @test cwe_figure(cwe_table(ext, ["A", "B"])) !== nothing
    end

    @testset "generator_check" begin
        Random.seed!(2)
        n = 600
        gen(n) = (tcr = randn(n), A = rand(n) .* 0.5 .+ 0.5, Tr = rand(n) .+ 1, Omn = 1 .+ 0.05randn(n),
                  phin = π .* (2rand(n) .- 1), Dtcr = 0.3 .+ rand(n))
        dhg = gen(n)
        e = gen(n)
        emp = [e.A zeros(n) e.Tr zeros(n) e.tcr e.Omn e.phin]   # columns [A, T, Td, tc, tcd, Om_n, phi_n]
        figs, M = redirect_stdout(devnull) do
            generator_check(dhg, emp, dhg.tcr .* 2)
        end
        @test first.(figs) == ["hmap_tdA_dhg", "hmap_ATd_dhg", "hmap_TdOmn_dhg", "comp_plt", "t_phin_dhg", "dist_Dtcr_dhg"]
        @test keys(M) == (:tdA, :ATd, :TdOmn, :phase_band) && ismissing(M.phase_band)
        @test 0 ≤ M.tdA.Hellinger ≤ 1
        # Phases drawn from a phase model lie within its 10–90 % band in about 80 % of the GEEs
        m = SetsSummary.PhaseModel(0.08, (1.04, 0.98), ((60.0, 0.3, 1.75), (60.0, 0.3, 1.75)), true, false, 0.0, 0)
        u = 6 .* (2 .* rand(4000) .- 1)
        dhgϕ = merge(gen(4000), (phin = SetsSummary.phase_samp(m, u),))
        figs, Mϕ = redirect_stdout(devnull) do
            generator_check(dhgϕ, emp, u; phase = m)
        end
        @test abs(Mϕ.phase_band - 0.8) < 0.03
        @test SetsSummary.phase_halfwidth(m, 0.0) < 0.3                      # locked near the crest
        @test isapprox(SetsSummary.phase_halfwidth(m, 1e4), 0.8π; rtol = 1e-3)   # uniform far from it
        # The same sample against itself: no distance
        _, M0 = redirect_stdout(devnull) do
            generator_check(dhg, [dhg.A zeros(n) dhg.Tr zeros(n) dhg.tcr dhg.Omn dhg.phin], dhg.tcr)
        end
        @test M0.tdA.Hellinger ≈ 0 atol = 1e-12
    end
end

end # module
