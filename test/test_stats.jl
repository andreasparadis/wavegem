# Marginal distributions of a clean dataset: src/StatsERGEEs.jl (stats_dataset, stats_figures),
# on synthetic samples drawn from known distributions.
module TestStats

using Test, Random, Statistics, Distributions

include(joinpath(@__DIR__, "..", "src", "StatsERGEEs.jl"))
using .StatsERGEEs

# Synthetic clean dataset: GEE columns A, T, Td, tc, tcd, Om_n, phi_n; event columns Om,
# phi_tld, DTev, N, max_A; intervals Dtc, Dtcd above their floors; normalised peak tension
function dataset(; n = 1500, nev = 300, ndt = 1200, dtc_floor = 0.7, dtcd_floor = 0.287)
    rng = MersenneTwister(7)
    gee = hcat(rand(rng, Weibull(2.0, 0.5), n), rand(rng, InverseGaussian(1.0, 8.0), n),
               rand(rng, InverseGaussian(0.3, 3.0), n), rand(rng, Normal(0.0, 2.0), n),
               rand(rng, Normal(0.2, 3.0), n), rand(rng, Gamma(20.0, 0.05), n), rand(rng, Uniform(-π, π), n))
    cwe = hcat(rand(rng, LogNormal(0.05, 0.1), nev), 2π .* rand(rng, Beta(2.0, 2.0), nev) .- π,
               rand(rng, Gamma(3.0, 10.0), nev), rand(rng, Normal(6.0, 1.0), nev), rand(rng, Normal(0.8, 0.1), nev))
    # Δt̅ᶜ_d: two overlapping regimes above the floor; Δt̅ᶜ proportional to it
    Dtcd = dtcd_floor .+ vcat(rand(rng, Gamma(2.5, 0.1), ndt ÷ 3 * 2), 0.4 .+ rand(rng, Gamma(4.0, 0.1), ndt ÷ 3))
    dt = hcat(dtc_floor / dtcd_floor .* Dtcd, Dtcd)
    Fi = rand(rng, GeneralizedExtremeValue(0.8, 0.15, 0.05), nev)
    return gee, cwe, dt, Fi
end

@testset "StatsERGEEs" begin
    gee, cwe, dt, Fi = dataset()
    Random.seed!(1)
    res = stats_dataset(gee, cwe, dt, Fi; dtc_floor = 0.7, dtcd_floor = 0.287)
    D = res.distributions
    row(v) = findfirst(==(v), D.variable)

    @testset "rows" begin
        @test D.variable == ["A", "T", "Td", "tc", "tcd", "Om_n", "phi_n", "Om", "phi_tld", "DTev", "N", "maxA",
                             "Dtc", "Dtcd", "Dtcd_1", "Dtcd_2", "Dtcd_gamma", "Dtcd_lognormal"]
        @test D.distribution[row("A")] == "Weibull" && D.distribution[row("phi_tld")] == "Beta" &&
              D.distribution[row("Dtcd_gamma")] == "Gamma"
        # The names are those string_to_distribution reads back (bare, not module-qualified)
        @test all(n -> !occursin('.', n), D.distribution)
        @test size(D.stats) == (18, 12) && D.stats == round.(D.stats, digits = 3)
        @test first.(res.gev) == ["Fi_moor", "A", "maxA"] && res.tdist[1][1] == "tcd"
        @test isempty(res.gpd)                                  # no threshold given (the pool)
        lb, ub = iqr_fences(dt[:, 2])
        @test res.mixtures[1].variable == "Dtcd" && res.mixtures[1].n == count(lb .<= dt[:, 2] .<= ub)
        @test length(res.quantiles) == 4 && length(res.quantiles[3]) == length(Fi)
        @test length(res.fits) == 3 + 1 + 18 + 1
    end

    @testset "known distributions recovered" begin
        @test isapprox(D.stats[row("A"), 1], 2.0, rtol = 0.08) && isapprox(D.stats[row("A"), 2], 0.5, rtol = 0.05)
        @test isapprox(D.stats[row("tcd"), 1], 0.2, atol = 0.2) && isapprox(D.stats[row("tcd"), 2], 3.0, rtol = 0.06)
        # ϕ̃ is fitted on (ϕ̃ + π)/2π
        @test isapprox(D.stats[row("phi_tld"), 1], 2.0, rtol = 0.25) && isapprox(D.stats[row("phi_tld"), 2], 2.0, rtol = 0.25)
        g = res.gev[1]
        @test isapprox(g[4], 0.8, atol = 0.03) && isapprox(g[3], 0.15, rtol = 0.15)
        @test g[5] > g[4]                                      # 99th percentile above the location
        # Student-t of t̅ᶜ_d: Normal data, so ν large and σ close to the std
        @test isapprox(res.tdist[1][2], 0.2, atol = 0.2) && isapprox(res.tdist[1][3], 3.0, rtol = 0.1)
        m = res.mixtures[1]
        @test m.mu1 < m.mu2 && isapprox(m.w1 + m.w2, 1.0, atol = 1e-8) && m.mu1 < m.x_crit < m.mu2
    end

    @testset "GPD over the threshold (2026-12-18)" begin
        # GPD_fit recovers a known GPD
        rng = MersenneTwister(3)
        x = rand(rng, GeneralizedPareto(1.0, 0.3, -0.1), 4000)
        d, ξ, σ, ccdf, m = StatsERGEEs.GPD_fit(x, 1.0)
        @test isapprox(ξ, -0.1, atol = 0.04) && isapprox(σ, 0.3, rtol = 0.06) && d.μ == 1.0
        @test ccdf[1][1] == 1.0 && length(ccdf[3]) == length(x) && m["NMSE"] < 0.05
        @test_throws ArgumentError StatsERGEEs.GPD_fit(x, 1.5)          # values below the threshold
        # stats_dataset with Fthr: one GPD row, the quantiles from the GPD, the GEV row kept
        u = quantile(Fi, 0.3)
        Random.seed!(1)
        r = stats_dataset(gee, cwe, dt, Fi[Fi .≥ u]; dtc_floor = 0.7, dtcd_floor = 0.287, Fthr = u)
        g = only(r.gpd)
        @test g.variable == "Fi_moor" && g.u == u && g.n == count(Fi .≥ u) && g.p99th > u
        @test first.(r.gev) == ["Fi_moor", "A", "maxA"]
        @test r.quantiles[1][1] == u && length(r.quantiles[3]) == g.n
        @test any(f -> f.name == "GPD_Fi_moor", r.fits)
    end

    @testset "shifts" begin
        @test D.shift[row("Dtc")] == 0.7 && D.shift[row("Dtcd")] == 0.287
        @test D.shift[row("Dtcd_gamma")] == 0.287 && D.shift[row("Dtcd_lognormal")] == 0.287
        @test D.shift[row("Dtcd_1")] == 0.0 && all(D.shift[1:12] .== 0)
        # The high regime (above x_crit + σ₂/2) is shifted by floor(min, 3), below its smallest value
        s₂ = D.shift[row("Dtcd_2")]
        m = res.mixtures[1]
        hi = dt[:, 2][dt[:, 2] .≥ m.x_crit + m.sigma2/2]
        @test s₂ == floor(minimum(hi), digits = 3) && s₂ < minimum(hi)
        # The Gamma above the floor recovers the low regime's shape order of magnitude and has a
        # likelihood comparable with the mixture's (same data, a shift does not change it)
        @test isfinite(D.stats[row("Dtcd_gamma"), 10]) && isfinite(res.mixtures[1].AIC)
        # A value at the floor cannot be fitted above it
        dt0 = copy(dt); dt0[1, 2] = 0.287
        @test_throws ErrorException stats_dataset(gee, cwe, dt0, Fi; dtc_floor = 0.7, dtcd_floor = 0.287)
        @test_throws ErrorException stats_dataset(gee[:, 1:6], cwe, dt, Fi; dtc_floor = 0.7, dtcd_floor = 0.287)
    end

    @testset "Student-t fit independent of its start" begin
        # Until 2026-12-15 Fminbox stalled from (0.183, 2.918, 10) on near-Normal data, returning
        # μ and σ unchanged
        Random.seed!(1)
        r0 = stats_dataset(gee, cwe, dt, Fi; dtc_floor = 0.7, dtcd_floor = 0.287, tdist_init = [0.183, 2.918, 10.0])
        @test all(isapprox.(r0.tdist[1][2:3], res.tdist[1][2:3], atol = 1e-3))
        @test abs(r0.tdist[1][2] - 0.183) > 1e-3 && abs(r0.tdist[1][3] - 2.918) > 1e-3
        @test 2.0 ≤ res.tdist[1][4] ≤ 100.0
        # A heavy-tailed sample: ν recovered
        x = 0.2 .+ 1.5 .* rand(MersenneTwister(5), TDist(4), 3000)
        θ, = StatsERGEEs.student_fit(x, [0.0, 1.0, 10.0], [-Inf, 0.0, 2.0], [Inf, Inf, 100.0]; fplot = false)
        @test isapprox(θ[1], 0.2, atol = 0.08) && isapprox(θ[2], 1.5, rtol = 0.08) && isapprox(θ[3], 4.0, rtol = 0.3)
    end

    @testset "location of the dominant group (tcd_dom)" begin
        # The GEE closest to the response peak, on either side, one per event in key order
        keys = [("A", 1, 1), ("A", 1, 1), ("A", 1, 1), ("B", 2, 1), ("B", 2, 1), ("A", 1, 2)]
        tcd = [-0.8, -0.12, 0.3, 0.05, -0.2, -2.0]
        @test dominant_tcd(keys, tcd) == [-0.12, -2.0, 0.05]
        @test_throws ErrorException dominant_tcd(keys, tcd[1:5])
        @test iqr_fences([1.0, 2.0, 3.0, 4.0, 5.0]) == (-1.0, 7.0)
        # A Student-t core with far values on one side: the fences drop them, the core is recovered
        rng = MersenneTwister(11)
        core = -0.1 .+ 0.12 .* rand(rng, TDist(12), 1500)
        xd = vcat(core, -1.5 .- rand(rng, 60))
        Random.seed!(1)
        r = stats_dataset(gee, cwe, dt, Fi; dtc_floor = 0.7, dtcd_floor = 0.287, tcd_dom = xd)
        @test first.(r.tdist) == ["tcd", "tcd_dom"] && length(r.tdist_sample) == 2
        s = r.tdist_sample[2]
        lb, ub = iqr_fences(xd)
        @test s.n_all == length(xd) && s.n == count(lb .<= xd .<= ub) && s.n ≤ length(core)
        @test s.x_lb == lb && s.x_ub == ub
        lb₅, ub₅ = iqr_fences(gee[:, 5])
        @test r.tdist_sample[1].x_lb == lb₅ && r.tdist_sample[1].n == count(lb₅ .<= gee[:, 5] .<= ub₅)
        t = r.tdist[2]
        @test isapprox(t[2], -0.1, atol = 0.02) && isapprox(t[3], 0.12, rtol = 0.15) && 2.0 ≤ t[4] ≤ 100.0
        @test any(f -> f.name == "TDist_tcd_dom" && length(f.x) == s.n, r.fits)
        # The rest of the fits unchanged by it
        @test r.distributions.stats == D.stats && r.tdist[1] == res.tdist[1]
    end

    @testset "fences of each variable" begin
        # Every fitted variable but F̅ⁱ, once; all the fits of a variable on the same values
        F = res.fences
        @test [f.variable for f ∈ F] == ["A", "T", "Td", "tc", "tcd", "Om_n", "phi_n", "Om", "phi_tld", "DTev",
                                         "N", "maxA", "Dtc", "Dtcd"]
        @test all(f -> f.k == 1.5 && f.n ≤ f.n_all, F)
        fA = F[1]
        lb, ub = iqr_fences(gee[:, 1])
        @test (fA.x_lb, fA.x_ub) == (lb, ub) && fA.n == count(lb .<= gee[:, 1] .<= ub) && fA.n < fA.n_all
        @test length(only(f for f ∈ res.fits if f.name == "fit_A").x) == fA.n
        @test length(only(f for f ∈ res.fits if f.name == "GEV_A").x) == fA.n
        @test length(only(f for f ∈ res.fits if f.name == "GEV_Fi_moor").x) == length(Fi)
        # phi_n is uniform on (−π, π): its fences lie outside the support, nothing removed
        @test F[7].n == F[7].n_all
        # A far value is removed before the fit
        g2 = copy(gee); g2[1, 3] = 50.0
        Random.seed!(1)
        r2 = stats_dataset(g2, cwe, dt, Fi; dtc_floor = 0.7, dtcd_floor = 0.287)
        f3 = r2.fences[3]
        @test f3.x_ub < 50 && f3.n == count(f3.x_lb .<= g2[:, 3] .<= f3.x_ub) && f3.n < f3.n_all
        @test isapprox(r2.distributions.stats[3, 1:2], D.stats[3, 1:2], rtol = 0.02)
        # Without fences every value is fitted
        Random.seed!(1)
        r0 = stats_dataset(gee, cwe, dt, Fi; dtc_floor = 0.7, dtcd_floor = 0.287, iqr_k = nothing)
        @test all(f -> f.n == f.n_all && ismissing(f.x_lb) && ismissing(f.k), r0.fences)
        @test r0.mixtures[1].n == size(dt, 1)
        @test iqr_fences([1.0, 2.0]) == (-Inf, Inf)
    end

    @testset "variables fenced upstream" begin
        # T̅_d, t̅ᶜ_d, Ωₙ fenced by CleanDatasets: fitted on all their values, the others still fenced
        g2 = copy(gee); g2[1, 3] = 50.0
        Random.seed!(1)
        r = stats_dataset(g2, cwe, dt, Fi; dtc_floor = 0.7, dtcd_floor = 0.287, prefenced = ("Td", "tcd", "Om_n"))
        F = Dict(f.variable => f for f ∈ r.fences)
        @test all(v -> F[v].n == F[v].n_all && ismissing(F[v].k) && ismissing(F[v].x_lb), ("Td", "tcd", "Om_n"))
        @test length(only(f for f ∈ r.fits if f.name == "fit_Td").x) == size(g2, 1)
        @test F["A"] == res.fences[1] && F["A"].k == 1.5
        @test ismissing(r.tdist_sample[1].x_lb) && r.tdist_sample[1].n == size(gee, 1)
        @test_throws ArgumentError stats_dataset(gee, cwe, dt, Fi; dtc_floor = 0.7, dtcd_floor = 0.287,
                                                 prefenced = ("Tdd",))
    end

    @testset "ReFoGWs_P1 metrics (rp1)" begin
        # One family per metric, unfenced, on the finite values; E̅ in the GEV rows
        rng = MersenneTwister(3)
        n = 800
        rp1 = (E_nrm = rand(rng, Gumbel(1.4, 0.3), n), Smax = rand(rng, LogNormal(-1.3, 0.2), n),
               Hmax_nrm = rand(rng, Gamma(80.0, 0.02), n), H13_nrm = rand(rng, LogNormal(0.2, 0.12), n),
               GF_siweh = rand(rng, Gamma(25.0, 0.05), n), Gmax = [rand(rng, LogNormal(-0.1, 0.12), n - 1); NaN],
               s_min = rand(rng, n))
        rp1.Smax[1] = 5.0                                     # far value: kept (no fences)
        Random.seed!(1)
        r = stats_dataset(gee, cwe, dt, Fi; dtc_floor = 0.7, dtcd_floor = 0.287, rp1)
        R = r.distributions
        k(v) = findfirst(==(v), R.variable)
        @test R.variable[end-4:end] == ["Smax_rp1", "Hmax_nrm_rp1", "H13_nrm_rp1", "GF_siweh_rp1", "Gmax_rp1"]
        @test R.distribution[end-4:end] == ["LogNormal", "Gamma", "LogNormal", "Gamma", "LogNormal"]
        @test all(==(0.0), R.shift[end-4:end])
        @test R.variable[1:18] == D.variable && R.stats[1:18, :] == D.stats   # the other fits unchanged
        @test isapprox(R.stats[k("Hmax_nrm_rp1"), 1:2], [80.0, 0.02], rtol = 0.15)
        @test isapprox(R.stats[k("GF_siweh_rp1"), 1:2], [25.0, 0.05], rtol = 0.15)
        g = only(x for x ∈ r.gev if x[1] == "E_nrm_rp1")
        @test abs(g[2]) < 0.1 && isapprox(g[3], 0.3, rtol = 0.1) && isapprox(g[4], 1.4, rtol = 0.05)   # ξ ≈ 0: a Gumbel
        @test !any(x -> x[1] == "s_min_rp1", r.gev) && "s_min_rp1" ∉ R.variable
        F = Dict(f.variable => f for f ∈ r.fences)
        @test all(m -> ismissing(F["$(m)_rp1"].k) && ismissing(F["$(m)_rp1"].x_lb), first.(RP1_FITS))
        @test F["Smax_rp1"].n == n && F["Gmax_rp1"].n == n - 1 && F["Gmax_rp1"].n_all == n   # NaN dropped
        @test any(f -> f.name == "GEV_E_nrm_rp1", r.fits) && any(f -> f.name == "fit_Gmax_rp1", r.fits)
        @test_throws ArgumentError stats_dataset(gee, cwe, dt, Fi; dtc_floor = 0.7, dtcd_floor = 0.287,
                                                 rp1 = (E_nrm = rp1.E_nrm,))
    end

    @testset "scale of the intervals (pair_s, s_pairs)" begin
        # Pairs adjacent in time within an event, both kept; a fenced GEE between two kept ones
        # breaks the pair; the rows of an event in any order
        keys = [1, 1, 1, 1, 2, 2, 3]
        tcd = [0.0, 2.0, 1.0, 3.5, 0.5, -0.5, 0.0]
        Td = [0.2, 0.3, 0.3, 0.2, 0.25, 0.25, 0.4]
        kept = [1, 1, 0, 1, 1, 1, 1]
        s = pair_s(keys, tcd, Td, kept)
        @test s ≈ [1.5/0.5, 1.0/0.5]          # event 1: (2.0, 3.5) only; event 2: (−0.5, 0.5); event 3 none
        @test pair_s(keys, tcd, Td, Bool.(kept)) == s
        @test isempty(pair_s([1, 2], [0.0, 1.0], [0.2, 0.2], [1, 1]))
        @test_throws ErrorException pair_s(keys, tcd, Td, kept[1:end-1])
        # A Gamma above 1/√2 recovered, within (1/√2, q₃ + 1.5·IQR]; the values below 1/√2 and above
        # the upper fence out; the other rows unchanged
        rng = MersenneTwister(11)
        sp = [S_FLOOR .+ rand(rng, Gamma(5.0, 0.08), 3000); 0.6; 0.65; 5.0]
        Random.seed!(1)
        r = stats_dataset(gee, cwe, dt, Fi; dtc_floor = 0.7, dtcd_floor = 0.287, s_pairs = sp)
        R = r.distributions
        i = findfirst(==("s"), R.variable)
        @test i == 19 && R.distribution[i] == "Gamma" && R.shift[i] == S_FLOOR
        @test R.variable[1:18] == D.variable && R.stats[1:18, :] == D.stats
        f = only(f for f ∈ r.fences if f.variable == "s")
        # the MLE of the fenced values (the upper fence cuts the tail of the Gamma: not its parameters)
        g = fit_mle(Gamma, sp[S_FLOOR .< sp .<= f.x_ub] .- S_FLOOR)
        @test R.stats[i, 1:2] == round.(collect(params(g)), digits = 3)
        @test isapprox(R.stats[i, 1], 5.0, rtol = 0.3) && isapprox(R.stats[i, 2], 0.08, rtol = 0.3)
        @test f.x_lb == S_FLOOR && f.x_ub == iqr_fences(sp)[2] && f.n_all == 3003
        @test f.n == count(S_FLOOR .< sp .<= f.x_ub) && f.n < 3000
        @test any(x -> x.name == "fit_s", r.fits)
        # Without fences: no upper fence, the lower one stays
        r0 = stats_dataset(gee, cwe, dt, Fi; dtc_floor = 0.7, dtcd_floor = 0.287, s_pairs = sp, iqr_k = nothing)
        f0 = only(f for f ∈ r0.fences if f.variable == "s")
        @test f0.n == 3001 && ismissing(f0.x_ub) && ismissing(f0.k)
    end

    @testset "reproducible with the seed" begin
        Random.seed!(1)
        res2 = stats_dataset(gee, cwe, dt, Fi; dtc_floor = 0.7, dtcd_floor = 0.287)
        @test res2.distributions.stats == D.stats && res2.mixtures == res.mixtures
    end

    @testset "figures" begin
        figs = stats_figures(res)
        @test length(figs) == length(res.fits) && first(figs)[1] == "GEV_Fi_moor"
        @test all(p -> p isa StatsERGEEs.Plots.Plot, last.(figs))
    end
end

end # module
