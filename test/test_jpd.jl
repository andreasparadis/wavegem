# Joint PDFs and conditional-distribution models of the DHG parameter model:
# src/func/stat_process.jl (joint_pdf_hmap, poly_interp_jpd) and src/func/cond_model.jl
# (bin_conditional, fit_conditional, cond_params, cond_logpdf), DHGModel.crest_lag, on synthetic samples.
module TestJPD

using Test, Random, Statistics, LinearAlgebra, Distributions, FFTW
using Plots, LaTeXStrings, StatsBase, BSplineKit, Optim, HypothesisTests, InformationMeasures
using SQLite, DataFrames
import ColorSchemes.darkrainbow
import Polynomials: fit as pfit
import Optim

gr()
const cb = darkrainbow   # read by stat_process.jl
include(joinpath(@__DIR__, "..", "src", "func", "stat_process.jl"))
include(joinpath(@__DIR__, "..", "src", "func", "cond_model.jl"))
include(joinpath(@__DIR__, "..", "src", "func", "SQLiteQueries.jl"))
include(joinpath(@__DIR__, "..", "src", "DHGModel.jl"))   # module DHGModel (crest_lag)
mode_ref(x) = (h = fit(Histogram, x, nbins = 40); m = argmax(h.weights); (h.edges[1][m] + h.edges[1][m+1]) / 2)

@testset "joint PDFs" begin
    rng = MersenneTwister(3)

    @testset "histogram limits" begin
        x₁ = rand(rng, Normal(0.0, 1.0), 4000)
        x₂ = rand(rng, Weibull(2.5, 0.6), 4000)
        _, P, e₁, e₂, W = joint_pdf_hmap(x₁, x₂, 1)
        @test first(e₁) == minimum(x₁) && last(e₂) == maximum(x₂) && sum(W) ≤ length(x₁)
        # One extreme sample (as drawn from an extrapolated model, 2026-12-15: A̅ = Inf) would
        # set the range and, with the Freedman-Diaconis width, the number of bins. With lims
        # the edges span the limits and the pairs outside are dropped.
        x₂[1] = Inf;  x₂[2] = 1e30;  x₁[3] = 50.0
        lims = ((-3.0, 3.0), (0.0, 2.0))
        _, P, e₁, e₂, W = joint_pdf_hmap(x₁, x₂, 1; lims)
        @test (first(e₁), last(e₁)) == lims[1] && (first(e₂), last(e₂)) == lims[2]
        @test length(e₁) < 100 && length(e₂) < 100
        @test isapprox(sum(P), 1.0) && sum(W) ≤ count((-3 .≤ x₁ .≤ 3) .& (0 .≤ x₂ .≤ 2))
    end

    @testset "check of poly_interp_jpd within the fitted range" begin
        # x₂ | x₁ Weibull with parameters varying with x₁; x₁ from a long-tailed marginal, so
        # that many draws of the check fall beyond the fitted bins (the A̅ | T̅_d case)
        n = 3000
        x₁ = rand(rng, InverseGaussian(0.27, 1.8), n)
        x₂ = [rand(rng, Weibull(2.6 + 2x, 0.55 + 0.3x)) for x in x₁]
        Random.seed!(1)
        Π₁, Π₂, c₁, c₂, plots, lims = poly_interp_jpd(x₁, x₂, InverseGaussian(0.27, 1.8), Weibull,
                                                       "x_1", "x_2", 5, 4)
        @test minimum(x₁) < lims[1] < lims[2] < maximum(x₁)
        @test length(c₁) == 6 && length(c₂) == 5 && length(plots) == 4
        # The check histogram spans the fitted range of x₁ and the data range of x₂
        hm = plots[3]
        @test hm isa Plots.Plot
    end
    @testset "conditional model: bins" begin
        rng = MersenneTwister(11)
        n = 3050
        x₁ = rand(rng, InverseGaussian(0.27, 1.8), n)
        x₂ = [rand(rng, Gamma(40 + 100x, 0.03 - 0.03x)) for x in x₁]
        # Equal-count bins: ⌊n/nmin⌋ bins, sizes within one sample, every sample in one bin,
        # the bins in order of x₁, centres the medians
        b = bin_conditional(x₁, x₂, Gamma; binning = :count, nmin = 100)
        @test length(b.counts) == 30 && sum(b.counts) == n && minimum(b.counts) ≥ 100
        @test maximum(b.counts) - minimum(b.counts) ≤ 1
        @test issorted(b.centres) && all(b.lo .≤ b.centres .≤ b.hi) && all(b.hi[1:end-1] .≤ b.lo[2:end])
        @test b.lo[1] == minimum(x₁) && b.hi[end] == maximum(x₁)
        @test size(b.params) == (30, 2) && all(isfinite, b.loglik)
        # Fixed width: every sample counted once; only bins with nmin samples are fitted, and
        # the last of them too (distros_from_jpd dropped it, issues.md 2026-12-15)
        w = fd_width(x₁)
        e = range(extrema(x₁)..., length = Int(floor((maximum(x₁) - minimum(x₁)) / w)) + 1)
        cnt = [count(e[i] .≤ x₁ .< e[i+1]) for i in 1:length(e)-1];  cnt[end] += count(==(e[end]), x₁)
        @test sum(cnt) == n
        bw = bin_conditional(x₁, x₂, Gamma; binning = :width, nmin = 100)
        @test bw.counts == cnt[cnt .≥ 100]
        @test bw.centres[end] ≈ (e[findlast(≥(100), cnt)] + e[findlast(≥(100), cnt) + 1]) / 2
        @test_throws ArgumentError bin_conditional(x₁, x₂, Gamma; binning = :quantile)
        @test_throws ArgumentError bin_conditional(x₁[1:50], x₂[1:50], Gamma; nmin = 100)
        @test_throws ArgumentError bin_conditional([x₁; Inf], [x₂; 1.0], Gamma)
    end

    @testset "conditional model: known parameter curves recovered" begin
        # x₂ | x₁ with known parameter curves of x₁; both binnings recover them over the range
        rng = MersenneTwister(5)
        n = 6000
        x₁ = rand(rng, InverseGaussian(0.27, 1.8), n)
        k(x) = 2.0 + 4.0x;  λ(x) = 0.45 + 0.5x - 0.4x^2
        x₂ = [rand(rng, Weibull(k(x), λ(x))) for x in x₁]
        for binning in (:count, :width)
            m = fit_conditional(x₁, x₂, Weibull; degree = (1, 2), binning, nmin = 100)
            xs = range(m.range..., length = 50)
            @test maximum(abs.(first.(cond_params.(Ref(m), xs)) ./ k.(xs) .- 1)) < 0.08
            @test maximum(abs.(last.(cond_params.(Ref(m), xs)) ./ λ.(xs) .- 1)) < 0.04
        end
        m = fit_conditional(x₁, x₂, Weibull; degree = 2)
        @test m.degrees == (2, 2) && length.(m.coefs) == (3, 3)
        @test m.range == (first(m.bins.centres), last(m.bins.centres))
        # Inside the range both rules agree; outside, the default holds the values at the end
        # (methodology.md §5.5), :extrapolate evaluates the polynomials
        xin = sum(m.range) / 2
        @test cond_params(m, xin) == cond_params(m, xin; outside = :extrapolate)
        @test cond_params(m, 10.0) == cond_params(m, m.range[2])
        @test cond_params(m, -1.0) == cond_params(m, m.range[1])
        @test cond_params(m, 10.0; outside = :extrapolate) != cond_params(m, m.range[2])
        @test cond_dist(m, xin) isa Weibull
        @test cond_logpdf(m, xin, 0.5) ≈ logpdf(Weibull(cond_params(m, xin)...), 0.5)
        # Invalid parameters (far outside the range a quadratic scale turns negative): −Inf
        @test last(cond_params(m, 50.0; outside = :extrapolate)) < 0
        @test cond_logpdf(m, 50.0, 0.5; outside = :extrapolate) == -Inf
        @test isfinite(cond_logpdf(m, 50.0, 0.5))
        @test_throws ArgumentError cond_params(m, xin; outside = :reject)
        @test_throws ArgumentError fit_conditional(x₁, x₂, Weibull; degree = 40, nmin = 200)
    end
    @testset "Gaussian + Fourier curves" begin
        # Convention: a·cos(ωx + ϕ), as A_cond_samp (DHGFunctions.jl) evaluates the terms
        g = GaussFourier(0.1, 2.0, 0.5, 3.0, -0.2, [0.3], [2.0], [0.7])
        @test g(0.4) ≈ 3.0 + 2.0exp(-((0.4 - 0.1) / 0.5)^2) - 0.2 + 0.3cos(2.0 * 0.4 + 0.7)
        # fourier_terms: the mean keeps its sign (fourier_approx took abs), a harmonic of the
        # grid is recovered with its amplitude and phase
        tg = range(-2.0, 3.0, length = 1000)
        ω₀ = 2π * 3 / (1000 * step(tg))
        c₀, a, ω, ϕ = fourier_terms(-0.4 .+ 0.25 .* cos.(ω₀ .* tg .+ 1.1), tg, 2)
        @test isapprox(c₀, -0.4, atol = 1e-12)
        @test isapprox(a[1], 0.25, rtol = 1e-8) && ω[1] ≈ ω₀ && isapprox(ϕ[1], 1.1, atol = 1e-8)
        @test fourier_terms(zeros(10), range(0, 1, length = 10), 0)[2] == Float64[]
        # A Gaussian alone, sampled at irregular points, recovered by least squares
        x = sort(rand(MersenneTwister(2), Uniform(-4, 4), 40))
        y = 2.9 .+ 4.2 .* exp.(-((x .+ 0.15) ./ 0.45).^2)
        gg = fit_gauss_fourier(x, y; nf = 0)
        @test all(isapprox.((gg.μ, gg.K, gg.Tₗ, gg.Tᵣ, gg.s), (-0.15, 4.2, 0.45, 0.45, 2.9), atol = 1e-5))
        @test gg.c₀ == 0 && isempty(gg.a)
        # A Gaussian plus one harmonic of the fitted window: the joint fit recovers both (fitted
        # one after the other, the Gaussian took part of the cosine: K 4.41, a 0.14); spare
        # terms get no amplitude
        xd = collect(range(-4.0, 4.0, length = 400))
        ωw = 2π * 2 / (1000 * (8 / 999))
        yd = 2.9 .+ 4.2 .* exp.(-((xd .+ 0.15) ./ 0.45).^2) .+ 0.2 .* cos.(ωw .* xd .+ 0.5)
        gf = fit_gauss_fourier(xd, yd; nf = 1)
        @test all(isapprox.((gf.μ, gf.K, gf.Tₗ, gf.s), (-0.15, 4.2, 0.45, 2.9), atol = 1e-4))
        @test isapprox(gf.a[1], 0.2, atol = 1e-4) && gf.ω[1] ≈ ωw && isapprox(gf.ϕ[1], 0.5, atol = 1e-3)
        @test gf.c₀ == 0 && maximum(abs.(gf.(xd) .- yd)) < 1e-4
        g4 = fit_gauss_fourier(xd, yd; nf = 4)
        @test length(g4.a) == 4 && maximum(abs.(g4.a[2:end])) < 1e-4
        @test_throws ArgumentError fit_gauss_fourier(xd[1:10], yd[1:10]; nf = 4)
        # Split Gaussian: widths Tₗ before the peak, Tᵣ after it, recovered; the symmetric fit
        # of the same points misses them
        ga = GaussFourier(-0.15, 3.9, 0.8, 0.3, 3.0, 0.0, Float64[], Float64[], Float64[])
        @test ga(-0.15 - 0.4) ≈ 3.0 + 3.9exp(-0.25) && ga(-0.15 + 0.15) ≈ 3.0 + 3.9exp(-0.25)
        ya = ga.(x)
        fa = fit_gauss_fourier(x, ya; nf = 0, asym = true)
        @test all(isapprox.((fa.μ, fa.K, fa.Tₗ, fa.Tᵣ, fa.s), (-0.15, 3.9, 0.8, 0.3, 3.0), atol = 1e-4))
        @test maximum(abs.(fit_gauss_fourier(x, ya; nf = 0).(x) .- ya)) > 0.1
        # Second Gaussian (a bump before the main peak, as the preceding group of A̅ | t̅ᶜ_d):
        # recovered from irregular points; without it the fit misses the bump
        gb = GaussFourier(-0.15, 3.8, 0.3, 0.3, -0.85, 0.7, 0.25, 3.0, 0.0, Float64[], Float64[], Float64[])
        @test gb(-0.85) ≈ 3.0 + 3.8exp(-(0.7 / 0.3)^2) + 0.7
        xb = sort(rand(MersenneTwister(4), Uniform(-4, 4), 60))
        yb = gb.(xb)
        fb = fit_gauss_fourier(xb, yb; nf = 0, bump = true)
        @test all(isapprox.((fb.μ, fb.K, fb.Tₗ, fb.μ₂, fb.K₂, fb.T₂, fb.s),
                            (-0.15, 3.8, 0.3, -0.85, 0.7, 0.25, 3.0), atol = 1e-3))
        @test maximum(abs.(fit_gauss_fourier(xb, yb; nf = 0).(xb) .- yb)) > 0.3
        @test fit_gauss_fourier(xb, yb; nf = 0).K₂ == 0
        @test_throws ArgumentError fit_gauss_fourier(reverse(x), y)
    end

    @testset "conditional model with Gaussian curves recovered" begin
        # A̅ | t̅ᶜ_d-like: Weibull shape and scale peaked near t = −0.15, flat in the tails
        rng = MersenneTwister(9)
        n = 6000
        t = rand(rng, LocationScale(0.0, 1.5, TDist(5)), n)
        k(x) = 3.0 + 4.0exp(-((x + 0.15) / 0.5)^2);  λ(x) = 0.5 + 0.35exp(-((x + 0.1) / 0.7)^2)
        A = [rand(rng, Weibull(k(x), λ(x))) for x in t]
        m = fit_conditional_gf(t, A, Weibull; nf = 0)
        @test m isa CurveCondModel && m.bins.binning == :count && length(m.bins.counts) == 60
        @test isapprox(m.curves[1].μ, -0.15, atol = 0.08) && isapprox(m.curves[1].Tₗ, 0.5, rtol = 0.2)
        xs = range(m.range..., length = 60)
        @test maximum(abs.(first.(cond_params.(Ref(m), xs)) ./ k.(xs) .- 1)) < 0.15
        @test maximum(abs.(last.(cond_params.(Ref(m), xs)) ./ λ.(xs) .- 1)) < 0.06
        @test cond_params(m, 100.0) == cond_params(m, m.range[2])
        @test cond_dist(m, 0.0) isa Weibull
        m2 = fit_conditional_gf(t, A, Weibull; nf = (2, 1))
        @test length(m2.curves[1].a) == 2 && length(m2.curves[2].a) == 1
    end

    @testset "conditional model: mean and shape" begin
        rng = MersenneTwister(13)
        # Gamma with a mean 1.1 − 0.2x + 0.3x² and a shape 80 + 150x: neither α nor θ polynomial
        x = rand(rng, Uniform(0.1, 0.5), 6000)
        mf(x) = 1.1 - 0.2x + 0.3x^2;  kf(x) = 80 + 150x
        y = [rand(rng, Gamma(kf(xᵢ), mf(xᵢ) / kf(xᵢ))) for xᵢ in x]
        m = fit_conditional(x, y, Gamma; degree = (2, 1), parametrisation = :mean_shape)
        @test m.parametrisation == :mean_shape && m.degrees == (2, 1)
        xs = range(m.range..., length = 25)
        @test maximum(abs.([mean(cond_dist(m, xᵢ)) for xᵢ in xs] ./ mf.(xs) .- 1)) < 0.006   # bins of 100 fix the mean to ≈ 1 %
        @test maximum(abs.([shape(cond_dist(m, xᵢ)) for xᵢ in xs] ./ kf.(xs) .- 1)) < 0.12
        @test fit_conditional(x, y, Gamma; degree = 2).parametrisation == :natural
        for (F, θ) in ((Gamma, (70.0, 0.015)), (Weibull, (3.2, 0.55)), (InverseGaussian, (0.25, 1.6)))
            ψ = to_mean_shape(F, θ)
            @test ψ[1] ≈ mean(F(θ...)) && all(from_mean_shape(F, ψ) .≈ θ)
        end
        @test_throws ArgumentError fit_conditional(x, y, Gamma; parametrisation = :log)
        @test_throws ArgumentError to_mean_shape(Normal, (0.0, 1.0))
    end

    @testset "sampling: cond_samp" begin
        rng = MersenneTwister(11)
        x = rand(rng, Uniform(0.2, 0.9), 3000)
        y = [rand(rng, InverseGaussian(0.2 + 0.1xᵢ, 1.0 + 2xᵢ)) for xᵢ in x]
        m = fit_conditional(x, y, InverseGaussian; degree = 1)
        xq = [0.1, 0.5, 2.0]                       # below, inside and above the fitted range
        v, Π₁, Π₂ = cond_samp(m, xq; mode = true)
        @test v ≈ [mode(cond_dist(m, xᵢ)) for xᵢ in xq]
        @test (Π₁[1], Π₂[1]) == cond_params(m, m.range[1]) && (Π₁[3], Π₂[3]) == cond_params(m, m.range[2])
        w, _, _ = cond_samp(m, fill(0.5, 2000); lims = (0.2, 0.3))
        @test all(0.2 .≤ w .≤ 0.3)
        @test cond_samp(m, Float64[])[1] == Float64[]
    end

    @testset "DHGModel.db: models, marginals and MPVs round trip" begin
        rng = MersenneTwister(12)
        t = rand(rng, Normal(0.0, 1.2), 2000)
        A = [rand(rng, Weibull(3.0 + 3exp(-((x + 0.1) / 0.4)^2) + 0.7exp(-((x + 0.9) / 0.25)^2),
                               0.5 + 0.3exp(-((x + 0.2) / 0.6)^2))) for x in t]
        mg = fit_conditional_gf(t, A, Weibull; nf = (0, 1), bump = (true, false))
        mp = fit_conditional(A, rand(rng, Gamma(70, 0.014), 2000), Gamma; degree = (3, 2))
        ms = fit_conditional(A, rand(rng, Gamma(70, 0.014), 2000), Gamma; degree = (2, 1), parametrisation = :mean_shape)
        mktempdir() do dir
            db = joinpath(dir, "DHGModel.db")
            init_dhgmodel_db(db)
            add_cond_model(db, "A_tcd", model_record(mg); x1 = "tcd", x2 = "A", n = 2000, nmin = 100, fgee = 1)
            add_cond_model(db, "Omn_A", model_record(mp); x1 = "A", x2 = "Om_n", n = 2000, nmin = 100, fgee = 1)
            add_cond_model(db, "Omn_A", model_record(mp); x1 = "A", x2 = "Om_n", n = 2000, nmin = 100, fgee = 1)  # replaced
            add_cond_model(db, "Omn_A_ms", model_record(ms); x1 = "A", x2 = "Om_n", n = 2000, nmin = 100, fgee = 1)
            add_dhgmodel_marginal(db, "tcd", "TDist", (0.1, 1.7, 6.5))
            add_dhgmodel_marginal(db, "Dtcd", "Weibull", (1.45, 0.35); shift = 0.287)
            add_mpv(db, ["DTev" => 20.0, "N" => 6.25, "tlag" => -0.0557])
            M = read_dhg_model(db)
            g, p = M.models["A_tcd"], M.models["Omn_A"]
            @test g isa CurveCondModel && p isa CondModel && p.degrees == (3, 2)
            @test nrow(query_table(db, "cond_coefs"; cond = "name = 'Omn_A'")[1]) == 4 + 3
            xs = range(-6, 6, length = 101)
            @test all(cond_params(g, x) == cond_params(mg, x) for x in xs)
            @test all(cond_params(p, x) == cond_params(mp, x) for x in range(0, 1.5, length = 31))
            q = M.models["Omn_A_ms"]
            @test q.parametrisation == :mean_shape && p.parametrisation == :natural
            @test all(cond_params(q, x) == cond_params(ms, x) for x in range(0, 1.5, length = 31))
            @test g.range == mg.range && g.bins.params == mg.bins.params && g.bins.counts == mg.bins.counts
            @test g.curves[1].K₂ == mg.curves[1].K₂ && g.curves[2].ω == mg.curves[2].ω
            @test M.marginals["tcd"] == LocationScale(0.1, 1.7, TDist(6.5))
            @test M.marginals["Dtcd"] == LocationScale(0.287, 1.0, Weibull(1.45, 0.35))
            @test M.mpv == Dict("DTev" => 20.0, "N" => 6.25, "tlag" => -0.0557)
        end
        @test_throws ArgumentError family_type("Cauchy")
    end

    @testset "crest lag: wrapped into one period, mode and median" begin
        rng = MersenneTwister(5)
        T₀ₚ = 26.0
        Tp = repeat([8.0, 10.0, 12.0], inner = 400)
        w = -1.5 .+ 0.3 .* randn(rng, length(Tp))                     # lag about the response peak [s]
        k = [Tpᵢ == 8.0 && rand(rng) < 0.5 ? -1 : 0 for Tpᵢ in Tp]     # highest crest one period earlier
        lag = DHGModel.crest_lag(w .+ k .* Tp, Tp, T₀ₚ)
        @test lag.n == length(Tp)
        @test lag.median ≈ median(w) / T₀ₚ                             # the wrap undoes the period
        @test abs(lag.mode * T₀ₚ + 1.5) < 0.1
        @test lag.median_Tp ≈ median(w ./ Tp)
        @test abs(lag.mode_Tp - mode_ref(w ./ Tp)) < 0.02
        @test -0.5 <= lag.median_Tp < 0
    end
end

end # module
