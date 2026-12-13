# Distribution of the peaks over the rms threshold: RayleighExceedance (src/func/peak_dist.jl),
# the peak_fit of pitch and heave in BatchPostOFast, and the generic parameter label of
# dist_fit (generate_param_label, src/func/stat_process.jl).
module TestPeakDist

using Test, Random, Statistics, StatsBase, Distributions, HypothesisTests
using LaTeXStrings, Plots   # macros used in stat_process.jl (L"…", @layout); nothing is plotted

const SRC = joinpath(@__DIR__, "..", "src")
include(joinpath(SRC, "func", "peak_dist.jl"))
include(joinpath(SRC, "func", "stat_process.jl"))

# trapezoid on a fine grid
trapz(x, f) = sum((f[2:end] .+ f[1:end-1]) .* diff(x)) / 2

@testset "Peak distributions (RayleighExceedance)" begin
    @testset "Definition: survival, density, quantile, moments" begin
        d = RayleighExceedance(-1.04, 1.375)            # pitch, upper tail (LAE pilot)
        @test params(d) == (-1.04, 1.375)
        @test cdf(d, 0.0) == 0.0 && ccdf(d, 0.0) == 1.0 && cdf(d, -1.0) == 0.0
        @test pdf(d, 0.0) ≈ 1.04 / 1.375^2                # free density at the threshold
        @test pdf(d, -0.1) == 0.0
        y = range(0, 40; length = 400_001)
        f = pdf.(d, y)
        @test trapz(y, f) ≈ 1 atol = 1e-8
        for yy in (0.3, 1.0, 2.5)                         # cdf is the integral of the pdf
            i = searchsortedlast(y, yy)
            @test trapz(y[1:i], f[1:i]) ≈ cdf(d, y[i]) atol = 1e-8
        end
        for p in (0.01, 0.5, 0.99, 0.999)                 # quantile inverts the cdf
            @test cdf(d, quantile(d, p)) ≈ p
        end
        @test quantile(d, 0.0) == 0.0
        @test mean(d) ≈ trapz(y, y .* f) rtol = 1e-7
        @test var(d) ≈ trapz(y, (y .- mean(d)) .^ 2 .* f) rtol = 1e-6
        # ℓ = 0: a Rayleigh starting at the threshold
        r = RayleighExceedance(0.0, 0.8)
        @test pdf(r, 0.7) ≈ pdf(Rayleigh(0.8), 0.7)
        @test quantile(r, 0.99) ≈ quantile(Rayleigh(0.8), 0.99)
        @test mean(r) ≈ mean(Rayleigh(0.8)) && var(r) ≈ var(Rayleigh(0.8))
        # far-negative ℓ: no overflow in the moments, close to an exponential of mean σ²/|ℓ|
        e = RayleighExceedance(-200.0, 10.0)
        @test isfinite(mean(e))
        @test mean(e) ≈ 0.5 rtol = 1e-2
        @test_throws ArgumentError RayleighExceedance(0.1, 1.0)   # location above the threshold
        @test_throws ArgumentError RayleighExceedance(-1.0, 0.0)
        @test_throws DomainError quantile(d, 1.5)
    end

    @testset "Maximum-likelihood fit" begin
        rng = MersenneTwister(20261213)
        for (ℓ, σ) in ((-1.04, 1.375), (-3.35, 1.748), (-0.05, 0.92))
            d = RayleighExceedance(ℓ, σ)
            y = rand(rng, d, 20_000)
            @test all(≥(0), y)
            f = fit(RayleighExceedance, y)
            @test f isa RayleighExceedance
            @test quantile(f, 0.99) ≈ quantile(d, 0.99) rtol = 0.03   # the threshold it sets
            @test f.σ ≈ σ rtol = 0.1
            # a maximum of the likelihood
            L(g) = sum(logpdf.(g, y))
            for (dℓ, dσ) in ((0.05, 0.0), (-0.05, 0.0), (0.0, 0.02), (0.0, -0.02))
                @test L(f) ≥ L(RayleighExceedance(min(f.ℓ + dℓ, 0.0), f.σ + dσ))
            end
        end
        @test_throws ArgumentError fit(RayleighExceedance, [0.5, -0.1])
        @test_throws ArgumentError fit(RayleighExceedance, Float64[])
    end

    @testset "dist_fit helpers accept it" begin
        d = RayleighExceedance(-1.0, 1.2)
        y = rand(MersenneTwister(1), d, 2_000)
        m = distr_fit_metrics(y, fit(RayleighExceedance, y))
        @test isfinite(m["AIC"]) && m["NMSE"] < 0.01
        # label from the field names (types not in the Dict of generate_param_label)
        # (the type name prints with its module inside a test module)
        @test endswith(generate_param_label(RayleighExceedance, [-1.0, 1.2]), "RayleighExceedance : ℓ=-1.0, σ=1.2")
        @test endswith(generate_param_label(Weibull, [1.156, 0.127]), "Weibull : κ=1.156, λ=0.127")
    end
end

end # module
