# Differentiation, integration and spectra: src/func/signal_processing.jl
module TestSignalProcessing

using Test, FFTW, DSP, Statistics, Plots, LaTeXStrings

include(joinpath(@__DIR__, "..", "src", "func", "signal_processing.jl"))

@testset "signal processing" begin

    t = collect(0.5:0.01:10.5)        # starts away from 0, where sin(t) = 0 would hide errors
    maxerr(a, b) = maximum(abs.(a .- b))
    x = sin.(t)

    @testset "derivatives" begin
        ẋ, ẍ = derivatives(x, t)
        @test ẋ[2:end-1] ≈ cos.(t[2:end-1]) rtol = 1e-3
        @test maxerr(ẍ[3:end-2], -sin.(t[3:end-2])) < 1e-3
        @test ẋ[1] ≈ cos(t[1]) atol = 1e-3
        # Known issue: ẋ[end] and ẍ[1] are never computed and stay 0
        @test_broken ẋ[end] ≈ cos(t[end]) atol = 1e-3
        @test_broken ẍ[1] ≈ -sin(t[1]) atol = 1e-3
    end

    @testset "integration" begin
        @test maxerr(trapez_integral(t, cos.(t), sin(t[1])), sin.(t)) < 1e-4
        @test trapez_integral(t, ones(length(t)), 1.0) ≈ 1 .+ (t .- t[1])   # exact for a linear x
        # Known issue: Simpson's rule leaves x[2] and x[end] at 0
        @test_broken maxerr(time_integration(t, cos.(t), sin(t[1])), sin.(t)) < 1e-4
    end

    @testset "spectral_analysis" begin
        ts = collect(0:0.1:409.5)                     # 4096 samples
        a, f₀ = 1.5, 0.1
        spec = spectral_analysis(a .* cos.(2π * f₀ .* ts), ts; window = :none)
        @test spec.freq[argmax(spec.asp)] ≈ f₀ atol = 1 / (ts[end] - ts[1])
        @test maximum(spec.asp) ≈ a rtol = 0.05
        @test_throws ErrorException spectral_analysis(ts, ts; window = :kaiser)
    end

end

end # module
