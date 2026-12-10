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

    @testset "one_side_asp" begin
        dt = 0.125
        for L in (2049, 3000)                                  # L/Nfft = 0.50 and 0.73
            ts = collect(0:L-1) .* dt
            Nfft = nextpow(2, L) + 1
            f₀ = 200 / (Nfft * dt)                             # exactly on FFT bin 200
            x = 1.5 .* cos.(2π * f₀ .* ts .+ 0.4)
            f, A, ϕ, df, _, N, _ = one_side_asp(x, ts)
            @test N == Nfft && df ≈ 1 / (Nfft * dt)
            @test f[201] ≈ f₀                                  # bin k at k·fs/Nfft
            @test A[201] ≈ 1.5 rtol = 1e-2                     # true amplitude (norm = :signal)
            # norm = :padded rebuilds the record exactly as Σ A cos(2πft + ϕ)
            fp, Ap, ϕp, _ = one_side_asp(x, ts; norm = :padded)
            @test Ap ≈ A .* (L / Nfft)
            y = exp.(-((ts .- ts[end]/2) ./ 40).^2) .* cos.(2π * 0.1 .* ts)
            fy, Ay, ϕy, _ = one_side_asp(y, ts; norm = :padded)
            rec = [sum(Ay .* cos.(2π .* fy .* τ .+ ϕy)) for τ in ts]
            @test maxerr(rec, y) < 1e-8
        end
        @test_throws ErrorException one_side_asp(ones(16), collect(1.0:16.0); norm = :none)
    end

    @testset "decomp_3rd recovers known components" begin
        # Four realisations shifted by ϕ = 0, π/2, π, 3π/2: the linear part goes with ϕ, the
        # 2nd+ with 2ϕ, the 3rd with 3ϕ, and the 2nd− does not depend on ϕ
        t0 = collect(0:0.125:2000.0)
        g = exp.(-((t0 .- 1000) ./ 60).^2)
        ω = 2π / 10
        comps(ϕ) = (0.8 .* g .* cos.(ω .* t0 .+ ϕ),                 # linear
                    -0.05 .* g.^2,                                   # 2nd− (set-down)
                    0.06 .* g.^2 .* cos.(2ω .* t0 .+ 2ϕ),            # 2nd+
                    0.02 .* g.^3 .* cos.(3ω .* t0 .+ 3ϕ))            # 3rd
        η(ϕ) = sum(comps(ϕ))
        r = redirect_stdout(devnull) do
            decomp_3rd(t0, η(0), η(π/2), η(π), η(3π/2))
        end
        sig_comps, sig_recon = r[4], r[5]
        c = comps(0)
        for k in 1:4                                             # [lin minus2 plus2 third]
            @test maxerr(sig_comps[:, k], c[k]) < 1e-6
        end
        @test maxerr(sig_recon, η(0)) < 1e-6                     # the components add up to η
    end

end

end # module
