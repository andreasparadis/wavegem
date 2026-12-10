# Case names, time limits, JONSWAP spectrum, dispersion, focused groups and NewWave:
# src/func/{directories, calc_globals, jonswap, signal_processing, wave_theory, gausgress}.jl
module TestWaveTheory

using Test, FFTW, DSP, Statistics, Plots, LaTeXStrings

# Globals that the helpers read from the calling script
const g = 9.81
const Ldom = 2000.0

const FUNC = joinpath(@__DIR__, "..", "src", "func")
for f in ("directories", "calc_globals", "jonswap", "signal_processing", "wave_theory", "gausgress")
    include(joinpath(FUNC, f * ".jl"))
end

@testset "wave theory" begin

    @testset "js_case" begin
        @test js_case(5, 8, 3.3, true) == "LAE"
        @test js_case(7, 12, 3.3, true) == "LEG"
        @test js_case(12, 16, 1.0, false) == "IL"
        @test js_case(5.0, 8.0, 2.0, true) == js_case(5, 8, 3.3, true)   # γ not in the name
        @test redirect_stdout(devnull) do; js_case(1.25, 8.5, 3.3, true) end == "JS_125m_850s"
        @test redirect_stdout(devnull) do; js_case(13, 8, 3.3, true) end == "JS_1300m_800s"
    end

    @testset "time_lims" begin
        Tᵢ, λ⁻, υ⁻, tₑ, fcut = time_lims(false, false, 2^10, 8.0)
        @test fcut ≈ 5 / 8.0
        @test Tᵢ ≈ 1.6 && λ⁻ ≈ g / 2π * 1.6^2 && υ⁻ ≈ λ⁻ / Tᵢ
        @test ispow2(tₑ) && tₑ ≥ 2Ldom / υ⁻ && tₑ / 2 < 2Ldom / υ⁻
        @test time_lims(true, false, 2^10, 8.0)[4] == 2^13
        @test time_lims(false, true, 2^10, 8.0)[5] ≈ 1 / 2^10 + 1 / 2
    end

    @testset "JONSWAP spectrum" begin
        Hₛ, Tₚ, N = 5.0, 8.0, 2^12
        for γ in (1.0, 3.3, 6.0)
            f, S = spectrum(Hₛ, Tₚ, γ, 1.6, 2^10, N)
            df = f[2] - f[1]
            @test length(f) == N && f[1] ≈ 1 / 2^10 && f[end] ≈ 1 / 1.6
            @test sum(S) * df ≈ Hₛ^2 / 16                  # discrete m₀ exact on the grid
            @test abs(f[argmax(S)] - 1 / Tₚ) ≤ df          # peak at fₚ
            @test jonswap_grid(f, Hₛ, Tₚ, γ) ≈ S           # same spectrum on a given grid
        end
        # A sharper peak for a larger γ
        f, S1 = spectrum(Hₛ, Tₚ, 1.0, 1.6, 2^10, N)
        _, S6 = spectrum(Hₛ, Tₚ, 6.0, 1.6, 2^10, N)
        @test maximum(S6) > 2maximum(S1)
        @test_throws ArgumentError jonswap_grid(f, Hₛ, Tₚ, 0.5)
    end

    @testset "dispersion" begin
        for (T, d) in ((8.0, 100.0), (12.0, 20.0), (4.0, 1000.0), (16.0, 200.0))
            λ, _, ϵ, _ = dispersion(T, d)
            k, ω = 2π / λ, 2π / T
            @test ω^2 ≈ g * k * tanh(k * d) rtol = 1e-10
            @test ϵ < 1e-10
            @test wavenumber(ω, d) ≈ k rtol = 1e-8
        end
        @test dispersion(4.0, 1000.0)[1] ≈ g * 4.0^2 / 2π rtol = 1e-8        # deep water
        @test dispersion(100.0, 1.0)[1] ≈ 100.0 * sqrt(g * 1.0) rtol = 1e-3  # shallow water
    end

    @testset "focused group and NewWave" begin
        f, S = spectrum(5.0, 8.0, 3.3, 1.6, 2^10, 2^10)
        t = collect(0:0.1:200.0)
        η, η̂ = fcsd_wg(f, S, t, 2.0, 100.0, 0.0)
        @test η[t .== 100.0][1] ≈ 2.0                  # crest amplitude at the focus
        @test argmax(η) == findfirst(==(100.0), t)
        @test sum(η̂) ≈ 2.0

        Hₘₐₓ = 9.0
        η_t, τ, η_x, _ = NewWave(Hₘₐₓ, f, S, 4.0, 100.0)
        @test maximum(η_t) ≈ Hₘₐₓ / 2 rtol = 1e-6
        @test abs(τ[argmax(η_t)]) ≤ τ[2] - τ[1]        # crest at the focus time
        @test τ ≈ -reverse(τ) && η_t ≈ reverse(η_t)      # symmetric about the focus
        @test maximum(η_x) ≈ Hₘₐₓ / 2 rtol = 1e-2
    end

end

end # module
