# Gaussian envelope regression used by ERGEEs: src/func/{gausgress, runge_kutta}.jl
module TestRegression

using Test, Statistics, Plots, LaTeXStrings

const FUNC = joinpath(@__DIR__, "..", "src", "func")
include(joinpath(FUNC, "runge_kutta.jl"))
include(joinpath(FUNC, "gausgress.jl"))

@testset "Gaussian regression" begin

    t = collect(0:0.1:120.0)
    dt = t[2] - t[1]
    A, tᶜ, T = [2.0, 1.0, 0.6], [40.0, 60.0, 85.0], [6.0, 9.0, 4.0]

    @testset "model and gradient" begin
        @test gauss_envelope(t, 2.0, 40.0, 6.0)[t .== 40.0][1] == 2.0
        @test gauss_fun(t, A, tᶜ, T) ≈ sum(gauss_envelope(t, A[n], tᶜ[n], T[n]) for n in 1:3)
        # dGdT returns minus the derivative of each envelope with respect to its width
        h = 1e-6
        for n in 1:3
            Tp = copy(T); Tp[n] += h
            Tm = copy(T); Tm[n] -= h
            ∂g = (gauss_envelope(t, A[n], tᶜ[n], Tp[n]) - gauss_envelope(t, A[n], tᶜ[n], Tm[n])) / 2h
            @test dGdT(t, A, tᶜ, T)[n] ≈ -∂g rtol = 1e-6
        end
        # At the exact widths the descent rate is zero
        @test all(abs.(dTdτ(0.0, T, t, A, tᶜ, gauss_fun(t, A, tᶜ, T), dt)) .< 1e-12)
    end

    @testset "steepest descent recovers the widths" begin
        u = gauss_fun(t, A, tᶜ, T)
        T₀ = [3.0, 12.0, 2.0]
        Nτ, dτ = 20_000, 0.01
        τ = collect(0:Nτ-1) .* dτ
        fun(τ, Tw) = dTdτ(τ, Tw, t, A, tᶜ, u, dt)
        Tₒₚₜ, hist, _ = redirect_stdout(devnull) do
            RK4_nln_sys(τ, T₀, fun, 0.5, 30.0, 1e-7)    # stop at |dTₙ/dτ|/Tₙ ≤ 1e-7
        end
        @test Tₒₚₜ ≈ T rtol = 1e-3
        @test hist[1, :] == T₀
        @test size(hist, 1) < Nτ                       # stopped on convergence
        nmse = mean((gauss_fun(t, A, tᶜ, Tₒₚₜ) - u) .^ 2) / mean(u .^ 2)
        @test nmse < 1e-6
    end

    @testset "RK4_nln_sys bounds" begin
        # dy/dx = -1 pushes y below the lower bound: it is held at the bound
        y, Y, _ = RK4_nln_sys(collect(0:0.1:10.0), [1.0], (x, y) -> [-1.0], 0.5, 2.0, 1e-12)
        @test minimum(Y) ≥ 0.5 && y[1] ≥ 0.5
        # dy/dx = y on [0, 1] from 1 gives e with 4th-order accuracy
        y, _, _ = RK4_nln_sys(collect(0:0.01:1.0), [1.0], (x, y) -> y, 0.0, 10.0, 0.0)
        @test y[1] ≈ exp(1) rtol = 1e-8
    end

end

end # module
