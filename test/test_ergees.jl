# ERGEEs on one event: src/ERGEEs.jl (`ERGEEs.ergees_event`) and the `Tcut` keyword of
# `regress_gauss_fun` in src/func/gausgress.jl. Plots are neither saved nor displayed.
module TestERGEEs

using Test, DelimitedFiles

const SRC = joinpath(@__DIR__, "..", "src")
include(joinpath(SRC, "ERGEEs.jl"))
import .ERGEEs
include(joinpath(SRC, "WAVEGEM.jl"))
import .WAVEGEM

@testset "ERGEEs" begin

    # Synthetic event: two Gaussian-envelope wave groups on a 10 s carrier. Time is relative
    # to the extreme response (t = 0), which is not at the highest crest (t = -20 s).
    t = collect(-160:0.125:140.0)
    ω = 2π/10
    grp(A, tc, T) = A .* exp.(-((t .- tc) ./ T).^2) .* cos.(ω .* (t .- tc))
    η = grp(3.0, -20.0, 25.0) .+ grp(1.5, 50.0, 18.0)

    # Settings as in WAVEGEM.jl (fcoff = true): fcut = 17/32 Hz, Tᵢ = 1/fcut, Tₑ = 32 s,
    # built as the pipeline does (WAVEGEM.case, ergees_inp)
    cs = WAVEGEM.case(4.0, 10.0)
    fcut = cs.fcut
    @test fcut == 17/32
    inp = WAVEGEM.ergees_inp(cs)
    @test inp == (0.5*fcut, 0, 4*cs.Tᵢ, 1e-4, Int(1e4), 1e-1, 0.1*cs.Tᵢ, 32.0)

    @testset "regression recovers the wave groups" begin
        dir = mktempdir()
        r = redirect_stdout(devnull) do
            ERGEEs.ergees_event(t, η, 4.0, 10.0, dir; inp, fcut, frec=true, fsave=false)
        end
        @test r.NMSEᵤ < 1e-3
        @test r.Lᵢₜₑᵣ ≥ 1
        # The two largest GEEs are the two groups (a 2nd pass may add small ones)
        k = sortperm(r.A, rev=true)[1:2]
        @test r.A[k] ≈ [3.0, 1.5] rtol = 0.02
        @test r.T[k] ≈ [25.0, 18.0] rtol = 0.02
        @test r.tᶜ[k] ≈ [-20.0, 50.0] atol = 0.5              # on the given time axis, not shifted
        @test r.Ω ≈ 1.0 rtol = 0.01                           # carrier at Tₚ
        @test all(abs.(r.ω̃ₙ[k] .- ω) .< 0.01)
        # Text results; no figures with fsave = false
        @test sort(readdir(dir)) == sort(["etaG", "ReFoGWs", "GEE_pars", "GEE_norm_pars", "G_pars"])
        # etaG is written on the given time axis
        @test readdlm(joinpath(dir, "etaG"))[:, 1] == t
    end

    @testset "time must be relative to the response" begin
        # Time from 0 at the start of the window (old CWEs databases) is refused
        @test_throws ErrorException ERGEEs.ergees_event(t .- t[1], η, 4.0, 10.0, mktempdir(); inp,
                                                        fcut, frec=false, fsave=false)
    end

    @testset "nothing written without frec and fsave" begin
        dir = joinpath(mktempdir(), "ERGEEs")
        redirect_stdout(devnull) do
            ERGEEs.ergees_event(t, η, 4.0, 10.0, dir; inp, fcut, frec=false, fsave=false)
        end
        @test !isdir(dir)
    end

    @testset "fcut is required" begin
        # It sets Tcut = 1/fcut, which decides which GEEs are kept
        @test_throws UndefKeywordError ERGEEs.ergees_event(t, η, 4.0, 10.0, mktempdir(); inp,
                                                           frec=false, fsave=false)
    end

    @testset "regress_gauss_fun needs Tcut" begin
        # It used to read `Tcut` from the including module (hidden global)
        u = abs.(η)
        @test_throws UndefKeywordError ERGEEs.regress_gauss_fun(t, u, [3.0], [140.0], [25.0], [1121],
                                                                 10, 0.1, 0.0, 32.0, 1e-4)
        # A zero lower bound would let a width reach 0 (Gaussian undefined at its centre)
        @test_throws ErrorException ERGEEs.regress_gauss_fun(t, u, [3.0], [140.0], [25.0], [1121],
                                                              10, 0.1, 0.0, 32.0, 1e-4; Tcut=1.0)
    end

    @testset "RK4 descent: bounds and stopping" begin
        τ(dτ) = collect(0:dτ:(1e4-1)*dτ)
        f(x, y) = [-(y[1] - 5.0), -(y[2] - 40.0)]           # optima 5 (inside) and 40 (> yub = 32)
        y, Y, ϵⱼ = ERGEEs.RK4_nln_sys(τ(0.1), [10.0, 20.0], f, 0.1, 32.0, 1e-4)
        @test y[2] == 32.0                                   # held at the bound, not short of it
        @test y[1] ≈ 5.0 rtol = 1e-3
        @test size(Y, 1) < 1000                              # converged, not stopped by the cap
        @test ϵⱼ[2] == 0.0
        # The converged value does not depend on the fictitious step
        y₁ = ERGEEs.RK4_nln_sys(τ(0.1), [10.0], (x, y) -> [-(y[1] - 5.0)], 0.1, 32.0, 1e-4)[1]
        y₂ = ERGEEs.RK4_nln_sys(τ(0.01), [10.0], (x, y) -> [-(y[1] - 5.0)], 0.1, 32.0, 1e-4)[1]
        @test abs(y₁[1] - 5.0) ≤ 5e-4 && abs(y₂[1] - 5.0) ≤ 5e-4
        # Scalar version: held at the bound as well, also when the bound is the irrational π
        ϕ, Φ, _ = ERGEEs.RK4_1V(τ(0.1), 0.0, (x, y) -> 1.0, -π, π, 1e-3)
        @test ϕ == Float64(π)
        @test length(Φ) < 100
    end

    @testset "peak_freq interpolates between bins" begin
        for f₀ in (0.0937, 0.1234)
            x = exp.(-(t ./ 30).^2) .* cos.(2π * f₀ .* t)
            FR, MAG, _ = ERGEEs.one_side_asp(x, t)
            @test ERGEEs.peak_freq(FR, MAG) ≈ f₀ rtol = 2e-3
        end
    end
end

end
