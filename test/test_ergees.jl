# ERGEEs on one event: src/ERGEEs.jl (`ERGEEs.ergees_event`) and the `Tcut` keyword of
# `regress_gauss_fun` in src/func/gausgress.jl. Plots are neither saved nor displayed.
module TestERGEEs

using Test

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

    # The calibration settings (FOWT 1, d100m, fcoff = true, γ₀), fixed here rather than read
    # from the flags of WAVEGEM.jl, which are switched by hand between the chains:
    # fcut = 17/32 Hz, Tᵢ = 1/fcut, Tₑ = 32 s, built as the pipeline does (case_setup, ergees_inp)
    S = merge(WAVEGEM.SETTINGS, (fcoff = true, fgamma = false, whichFOWT = Int8(1), d = 100.0,
                                 Ldom = WAVEGEM.domain_lengths[100.0], group = ""))
    cs = WAVEGEM.case_setup(4.0, 10.0, S)
    fcut = cs.fcut
    @test fcut == 17/32
    inp = WAVEGEM.ergees_inp(cs)
    @test inp == (0.5*fcut, 0, 4*cs.Tᵢ, 1e-4, Int(1e4), 1e-1, 0.1*cs.Tᵢ, 32.0)

    band = (-120.0, 100.0)   # the CWE limits; the rest of the window is padding

    @testset "regression recovers the wave groups" begin
        dir = mktempdir()
        r = redirect_stdout(devnull) do
            ERGEEs.ergees_event(t, η, 10.0, dir; inp, fcut, band, fsave=false)
        end
        @test r.NMSEᵤ < 1e-3
        @test r.NMSEᵤ₁ₚ ≥ r.NMSEᵤ                              # fewer GEEs, no better fit
        @test r.Lᵢₜₑᵣ ≥ 1
        # The two largest GEEs are the two groups (a 2nd pass may add small ones)
        k = sortperm(r.A, rev=true)[1:2]
        @test r.A[k] ≈ [3.0, 1.5] rtol = 0.02
        @test r.T[k] ≈ [25.0, 18.0] rtol = 0.02
        @test r.tᶜ[k] ≈ [-20.0, 50.0] atol = 0.5              # on the given time axis, not shifted
        @test r.ω̃ ≈ ω rtol = 0.01                             # carrier at Tₚ
        @test -π ≤ r.ϕ̃ < π
        @test all(abs.(r.ω̃ₙ[k] .- ω) .< 0.01)
        # Pass of each GEE: the two groups are 1st-pass peaks; 1st-pass GEEs come first
        @test length(r.pass) == length(r.tᶜ) && all(∈((1, 2)), r.pass)
        @test all(r.pass[k] .== 1)
        @test issorted(r.pass)
        # No files: the results go to the database (BatchERGEEs), figures only with fsave
        @test isempty(readdir(dir))
    end

    @testset "peaks only inside the band" begin
        # A third group at t = 110 s lies in the padding: no GEE is centred there
        η₃ = η .+ grp(2.0, 110.0, 12.0)
        r = redirect_stdout(devnull) do
            ERGEEs.ergees_event(t, η₃, 10.0, mktempdir(); inp, fcut, band = (-100.0, 85.0), fsave=false)
        end
        @test all(-100.0 .≤ r.tᶜ .≤ 85.0)
        k = sortperm(r.A, rev=true)[1:2]
        @test r.tᶜ[k] ≈ [-20.0, 50.0] atol = 0.5
        # The band must lie in the window and hold a peak
        @test_throws ArgumentError ERGEEs.ergees_event(t, η, 10.0, mktempdir(); inp, fcut,
                                                       band = (150.0, 160.0), fsave=false)
        @test_throws ArgumentError ERGEEs.ergees_event(t, η, 10.0, mktempdir(); inp, fcut,
                                                       band = (10.0, -10.0), fsave=false)
    end

    @testset "time must be relative to the response" begin
        # Time from 0 at the start of the window (old CWEs databases) is refused
        @test_throws ErrorException ERGEEs.ergees_event(t .- t[1], η, 10.0, mktempdir(); inp,
                                                        fcut, band, fsave=false)
    end

    @testset "nothing written without fsave" begin
        dir = joinpath(mktempdir(), "ERGEEs")
        redirect_stdout(devnull) do
            ERGEEs.ergees_event(t, η, 10.0, dir; inp, fcut, band, fsave=false)
        end
        @test !isdir(dir)
    end

    @testset "fcut and band are required" begin
        # fcut sets Tcut = 1/fcut, which decides which GEEs are kept
        @test_throws UndefKeywordError ERGEEs.ergees_event(t, η, 10.0, mktempdir(); inp, band,
                                                           fsave=false)
        @test_throws UndefKeywordError ERGEEs.ergees_event(t, η, 10.0, mktempdir(); inp, fcut,
                                                           fsave=false)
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

    @testset "regress_gauss_fun returns the indices it keeps" begin
        # The narrow 2nd Gaussian (T = 4 s) ends below Tcut = 10 s and is dropped
        u = 3.0 .* exp.(-((t .+ 20) ./ 25).^2) .+ 1.5 .* exp.(-((t .- 50) ./ 4).^2)
        i = [findfirst(==(-20.0), t), findfirst(==(50.0), t)]
        Tₒ, Aₒ, tᶜₒ, i⁺ₒ, _, _, _, kₒ = redirect_stdout(devnull) do
            ERGEEs.regress_gauss_fun(t, u, [3.0, 1.5], [-20.0, 50.0], [20.0, 5.0], i,
                                     Int(1e4), 0.1, 0.1, 32.0, 1e-4; Tcut = 10.0)
        end
        @test kₒ == [1]
        @test tᶜₒ == [-20.0] && i⁺ₒ == i[1:1]
        @test Tₒ[1] ≈ 25.0 rtol = 0.02
    end

    @testset "ergees_norm" begin
        res = (Lᵢₜₑᵣ = 120, L²ᵢₜₑᵣ = 80, NMSEᵤ = 0.01, NMSEᵤ₁ₚ = 0.03,
               tᶜ = [-20.0, 50.0, 5.0], T = [25.0, 18.0, 6.0], A = [3.0, 1.5, 0.2],
               ω̃ₙ = [0.6, 0.65, 0.7], ϕ̃ₙ = [0.1, -0.2, 0.3], pass = [1, 1, 2], ω̃ = 2π/10 * 1.1, ϕ̃ = 0.5)
        g = 9.81
        cwe, gee = ERGEEs.ergees_norm(res; Hₛ = 4.0, Tₚ = 10.0, g, T₀ᵉᵛ = 100.0, T₀ᵍ = 25.0, ΔTₑᵥ = 200.0)
        ϵₛₛ = 2π*4.0/(g*100)
        @test cwe.Om ≈ 1.1 && cwe.phi_tld == 0.5
        @test cwe.DelT_norm ≈ 200/(ϵₛₛ*100)
        @test cwe.N_1p ≈ 2/2 && cwe.N_2p ≈ 1/2               # N/(ΔTₑᵥ/T₀ᵉᵛ)
        @test cwe.maxA ≈ 3.0/4.0
        @test (cwe.NMSE_u, cwe.NMSE_u_1p, cwe.N_iter_1p, cwe.N_iter_2p) == (0.01, 0.03, 120, 80)
        @test gee.pass == [1, 1, 2] && gee.n == [1, 2, 1]
        @test gee.A ≈ res.A ./ 4 && gee.T ≈ res.T ./ 10 && gee.T_d ≈ res.T ./ 25
        @test gee.t_c ≈ res.tᶜ ./ 10 && gee.t_c_d ≈ res.tᶜ ./ 25
        @test gee.Om_n ≈ res.ω̃ₙ ./ (2π/10) && gee.phi_n == res.ϕ̃ₙ
        # No 1st-pass GEE: maxA is missing
        cwe2, _ = ERGEEs.ergees_norm(merge(res, (pass = [2, 2, 2],)); Hₛ = 4.0, Tₚ = 10.0, g,
                                     T₀ᵉᵛ = 100.0, T₀ᵍ = 25.0, ΔTₑᵥ = 200.0)
        @test ismissing(cwe2.maxA) && cwe2.N_1p == 0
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
