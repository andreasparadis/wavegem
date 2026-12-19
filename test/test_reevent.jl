# Reconstruction of one event from its GEEs: src/ReEvent.jl (`ReEvent.reevent_event`,
# `ReEvent.recon_stats`), fed with the GEEs of `ERGEEs.ergees_event` as BatchReEvent reads them
# from `gee_pars_dim`. Plots are neither saved nor displayed, except in the fsave test.
module TestReEvent

using Test
using Statistics: var

const SRC = joinpath(@__DIR__, "..", "src")
include(joinpath(SRC, "ERGEEs.jl"));  import .ERGEEs
include(joinpath(SRC, "ReEvent.jl")); import .ReEvent
include(joinpath(SRC, "WAVEGEM.jl")); import .WAVEGEM

@testset "ReEvent" begin

    # The synthetic event of test_ergees.jl: two wave groups, time relative to the response
    t = collect(-160:0.125:140.0)
    ω = 2π/10
    grp(A, tc, T) = A .* exp.(-((t .- tc) ./ T).^2) .* cos.(ω .* (t .- tc))
    η = grp(3.0, -20.0, 25.0) .+ grp(1.5, 50.0, 18.0)
    cs = WAVEGEM.case(4.0, 10.0)
    band = (-120.0, 100.0)
    r = redirect_stdout(devnull) do
        ERGEEs.ergees_event(t, η, 10.0, mktempdir(); inp = WAVEGEM.ergees_inp(cs), fcut = cs.fcut,
                            band, fsave = false)
    end
    # Columns of gee_pars_dim
    gees = (pass = r.pass, t_c = r.tᶜ, T = r.T, A = r.A, omega_n = r.ω̃ₙ, phi_n = r.ϕ̃ₙ)
    fₛ = WAVEGEM.fₛ
    res = ReEvent.reevent_event(t, η, band, gees; fₛ, fcut = cs.fcut)

    @testset "hyper-group record" begin
        # Power-of-2 duration at fₛ, the window centred, on the time axis of the event
        Tₑ = nextpow(2, t[end] - t[1])
        @test length(res.t) == Tₑ * fₛ
        @test res.t[2] - res.t[1] ≈ 1/fₛ
        @test res.t[1] ≈ t[1] - (Tₑ - (t[end] - t[1]))/2
        @test res.t == ReEvent.record_grid(t[1], t[end], fₛ)   # the grid StateSnapshots.jl aligns the long runs by
        # The resampled event is the event inside the window and zero outside
        i₀ = findfirst(≈(t[1]), res.t)
        @test res.η[i₀:i₀+length(t)-1] ≈ η atol = 1e-12
        @test all(iszero, res.η[1:i₀-2]) && all(iszero, res.η[i₀+length(t)+1:end])
        @test length(res.ηᵣ) == length(res.η₁ₚ) == length(res.t)
        @test length(res.fr) == length(res.mag) == length(res.mag₁ₚ) == length(res.ϕ_η)
    end

    @testset "reconstruction errors over the band" begin
        @test res.stats.t_NMSE < 1e-3
        @test res.stats.t_CS > 0.999 && res.stats.s_CS > 0.999
        # The 1st pass alone is no better
        @test res.stats₁ₚ.t_NMSE ≥ res.stats.t_NMSE
        # ReFoGWs_P1 is the sum of the 1st-pass FWGs only
        p₂ = findall(==(2), gees.pass)
        g₂ = (; (k => v[p₂] for (k, v) ∈ pairs(gees))...)
        res₂ = ReEvent.reevent_event(t, η, band, merge(g₂, (pass = fill(1, length(p₂)),)); fₛ, fcut = cs.fcut)
        @test res.ηᵣ ≈ res.η₁ₚ .+ res₂.η₁ₚ
    end

    @testset "recon_stats" begin
        x = sin.(0:0.1:20)
        s = ReEvent.recon_stats(x, x, collect(0:0.1:20))
        @test s.t_NMSE == 0 && s.s_NMSE == 0
        @test s.t_CS ≈ 1 && s.s_CS ≈ 1
        # CCR of the mean-removed signals: 1 for identical signals, in time and for the spectra
        @test s.t_CCR ≈ 1 && s.s_CCR ≈ 1
        # Invariant to scale and offset, ≤ 1, and it finds a lagged copy
        @test ReEvent.recon_stats(x, 2x .+ 1, collect(0:0.1:20)).t_CCR ≈ 1
        y = sin.((0:0.1:20) .+ 0.7) .+ 0.3cos.(3 .* (0:0.1:20))
        sy = ReEvent.recon_stats(x, y, collect(0:0.1:20))
        @test sy.t_CCR ≤ 1 && sy.s_CCR ≤ 1
        z = [zeros(10); x[1:end-10]]
        @test ReEvent.recon_stats(x, z, collect(0:0.1:20)).t_CCR > 0.9
        @test ReEvent.recon_stats(x, 0.5x, collect(0:0.1:20)).t_NMSE ≈ 0.25 * sum(abs2, x) / length(x) / var(x)
    end

    @testset "inputs are checked" begin
        @test_throws ArgumentError ReEvent.reevent_event(t, η, (150.0, 160.0), gees; fₛ, fcut = cs.fcut)
        @test_throws ArgumentError ReEvent.reevent_event(t, η, (10.0, -10.0), gees; fₛ, fcut = cs.fcut)
        no1 = merge(gees, (pass = fill(2, length(gees.pass)),))
        @test_throws ArgumentError ReEvent.reevent_event(t, η, band, no1; fₛ, fcut = cs.fcut)
    end

    @testset "figures only with fsave" begin
        d = mktempdir()
        ReEvent.reevent_event(t, η, band, gees; fₛ, fcut = cs.fcut, out_dir = d)
        @test isempty(readdir(d))
        ReEvent.reevent_event(t, η, band, gees; fₛ, fcut = cs.fcut, out_dir = joinpath(d, "ReEvent"), fsave = true)
        @test sort(readdir(joinpath(d, "ReEvent"))) == ["GEEs.svg", "passes.svg", "reconstruction.svg"]
    end
end

end
