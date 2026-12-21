# Case names, time limits, JONSWAP spectrum, dispersion, focused groups and NewWave:
# src/func/{directories, calc_globals, jonswap, case_setup, signal_processing, wave_theory, gausgress}.jl
module TestWaveTheory

using Test, FFTW, DSP, Statistics, Plots, LaTeXStrings, Random

# Settings passed to the helpers (and read as globals by some, e.g. wave_theory.jl)
const g = 9.81
const Ldom = 2000.0

const FUNC = joinpath(@__DIR__, "..", "src", "func")
for f in ("directories", "calc_globals", "jonswap", "case_setup", "signal_processing", "wave_theory", "gausgress")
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
        Tᵢ, λ⁻, υ⁻, tₑ, fcut = time_lims(false, false, 2^10, 8.0; g, Ldom)
        @test fcut ≈ 5 / 8.0
        @test Tᵢ ≈ 1.6 && λ⁻ ≈ g / 2π * 1.6^2 && υ⁻ ≈ λ⁻ / Tᵢ
        @test ispow2(tₑ) && tₑ ≥ 2Ldom / υ⁻ && tₑ / 2 < 2Ldom / υ⁻
        @test time_lims(true, false, 2^10, 8.0; g, Ldom)[4] == 2^13
        @test time_lims(false, true, 2^10, 8.0; g, Ldom)[5] ≈ 1 / 2^10 + 1 / 2
    end

    @testset "case_setup (case-dependent settings)" begin
        S = (g = g, ρ = 1025.0, Ldom = Ldom, d = 100.0, fₛ = 2^3, Tₑ = 32.0, γ₀ = 3.3, flong = true,
             fcoff = true, fgamma = false, whichFOWT = Int8(1), phi_id = Int8(0), prb_id = Int8(4),
             pdir = "SE")
        cs = case_setup(5.0, 8.0, S)
        # Calibration values (decisions.md: fcut = 17/32 Hz, record 340 … 8191.75 s, γ₀)
        @test (cs.case_id, cs.case_label, cs.dstr) == ("LAE", "Hs5_Tp8", "d100m")
        @test cs.fcut == 17 / 32 && cs.Tᵢ == 32 / 17 && cs.tₑ == 2^13 && cs.γ == 3.3
        @test (cs.tstart, cs.tend) == (340.0, 8191.75)
        @test cs.run_id == 0 && cs.paths[4] == cs.summ_dir             # run 0: summary folder
        @test endswith(cs.summ_dir, joinpath("SE", "LAE", "d100m", "0"))
        @test endswith(case_setup(5.0, 8.0, S; run_id = 3).paths[4], joinpath("LAE", "d100m", "3"))
        # Validation settings: fcut = 5/Tₚ and the DNV γ
        cv = case_setup(5.0, 8.0, merge(S, (fcoff = false, fgamma = true)))
        @test cv.fcut ≈ 5 / 8 && cv.γ == DNV_gamma(5.0, 8.0)
        # d = 200 m (FOWTs 3, 4): DNV γ, depth folder; a depth that does not match the FOWT stops
        c2 = case_setup(6.0, 12.0, merge(S, (d = 200.0, whichFOWT = Int8(3))))
        @test c2.dstr == "d200m" && c2.γ == DNV_gamma(6.0, 12.0)
        @test_throws ErrorException case_setup(6.0, 12.0, merge(S, (d = 200.0,)))
        # Non-integer case: the label falls back to the case name
        @test redirect_stdout(devnull) do; case_setup(5.5, 8.0, S) end.case_label == "JS_550m_800s"
    end

    @testset "run groups (plan.md 4f)" begin
        S = (g = g, ρ = 1025.0, Ldom = Ldom, d = 100.0, fₛ = 2^3, Tₑ = 32.0, γ₀ = 3.3, flong = true,
             fcoff = false, fgamma = true, whichFOWT = Int8(1), phi_id = Int8(0), prb_id = Int8(4),
             pdir = "SE")
        # No group field and group "" are the same: the folders at the depth level
        for r ∈ (0, 3)
            c0, ce = case_setup(6.0, 12.0, S; run_id = r), case_setup(6.0, 12.0, merge(S, (group = "",)); run_id = r)
            @test c0.paths == ce.paths && c0.summ_dir == ce.summ_dir && c0.group == ""
        end
        c0 = case_setup(6.0, 12.0, S; run_id = 3)
        cv = case_setup(6.0, 12.0, merge(S, (group = "validation",)); run_id = 3)
        @test cv.group == "validation" && cv.case_label == c0.case_label && cv.fcut == c0.fcut
        # The sea state (OW3D output, the decomposition's inputs) stays at the depth level ...
        for i ∈ (1, 2, 3, 5, 6, 7, 8, 9, 13, 14)   # runstr … OW3Dphipath, Decpath, postOW3Dpath, OFASTpath
            @test cv.paths[i] == c0.paths[i]
        end
        @test endswith(cv.paths[9], joinpath("LEF", "d100m", "3", "Decomposition"))
        # ... what depends on the settings goes to the group
        lev = joinpath("LEF", "d100m", "validation", "3")
        @test endswith(cv.paths[4], lev)                                           # rundir
        @test endswith(cv.paths[11], joinpath(lev, "Decomposition", "Figures"))    # DecFigs
        @test endswith(cv.paths[12], joinpath(lev, "0", "postOFAST", "1_OC4Semi")) # postOFpath
        @test endswith(cv.summ_dir, joinpath("SE", "LEF", "d100m", "validation", "0"))
        @test case_setup(6.0, 12.0, merge(S, (group = "validation",))).paths[4] == cv.summ_dir
        # OpenFAST inputs on the ofpipe side
        @test endswith(extelev_run_dir(c0, 3), joinpath("ExtElev", "LEF", "d100m", "3"))
        @test endswith(extelev_run_dir(cv, 3), joinpath("ExtElev", "LEF", "d100m", "validation", "3"))
        @test endswith(extelev_fowt_dir(c0, "1_OC4Semi"), joinpath("ExtElev", "LEF", "d100m", "OC4Semi"))
        @test endswith(extelev_fowt_dir(cv, "4_IEA_UMaineSemi"),
                       joinpath("ExtElev", "LEF", "d100m", "validation", "IEA_UMaineSemi"))
        @test group_runstr("SE", "LEF", "d100m", "", 0) == joinpath("SE", "LEF", "d100m", "0")
        # validation/ only with the validation settings; unknown groups stop
        @test_throws ErrorException case_setup(6.0, 12.0, merge(S, (group = "validation", fcoff = true)))
        @test_throws ErrorException case_setup(6.0, 12.0, merge(S, (group = "validation", fgamma = false)))
        @test_throws ErrorException case_setup(6.0, 12.0, merge(S, (group = "heldout",)))
    end

    @testset "check_decomp_provenance" begin
        S = (g = g, ρ = 1025.0, Ldom = Ldom, d = 100.0, fₛ = 2^3, Tₑ = 32.0, γ₀ = 3.3, flong = true,
             fcoff = true, fgamma = false, whichFOWT = Int8(1), phi_id = Int8(0), prb_id = Int8(4),
             pdir = "SE")
        cc = case_setup(7.0, 12.0, S)                                   # calibration settings
        cv = case_setup(7.0, 12.0, merge(S, (fcoff = false, fgamma = true)))
        # provenance as BatchDecomposition stores it: γ to 3 decimals
        prov(c; n = 3) = (run_id = collect(1:n), tstart = fill(c.tstart, n), fcut = fill(c.fcut, n),
                          gamma = fill(round(c.γ, digits = 3), n))
        @test check_decomp_provenance(prov(cc), cc, S) === nothing
        @test check_decomp_provenance(prov(cv), cv, S) === nothing
        @test_throws ErrorException check_decomp_provenance(prov(cc), cv, S)   # wrong flags either way
        @test_throws ErrorException check_decomp_provenance(prov(cv), cc, S)
        p = prov(cc); p.gamma[2] += 0.01                                # one run off: stops
        @test_throws ErrorException check_decomp_provenance(p, cc, S)
        @test_throws ErrorException check_decomp_provenance(prov(cc; n = 0), cc, S)
        e = try check_decomp_provenance(prov(cv), cc, S) catch err; sprint(showerror, err) end
        @test occursin("run 1", e) && occursin("fcoff = true", e)       # names the run and the flags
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

    @testset "wave-height distributions (wave_height_stats)" begin
        # The largest of N Rayleigh heights, exactly (methodology.md §5.13): N = 15,275 (LEH)
        S = h -> exp(-2h^2)                        # Hs = 1
        md = max_height_dist(S, 15275)
        @test md.mode ≈ 2.2008 atol = 2e-4         # asymptotic √(ln N/2) = 2.1948
        @test md.mean ≈ 2.2553 atol = 2e-4
        @test md.hp[1] ≈ sqrt(log(15275/log(2))/2) atol = 1e-3   # median of the largest (Gumbel)
        @test survival_quantile(S, 0.01) ≈ sqrt(log(100)/2)
        # Weibull fit of a sample of known quantiles
        u = (0.5:1:9999.5) ./ 10000
        k, λ = weibull_mle(1.7 .* (-log.(1 .- u)) .^ (1/2.3))
        @test isapprox(k, 2.3; rtol = 0.01) && isapprox(λ, 1.7; rtol = 0.01)
        # A narrow-band Gaussian sea: heights nearly Rayleigh, ρ near −1
        Random.seed!(1)
        t = collect(0.0:0.25:40000.0)
        f = range(0.095, 0.105, length = 400)
        η = sum(cos.(2π * fi .* t .+ ϕ) for (fi, ϕ) ∈ zip(f, 2π .* rand(400))) ./ sqrt(200)   # σ = 1
        st = wave_height_stats((η, t))
        @test st.rho < -0.99 && isapprox(st.Hm0, 4.0; rtol = 0.02)
        @test isapprox(st.H13 / st.Hm0, 1.0; atol = 0.03)
        @test isapprox(st.models.weibull_fit.pars.k, 2.0; atol = 0.15)
        @test isapprox(st.models.naess.q[3], st.models.rayleigh.q[3]; rtol = 0.01)
        @test all(abs.(st.models.rayleigh.exc[1:3] .- (0.5, 0.1, 0.01)) .< (0.03, 0.02, 0.005))   # few groups: loose
        @test 0 ≤ st.models.rayleigh.p_obs ≤ 1 && st.N == length(wave_heights(η, t))
        @test isempty(wave_heights([1.0, 2.0, 3.0], [0.0, 1.0, 2.0]))
    end

end

end # module
