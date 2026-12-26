# Decomposition of a run and its stored parameters: src/func/decomposition.jl,
# src/func/calc_globals.jl (decomp_lims)
module TestDecomposition

using Test, DelimitedFiles, FFTW, DSP, Statistics, StatsBase, LinearAlgebra, Random, Plots, LaTeXStrings

const g = 9.81   # read by wave_theory.jl / calc_globals.jl as a global
include(joinpath(@__DIR__, "..", "src", "func", "signal_processing.jl"))
include(joinpath(@__DIR__, "..", "src", "func", "wave_theory.jl"))
include(joinpath(@__DIR__, "..", "src", "func", "event_proc.jl"))
include(joinpath(@__DIR__, "..", "src", "func", "jonswap.jl"))
include(joinpath(@__DIR__, "..", "src", "func", "calc_globals.jl"))
include(joinpath(@__DIR__, "..", "src", "func", "decomposition.jl"))

maxerr(a, b) = maximum(abs.(a .- b))
quiet(f) = redirect_stdout(f, devnull)    # decomp_3rd prints the peak bin and phase shifts

@testset "decomposition" begin

    @testset "truncation limits and record" begin
        # OW3D record of the calibration runs: 65535 samples, t = 0 … 8191.75 s
        tstart, tend = decomp_lims(2000.0, 1000/340, 8192, 8)
        @test (tstart, tend) == (340.0, 8191.75)
        t = collect(0:0.125:8191.75)
        r = truncate_record(t, tstart, tend)
        @test (t[r[1]], t[r[end]], length(r)) == (340.0, 8191.75, 62815)   # both ends kept
        @test_throws ErrorException truncate_record(t, 340.0, 8191.875)    # past the record
        @test_throws ErrorException truncate_record(t, 500.0, 400.0)
    end

    @testset "decompose_run: files, truncation, components, spectra" begin
        # Four realisations shifted by ϕ = 0, π/2, π, 3π/2 (as in test_signal_processing.jl),
        # written as eta0–eta3; a wave group far from the ends, so no edge effects
        t = collect(0:0.125:3000.0)
        G = exp.(-((t .- 1500) ./ 80).^2)
        ω = 2π / 10
        comps(ϕ) = (0.8 .* G .* cos.(ω .* t .+ ϕ), -0.05 .* G.^2,
                    0.06 .* G.^2 .* cos.(2ω .* t .+ 2ϕ), 0.02 .* G.^3 .* cos.(3ω .* t .+ 3ϕ))
        mktempdir() do dir
            for (k, ϕ) in enumerate((0, π/2, π, 3π/2))
                writedlm(joinpath(dir, "eta$(k-1)"), [t sum(comps(ϕ))], '\t')
            end
            dec = quiet(() -> decompose_run(dir, ("eta0", "eta1", "eta2", "eta3"), 100.0, 2900.0))
            r = 801:23201                                    # t = 100 … 2900 s
            @test (dec.nₜ, dec.tstart, dec.tend, dec.tOG[1], dec.tOG[end]) == (length(r), 100.0, 2900.0, 0.0, 2800.0)
            @test dec.A̅00 == sum(comps(0))[r]
            c = comps(0)
            for k in 1:4                                     # [lin minus_2nd plus_2nd third]
                @test maxerr(dec.sig_comps[:, k], c[k][r]) < 1e-6
            end
            @test dec.Val_LNR == dec.sig_comps[:, 1]

            # Spectra on the :signal scale: × n/Nfft they rebuild each component exactly
            f, amp, phi = decomp_spectra(dec)
            @test size(amp) == size(phi) == (length(f), 5)
            @test all(abs.(phi) .<= π)
            @test dec.Nfft == nextpow(2, dec.nₜ) + 1
            for k in 1:5
                x = [dec.A̅00 dec.sig_comps][:, k]
                rebuilt = [sum(amp[:, k] .* (dec.nₜ / dec.Nfft) .* cos.(2π .* f .* τ .+ phi[:, k]))
                           for τ in dec.tOG[1:500:end]]
                @test maxerr(rebuilt, x[1:500:end]) < 1e-8
            end

            # A file of another length is refused
            writedlm(joinpath(dir, "eta3"), [t[1:end-1] sum(comps(3π/2))[1:end-1]], '\t')
            @test_throws ErrorException quiet(() -> decompose_run(dir, ("eta0", "eta1", "eta2", "eta3"), 100.0, 2900.0))
        end
    end

    @testset "comp_pars of a sinusoid" begin
        a, f₀ = 1.5, 0.1
        t = collect(0:0.125:4095.875)
        x = a .* cos.(2π * f₀ .* t)
        p = comp_pars(x, t; nperseg = 4096)
        @test p.Hs ≈ 4a/√2 rtol = 1e-3
        @test p.Tp ≈ 1/f₀ rtol = 5e-3          # between Welch bins (df = 8/4096 Hz)
        @test p.Hmax ≈ 2a rtol = 1e-6
        @test p.Nw == 409                       # down-crossings at t = 2.5 + 10k, k = 0 … 409
        @test p.om_inst ≈ 2π * f₀ rtol = 1e-3
        @test p.Nwe <= 2                        # constant frequency: re-entries only at the
                                                # two ends (Hilbert transform end effects)
        @test p.E ≈ a^2/2 rtol = 2e-2
        @test abs(p.mean) < 1e-3 && abs(p.skew) < 1e-2   # 409.6 periods: not exactly 0
        @test p.rms ≈ a/√2 rtol = 1e-3
        @test p.kurt ≈ -1.5 rtol = 1e-3         # excess kurtosis of a sinusoid
        # A component with a mean (set-down) is counted about its mean
        q = comp_pars(x .- 0.3, t; nperseg = 4096)
        @test (q.Nw, q.Hmax, q.Hs) == (p.Nw, p.Hmax, p.Hs)
        @test q.mean ≈ p.mean - 0.3
        # Bound components: no wave heights, counts or instantaneous frequency
        b = comp_pars(x, t; nperseg = 4096, waves = false)
        @test all(ismissing, (b.Hmax, b.om_inst, b.Nw, b.Nwe))
        @test (b.Hs, b.Tp, b.E, b.kurt) == (p.Hs, p.Tp, p.E, p.kurt)
        # Stored values: 4 significant digits, counts and missing kept
        r = round_comp_pars(p)
        @test keys(r) == keys(p) && r.Nw === p.Nw && r.Nwe === p.Nwe
        @test r.Hs == round(p.Hs, sigdigits = 4) && abs(r.Hs - p.Hs) ≤ 5e-4 * p.Hs
        @test r.mean == round(p.mean, sigdigits = 4) && r.mean != 0   # small values kept
        @test all(ismissing, (round_comp_pars(b).Hmax, round_comp_pars(b).Nw))
    end

    @testset "lin_gamma_fit on a JONSWAP sea" begin
        # Random-phase sea with γ = 3.3 (fixed seed), 2¹⁶ samples at 8 Hz
        rng = MersenneTwister(11)
        n, fs = 2^16, 8.0
        t = collect(0:n-1) ./ fs
        df = fs / n
        f = collect(1:n÷2-1) .* df
        S = jonswap_grid(f, 6.0, 10.0, 3.3)
        H = zeros(ComplexF64, n)
        H[2:n÷2] = sqrt.(2 .* S .* df) .* exp.(2π * im .* rand(rng, length(f))) .* n
        x = real(ifft(H))                # = Σ aⱼ cos(2π fⱼ t + ϕⱼ), aⱼ = √(2 Sⱼ df)
        @test 4*std(x) ≈ 6.0 rtol = 0.05
        γ = lin_gamma_fit(x, t; nperseg = 4096)
        @test 2.5 < γ < 4.2
    end

    @testset "OpenFAST's processing of the linear elevation" begin
        # FFT length rule: smallest number ≥ n with prime factors ≤ 23
        @test openfast_psf(31407) == 31416     # 2³·3·7·11·17: the 62815-sample calibration records
        @test openfast_psf(31416) == 31416
        @test openfast_psf(29) == 30           # 29 is prime and > 23
        @test openfast_psf(1) == 1

        # n = 1001 at dt = 0.125: WaveTMax = 125 s, FFT length 1000 = n - 1, so the bins are
        # exactly k·2π/WaveTMax and the output wraps (sample n = sample 1)
        dt, n = 0.125, 1001
        t = (0:n-1) .* dt
        ω₀ = 2π / 125
        inband = 0.8 .* cos.(20ω₀ .* t .+ 0.3)            # 1.005 rad/s
        x = 0.4 .+ inband .+ 0.5 .* sin.(80ω₀ .* t)       # mean, and 4.02 rad/s above the band
        y = seastate_elev(x, dt; wlo = 0.19635, whi = 3.33794)
        @test length(y) == n
        @test maxerr(y, inband) < 1e-12
        @test y[end] == y[1]

        # Zero padding: n = 1002 gives an FFT length of 1008; the result keeps n samples
        z = seastate_elev(randn(MersenneTwister(3), 1002), dt; wlo = 0.19635, whi = 3.33794)
        @test length(z) == 1002      # (the mean is removed over the padded length, not over these samples)

        # echo_check: a correct echo passes, a one-sample shift warns, a length mismatch stops
        lin = 1.2 .* cos.(40ω₀ .* t) .+ 0.7 .* cos.(55ω₀ .* t .+ 1.0)
        w1e1 = seastate_elev(lin, dt; wlo = 0.19635, whi = 3.33794) .+ 1e-4
        @test (@test_logs echo_check(w1e1, lin, dt; wlo = 0.19635, whi = 3.33794)) ≈ 1e-4 atol = 1e-12
        @test (@test_logs (:warn, r"^Echo check") echo_check(w1e1, circshift(lin, 1), dt;
                                                               wlo = 0.19635, whi = 3.33794)) > 2e-3
        @test_throws ErrorException echo_check(w1e1[1:end-1], lin, dt; wlo = 0.19635, whi = 3.33794)
    end

    @testset "instant_freq: outputs, band and end samples" begin
        # The event statistics written out plainly: evsep at max(x) inside the band, the re-entries
        # into the band as event limits, and the times and maxima between them
        function plain(x, t)
            n = length(t)
            θ = unwrap(angle.(hilbert(x)))
            ω = [i in (1, n) ? 0.0 : (θ[i+1] - θ[i-1]) / (t[i+1] - t[i-1]) for i in 1:n]
            ω̄ = mean(ω[2:n-1])
            b = in_freq_band.(ω, ω̄, 1.0)
            sep = [1 < i < n && b[i] ? maximum(x) : 0.0 for i in 1:n]
            up = [i for i in 2:n-2 if !b[i] && b[i+1]]
            e = [1; up]                                   # start of each event; the first at the record start
            N = length(up)
            ΔT = N == 0 ? t[end] - t[1] : N == 1 ? t[up[1]] : [t[up[1]]; diff(t[up])]
            tm = [k == 1 ? t[up[1]]/2 : (t[up[k-1]] + t[up[k]])/2 for k in 1:N]
            A = [maximum(x[e[k]:e[k+1]]) for k in 1:N]
            return abs.(hilbert(x)), θ, ω, sep, ω̄, ΔT, tm, up, N, A
        end
        t = collect(0:0.125:200.0)
        for (x, N) in ((cos.(t), 0), (cos.(t) .+ 1.2 .* cos.(1.02 .* t), 1), (cos.(t) .+ 0.8 .* cos.(1.3 .* t), 10),
                       (-2 .- abs.(cos.(t)), 1))          # none, one and several events; negative x
            r = instant_freq(x, t)
            @test r[9] == N
            @test all(isequal(a, b) for (a, b) in zip(r, plain(x, t)))
            # ωᴴ = 0 at the ends, not computed: the limits and the bounds do not use it
            ω, ω̄ = r[3], r[5]
            @test ω[1] == ω[end] == 0
            w = copy(ω);  w[1] = w[end] = NaN
            @test all(cwe_bounds(w, ω̄, i) == cwe_bounds(ω, ω̄, i) for i in 2:length(t)-2)
        end
    end

    @testset "git_state" begin
        commit, dirty = git_state(joinpath(@__DIR__, ".."))
        @test commit == "unknown" || occursin(r"^[0-9a-f]{40}$", commit)
        @test dirty isa Bool
    end
end

end # module
