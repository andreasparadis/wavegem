# decomposition.jl
# Third-order decomposition of one run's surface elevation (four π/2 phase-shifted OceanWave3D
# realisations), and the parameters, spectra and provenance stored in Decomp_<case>.db by
# BatchDecomposition.jl. Also what OpenFAST makes of the linear elevation (seastate_elev,
# echo_check; used by BatchPostOFast.jl).
# Expects in the calling script: using DelimitedFiles, Statistics, StatsBase, LinearAlgebra, DSP,
# FFTW, Plots, LaTeXStrings, and the helper files signal_processing.jl (decomp_3rd, welch_psd, peak_freq),
# event_proc.jl (instant_freq), wave_theory.jl (max_wave_height), jonswap.jl
# (fit_jonswap_gamma).

# Components, in the column order of the decomposition outputs and of the database
const DECOMP_COMPS = ("nln", "lin", "minus_2nd", "plus_2nd", "third")

"""
    truncate_record(t, tstart, tend)

Index range of the samples of the uniform time vector `t` with `tstart ≤ t ≤ tend`, both ends
kept (to within half a time step). Stops with an error if the limits lie outside the record
or `tstart ≥ tend`.
"""
function truncate_record(t, tstart, tend)
    dt = (t[end] - t[1]) / (length(t) - 1)
    tstart < tend || error("Truncation: tstart = $tstart s is not before tend = $tend s")
    (tstart >= t[1] - dt/2 && tend <= t[end] + dt/2) ||
        error("Truncation [$tstart, $tend] s lies outside the record [$(t[1]), $(t[end])] s")
    ibeg = findfirst(>=(tstart - dt/2), t)
    iend = findlast(<=(tend + dt/2), t)
    return ibeg:iend
end

"""
    decompose_run(Decpath, sigf, tstart, tend; tshift = false)

Third-order decomposition of one run (`decomp_3rd`), from the four π/2 phase-shifted
elevations in `Decpath` (file names `sigf`, e.g. `("eta0", "eta1", "eta2", "eta3")`),
truncated to `tstart ≤ t ≤ tend` of the record ([`truncate_record`](@ref)). Time starts at 0
at `tstart`. Writes no files.

Returns a named tuple:
- `tOG`, `nₜ`, `dt`: time vector from 0 [s], its length and step;
- `A̅00`: nonlinear elevation; `Val_LNR`: linear component; `sig_comps`: the components
  `[lin minus_2nd plus_2nd third]`;
- `ωᴴ`, `ω̄`: instantaneous frequency of the linear component and its mean (CWE boundaries);
- `fₚ`: frequency of the largest FFT bin of the nonlinear elevation;
- `SPEC0`, `AMPS`, `ARGS`, `Nfft`: spectra as returned by `decomp_3rd` (amplitudes on the
  `:padded` scale of FFT length `Nfft`; see [`decomp_spectra`](@ref));
- `tstart`, `tend`: record times of the first and last samples kept [s].
"""
function decompose_run(Decpath, sigf, tstart, tend; tshift = false)
    # Reference signal and π/2 phase-shifted signals
    A00 = readdlm(joinpath(Decpath, sigf[1]), '\t', Float64, '\n')
    A = zeros(Float64, size(A00, 1), 3)
    for i ∈ 1:3
        cont = readdlm(joinpath(Decpath, sigf[i+1]), '\t', Float64, '\n')
        size(cont, 1) == size(A00, 1) ||
            error("$(sigf[i+1]) has $(size(cont, 1)) samples, $(sigf[1]) has $(size(A00, 1)) ($Decpath)")
        A[:, i] = cont[:, 2]
    end

    # Signal truncation
    rng = truncate_record(A00[:, 1], tstart, tend)
    dt = A00[2,1] - A00[1,1]                      # t step
    t00 = A00[rng, 1] .- A00[rng[1], 1]           # Set first value as t zero
    tOG = round.(t00*1000)/1000                   # Global t vector for all components
    A̅00 = A00[rng, 2]

    # 3rd order decomposition
    SPEC0, AMPS, ARGS, sig_comps, _, Nfft, fₚ, _ =
        decomp_3rd(tOG, A̅00, A[rng, 1], A[rng, 2], A[rng, 3]; tshift = tshift)

    # Instantaneous frequency of the 1st order component and its mean (CWE boundaries)
    _, _, ωᴴ, _, ω̄ = instant_freq(sig_comps[:, 1], tOG)

    return (tOG = tOG, nₜ = length(tOG), dt = dt, A̅00 = A̅00, Val_LNR = sig_comps[:, 1],
            sig_comps = sig_comps, ωᴴ = ωᴴ, ω̄ = ω̄, fₚ = fₚ,
            SPEC0 = SPEC0, AMPS = AMPS, ARGS = ARGS, Nfft = Nfft,
            tstart = A00[rng[1], 1], tend = A00[rng[end], 1])
end

"""
    decomp_spectra(dec)

One-sided spectra of the nonlinear elevation and of the four components of a decomposition
`dec` ([`decompose_run`](@ref)), in the order of `DECOMP_COMPS`.

`decomp_3rd` works on the `:padded` scale (FFT length Nfft > n, the number of samples), which
rebuilds the record; here the amplitudes are rescaled by Nfft/n to the `:signal` scale, the
amplitudes of the components themselves (see `one_side_asp`). Phases are wrapped to [−π, π],
relative to t = 0 of the truncated record.

Returns `f, amp, phi`: frequencies [Hz] and two matrices with one column per component.
"""
function decomp_spectra(dec)
    s = dec.Nfft / dec.nₜ
    f = dec.SPEC0[:, 1]
    amp = [dec.SPEC0[:, 2] dec.AMPS] .* s
    phi = rem2pi.([dec.SPEC0[:, 3] dec.ARGS], RoundNearest)
    return f, amp, phi
end

"""
    comp_pars(x, t; nperseg, waves = true)

Parameters of one component `x` of a decomposed record, sampled at times `t`:
- `Hs` = 4σ; `Tp` = 1/fₚ, fₚ the peak of the Welch PSD (segment length `nperseg`, DC bin
  excluded, refined with [`peak_freq`](@ref));
- `Hmax`, `Nw`: largest wave height and number of waves, zero down-crossing waves about the
  mean (`max_wave_height`; `Nw` = 0 if there are fewer than two down-crossings);
- `om_inst`, `Nwe`: mean instantaneous frequency [rad/s] and number of wave events (re-entries
  into the coherence band, `instant_freq`), of x − mean(x);
- `E`: spectral energy ∫S df of x − mean(x) (Welch, ≈ σ²);
- `mean`, `std`, `rms`, `skew`, `kurt` (excess kurtosis).

The mean is removed for the wave counts, the instantaneous frequency and `E`, so that the
2nd-order difference component (set-down, negative mean) is treated like the others.

`waves = false` gives `Hmax = om_inst = Nw = Nwe = missing` (stored as NULL), without
computing them: for the bound components (2nd−, 2nd+, 3rd), whose wave heights, counts and
instantaneous frequency are not meaningful.

Returns a named tuple with these fields.
"""
function comp_pars(x, t; nperseg, waves = true)
    x̃ = x .- mean(x)
    f, S, _, _, _, E = welch_psd(x̃, t, nperseg)
    f = collect(f)
    fₚ = peak_freq(f[2:end], S[2:end])
    Hmax, om_inst, Nw, Nwe = missing, missing, missing, missing
    if waves
        H, _, Hmax, _, _, _, _, _, _, _, fallback = max_wave_height(x̃, t)
        _, _, _, _, om_inst, _, _, _, Nwe, _ = instant_freq(x̃, t)
        Nw = fallback ? 0 : length(H)
    end
    return (Hs = 4*std(x), Tp = 1/fₚ, Hmax = Hmax, om_inst = om_inst, Nw = Nw, Nwe = Nwe,
            E = E, mean = mean(x), std = std(x), rms = sqrt(mean(abs2, x)),
            skew = skewness(x), kurt = kurtosis(x))
end

"""
    round_comp_pars(p; sigdigits = 4)

`p` (from [`comp_pars`](@ref)) with its real values rounded to `sigdigits` significant
digits, for storage in `comp_pars` of `Decomp_<case>.db`. Significant digits rather than
decimals because the components span orders of magnitude (Hs of nln ~ 5 m, mean of the
3rd order ~ 1e-3 m). The counts (`Nw`, `Nwe`) and `missing` values are left as they are.
"""
round_comp_pars(p; sigdigits = 4) =
    map(v -> v isa AbstractFloat ? round(v; sigdigits = sigdigits) : v, p)

"""
    lin_gamma_fit(lin, t; nperseg)

JONSWAP peak enhancement factor γ fitted to the Welch PSD of the linear component `lin`, as
in `BatchPostOFast.jl`: Hₘ₀ = 4√m₀ and Tₚ from the PSD peak ([`peak_freq`](@ref)), fit over
0.5–2 fₚ, uniform weights, 1 ≤ γ ≤ 10 (`fit_jonswap_gamma`).
"""
function lin_gamma_fit(lin, t; nperseg)
    f, S, _, _, _, E = welch_psd(lin, t, nperseg)
    f = collect(f)[2:end];  S = S[2:end]          # drop f = 0 (JONSWAP is singular there)
    fₚ = peak_freq(f, S)
    return fit_jonswap_gamma(f, S, 4*sqrt(E), 1/fₚ; f_range = (0.5*fₚ, 2.0*fₚ),
                             weighting = :uniform, γ_bounds = (1.0, 10.0))
end

"""
    git_state(dir = pwd())

Commit of the repository at `dir` (`git rev-parse HEAD`) and whether `src/` has uncommitted
changes, including new files. Returns `("unknown", true)` if git is not available.
"""
function git_state(dir = pwd())
    try
        commit = readchomp(`git -C $dir rev-parse HEAD`)
        dirty = !isempty(readchomp(`git -C $dir status --porcelain -- src`))
        return commit, dirty
    catch
        return "unknown", true
    end
end

#############################################################################################
# What OpenFAST makes of the linear elevation (Full.Elev)

"""
    openfast_psf(n)

Smallest integer ≥ `n` whose prime factors all lie among the first 9 primes (2 … 23): the rule
OpenFAST uses for its FFT lengths (`PSF(n, 9)` in `NWTC_Num.f90`).
"""
function openfast_psf(n::Integer)
    n ≥ 1 || error("openfast_psf: n = $n must be positive")
    m = n
    while true
        r = m
        for p in (2, 3, 5, 7, 11, 13, 17, 19, 23)
            while r % p == 0
                r ÷= p
            end
        end
        r == 1 && return m
        m += 1
    end
end

"""
    seastate_elev(η, dt; wlo, whi)

The first-order elevation that OpenFAST's SeaState builds from an external elevation record
(`WaveMod = 5`; `UserWaveElevations_Init` in `UserWaves.f90` and the cut-offs in `Waves.f90`,
v4.0.2), at the point where the record is given. This is what `Wave1Elev1` reports there.

1. `WaveTMax = (n-1)·dt`, as ofpipe sets it. The FFT length is `NStepWave = ceil(WaveTMax/dt)`,
   made even, then `2·PSF(NStepWave/2)` (`openfast_psf`). The record is zero-padded to that
   length (or cut to it).
2. FFT. The mean and Nyquist bins are zeroed, and so is every bin whose frequency
   `k·2π/WaveTMax` lies outside `[wlo, whi]` rad/s (`WvLowCOff`, `WvHiCOff`). OpenFAST takes the
   bin frequency from the input `WaveTMax`, not from the padded length, and so does this function.
3. Inverse FFT, keeping the first `n` samples (periodic, if the FFT length is shorter).

The record is treated as periodic, so the jump from the last sample through the zero padding
back to the first sample rings near both ends; the result reproduces that too.
"""
function seastate_elev(η::AbstractVector{<:Real}, dt::Real; wlo::Real, whi::Real)
    n = length(η)
    n ≥ 2 || error("seastate_elev: the record needs at least 2 samples")
    tmax = (n - 1) * dt
    N = ceil(Int, round(tmax / dt, digits = 6))   # guard against round-off in tmax/dt
    isodd(N) && (N += 1)
    N = 2 * openfast_psf(max(N ÷ 2, 1))
    x = zeros(Float64, N)
    m = min(n, N)
    x[1:m] = η[1:m]
    X = rfft(x)                                   # bins k = 0 … N/2
    ω = (0:length(X)-1) .* (2π / tmax)
    X[1] = 0
    X[end] = 0
    X[(ω .< wlo) .| (ω .> whi)] .= 0
    y = irfft(X, N)
    return y[mod.(0:n-1, N) .+ 1]                 # periodic in N (only matters if N < n)
end

"""
    echo_check(w1e1, lin, dt; wlo, whi, tol = 2e-3)

Checks that OpenFAST read the linear elevation `lin` (the `Full.Elev` record, as stored in
`Decomp_<case>.db`) sample by sample from t = 0: its first-order elevation output `w1e1`
(`Wave1Elev1`) must equal `seastate_elev(lin, dt; wlo, whi)` to within `tol` [m] over the whole
record. Stops with an error if the lengths differ; warns if the largest difference exceeds
`tol`. Returns that difference.

The OpenFAST output is single precision, so a correct run agrees to a few 1e-4 m. A record
shifted by one sample differs by about ω·a·dt, a few tenths of a metre for these seas. So
does a run whose SeaState cut-offs (WvLowCOff, WvHiCOff) are not `wlo`, `whi`: until
2026-12-21 ofpipe left them at the template's values (FOWT 1: 2π/Tₑ and 2π·(1/Tₑ + 1/2),
the calibration band; FOWTs 3, 4: 0.1963 and π rad/s), so the validation runs made before then
(fcut = 5/Tₚ) warn although OpenFAST read the record correctly. A warning instead of an
error since then (the author's decision, 2026-12-21): check the run by hand.
"""
function echo_check(w1e1::AbstractVector{<:Real}, lin::AbstractVector{<:Real}, dt::Real;
                    wlo::Real, whi::Real, tol::Real = 2e-3)
    length(w1e1) == length(lin) ||
        error("Echo check: Wave1Elev1 has $(length(w1e1)) samples, the linear elevation $(length(lin))")
    ref = seastate_elev(lin, dt; wlo = wlo, whi = whi)
    err, i = findmax(abs.(w1e1 .- ref))
    err ≤ tol || @warn("Echo check: Wave1Elev1 differs from the processed linear elevation by " *
                       "$(round(err, sigdigits = 3)) m at t = $((i - 1) * dt) s (tolerance $tol m): " *
                       "a shifted record, or SeaState cut-offs other than $(round(wlo, digits = 5))–" *
                       "$(round(whi, digits = 5)) rad/s (runs before 2026-12-21)")
    return err
end
