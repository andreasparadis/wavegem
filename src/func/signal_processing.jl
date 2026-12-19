function spectral_analysis(x, t; window)
    # x: vector of signal values (assumed in [m] for the denoted units)
    # t: time vector
    # window: :none, :hann, or :hamming
    
    L = length(x)
    T = (t[end] - t[1]) / (L - 1)  # Sampling period (dt)
    fs = 1 / T                     # Sampling frequency
    duration = t[end] - t[1]       # Total signal duration

    # 1. Generate window weights
    w = ones(Float64, L)
    if window == :hann
        w = 0.5 .* (1.0 .- cos.(2π .* (0:L-1) ./ (L - 1)))
    elseif window == :hamming
        w = 0.54 .- 0.46 .* cos.(2π .* (0:L-1) ./ (L - 1))
    elseif window != :none
        error("Unknown window type. Use :none, :hann, or :hamming")
    end

    # 2. Apply windowing to mitigate spectral leakage
    x_windowed = x .* w

    # 3. Zero-pad to an efficient power of 2
    Nfft = nextpow(2, L)
    y = zeros(Float64, Nfft)
    y[1:L] = x_windowed[:]

    H = fft(real(y))               # Compute FFT

    # --- PARSEVAL'S THEOREM VALIDATION ---
    # Energy of the windowed signal in time domain vs frequency domain
    time_energy_windowed = sum(x_windowed .^ 2)
    freq_energy_windowed = sum(abs.(H) .^ 2) / Nfft
    
    # Calculate energy conservation ratio (Should be exactly 1.0)
    parseval_ratio = freq_energy_windowed / (time_energy_windowed + 1e-15)
    
    if abs(parseval_ratio - 1.0) > 1e-1
        @warn "Parseval's Theorem Violation! Energy is not conserved. Ratio: $parseval_ratio"
    end
    # -------------------------------------
    
    # Single-sided bounds index
    L1 = Int(Nfft / 2) + 1
    f1 = range(0, fs / 2, length = L1) |> collect
    df = fs / Nfft                 # Frequency resolution step

    # 4. Amplitude Spectrum [m] (Coherent Gain Correction)
    P2_amp = abs.(H) / sum(w)
    P1_amp = P2_amp[1:L1]
    P1_amp[2:end-1] .*= 2   # one-sided         

    # 5. One-Sided Phase Angle [rad] ∈ [-π, +π]
    one_sided_phase = angle.(H[1:L1])

    # 6. Power Spectral Density [m²/Hz] (Incoherent Gain Correction)
    P2_psd = (abs.(H) .^ 2) / (fs * sum(w .^ 2))
    P1_psd = P2_psd[1:L1]
    P1_psd[2:end-1] .*= 2   # one-sided 

    # 7. Amplitude Spectral Density [m/√Hz]
    amplitude_density = sqrt.(P1_psd)

    # 8. Variance Density Spectrum [m²/Hz]
    # Directly from window-corrected energy to preserve time-domain variance
    # P1_amp is scaled by the unpadded length L while df = fs/Nfft is the padded
    # resolution, so L/Nfft removes the zero-padding excess (Σ vsd·df = variance)
    variance_spectrum = 0.5 / df .* (P1_amp .^ 2) .* (L / Nfft)
    if window != :none
        # Map directly to the energy-preserved PSD to keep total variance
        variance_spectrum = copy(P1_psd) 
    end

    # --- Comparative Metrics ---
    average_power = sum(P1_psd) * df         # [m²] (=m₀ - Total variance)
    total_energy = average_power * duration  # [m²s]
    rms_value = sqrt(average_power)          # [m]
    dominant_freq = f1[argmax(P1_amp)]       # [Hz]
    spectral_centroid = sum(P1_amp .* f1) / (sum(P1_amp) + 1e-12) # [Hz]

    return (
        freq = f1,
        asp = P1_amp,
        phi = one_sided_phase,
        df = df,
        dt = T,
        asd = amplitude_density,         
        psd = P1_psd,
        vsd = variance_spectrum, 
        Etot = total_energy,
        Pav = average_power,
        RMS = rms_value,
        fp = dominant_freq,
        centroid = spectral_centroid
    )
end

"""
    one_side_asp(x, t; norm = :signal)

One-sided amplitude spectrum of the signal `x` sampled uniformly at times `t`, by FFT after
zero-padding to Nfft = nextpow(2, L) + 1 samples (L = length of `x`).

`norm` sets the amplitude scaling:
- `:signal` (default): 2|H|/L, the amplitudes of the signal's own components (a sinusoid of
  amplitude a on a bin reads a; Σ P1²/2 = mean square of `x` for broadband signals).
- `:padded`: 2|H|/Nfft, the Fourier coefficients of the zero-padded record, which rebuild it
  exactly as Σ P1 cos(2πf t + ϕ) over `t`. Use this to synthesise time series from the
  spectrum (`decomp_3rd`, `EventRecreat.jl`, `HGRecreate.jl`).
The DC term is not doubled in either case.

Frequencies are those of FFT bins 0 … (Nfft − 3)/2, f = k·fs/Nfft, so `df` = fs/Nfft.

Returns `f1, P1, ϕ₁, df, T, Nfft, H`: frequencies [Hz], amplitudes, phases [rad], frequency
step [Hz], time step [s], FFT length and the two-sided FFT.
"""
function one_side_asp(x,t; norm::Symbol=:signal)
    L = length(x) # Length of the time signal

    T = (t[end]-t[1])/(L-1) # Sampling period of the signal
    fs = 1/T # Sampling frequency

    Nfft = nextpow(2,L)+1
    y = zeros(Float64,Nfft)
    y[1:L] = x[:]

    H = fft(real(y)) # FFT of the signal
    norm ∈ (:signal, :padded) || error("norm must be :signal or :padded (got :$norm)")
    P2 = abs.(H) / (norm == :signal ? L : Nfft)   # two sided spectrum
    ϕ₂ = angle.(H)

    # single sided spectrum (bin k of the FFT is at k·fs/Nfft)
    L1 = Int((Nfft-1)/2)
    df = fs/Nfft
    f1 = collect(0:L1-1) .* df

    P1 = P2[1:L1]       # single sided spectrum
    P1[2:end] = 2*P1[2:end] # f > 0 (Nfft is odd: no Nyquist bin)

    ϕ₁ = ϕ₂[1:L1]

    return f1, P1, ϕ₁, df, T, Nfft, H
end

"""
    peak_freq(FR, MAG)

Frequency of the largest peak of the magnitude spectrum `MAG` on the uniform grid `FR`,
refined between bins: a parabola through log `MAG` at the peak bin and its two neighbours
(Gaussian interpolation, exact for a Gaussian-windowed harmonic). Falls back to the bin
frequency at the ends of the grid or if a neighbour is zero.

Returns the frequency in the units of `FR`.
"""
function peak_freq(FR, MAG)
    k = argmax(MAG)
    (k == 1 || k == length(MAG) || MAG[k-1] <= 0 || MAG[k+1] <= 0) && return FR[k]
    a, b, c = log(MAG[k-1]), log(MAG[k]), log(MAG[k+1])
    return FR[k] + 0.5*(a - c)/(a - 2b + c) * (FR[k+1] - FR[k])
end

"""
    one_side_psd(x, t)

One-sided power spectral density of `x` sampled uniformly at times `t` (periodogram, no
window), by FFT after zero-padding to Nfft = nextpow(2, L) + 1: P = 2|H|²/(fs·L), in
units²/Hz, with the DC term not doubled, on f = k·fs/Nfft, so that E = Σ P·df is the mean
square of `x`.

Returns `f1, P1, ϕ₁, df, T, Nfft, H, E`.
"""
function one_side_psd(x,t)
    L = length(x) # Length of the signal

    T = (t[end]-t[1])/(L-1) # Sampling period of the signal
    fs = 1/T # Sampling frequency

    Nfft = nextpow(2,L)+1
    y = zeros(Float64,Nfft)
    y[1:L] = x[:]

    H = fft(real(y)) # FFT of the signal
    P2 = abs.(H).^2/(fs*L)        # two sided PSD
    ϕ₂ = angle.(H)

    # single sided spectrum (bin k of the FFT is at k·fs/Nfft)
    L1 = Int((Nfft-1)/2)
    df = fs/Nfft
    f1 = collect(0:L1-1) .* df

    P1 = P2[1:L1]       # single sided spectrum
    P1[2:end] = 2*P1[2:end] # f > 0 (Nfft is odd: no Nyquist bin)

    ϕ₁ = ϕ₂[1:L1]       

    # Spectral energy
    E = sum(P1*df)

    return f1, P1, ϕ₁, df, T, Nfft, H, E
end

function welch_psd(x, t, nperseg; overlap=0.5)
    # x: vector of signal values
    # t: time vector
    # nperseg: segment length (controls frequency resolution vs smoothness)
    # overlap: fractional overlap between segments (0.5 = 50%)

    L = length(x)
    T = (t[end] - t[1]) / (L - 1) # Sampling period
    fs = 1 / T                   # Sampling frequency

    # Compute window and overlap lengths
    noverlap = round(Int, nperseg * overlap)
    win = hanning(nperseg) # Smooth Hann window to prevent leakage

    # Compute Welch periodogram (returns single-sided PSD by default for real signals)
    res = welch_pgram(x, nperseg, noverlap; fs=fs, window=win)

    f1 = freq(res)          # Frequency vector (0 to fs/2)
    P1 = power(res)         # Single-sided Power Spectral Density
    df = step(f1)           # Frequency bin spacing
    Nfft = nperseg          # Effective FFT length per segment

    # Total spectral energy (integration under the PSD curve)
    E = sum(P1 * df)

    return f1, P1, df, T, Nfft, E
end

"""
    frfs_2sig(x1, x2, t; window = :hann, nperseg = nothing, overlap = 0.5)

Dual-channel Frequency Response Function (FRF) analysis.

Estimates the FRF between two synchronously sampled time signals from Welch-averaged auto-
and cross-spectra, built on top of `spectral_analysis`.

# Arguments
- `x1`, `x2`: output and input time signals (`Vector{Float64}`). `x1` is spectrum "B" and
  `x2` is spectrum "A". The FRF estimators are deliberately `x1`-referenced
  (Hx = asp(x1)/asp(x2), H1 = S_x1x2/S_x1x1, H2 = S_x2x2/S_x2x1), i.e. the reciprocal of the
  textbook input→output convention H1 = Sxy/Sxx. This direction is intentional (it matches
  earlier usage); swap `x1` and `x2` at the call site to invert it.
- `t`: common time vector of `x1` and `x2` (uniform sampling assumed).

# Keyword arguments
- `window`: window applied to each segment before the FFT (`:none`, `:hann`, `:hamming`);
  see `spectral_analysis`.
- `nperseg`: segment length for Welch-style averaging of the auto- and cross-spectra.
  `nothing` (default) uses the whole record as one segment (nd = 1, see below). Pass e.g.
  `nperseg = length(x1) ÷ 8` to average over about 8 overlapping segments and obtain a
  meaningful coherence estimate.
- `overlap`: fractional segment overlap in [0, 1), used when `nperseg` is given
  (default 50%).

# Uncertainty (nd)
The coherence `gam2`, `SN` and the error bound `er` are only statistically meaningful when
computed from `nd` independent averages (segments or realisations). With a single FFT frame
(nd = 1, the default), `gam2 = |GAB|² / (GAA·GBB)` is identically 1 at every frequency by
construction, so `er = 1/√(gam2·nd)` collapses to 1 and carries no information. Pass
`nperseg` to average over nd > 1 segments; the usual normal-approximation confidence bound
on `gam2` is only accurate for nd ≳ 10–20 independent averages.

# Returns
A `NamedTuple`, also destructurable positionally in this field order:
- `t`: time vector, as given;
- `f1`: frequency vector [Hz];
- `Hx`: direct amplitude-ratio FRF estimator, asp(x1) ./ asp(x2);
- `A`, `B`: complex spectra of `x2` and `x1` (Welch-averaged segments);
- `gam2`: coherence |GAB|² / (GAA·GBB), in [0, 1];
- `SN`: signal-to-noise ratio, gam2 ./ (1 .- gam2);
- `rhoAB`: squared Pearson correlation coefficient (equal to `gam2` in theory, returned
  separately for clarity);
- `er`: normalised random error bound, 1 ./ √(gam2 .* nd);
- `H1`: GAB ./ GAA FRF estimator;
- `H2`: GBB ./ GBA FRF estimator;
- `nd`: number of independent segments actually averaged;
- `fs`: sampling frequency [Hz].
"""
function frfs_2sig(x1, x2, t; window::Symbol=:hann, nperseg::Union{Int,Nothing}=nothing, overlap::Real=0.5)

    length(x1) == length(x2) == length(t) || error("x1, x2 and t must have equal length")

    L  = length(x1)
    fs = 1 / ((t[end] - t[1]) / (L - 1))

    nseg = nperseg === nothing ? L : min(nperseg, L)
    step = max(1, round(Int, nseg * (1 - overlap)))
    starts = collect(1:step:(L - nseg + 1))
    nd = length(starts)

    local f1, GAA, GBB, GAB, GBA, A, B
    for (i, s) in enumerate(starts)
        idx = s:(s + nseg - 1)

        sa1 = spectral_analysis(x1[idx], t[idx]; window=window)  # segment spectrum of x1
        sa2 = spectral_analysis(x2[idx], t[idx]; window=window)  # segment spectrum of x2

        # Continuous (unwrapped) phase before recombining into a complex spectrum
        φ1 = unwrap(sa1.phi)
        φ2 = unwrap(sa2.phi)

        Bi = sa1.asp .* exp.(im .* φ1)   # complex spectrum of x1
        Ai = sa2.asp .* exp.(im .* φ2)   # complex spectrum of x2

        if i == 1
            f1 = sa1.freq
            A, B = Ai, Bi
            GAA = abs.(Bi) .^ 2
            GBB = abs.(Ai) .^ 2
            GAB = conj.(Bi) .* Ai
            GBA = conj.(Ai) .* Bi
        else
            GAA .+= abs.(Bi) .^ 2
            GBB .+= abs.(Ai) .^ 2
            GAB .+= conj.(Bi) .* Ai
            GBA .+= conj.(Ai) .* Bi
        end
    end
    GAA ./= nd
    GBB ./= nd
    GAB ./= nd
    GBA ./= nd

    # Coherence (meaningful only for nd > 1, see Uncertainty note above)
    gam2 = abs.(GAB) .^ 2 ./ (GAA .* GBB)
    er = 1.0 ./ sqrt.(gam2 .* nd)

    # Pearson's correlation coefficient squared (mathematically ≡ gam2)
    rhoAB = abs.(GAB ./ sqrt.(GAA .* GBB)) .^ 2

    SN = gam2 ./ (1 .- gam2)

    # FRF estimators (x1-referenced convention, see docstring)
    Hx = sqrt.(GAA) ./ sqrt.(GBB)   # naive amplitude-ratio estimator
    H1 = GAB ./ GAA
    H2 = GBB ./ GBA

    return (t=t, f1=f1, Hx=Hx, A=A, B=B, gam2=gam2, SN=SN, rhoAB=rhoAB, er=er,
            H1=H1, H2=H2, nd=nd, fs=fs)
end

function full_fft_asp!(x,t)
# Amplitude spectrum by fast Fourier transform of a timeseries
# x: vector of signal values
# t: time vector

    L = length(x) # Length of the time signal

    T = (t[end]-t[1])/(L-1) # Sampling period of the signal
    fs = 1/T # Sampling frequency

    # Checks if odd No. of sampling points, if true linearly appends the signals
    t, x, L = fix_odd!(t,x,L,T)

    H = fft(real(x)) # FFT of the signal
    freq2 = fftfreq(L,fs)  # frequency range
    P2 = abs.(H)/L        # two sided spectrum
    ϕ₂ = angle.(H)

    # single sided spectrum 
    L1 = Int(L/2+1)
    f1 = range(0,fs/2,L1)
    freq1 = collect(f1)
    df = (f1[end]-f1[1])/(length(f1)-1)

    P1 = P2[1:L1]       # single sided spectrum 
    P1[2:end-1] = 2*P1[2:end-1] # f > 0 

    ϕ₁ = ϕ₂[1:L1]   

    return H, freq1, P1, ϕ₁, freq2, P2, ϕ₂, x, t, T, L
end

"""
    fix_odd!(t, x, L, T)

Make a signal's length even for the FFT. If the length `L` is odd, one sample is appended:
time `t[end] + T` (`T` is the time step [s]) and value `2x[end] − x[end−1]` (linear
extrapolation), and a warning is printed. Assumes a constant time step.

Modifies `t` and `x` in place. Returns `t, x, L` with the new length.
"""
function fix_odd!(t,x,L,T)
    if mod(L,2)==1
        curr_time = Dates.format(now(), "HH:MM:SS")
        print("--------------------------------------------------------\n")
        print("FFT WARNING:   HH:MM:SS = ", curr_time, "               \n")
        print(" - The signal has odd number of elements.               \n")
        print(" - Relevant vectors have been appended linearly,        \n")
        print("   for FFT combatibility.                               \n")
        print(" - Used scheme assumes dt=const.                        \n")
        print("--------------------------------------------------------\n")
        # Append signal with linear interpolation
        push!(t,t[end]+T)
        push!(x,2*x[end]-x[end-1])
        L = L+1
    end

    return t, x, L
end

"""
    phase_shift(arg)

Number of whole turns that brings the angle `arg` [rad] closest to zero.

Returns the integer N for which |arg + 2πN| is smallest, so that `arg + 2πN` lies in about
[−π, π]. Used by `decomp_3rd` to align the phases of the four phase-shifted signals at the
spectral peak.
"""
function phase_shift(arg)
    N=0

    if abs(arg+2*pi) < abs(arg)
        while abs(arg+2*pi*(N+1)) < abs(arg+2*pi*N)
            N=N+1
         end
    elseif abs(arg-2*pi) < abs(arg)
        while abs(arg+2*pi*(N-1)) < abs(arg+2*pi*N)
            N=N-1
        end
    end

    return N
end

function time_shift!(FR, ARG, fₚ, iₚ)
    # Number of runs and frequencies
    Nᵣ = size(ARG)[1] # Should be 4
    Lᵣ = size(ARG)[2]
    
    ωₚ = 2π*fₚ
    OM = 2π*FR

    # Pre-allocate necessary arrays
    Δt = zeros(Float64, Nᵣ)   # Time shifts array for 4 signals

    # Time Shifts to Sync with First Signal
    for n ∈ 2:Nᵣ
        # Adjust the phase to align with the first signal
        if ARG[n, iₚ] < ARG[1, iₚ]
            for i ∈ 1:Lᵣ
                ARG[n, i] += 2π
            end
        end
        
        # Calculate time shifts for synchronization
        Δt[n] = -(ARG[1, iₚ] - (ARG[n, iₚ] - (n-1)*π/2)) / ωₚ
    end

    # Applying Time Shifts
    println("Time shifts (sync between 4 signals):")
    for n ∈ 2:Nᵣ
        for i ∈ 1:Lᵣ
            # Apply the time shifts to each signal phase
            ARG[n, i] -= OM[i] * Δt[n]
        end
        println("Signal ", n, ": Time shift applied = ", Δt[n])
    end

    return ARG
end

"""
    UpDownCross(intime, indata, cs)

Zero-crossing wave heights and periods of a signal.

The first column of `indata` has its mean removed **in place** (the caller's array is
changed), then waves are delimited by consecutive zero up-crossings (`cs = 0`) or zero
down-crossings (`cs = 1`); any other `cs` is an error. A crossing is detected where the sign
changes from −1 to +1 (or back), so samples exactly at zero are not counted as crossings.

Returns `H, T, iD`: the height of each wave (maximum − minimum between two crossings), its
period (time between the crossings, from the first column of `intime`) and the crossing
indices.
"""
function UpDownCross(intime, indata, cs)
    indata[:, 1] .-= mean(indata[:, 1])

    if cs == 0
        iD = findall(diff(sign.(indata[:, 1])) .== 2)  # Up-crossing
    elseif cs == 1
        iD = findall(diff(sign.(indata[:, 1])) .== -2)  # Zero-Down-crossing
    end

    H = Float64[]
    T = Float64[]
    
    for ik in 1:length(iD)-1
        Hk = maximum(indata[iD[ik]:iD[ik+1], 1]) - minimum(indata[iD[ik]:iD[ik+1], 1])
        Tk = maximum(intime[iD[ik]:iD[ik+1], 1]) - minimum(intime[iD[ik]:iD[ik+1], 1])
        push!(H, Hk)
        push!(T, Tk)
    end

    return H, T, iD
end

function decomp_3rd(t0, A0, A1, A2, A3; tshift = false)
    # tshift: synchronise the phases of the realisations by time shifting (true for experimental data)
    # Obtain spectra for each realization via FFT
    # (norm = :padded: the components are rebuilt by inverse FFT below; L is Nfft here)
    FR1, Â₀₀, ϕ₀₀, _, Tₛ, L, _ = one_side_asp(A0, t0; norm=:padded)
    _, Â₀₅, ϕ₀₅, _, _, _, _ = one_side_asp(A1, t0; norm=:padded)
    _, Â₁₀, ϕ₁₀, _, _, _, _ = one_side_asp(A2, t0; norm=:padded)
    _, Â₁₅, ϕ₁₅, _, _, _, _ = one_side_asp(A3, t0; norm=:padded)

    SPEC0 = [FR1 Â₀₀ ϕ₀₀]

    # Spectral amplitudes (not scaled)
    amp00 = Â₀₀*L
    amp05 = Â₀₅*L
    amp10 = Â₁₀*L
    amp15 = Â₁₅*L

    # Spectral phase angles
    arg00 = unwrap(ϕ₀₀)
    arg05 = unwrap(ϕ₀₅)
    arg10 = unwrap(ϕ₁₀)
    arg15 = unwrap(ϕ₁₅)

    # Phase shifting
    sp_peak = findmax(Â₀₀);     iₚ = sp_peak[2];    fₚ = FR1[iₚ]
    println("iₚ=$iₚ , fₚ=$fₚ")

    phi_before = plot(title="Initial Phase Angles",xlab = L"f~[Hz]", ylab = "ϕ [rad]",legend=:topright, legendcolumns=4)
    plot!(FR1[1:4*iₚ], arg00[1:4*iₚ], lab="0")
    plot!(FR1[1:4*iₚ], arg05[1:4*iₚ], lab="+π/2")
    plot!(FR1[1:4*iₚ], arg10[1:4*iₚ], lab="+π")
    plot!(FR1[1:4*iₚ], arg15[1:4*iₚ], lab="+3π/2")
    
    N00 = phase_shift(arg00[iₚ])
    arg00 .+= 2 * π * N00
    N05 = phase_shift(arg05[iₚ])
    arg05 .+= 2 * π * N05
    N10 = phase_shift(arg10[iₚ])
    arg10 .+= 2 * π * N10
    N15 = phase_shift(arg15[iₚ])
    arg15 .+= 2 * π * N15

    println("N00=$N00 , N05=$N05 , N10=$N10 , N15=$N15")

    # Time shifting
    if tshift
        arg_array = [arg00' ; arg05' ; arg10' ; arg15'] # Array of phases Nᵣ × Lᵣ
        arg_array = time_shift!(FR1, arg_array, fₚ, iₚ)
        arg05 = arg_array[2, :]
        arg10 = arg_array[3, :]
        arg15 = arg_array[4, :]
    end

    phi_after = plot(title="Synchronisation", xlab = L"f~[Hz]", ylab = "ϕ [rad]",legend=:topright, legendcolumns=4)
    plot!(FR1[1:4*iₚ], arg00[1:4*iₚ], lab="0")
    plot!(FR1[1:4*iₚ], arg05[1:4*iₚ], lab="+π/2")
    plot!(FR1[1:4*iₚ], arg10[1:4*iₚ], lab="+π")
    plot!(FR1[1:4*iₚ], arg15[1:4*iₚ], lab="+3π/2")
    plot!([fₚ;fₚ], [arg15[4*iₚ];arg00[4*iₚ]], ls=:dash, lab=L"f_p")

    plt_phi = plot(phi_before, phi_after, layout = @layout [a ; b ])

    # Decomposition
    c00 = amp00 .* exp.(1im .* arg00)
    c05 = amp05 .* exp.(1im .* arg05)
    c10 = amp10 .* exp.(1im .* arg10)
    c15 = amp15 .* exp.(1im .* arg15)

    # Amplitudes and phase angles of each component
    ## Linear
    cc1 = ((c00 - c10) - 1im * (c05 - c15)) / 4
    AMP1, ARG1 = abs.(cc1)/L, unwrap(angle.(cc1))
    ## 2nd+
    cc2 = ((c00 + c10) - (c05 + c15)) / 4
    AMP2, ARG2 = abs.(cc2)/L, unwrap(angle.(cc2))
    ## 3rd
    cc3 = ((c00 - c10) + 1im * (c05 - c15)) / 4
    AMP3, ARG3 = abs.(cc3)/L, unwrap(angle.(cc3))
    ## 2nd-
    cc4 = (c00 + c05 + c10 + c15) / 4
    AMP4, ARG4 = abs.(cc4)/L, unwrap(angle.(cc4))

    AMPS = [AMP1 AMP4 AMP2 AMP3]
    ARGS = [ARG1 ARG4 ARG2 ARG3]

    # Obtain time signals of the components via inverse FFT
    nₜ = length(t0)
    L2 = L - length(cc1);     pad = zeros(Float64,L2)   # inverse FFT of length Nfft (= L here)
    lin = ifft([cc1; pad]);     lin = real(lin[1:nₜ])
    plus2 = ifft([cc2; pad]);   plus2 = real(plus2[1:nₜ])
    third = ifft([cc3; pad]);   third = real(third[1:nₜ])
    minus2 = ifft([cc4; pad]);  minus2 = real(minus2[1:nₜ])

    sig_comps = [lin minus2 plus2 third]
    sig_recon = real(lin+plus2+third+minus2)

    return SPEC0, AMPS, ARGS, sig_comps, sig_recon, L, fₚ, plt_phi
end

"""
    low_pass_filter(x, fcut, fsamp, Ntaps)

Zero-phase low-pass filter: an FIR filter with cut-off `fcut` [Hz], designed with a Hann
window of `Ntaps` taps for a signal sampled at `fsamp` [Hz], applied forwards and backwards
with `filtfilt` (DSP.jl), so the output has no phase shift.

Returns the filtered signal.
"""
function low_pass_filter(x,fcut,fsamp,Ntaps)
    responsetype = Lowpass(fcut; fs=fsamp)
    designmethod = FIRWindow(hanning(Ntaps; zerophase=false))
    xₗₚ = filtfilt(digitalfilter(responsetype, designmethod), x)

    return xₗₚ
end

function cb_exp(fpath,fNo)
    # Calibration of experimental probe measurements
    # Remove ramp channel, transform Volt to meters and adjust time
    # fpath = path to folder
    # fNo = 1,2,3 or 4 ≡ A00, A05, A10, A15

    fnames = ("A00.txt", "A05.txt", "A10.txt", "A15.txt")
    fid = joinpath(fpath,fnames[fNo])
    fcont = parse_fxw(fid, 1)

    Vres = 0.02 # [m/Volt]
    t = fcont[:,1]
    t = t .- t[1]
    PR1_6 = Vres * fcont[:,3:8]
    PR_head = ["Time [s]" "Probe 1" "Probe 2" "Probe 3" "Probe 4" "Probe 5" "Probe 6"]

    Decpath = joinpath(fpath,"CB_DTA")
    println(Decpath)

    if !isdir(Decpath)
        mkdir(Decpath)
        println("Made directory CB_DTA")
    end

    fid_cb = joinpath(Decpath,fnames[fNo])

    open(fid_cb, "w")
    writedlm(fid_cb, [PR_head; t PR1_6], '\t')
    println("Written $(fnames[fNo]) file")
end

function derivatives(x,t)
    # Initialize variables
    m = length(t)
    𝚶⃗ₘ = zeros(Float64,m)
    ẋ, ẍ = 𝚶⃗ₘ[:], 𝚶⃗ₘ[:]

    # 1st differentiation
    for i ∈ 2:m-1
        ẋ[i] = (x[i+1] - x[i-1]) / (t[i+1]-t[i-1])
    end

    # Linear interpolation for first element
    ẋ[1] = 2*ẋ[2]-ẋ[3]

    # 2nd differentiation and storing of maxima and minima
    for i ∈ 2:m-1
        ẍ[i] = (ẋ[i+1] - ẋ[i-1]) / (t[i+1]-t[i-1])
    end

    # Linear interpolation of last element
    ẍ[end] = 2*ẍ[end-1]-ẍ[end-2]

    return ẋ, ẍ
end

"""
    record_grid(t_first, t_last, fₛ)

Time grid of the hyper-group record that holds the window [`t_first`, `t_last`] of a CWE, as
`ReEvent.reevent_event` builds it: duration Tₑ = `nextpow(2, t_last − t_first)`, the window
centred, sampled at `fₛ` [Hz], on the time axis of the window (t = 0 at the response peak of the
long run). The `.Elev` files (`event.Elev`, `ReFoGWs.Elev`, `ReFoGWs_P1.Elev`) start it from 0,
so its first value is the instant of the long run at which their OpenFAST runs start from rest
(`StateSnapshots.jl`). Returns the vector.
"""
function record_grid(t_first::Real, t_last::Real, fₛ::Real)
    ΔT = t_last - t_first
    Tₑ = nextpow(2, ΔT)
    dt = 1/fₛ
    Nₜ = Int(round(Tₑ/dt))
    return collect(0:Nₜ-1) .* dt .- (Tₑ - ΔT)/2 .+ t_first
end

"""
    time_integration(t, ẋ, x0)

Integrate the rate `ẋ` over the uniform time vector `t` with Simpson's rule, starting from
`x[1] = x0`: x[i+1] = x[i−1] + Δt/3 · (ẋ[i−1] + 4ẋ[i] + ẋ[i+1]).

Known limitations: `x[2]` and `x[end]` are not computed and stay 0, so every value at an
even index is offset by the missing `x[2]`. [`trapez_integral`](@ref) has neither problem.

Returns the vector `x`.
"""
function time_integration(t::Vector, ẋ::Vector, x0::Float64)
    n = length(t)
    dt = (t[end] - t[1])/(n-1)
    x = zeros(Float64, n)  # Array to store values
    x[1] = x0             # Set initial value

    # Simpson's rule for most of the points
    for i in 2:n-2
        x[i+1] = x[i-1] + (dt / 3) * (ẋ[i-1] + 4*ẋ[i] + ẋ[i+1])
    end

    return x
end

"""
    trapez_integral(t, ẋ, x0)

Integrate the rate `ẋ` over the uniform time vector `t` with the trapezoidal rule, starting
from `x[1] = x0`: x[i+1] = x[i] + Δt · (ẋ[i] + ẋ[i+1])/2.

Returns the vector `x`.
"""
function trapez_integral(t::Vector, ẋ::Vector, x0::Float64)
    n = length(t)
    dt = (t[end] - t[1])/(n-1)
    x = zeros(Float64, n)  # Array to store values
    x[1] = x0             # Set initial value

    # Simpson's rule for most of the points
    for i in 1:n-1
        x[i+1] = x[i] + dt  * (ẋ[i] + ẋ[i+1])/2
    end

    return x
end

function inst_freq_extra(x,t)
    # Hilbert transform
    𝓗 = hilbert(x)     
    u = abs.(𝓗)             # envelope
    θ = angle.(𝓗)   # phase angle
    θᵤ = unwrap(θ)   # unwrapped phase angle

    # Calculation of instantaneous frequency 
    nₜ = length(t)
    ωᴴ = zeros(Float64, nₜ)     # Instantaneous frequency

    for i ∈ 2:nₜ-1
        ωᴴ[i] = (θᵤ[i+1] - θᵤ[i-1]) / (t[i+1]-t[i-1])
    end

    # Statistics of instantaneous frequency
    ω̅ᵢₙₛₜ = mean(ωᴴ)
    idᵤₚ = findall(diff(sign.(ωᴴ)) .== 2) # Up-crossings of instantaneous frequency
    Nᵤₚ = length(idᵤₚ)


    return u, θ, ωᴴ, ω̅ᵢₙₛₜ, idᵤₚ, Nᵤₚ
end