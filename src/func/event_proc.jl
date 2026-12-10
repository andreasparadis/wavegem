function ev_identify!(x, t, PeakVal, PeakPos, PeakId, t_range, NP, shift)
    # shift = 0, 1 or 2 == Shift peak at t=0, Start at t=0, No shift
    Lₜ = length(t)
    Tₛ = (t[end]-t[1])/(Lₜ+1)

    PId = sortperm(PeakVal, rev=true)
    PeakVal = PeakVal[PId]
    PeakPos = PeakPos[PId]
    PeakId = PeakId[PId]

    Peaks_len = length(PeakId)

    # Identify and exctract events based on peaks
    rng = round(Int, (t_range/2) / Tₛ + 1)

    ## Move peaks with time range outside the time limits, at the end of the pecking order
    NPout = 0 # No of peaks outside time limits
    for i ∈ 2:Peaks_len-1
        if PeakId[i] < rng+1 || PeakId[i]+rng > Lₜ
            PeakId = [PeakId[1:i-1]; PeakId[i+1:end]; PeakId[i]]
            PeakPos = [PeakPos[1:i-1]; PeakPos[i+1:end]; PeakPos[i]]
            PeakVal = [PeakVal[1:i-1]; PeakVal[i+1:end]; PeakVal[i]]
            NPout += 1 
        end
    end

    ## Isolate events around peaks
    NoPeaks = NP-NPout
    println("$NoPeaks number of qualified events have been identified.")
    
    ∅ = zeros(2*rng+1,NoPeaks)
    tₑᵥ, events = (∅[:,:] for _ = 1:2)

    for i ∈ 1:NoPeaks
        # Time vector of t_range around peak i
        if shift == 0
            tₑᵥ[:, i] = (t[PeakId[i]-rng:PeakId[i]+rng]) .- t[PeakId[i]]
        elseif shift == 1
            tₑᵥ[:, i] = (t[PeakId[i]-rng:PeakId[i]+rng]) .- t[PeakId[i]-rng]
        elseif shift == 2
            tₑᵥ[:, i] = (t[PeakId[i]-rng:PeakId[i]+rng])
        else
            error("Pick a valid shift flag (0, 1 or 2) for the time vectors of events.")
        end

        events[:, i] = x[PeakId[i]-rng:PeakId[i]+rng]
    end

    return tₑᵥ, events, rng, PeakId, PeakPos, PeakVal, NoPeaks
end

function ev_identify_itp!(x, t, PeakVal, PeakPos, PeakId, t_range, NP, shift, res_f)
    # shift = 0, 1 or 2 == Shift peak at t=0, Start at t=0, No shift
    Lₜ = length(t)
    Tₛ = (t[end]-t[1])/(Lₜ+1)

    PId = sortperm(PeakVal, rev=true)
    PeakVal = PeakVal[PId]
    PeakPos = PeakPos[PId]
    PeakId = PeakId[PId]

    Peaks_len = length(PeakId)

    # Identify and exctract events based on peaks
    rng = round(Int, (t_range/2) / Tₛ + 1)

    ## Move peaks with time range outside the time limits, at the end of the pecking order
    NPout = 0 # No of peaks outside time limits
    for i ∈ 2:Peaks_len-1
        if PeakId[i] < rng+1 || PeakId[i]+rng > Lₜ
            PeakId = [PeakId[1:i-1]; PeakId[i+1:end]; PeakId[i]]
            PeakPos = [PeakPos[1:i-1]; PeakPos[i+1:end]; PeakPos[i]]
            PeakVal = [PeakVal[1:i-1]; PeakVal[i+1:end]; PeakVal[i]]
            NPout += 1 
        end
    end

    ## Isolate events around peaks
    NoPeaks = NP-NPout
    println("$NoPeaks number of qualified events have been identified.")
    
    ∅ = zeros(2*rng+1,NoPeaks)
    tₑᵥ, events = (∅[:,:] for _ = 1:2)

    for i ∈ 1:NoPeaks
        # Time vector of t_range around peak i
        if shift == 0
            tₑᵥ[:, i] = (t[PeakId[i]-rng:PeakId[i]+rng]) .- t[PeakId[i]]
        elseif shift == 1
            tₑᵥ[:, i] = (t[PeakId[i]-rng:PeakId[i]+rng]) .- t[PeakId[i]-rng]
        elseif shift == 2
            tₑᵥ[:, i] = (t[PeakId[i]-rng:PeakId[i]+rng])
        else
            error("Pick a valid shift flag (0, 1 or 2) for the time vectors of events.")
        end

        events[:, i] = x[PeakId[i]-rng:PeakId[i]+rng]
    end

    if res_f == 1
        Tₛᵉᵛ = Tₛ/res_f         # Increase resolution by factor res_f
        tₑᵥⁱ = tₑᵥ
        ev_int = events
    else
        # Interpolate events to increase resolution of resulting spectra
        Tₛᵉᵛ = Tₛ/res_f         # Increase resolution by factor res_f
        Lₑᵥ = (2*rng+1) * res_f # Increase length by factor res_f

        ∅ⁱ = zeros(Lₑᵥ, NoPeaks)
        tₑᵥⁱ, ev_int = (∅ⁱ[:,:] for _ = 1:2)

        for i ∈ 1:NoPeaks
            itp = interpolate(tₑᵥ[:, i], events[:, i], BSplineOrder(4))
            tₑᵥⁱ[:, i] = range(tₑᵥ[1],tₑᵥ[end], Lₑᵥ)
            ev_int[:, i] = itp.(tₑᵥⁱ[:, i])
        end
    end

    return tₑᵥⁱ, ev_int, tₑᵥ, events, rng, Tₛᵉᵛ, PeakId, PeakPos, PeakVal, NoPeaks
end

"""
    sect_corr(t_rng, dt, Sects)

Compare a set of time-aligned pulses (e.g. extreme wave events) with the largest one.

`Sects` holds one pulse per column, all of the same length with t = 0 in the middle row.
Each column is cut to a window of about ±`t_rng`/2 [s] around the middle (`dt` is the time
step [s]). The reference pulse A is the column holding the largest value in that window;
every other column B is compared with it.

Returns `rho, Ravg, sigR`, each a 1 × (N − 1) row (one entry per other pulse): the Pearson
correlation coefficient of A with B, and the mean and standard deviation of the difference
A − B. Needs at least two pulses.
"""
function sect_corr(t_rng, dt, Sects)
    id_rng = round(Int, (t_rng/2) / dt + 1)  # +- in terms of time intervals
    ID0 = div(size(Sects, 1), 2)  # Index of t=0 (middle of vector)

    ## Pulses corresponding to the shortened time range
    shrt = Sects[ID0-id_rng:ID0+id_rng, :]

    # Find the pulse with the highest peak
    M_pls_i = findmax(shrt)[2]
    fmf, inx = M_pls_i[1], M_pls_i[2]

    ## 'inx' is the identifier of the pulse containing the overall max
    A = shrt[:, inx]

    ## Statistical comparison of other pulses against the identified pulse
    ## Exclude pulse A from the set of pulses
    B = hcat(shrt[:, 1:inx-1], shrt[:, inx+1:end])

    cvar = cov(A, B)
    sigA = std(A)
    sigB = std(B, dims=1)

    ## Pearson correlation coefficient
    rho = cvar ./ (sigA * sigB)

    R = A .- B
    Ravg = mean(R, dims=1)
    sigR = std(R, dims=1)

    return rho, Ravg, sigR
end

function in_freq_band(ωᴴ, ω̄, α)
    # True where the instantaneous frequency lies in the coherence band |ωᴴ/ω̄ - 1| ≤ α.
    # α = 1 gives 0 ≤ ωᴴ ≤ 2ω̄: the symmetric completion (about the mean frequency ω̄)
    # of the former ωᴴ > 0 criterion; excursions on either side mark wave-group nodes.
    return abs(ωᴴ/ω̄ - 1) <= α
end

function cwe_bounds(ωᴴ, ω̄, i₀; α = 1.0)
    # Boundaries of the coherent wave train around index i₀ (e.g. a response peak):
    # expand on both sides while ωᴴ stays inside the band |ωᴴ/ω̄ - 1| ≤ α.
    #   ωᴴ : instantaneous frequency of the 1st order elevation
    #   ω̄  : its record mean (≈ 2π m₁/m₀), as returned by instant_freq
    # Returns (lb, ub): first and last index inside the band.
    nₜ = length(ωᴴ)
    lb = i₀
    ub = i₀ + 1
    while lb > 2 && in_freq_band(ωᴴ[lb-1], ω̄, α)
        lb -= 1
    end
    while ub < nₜ-1 && in_freq_band(ωᴴ[ub+1], ω̄, α)
        ub += 1
    end
    return lb, ub
end

function instant_freq(x,t; α = 1.0)
    # Hilbert transform
    𝓗 = hilbert(x)     
    u = abs.(𝓗)             # envelope
    θ = unwrap(angle.(𝓗))   # phase angle

    # Calculation of instantaneous frequency 
    nₜ = length(t)
    ωᴴ = zeros(Float64, nₜ)     # Instantaneous frequency
    evsep = zeros(Float64, nₜ)  # Event separator line

    for i ∈ 2:nₜ-1
        ωᴴ[i] = (θ[i+1] - θ[i-1]) / (t[i+1]-t[i-1])
    end

    # Statistics of instantaneous frequency
    ω̅ᵢₙₛₜ = mean(ωᴴ[2:nₜ-1])    # mean frequency (end points are not computed)

    # Wave event limits: re-entries of ωᴴ into the coherence band |ωᴴ/ω̄ - 1| ≤ α
    # (α = 1: former up-crossings of ωᴴ = 0 plus down-crossings of ωᴴ = 2ω̄)
    inband = [in_freq_band(ωᴴ[i], ω̅ᵢₙₛₜ, α) for i in 1:nₜ]
    for i ∈ 2:nₜ-1
        if inband[i]
            evsep[i] = maximum(x)
        end
    end
    idᵤₚ = filter(i -> !inband[i] && inband[i+1], 2:nₜ-2)   # interior only (ωᴴ[1], ωᴴ[nₜ] not computed)
    Nᵤₚ = length(idᵤₚ)
    tΔT = zeros(Float64,Nᵤₚ)     
    evAmax = zeros(Float64,Nᵤₚ)

    if Nᵤₚ == 0
        ΔTᵉ = t[end] - t[1]
    elseif Nᵤₚ == 1
        ΔTᵉ = t[idᵤₚ[1]]
        tΔT[1] = t[idᵤₚ[1]]/2
        evAmax[1] = maximum(x[1:idᵤₚ[1]])
    else
        ΔTᵉ = diff(t[idᵤₚ])          
        ΔTᵉ = [t[idᵤₚ[1]]; ΔTᵉ]
        tΔT[1] = t[idᵤₚ[1]]/2
        evAmax[1] = maximum(x[1:idᵤₚ[1]])

        for i ∈ 2:Nᵤₚ
            tΔT[i] = (t[idᵤₚ[i-1]] + t[idᵤₚ[i]])/2
            evAmax[i] = maximum(x[idᵤₚ[i-1]:idᵤₚ[i]])
        end
    end

    plt_cmplx = plot(real(𝓗), imag(𝓗), title="Analytic signal", xlab=L"\mathcal{R} \lbrace \mathcal{H} \rbrace", ylab=L"\mathcal{Im} \lbrace \mathcal{H} \rbrace")
    # display(plt_cmplx)

    return u, θ, ωᴴ, evsep, ω̅ᵢₙₛₜ, ΔTᵉ, tΔT, idᵤₚ, Nᵤₚ, evAmax
end

"""
    separate_duplicates(arr)

Split the values of `arr` (converted to `Float64`) into those that occur more than once and
those that occur exactly once.

Returns `duplicates, non_duplicates, counts`: two vectors of distinct values, in no
particular order, and a `Dict{Float64, Int}` with the number of occurrences of each value.
"""
function separate_duplicates(arr)
    counts = Dict{Float64, Int}()

    # Count occurrences of each element
    for value in arr
        counts[value] = get(counts, value, 0) + 1
    end

    # Separate values into duplicates and non-duplicates
    duplicates = [key for (key, count) in counts if count > 1]
    non_duplicates = [key for (key, count) in counts if count == 1]

    return duplicates, non_duplicates, counts
end

function decompose_run(Decpath, sigf, tstart, tend; tshift = false)
    # 3rd order decomposition of a single run: same steps as the Decomposition module,
    # without writing files or making plots (used by Events.jl to loop over runs).
    #   Decpath     : Decomposition folder of the run (paths(...)[9])
    #   sigf        : signal file names of the π/2 phase-shifted realisations (WAVEGEM.DecSigs)
    #   tstart, tend: truncation limits [s] (WAVEGEM.tstart, WAVEGEM.tend)

    # Reference signal and π/2 phase-shifted signals
    A00 = readdlm(joinpath(Decpath, sigf[1]), '\t', Float64, '\n')
    A = zeros(Float64, size(A00, 1), 3)
    for i ∈ 1:3
        cont = readdlm(joinpath(Decpath, sigf[i+1]), '\t', Float64, '\n')
        A[:, i] = cont[:, 2]
    end

    # Signal truncation
    dt = A00[2,1] - A00[1,1]                  # t step
    ibeg = Int64(round(tstart/dt)) + 1        # lower limit
    iend = Int64(round(tend/dt))              # upper limit
    t00 = A00[ibeg:iend, 1] .- A00[ibeg, 1]   # Set first value as t zero
    tOG = round.(t00*1000)/1000               # Global t vector for all components
    A̅00 = A00[ibeg:iend, 2]

    # 3rd order decomposition
    _, _, _, sig_comps, _, _, fₚ, _ = decomp_3rd(tOG, A̅00, A[ibeg:iend, 1], A[ibeg:iend, 2], A[ibeg:iend, 3]; tshift = tshift)

    # Instantaneous frequency of the 1st order component and its mean (CWE boundaries)
    _, _, ωᴴ, _, ω̄ = instant_freq(sig_comps[:, 1], tOG)

    return (tOG = tOG, nₜ = length(tOG), dt = dt, A̅00 = A̅00, Val_LNR = sig_comps[:, 1],
            sig_comps = sig_comps, ωᴴ = ωᴴ, ω̄ = ω̄, fₚ = fₚ)
end
