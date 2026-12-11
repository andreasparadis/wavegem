"""
    time_lims(flong, fcoff, Tₑ, Tₚ; g, Ldom)

Frequency and time limits of a simulation, derived from the settings (gravity `g` [m/s²] and
domain length `Ldom` [m] are required keywords).

- Cut-off frequency: `fcut = 1/Tₑ + 1/2` [Hz] when `fcoff` is true (fixed cut-off), otherwise
  `fcut = 5/Tₚ` (five times the peak frequency).
- The shortest period Tᵢ = 1/fcut, its deep-water wavelength λ⁻ = gTᵢ²/2π and phase speed
  υ⁻ = λ⁻/Tᵢ (the slowest wave in the spectrum).
- Duration tₑ: 2¹³ = 8192 s for a long simulation (`flong`, the power of 2 closest to 3 h),
  otherwise the next power of 2 above 2·Ldom/υ⁻, the time for the slowest wave to cross the
  domain twice.

Returns `Tᵢ, λ⁻, υ⁻, tₑ, fcut`.
"""
function time_lims(flong, fcoff, Tₑ, Tₚ; g, Ldom)
    fₚ = 1/Tₚ
    fcut = 5 * fₚ
    if fcoff
        fcut = 1/Tₑ+1/2
    end

    Tᵢ = 1/fcut             # Cut-off period of JONSWAP spectrum [s]
    λ⁻ = g/(2*π) * Tᵢ^2     # Shortest wavelength (Deep water) [m]
    υ⁻ = λ⁻/Tᵢ              # Slowest wave [m/s]

    if flong 
        tₑ = 2^13 # Duration of long simulation [s] (closest power of 2 to the 3 hrs=10800 s)
    else
        tₑ = nextpow(2,2*Ldom/υ⁻) # Duration of simulation [s]
    end

    return Tᵢ, λ⁻, υ⁻, tₑ, fcut
end

"""
    decomp_lims(Ldom, υ⁻, tₑ, fₛ)

Truncation limits [s] of the OceanWave3D record used by the decomposition (and so of the
OpenFAST input `Full.Elev`):
- `tstart = round(Ldom/2/υ⁻)`: the time the slowest wave (phase speed υ⁻, from the cut-off
  frequency, see [`time_lims`](@ref)) takes to reach the FOWT at x = Ldom/2;
- `tend = tₑ − 2/fₛ`: the last sample of the record. The OW3D output has tₑ·fₛ − 1 samples,
  t = 0 … tₑ − 2/fₛ (65535 samples, 0 … 8191.75 s, for tₑ = 8192 s and fₛ = 8 Hz).

Both samples are kept ([`truncate_record`](@ref)). Returns `tstart, tend`.
"""
function decomp_lims(Ldom, υ⁻, tₑ, fₛ)
    tstart = round(Ldom/2/υ⁻)
    tend = tₑ - 2/fₛ
    return tstart, tend
end