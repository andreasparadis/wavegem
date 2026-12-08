function time_lims(flong, fcoff, Tₑ, Tₚ)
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