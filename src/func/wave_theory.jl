function dispersion(T, d)
    # Linear dispersion relation ω² = g k tanh(k d), solved for k with Newton's method.
    # Returns the wavelength λ, the history of λ over the iterations, the final relative
    # change ϵ and the number of iterations i (same outputs as the earlier fixed-point version).
    # Newton converges monotonically from Eckart's initial guess for any T and d.
    g = 9.81
    ω = 2π / T

    # Infinite period (ω = 0): infinitely long wave
    if ω == 0
        return Inf, [Inf], 0.0, 0
    end

    # Eckart's approximation as initial guess
    k = ω^2 / g / sqrt(tanh(ω^2 * d / g))
    λ = [2π / k]

    ϵ = 1.0
    i = 0
    max_iter = 50
    while ϵ > 1e-12 && i < max_iter
        i += 1
        th = tanh(k * d)
        F = g * k * th - ω^2
        dF = g * th + g * k * d * (1 - th^2)
        k_next = k - F / dF
        ϵ = abs(k_next - k) / k
        k = k_next
        push!(λ, 2π / k)
    end

    return λ[end], λ, ϵ, i
end

"""
    wave_qnts(T, d)

Linear wave quantities of a regular wave of period `T` [s] in water depth `d` [m].

The wavelength is the deep-water value λ₀ = gT²/2π when `d > λ₀/2`, otherwise the solution
of the dispersion relation ([`dispersion`](@ref)).

Returns a `Wave` struct (defined in `WAVEGEM.jl`) with fields `f` [Hz], `T` [s],
`ω` [rad/s], `λ` [m], `κ` [rad/m] and the phase speed `υᶜ` [m/s].
Uses the global `g`.
"""
function wave_qnts(T,d)
    f = 1/T
    ω = 2π/T
    λ₀ = g/(2*π) * T^2 # Deep water wavelength / Initial guess
    
    if d > λ₀/2
        λ = λ₀
        # println("Deep water (T=$(round(T*100)/100) [s], λ=$(round(λ*100)/100) [m])")
    elseif d>λ₀/20 && d<=λ₀/2 
        λ,_ = dispersion(T,d)
        # println("Intermediate water (T=$(round(T*100)/100) [s], λ=$(round(λ*100)/100) [m])")
    else
        λ,_ = dispersion(T,d)
        # println("Shallow water (T=$(round(T*100)/100) [s], λ=$(round(λ*100)/100) [m])")
    end

    κ = 2π/λ
    υᶜ = ω/κ

    wave = Wave(f, T, ω, λ, κ, υᶜ)

    return wave
end

"""
    rand_sea(fⱼ, Sⱼ, Tₑ, dt, Nₜ, phi_id, A_id, Ldom, d, Cr, runstr)

Linear random sea state from a variance spectrum: surface elevation and kinematics at
x = 0 over time, and the elevation along the domain at t = 0.

The component amplitudes are η̂ = √(2 Sⱼ Δf), scaled by amplitude coefficients chosen with
`A_id`. Wavenumbers come from [`dispersion`](@ref) in depth `d`. The grid spacing dx is set
from the Courant number `Cr` and the phase speed at the spectral peak (dz = 2dx).

# Arguments
- `fⱼ`, `Sⱼ`: frequencies [Hz] and variance spectrum [m²/Hz], on a uniform grid.
- `Tₑ`: return period [s]; not used in the calculation.
- `dt`, `Nₜ`: time step [s] and number of time steps.
- `phi_id`: 0 draws random phases (angle of a complex normal vector); 1, 2, 3 read the phases
  of phase case `phi_id − 1` from `<runstr>/<phi_id − 1>/phi` and add π/2.
- `A_id`: amplitude coefficients: 0 ones, 1 normal, 2 Rayleigh (unit scale), other |Re(amp)|.
- `Ldom`, `d`: domain length and water depth [m].
- `Cr`: target Courant number (the value actually used follows from the rounded dx).
- `runstr`: run directory, used only when `phi_id ≠ 0`.

# Returns
`η̂, t, dt, ηₜ, u, u̇, ẇ, Φ, ηₜᵈ, ϕ, x, dx, Nₓ, ηₓ, z, dz, Nz, U`: component amplitudes;
time vector (`Float32`) and step; at x = 0 the elevation `ηₜ`, horizontal velocity `u`,
horizontal and vertical accelerations `u̇`, `ẇ`, velocity potential `Φ`, the elevation with
each component weighted by exp(−k d) `ηₜᵈ`; the phases `ϕ`; the x grid, its step and size;
the elevation along x at t = 0 `ηₓ`; the z grid, its step and size; and the
horizontal velocity using the depth-mean of each component, `U`.

Uses the globals `g` and the packages `Distributions` and `Random`.
"""
function rand_sea(fⱼ, Sⱼ, Tₑ, dt, Nₜ, phi_id, A_id, Ldom, d, Cr, runstr)
    Nₛ = length(fⱼ)
    dfⱼ = abs(fⱼ[end]-fⱼ[1])/(Nₛ-1)

    ω = 2π * fⱼ
    k = 1/g * ω.^2

    sp_peak = findmax(Sⱼ)    
    iₚ = sp_peak[2]

    for i ∈ 1:Nₛ
        λ,_ = dispersion(2π/ω[i],d)
        k[i] = 2π/λ
    end
    υ = ω./k
    υₚ = υ[iₚ]

    # Spatial discretisation
    ## x-axis
    dx = round(dt*υₚ/Cr *10)/10
    Cr = dt*υₚ/dx
    Nₓ = Int64(round(Ldom/dx))+1
    ## z-axis   
    dz = 2*dx
    Nz = Int64(round(d/dz))+1

    # Initialize vectors
    t = zeros(Float32,Nₜ)
    [t[i] = (i-1)*dt for i ∈ 1:Nₜ]

    x = zeros(Float64,Nₓ)
    [x[i] = (i-1)*dx for i ∈ 1:Nₓ]

    z = zeros(Float64,Nz)
    [z[i] = -(i-1)*dz for i ∈ 1:Nz]

    𝚶⃗ₜ = zeros(Float32,Nₜ)
    𝚶⃗ₛ = zeros(Float32,Nₛ)
    𝚶⃗ₓ = zeros(Float32,Nₓ)

    ηₜ, ηₜᵈ, u, u̇, ẇ, Φ, U = (𝚶⃗ₜ[:] for _ = 1:9)
    U̅ = 𝚶⃗ₛ[:]
    ηₓ = 𝚶⃗ₓ[:]

    # Wave component amplitudes
    η̂ = sqrt.(2*Sⱼ*dfⱼ)

    # Phase
    amp = rand(Normal(),Nₛ) + 1im*rand(Normal(),Nₛ) # Random complex vector (Normal distribution, 0 mean, 1 variance)
    if phi_id == 0
        ϕ = angle.(amp) # ϕ ∈ [0,2π]
    else
        cont = parse_fxw_pf(joinpath(runstr,"$(phi_id-1)","phi"), 0, 1)
        ϕ = cont[:,2] .+ π/2
        print("$(phi_id)π/2 phase shift \n")
    end

    # Randomly distributed amplitude coefficient
    if A_id == 0
        A = ones(Float64,Nₛ)
        println("Unit amplitude coefficients")
    elseif A_id == 1
        A = rand(Normal(),Nₛ)
        println("Normally distributed amplitude coefficients")
    elseif A_id == 2
        seed = Int64(round(rand(1)[1]*1000));   Random.seed!(seed);    
        distr = Rayleigh(1);    A = rand(distr,Nₛ) # Rayleigh distribution with unit scale
        println("Rayleigh distributed amplitude coefficients")
    else
        A = abs.(real(amp))
        println("Amplitude coefficients from normally distributed real part of amp")
    end

    # Surface Wave kinematics at x=0
    Ĥ = A .* η̂
    Û = ω .* Ĥ
    α̂ = ω.^2 .* Ĥ
    Φ̂ = g * Ĥ ./ ω

    for m ∈ 1:Nₛ
        θ = ω[m]*t .+ ϕ[m]
        ϵ = k[m]*x .+ ϕ[m]
        csθ = cos.(θ)
        snθ = sin.(θ)
        csϵ = cos.(ϵ)

        ηₜ[:] += Ĥ[m] * csθ
        ηₜᵈ[:] += Ĥ[m] * exp(-k[m]*d) * csθ
        Φ[:] += Φ̂[m] *snθ
        u[:] += Û[m] * csθ
        u̇[:] += α̂[m] * snθ
        ẇ[:] += - α̂[m] * snθ

        uᶻ = ω[m] * η̂[m] * exp.(k[m]*z)
        U̅[m] = mean(uᶻ)
        U[:] += U̅[m] * csθ

        ηₓ[:] += Ĥ[m] * csϵ
    end

    return η̂, t, dt, ηₜ, u, u̇, ẇ, Φ, ηₜᵈ, ϕ, x, dx, Nₓ, ηₓ, z, dz, Nz, U
end

"""
    wave_group(H₁, T₁, H₂, T₂, d, t, tᶜ, ϕ)

Linear bichromatic wave group written as a modulated carrier:
η(t) = (H₁ + H₂)/2 · cos(2π(t − tᶜ)/T_g + ϕ) · cos(2π(t − tᶜ)/T_w + ϕ),
with carrier period T_w = 4π/(ω₁ + ω₂) and group period T_g = 4π/(ω₁ − ω₂).

This equals the sum of the two components only when H₁ = H₂. `T₁ < T₂` gives a positive
T_g. The depth `d` is used only for the wavelengths, which do not enter η. `tᶜ` [s] is the
time of the group focus and `ϕ` [rad] a phase offset applied to both factors.

Returns `η, Tg, Tw`.
"""
function wave_group(H₁,T₁,H₂,T₂,d,t,tᶜ,ϕ)
    ω₁ = 2π / T₁ 
    λ₁⁰ = g/(2*π) * T₁^2
    λ₁,_ = dispersion(T₁,d)
    υ₁ = λ₁/T₁;     κ₁ = 2π/λ₁

    ω₂ = 2π / T₂ 
    λ₂⁰ = g/(2*π) * T₂^2
    λ₂,_ = dispersion(T₂,d)   
    υ₂ = λ₂/T₂;     κ₂ = 2π/λ₂

    λw = 4π/(κ₁+κ₂)
    Tw = 4π/(ω₁+ω₂)
    λg = 4π/(κ₁-κ₂)
    Tg = 4π/(ω₁-ω₂)

    η̂₁ = H₁/2
    η̂₂ = H₂/2

    η = (η̂₁+η̂₂) * cos.(2π/Tg *(t.-tᶜ).+ϕ).*cos.(2π/Tw *(t.-tᶜ).+ϕ)

    return η, Tg, Tw
end

"""
    NewWave(Hₘₐₓ, fⱼ, Sⱼ, fₛ, d)

Linear NewWave (the expected shape of a large crest): a focused wave whose profile is the
autocorrelation of the spectrum `Sⱼ` on `fⱼ` [Hz], scaled to a crest amplitude `Hₘₐₓ/2` [m].

The record length is 1/Δf, sampled at `fₛ` [Hz], with the focus in the middle. The time
profile is taken at the focus point and the space profile at the focus time, over
20 peak wavelengths (the peak wavelength uses the deep-water wavenumber; the component
wavenumbers use [`dispersion`](@ref) in depth `d`).

Returns `η_t, τ, η_x, spec`: the time profile, the time relative to the focus τ = t − t₀,
the space profile (on a grid that is not returned) and the output of
`spectral_analysis(η_t, τ; window = :hann)`. Uses the global `g`.
"""
function NewWave(Hₘₐₓ, fⱼ, Sⱼ, fₛ, d)
    A_target = Hₘₐₓ/2
    df = fⱼ[2] - fⱼ[1]
    tend = 1/df
    ω = 2π .* fⱼ
    
    dt = 1/fₛ          # Time step
    Nₜ = Int(round(tend/dt))    # No of time steps
    t = zeros(Float64,Nₜ)   # Initialise time vector
    [t[i] = (i-1)*dt for i ∈ 1:Nₜ] # time vector
    t₀ = t[end] / 2
    # println("tend=",t[end])
    # println("Nₜ=",Nₜ)
    λ = zeros(Float64, length(ω))
    for i ∈ eachindex(ω)
        λ[i],_ = dispersion(2π/ω[i],d)
    end
    k = 2π ./ λ   # wavenumber

    # Calculate spectral variance m₀
    m₀ = sum(Sⱼ .* df)

    # Spatial Grid
    fₚ = fⱼ[findmax(Sⱼ)[2]]
    Tₚ = 1/fₚ
    ωₚ = 2π * fₚ
    kₚ = ωₚ^2 / g
    λₚ = 2π / kₚ
    c_p = λₚ / Tₚ # Phase speed at the spectral peak
    x = range(0, 20*λₚ, length=Nₜ)
    x₀ = x[end] / 2
    χ = x .- x₀
    τ = t .- t₀

    # Vectorized NewWave Construction
    # Time profile at x = x₀
    η_t = (A_target / m₀) .* (cos.(-ω * τ')' * (Sⱼ .* df))

    # Space profile at t = t₀
    η_x = (A_target / m₀) .* (cos.(k * χ')' * (Sⱼ .* df))

    spec = spectral_analysis(η_t, τ; window=:hann)

    return η_t, τ, η_x, spec
end

"""
    stokes_sum(H₁, T₁, H₂, T₂, d, t, tᶜ, ϕ)

Second-order bichromatic wave in depth `d` [m]: two linear components of heights `H₁`, `H₂`
and periods `T₁`, `T₂`, each with its second (Stokes) harmonic, plus the sum- and
difference-frequency interaction terms (coefficients `C` and `D`).

The phases are θᵢ = −ωᵢ(t + tᶜ) + ϕ. Note the sign of `tᶜ` differs from [`wave_group`](@ref).

Returns `η, Tg, Tw`, with the group and carrier periods defined as in [`wave_group`](@ref).
Uses the global `g`.
"""
function stokes_sum(H₁,T₁,H₂,T₂,d,t,tᶜ,ϕ)
    ω₁ = 2π / T₁ 
    λ₁⁰ = g/(2*π) * T₁^2
    λ₁,_ = dispersion(T₁,d)
    υ₁ = λ₁/T₁;     κ₁ = 2π/λ₁

    ω₂ = 2π / T₂ 
    λ₂⁰ = g/(2*π) * T₂^2
    λ₂,_ = dispersion(T₂,d)   
    υ₂ = λ₂/T₂;     κ₂ = 2π/λ₂

    λw = 4π/(κ₁+κ₂)
    Tw = 4π/(ω₁+ω₂)
    λg = 4π/(κ₁-κ₂)
    Tg = 4π/(ω₁-ω₂)

    η̂₁ = H₁/2
    η̂₂ = H₂/2

    θ₁ = -ω₁ * (t.+tᶜ).+ϕ
    θ₂ = -ω₂ * (t.+tᶜ).+ϕ

    α₁ = coth(κ₁*d)
    α₂ = coth(κ₂*d)
    Cnum = (2*ω₁*ω₂*(ω₁-ω₂)*(1+α₁*α₂) + ω₁^3*(α₁^2-1) - ω₂^3*(α₂^2-1))*(ω₁-ω₂)*(α₁*α₂-1)
    Cden = ω₁^2*(α₁^2-1) - 2*ω₁*ω₂*(α₁*α₂-1) + ω₂^2*(α₂^2-1) + (ω₁^2+ω₂^2) - ω₁*ω₂*(α₁*α₂+1) 
    C = Cnum/Cden
    Dnum = (2*ω₁*ω₂*(ω₁+ω₂)*(α₁*α₂-1) + ω₁^3*(α₁^2-1) + ω₂^3*(α₂^2-1))*(ω₁+ω₂)*(α₁*α₂+1)
    Dden = ω₁^2*(α₁^2-1) - 2*ω₁*ω₂*(α₁*α₂+1) + ω₂^2*(α₂^2-1) - (ω₁^2+ω₂^2) + ω₁*ω₂*(α₁*α₂-1) 
    D = Dnum/Dden

    Nₜ = length(t)
    η₁ = zeros(Float64,Nₜ)
    η₂ = zeros(Float64,Nₜ)

    η₁ = η₁ .+ η̂₁ * cos.(θ₁) .+ η̂₁^2 * κ₁/4 * cosh(κ₁*d)*(2+cosh(2κ₁*d))/sinh(κ₁*d)^3 * cos.(2*θ₁) 
    η₂ = η₂ .+ η̂₂ * cos.(θ₂) .+ η̂₂^2 * κ₂/4 * cosh(κ₂*d)*(2+cosh(2κ₂*d))/sinh(κ₂*d)^3 * cos.(2*θ₂) 
    η = η₁ .+ η₂ .+ α₁*α₂/(2*g) * (C*cos.(θ₁-θ₂) - D*cos.(θ₁+θ₂))

    return η, Tg, Tw
end

"""
    wave_energy(H, T, d)

Linear wave energy and energy flux of a regular wave of height `H` [m] and period `T` [s]
in depth `d` [m].

Returns `E̅, E̅̅, P`:
- `E̅`: energy per unit crest width over one wavelength, E̅̅·λ [J/m];
- `E̅̅`: mean energy per unit surface area, ρg(H/2)²/2 [J/m²];
- `P`: energy flux per unit crest width, E̅̅·c_g [W/m], with the finite-depth group velocity.

Uses the globals `ρ` and `g`.
"""
function wave_energy(H,T,d)
    λ,_ = dispersion(T,d)
    ω = 2π/T
    κ = 2π/λ
    υᶜ = ω/κ
    υᵍ = υᶜ/2 * (1+2*κ*d/sinh(2*κ*d))
    # Energy - Deep water, surface waves 
    E̅̅ = 1/2*ρ*g * (H/2)^2
    E̅ = E̅̅ * λ
    # Power
    P = E̅̅ * υᵍ
    
    return E̅, E̅̅, P
end

function max_wave_height(η, t)
    # Max wave height from a surface-elevation time history.
    # A wave is the segment between two consecutive zero down-crossings.
    # With fewer than two down-crossings there is no complete wave: the whole record
    # is treated as one wave and the flag `fallback` is returned as true.
    if isempty(η)
        throw(ArgumentError("η is empty"))
    end

    # Down-crossings: η goes from > 0 to ≤ 0 (also catches samples exactly at zero)
    iᵈ = findall((η[1:end-1] .> 0) .& (η[2:end] .<= 0))

    # Start (a) and end (b) index of each wave window
    if length(iᵈ) ≥ 2
        fallback = false
        a = iᵈ[1:end-1]
        b = iᵈ[2:end]
    else
        fallback = true
        a = [firstindex(η)]
        b = [lastindex(η)]
    end

    nw = length(a)
    H  = zeros(Float64, nw)
    tᴴ = zeros(Float64, nw)
    i⁻ = zeros(Int, nw)
    i⁺ = zeros(Int, nw)

    for m in 1:nw
        ηmin, jmin = findmin(η[a[m]:b[m]])
        ηmax, jmax = findmax(η[a[m]:b[m]])
        H[m]  = ηmax - ηmin
        i⁻[m] = a[m] + jmin - 1     # global index of trough
        i⁺[m] = a[m] + jmax - 1     # global index of crest
        tᴴ[m] = t[i⁺[m]]
    end

    Hₘₐₓ, k = findmax(H)
    return H, tᴴ, Hₘₐₓ, t[i⁻[k]], t[i⁺[k]], η[i⁻[k]], η[i⁺[k]], i⁻[k], i⁺[k], iᵈ, fallback
end

function Hs13(η; threshold_factor=0.05)
    # Calculates the significant wave height of a sea-state based 
    # on the average of the top 1/3 of wave heights, filtered for ripples.
    
    # 1. Find Down-crossings (positive to negative)
    signs = sign.(η)
    iᵈ = findall(diff(signs) .== -2) 
    
    M = length(iᵈ)
    if M < 2
        error("Not enough down-crossings found to compute sea-state statistics.")
    end
    
    # 2. Allocate and extract ALL individual wave heights
    # A wave event is defined from down-crossing m to down-crossing m+1
    H_all = zeros(Float64, M - 1)
    
    for m ∈ 1:M-1
        slice = η[iᵈ[m]:iᵈ[m+1]]
        if !isempty(slice)
            H_all[m] = maximum(slice) - minimum(slice)
        end
    end
    
    # 3. Filter out non-physical high-frequency ripples using local variance (4*std)
    H_sigma = 4.0 * std(η)
    wave_threshold = threshold_factor * H_sigma
    H_filtered = filter(h -> h > wave_threshold, H_all)
    
    if isempty(H_filtered)
        error("All waves were filtered out. Check your threshold_factor or signal variance.")
    end

    # 4. Calculate H_1/3 Significant Wave Height
    # Sort wave heights in descending order (highest first)
    sort!(H_filtered, rev=true)
    
    # Find the index marking the top 1/3 of waves
    num_waves = length(H_filtered)
    top_third_idx = round(Int, num_waves / 3)
    
    # Prevent edge case bounds errors
    top_third_idx = max(1, top_third_idx) 
    
    # Average the highest 1/3
    H_13 = mean(H_filtered[1:top_third_idx])
    
    return H_13, H_filtered
end

function wave_runs(H, Hᵗʰ)
    # Lengths of runs of consecutive waves with H > Hᵗʰ
    runs = Int[]
    n = 0
    for h in H
        if h > Hᵗʰ
            n += 1
        else
            if n > 0
                push!(runs, n)
            end
            n = 0
        end
    end
    if n > 0
        push!(runs, n)       # run reaching the end of the record
    end

    if isempty(runs)
        return 0, 0.0, runs
    end
    return maximum(runs), mean(runs), runs
end

#############################################################################################
# Distribution of the zero down-crossing wave heights of a sea state (methodology.md §5.13):
# the Rayleigh of a narrow-band sea, the finite-bandwidth forms of Naess and Forristall, and
# Rayleigh and Weibull fits to the heights; the distribution of the largest of N waves.

"""
    wave_heights(η, t)

The zero down-crossing wave heights of the record `η` (mean removed; `max_wave_height`) [m].
Empty if the record holds fewer than two down-crossings.
"""
function wave_heights(η, t)
    out = max_wave_height(η .- mean(η), t)
    return out[end] ? Float64[] : out[1]
end

"""
    acf_first_min(η; kmax = length(η) ÷ 4)

The first minimum of the normalised autocorrelation of `η` (mean removed), ρ = r(τ*) < 0, and
its lag τ* in samples; r(k) = Σ xᵢxᵢ₊ₖ / Σ xᵢ². ρ is the bandwidth parameter of the wave-height
distribution of Naess (1985): −1 for a narrow-band sea, typically −0.65 to −0.75 for wind seas.
"""
function acf_first_min(η; kmax::Integer = length(η) ÷ 4)
    x = η .- mean(η)
    n = length(x)
    r₀ = sum(abs2, x)
    rprev = 1.0
    for k ∈ 1:kmax
        s = 0.0
        @inbounds for i ∈ 1:n-k
            s += x[i] * x[i+k]
        end
        r = s / r₀
        r > rprev && rprev < 0 && return rprev, k - 1
        rprev = r
    end
    error("No minimum of the autocorrelation within $kmax lags")
end

"""
    weibull_mle(H)

The 2-parameter Weibull P(H > h) = exp(−(h/λ)^k) fitted to the positive values of `H` by maximum
likelihood: k solves Σ Hᵏ ln H / Σ Hᵏ − 1/k = mean(ln H) (bisection on k ∈ [0.2, 20]), then
λ = mean(Hᵏ)^(1/k). Returns `(k, λ)`.
"""
function weibull_mle(H)
    x = filter(>(0), collect(Float64, H))
    length(x) ≥ 2 || throw(ArgumentError("Weibull fit: fewer than two positive values"))
    lx = log.(x)
    m = mean(lx)
    g(k) = (w = x .^ k; sum(w .* lx) / sum(w) - 1/k - m)   # increasing in k
    lo, hi = 0.2, 20.0
    for _ ∈ 1:100
        k = (lo + hi)/2
        g(k) < 0 ? (lo = k) : (hi = k)
    end
    k = (lo + hi)/2
    return k, mean(x .^ k)^(1/k)
end

"""
    height_models(m₀, ρ; Hs = 4√m₀, H = nothing)

Distributions of the zero down-crossing wave height of a sea state, as exceedance probabilities
S(h) = P(H > h) [h in m], from the variance `m₀` [m²] of the elevation and the first minimum `ρ`
of its autocorrelation (`acf_first_min`):
- `rayleigh`: the narrow-band sea, exp(−2h²/Hs²), with `Hs` (4√m₀, or e.g. the Hm0 of a fitted
  JONSWAP); an upper bound of the heights in a sea of finite bandwidth;
- `naess`: exp(−h²/(4m₀(1 − ρ))), Naess (1985); ρ = −1 gives the Rayleigh with Hs = 4√m₀;
- `forristall`: exp(−(h/√m₀)^2.126/8.42), Forristall (1978), fitted to storm records;
and, with the heights `H` of the sea state, the fits to them by maximum likelihood:
- `rayleigh_fit`: exp(−h²/H²ᵣₘₛ), H²ᵣₘₛ = mean(H²);
- `weibull_fit`: exp(−(h/λ)^k) (`weibull_mle`).
Returns a named tuple of `(S, pars)` per model, `pars` a named tuple of its parameters.
"""
function height_models(m₀::Real, ρ::Real; Hs::Real = 4sqrt(m₀), H = nothing)
    M = (rayleigh = (S = h -> exp(-2(h/Hs)^2), pars = (Hs = Float64(Hs),)),
         naess = (S = h -> exp(-h^2/(4m₀*(1 - ρ))), pars = (m0 = Float64(m₀), rho = Float64(ρ))),
         forristall = (S = h -> exp(-(h/sqrt(m₀))^2.126/8.42), pars = (m0 = Float64(m₀),)))
    H === nothing && return M
    Hrms = sqrt(mean(abs2, H))
    k, λ = weibull_mle(H)
    return merge(M, (rayleigh_fit = (S = h -> exp(-(h/Hrms)^2), pars = (Hrms = Hrms,)),
                     weibull_fit = (S = h -> exp(-(h/λ)^k), pars = (k = k, lambda = λ))))
end

"""
    survival_quantile(S, p; hi)

The height h at which the exceedance probability `S` (decreasing, S(0) = 1) equals `p`, by
bisection between 0 and `hi`, which is doubled until S(hi) < p.
"""
function survival_quantile(S, p::Real; hi::Real = 1.0)
    0 < p < 1 || throw(ArgumentError("p = $p must lie in (0, 1)"))
    while S(hi) ≥ p
        hi *= 2
    end
    lo = 0.0
    for _ ∈ 1:100
        h = (lo + hi)/2
        S(h) > p ? (lo = h) : (hi = h)
    end
    return (lo + hi)/2
end

"""
    max_height_dist(S, N; href = 1.0, pmax = (0.5, 0.1, 0.01), n = 200_001)

The largest of `N` independent wave heights of exceedance probability `S`: its distribution
F(h) = (1 − S(h))^N, exact (not the Gumbel limit; the asymptotic most probable value of the
Rayleigh, Hs√(ln N/2), is 0.3 % low at N ≈ 15,000). Returns the most probable value `mode` and
the `mean` [m], on a grid of `n` heights up to where N·S < 10⁻¹², and `hp`, the heights the
largest exceeds with the probabilities `pmax`. `href` is a height scale for the grid (e.g. Hs).
"""
function max_height_dist(S, N::Integer; href::Real = 1.0, pmax = (0.5, 0.1, 0.01), n::Integer = 200_001)
    hhi = Float64(href)
    while N * S(hhi) ≥ 1e-12
        hhi *= 1.25
    end
    h = range(0.0, hhi, length = n)
    F = [exp(N * log1p(-min(S(x), 1.0))) for x ∈ h]
    dF = diff(F)
    mode = (h[argmax(dF)] + h[argmax(dF) + 1])/2
    mean_ = step(h) * (sum(1 .- F) - (2 - F[1] - F[end])/2)   # trapezoid of 1 − F
    hp = map(p -> survival_quantile(x -> 1 - exp(N * log1p(-min(S(x), 1.0))), p; hi = href), pmax)
    return (mode = mode, mean = mean_, hp = hp)
end

"""
    wave_height_stats(records; Hs = nothing, probs = (0.5, 0.9, 0.99, 0.999), pmax = (0.5, 0.1, 0.01))

The distribution of the zero down-crossing wave heights of a sea state from its surface
elevation: `records` a vector of `(η, t)` pairs, the runs of one sea state (pooled), or one
`(η, t)`. `Hs` the significant wave height of the Rayleigh model (default 4√m₀ of the records;
e.g. the Hm0 of the fitted JONSWAP); `probs` non-exceedance probabilities of one wave height;
`pmax` exceedance probabilities of the largest of the N waves.

Returns a named tuple:
- `N` waves, `Hmax`, `H13` (mean of the highest third), `Hrms`, `Hmean` [m], `m0` (variance of
  the elevation, all records) [m²], `Hm0` = 4√m₀ [m], `rho` (`acf_first_min`, the mean over the
  records, weighted by their length);
- `emp`: the empirical quantiles of H at `probs`;
- `models`: per model of `height_models` (with the fits), a named tuple of its `pars`, the
  quantiles `q` at `probs`, `exc` the share of the waves above each (to compare with 1 − probs),
  the `mode` and `mean` of the largest of N waves, `hp` the heights it exceeds with the
  probabilities `pmax`, and `p_obs` = P(largest > Hmax), the probability that the largest of N
  waves of the model exceeds the observed one.
"""
function wave_height_stats(records; Hs = nothing, probs = (0.5, 0.9, 0.99, 0.999), pmax = (0.5, 0.1, 0.01))
    recs = records isa Tuple ? [records] : records
    H = reduce(vcat, [wave_heights(η, t) for (η, t) ∈ recs])
    N = length(H)
    N ≥ 2 || throw(ArgumentError("fewer than two waves in the records"))
    n = [length(η) for (η, _) ∈ recs]
    m₀ = sum(sum(abs2, η .- mean(η)) for (η, _) ∈ recs) / sum(n)
    ρ = sum(acf_first_min(η)[1] * length(η) for (η, _) ∈ recs) / sum(n)
    Hm0 = 4sqrt(m₀)
    Hs = something(Hs, Hm0)
    Hsort = sort(H; rev = true)
    Hmax = Hsort[1]
    M = height_models(m₀, ρ; Hs, H)
    sq(S, p) = survival_quantile(S, p; hi = Hm0)
    models = map(M) do m
        q = map(p -> sq(m.S, 1 - p), probs)
        md = max_height_dist(m.S, N; href = Hm0, pmax)
        (pars = m.pars, q = q, exc = map(x -> mean(H .> x), q), mode = md.mode, mean = md.mean, hp = md.hp,
         p_obs = -expm1(N * log1p(-m.S(Hmax))))
    end
    return (N = N, Hmax = Hmax, H13 = mean(Hsort[1:max(1, N ÷ 3)]), Hrms = sqrt(mean(abs2, H)), Hmean = mean(H),
            m0 = m₀, Hm0 = Hm0, rho = ρ, emp = map(p -> quantile(H, p), probs), models = models)
end

function goda_peakedness(f, S)
    # Goda's peakedness factor Qp = 2/m₀² ∫ f S(f)² df
    #   f, S : variance spectrum on a uniform frequency grid
    df = (f[end] - f[1]) / (length(f) - 1)
    m₀ = sum(S) * df
    return 2 / m₀^2 * sum(f .* S.^2) * df
end

function spectral_bandwidth(f, S)
    # Longuet-Higgins spectral bandwidth ν = √(m₀m₂/m₁² − 1)
    #   f, S : variance spectrum on a uniform frequency grid
    df = (f[end] - f[1]) / (length(f) - 1)
    m₀ = sum(S) * df
    m₁ = sum(f .* S) * df
    m₂ = sum(f.^2 .* S) * df
    return sqrt(m₀ * m₂ / m₁^2 - 1)
end

function goda_groupiness(η, t, f, S; Hᶜ = 4*std(η))
    # Goda's run-length groupiness of a sea state and Goda's spectral peakedness Qp.
    #   η, t : surface elevation record of the sea state
    #   f, S : variance spectrum on a uniform frequency grid (e.g. from `spectrum`)
    #   Hᶜ   : threshold height (default: Hₛ = 4σ of the record)
    # A run (j₁) is a succession of consecutive waves with H > Hᶜ.
    # A total run (j₂) is the number of waves from the start of one run to the start of the next.

    # Zero down-crossing wave heights
    H = max_wave_height(η, t)[1]
    Nʷ = length(H)

    # Run lengths j₁ (from wave_runs) and start index of each run
    _, _, j₁ = wave_runs(H, Hᶜ)
    high = H .> Hᶜ
    iˢ = Int[]
    for i in 1:Nʷ
        if high[i]
            if i == 1
                push!(iˢ, i)
            elseif !high[i-1]
                push!(iˢ, i)
            end
        end
    end
    j₂ = diff(iˢ)

    # Run statistics (need at least two runs for a standard deviation)
    if length(j₁) ≥ 2
        j̅₁ = mean(j₁)
        GF = std(j₁) / j̅₁
    elseif length(j₁) == 1
        j̅₁ = Float64(j₁[1])
        GF = NaN
    else
        j̅₁ = 0.0
        GF = NaN
    end

    if isempty(j₂)
        j̅₂ = NaN
    else
        j̅₂ = mean(j₂)
    end

    # Benchmark for independent wave heights: geometric run-length distribution
    # P(j₁) = pʲ⁻¹ q,  p = Prob[H > Hᶜ],  q = 1 - p
    p = count(high) / Nʷ
    q = 1 - p
    j̅₁ᵢ = 1 / q            # mean run length
    j̅₂ᵢ = 1/p + 1/q        # mean total run length
    GFᵢ = sqrt(p)          # coefficient of variation of j₁

    # Goda's peakedness factor
    Qₚ = goda_peakedness(f, S)

    return (GF = GF, j̅₁ = j̅₁, j̅₂ = j̅₂, j₁ = j₁, j₂ = j₂,
            p = p, GFᵢ = GFᵢ, j̅₁ᵢ = j̅₁ᵢ, j̅₂ᵢ = j̅₂ᵢ,
            Qₚ = Qₚ, Hᶜ = Hᶜ, Nʷ = Nʷ)
end

function siweh(η, t, Tₚ; window = :bartlett)
    # Smoothed Instantaneous Wave Energy History (Funke & Mansard, 1980):
    #   E(t) = 1/Tₚ ∫ η²(t+τ) Q(τ) dτ
    #   window = :bartlett -> Q(τ) = 1 - |τ|/Tₚ for |τ| < Tₚ  (Funke & Mansard)
    #   window = :rect     -> Q(τ) = 1           for |τ| ≤ Tₚ/2 (plain moving mean)
    # Near the ends of the record the window is cut short and the weights are renormalised.
    dt = t[2] - t[1]
    N = length(η)

    if window == :bartlett
        n = round(Int, Tₚ / dt)
        w = [1 - abs(k) / (n + 1) for k in -n:n]
    elseif window == :rect
        n = round(Int, Tₚ / (2dt))
        w = ones(2n + 1)
    else
        throw(ArgumentError("window must be :bartlett or :rect (got $window)"))
    end

    η² = η.^2
    E = zeros(Float64, N)
    for i in 1:N
        kₗ = max(-n, 1 - i)       # window limits clipped to the record
        kᵤ = min(n, N - i)
        sₑ = 0.0
        sʷ = 0.0
        for k in kₗ:kᵤ
            sₑ += w[k + n + 1] * η²[i + k]
            sʷ += w[k + n + 1]
        end
        E[i] = sₑ / sʷ
    end

    return E
end

function siweh_groupiness(η, t, Tₚ; window = :bartlett)
    # SIWEH-based groupiness factor (Funke & Mansard, 1980):
    #   GF = sqrt( Σ (E - Ē)² / Σ Ē² ) = σ(E) / Ē
    # GF = 0 for a constant envelope; larger values mean stronger grouping.
    E = siweh(η, t, Tₚ; window = window)
    Ē = mean(E)
    GF = sqrt(sum((E .- Ē).^2) / (length(E) * Ē^2))

    return GF, E, Ē
end

function spectral_parameters(η::Vector{Float64}, t::Vector{Float64}, JP::Tuple; η¹::Vector{Float64} = η)
    # Same quantities as spec_pars_NW_norm, normalised with an equivalent JONSWAP spectrum
    #   η¹ : 1st order component of η, whose instantaneous frequency sets κₘₐₓ
    #        (default η itself, i.e. when η is already the 1st order elevation)
    Hₛᴿ, Tₚᴿ, γ, Tᶜᵘᵗ, Tₑ, d, g = JP

    # Spectral analysis
    spec = spectral_analysis(η, t; window=:none)

    m₀ = spec.Pav      # Total variance
    # Hₛ = 4 * std(η)  # Significant wave height
    Hₛ = 4 * sqrt(m₀)  # Significant wave height (spectral)
    Tₚ = 1 / spec.fp   # Peak wave period
    Cₛ = spec.centroid # spectral centroid
    fₚ = 1 / Tₚᴿ

    # Significant wave height (1/3 definition)
    H₁₃, _ = Hs13(η; threshold_factor=0.05)

    # Energy-weighted wavenumber
    Nₛ = length(spec.freq)
    κⱼ = zeros(Float64,Nₛ)
    for j ∈ 2:Nₛ
        λⱼ,_ = dispersion(1/spec.freq[j],d)
        κⱼ[j] = 2π/λⱼ
    end
    κ̅ = sum((spec.asp).^2 .* κⱼ) / sum((spec.asp).^2)
    Pₛₚ = 1/2*ρ*g*sum(spec.vsd*spec.df)

    # Maximum local envelope steepness
    ## Hilbert transform and envelope of surface elevation
    ## Envelope maximum from η; wavenumber from the 1st order instantaneous frequency there
    ## (bound harmonics distort the local phase of η at steep crests and inflate its ωᴴ)
    u, _, _, _ = inst_freq_extra(η,t)
    uₘₐₓ, iᵤₘ = findmax(u)
    _, _, ωᴴ¹, _ = inst_freq_extra(η¹,t)
    ωᴴₘₐₓ = ωᴴ¹[iᵤₘ]
    λₘₐₓ,_ = dispersion(2π/ωᴴₘₐₓ,d)
    κₘₐₓ = 2π/λₘₐₓ   # wavenumber
    Sₘₐₓ = κₘₐₓ*uₘₐₓ

    # Equivalent JONSWAP spectrum
    Nₛⱼ = Int(floor(1/spec.df * (1/Tᶜᵘᵗ - 1/Tₑ))+1)
    fⱼ,Sⱼ = spectrum(Hₛᴿ,Tₚᴿ,γ,Tᶜᵘᵗ,Tₑ,Nₛⱼ)
    aⱼ = sqrt.(2*Sⱼ.*spec.df)

    # JONSWAP reference quantities
    Eᴶ = Hₛᴿ^2 / 16                        # energy (H₁₃ definition ↔ Hₛᴿ)
    Cₛᴶ = sum(aⱼ .* fⱼ) / sum(aⱼ)          # spectral centroid (same definition as spectral_analysis)
    Pᴶₛₚ = 1/2*ρ*g*sum(Sⱼ*spec.df)

    ## Energy-weighted wavenumber
    κᴶ = zeros(Float64,Nₛⱼ)
    for j ∈ 1:Nₛⱼ
        λⱼ,_ = dispersion(1/fⱼ[j],d)
        κᴶ[j] = 2π/λⱼ
    end
    κ̅ᴶ = sum(aⱼ.^2 .* κᴶ) / sum(aⱼ.^2)

    ## Characteristic sea-state steepness κₚ·Hₛᴿ/2 (reference for Sₘₐₓ)
    λₚ,_ = dispersion(Tₚᴿ,d)
    κₚ = 2π/λₚ
    Sᴶ = κₚ*Hₛᴿ/2

    # Normalized quantities
    H̅₁₃ = H₁₃ / Hₛᴿ
    T̅ₚ = Tₚ / Tₚᴿ
    ϵₛₛ = H₁₃ / Tₚ^2 * 2π / g
    ϵₛₛⱼ = Hₛᴿ / Tₚᴿ^2 * 2π / g
    ϵ̅ₛₛ = ϵₛₛ/ϵₛₛⱼ

    # Normalized energy and steepness
    E = H₁₃^2 / 16
    E̅ = E / Eᴶ
    S̅ = Sₘₐₓ / Sᴶ
    C̅ₛ = Cₛ/Cₛᴶ
    P̅ = Pₛₚ / Pᴶₛₚ

    # Initialize the plot
    plt_HGS = plot(title="Spectral comparison - Hs=$Hₛᴿ, Tp=$Tₚᴿ", xlab=L"q=f/f_p", ylab=L"A(f)~[m]", xlim=(0,Tₚᴿ/Tᶜᵘᵗ),
                    palette=[cb[11]; cb[8]; cb[4]], legend=:topright)
    # Plot the reference spectrum
    plot!(plt_HGS, fⱼ./fₚ, aⱼ, lab="JONSWAP", lw=3)
    plot!(plt_HGS, spec.freq./fₚ, spec.asp, lab="DHG", lw=3)

    norm_out = (H̅₁₃, T̅ₚ, ϵ̅ₛₛ, E̅, S̅, C̅ₛ, P̅)
    abs_out = (H₁₃, Tₚ, ϵₛₛ, E, Sₘₐₓ, Cₛ, Pₛₚ, κ̅)
    JS_out = (Hₛᴿ, Tₚᴿ, ϵₛₛⱼ, Eᴶ, Sᴶ, Cₛᴶ, Pᴶₛₚ, κ̅ᴶ)

    # Return the computed statistics
    return norm_out, abs_out, JS_out, plt_HGS
end

function spec_pars_NW_norm(η::Vector{Float64}, t::Vector{Float64}, JP::Tuple; η¹::Vector{Float64} = η)
    #   η¹ : 1st order component of η, whose instantaneous frequency sets κₘₐₓ
    #        (default η itself, i.e. when η is already the 1st order elevation)
    Hₛᴿ, Tₚᴿ, γ, Tᶜᵘᵗ, Tₑ, d, g = JP

    # Spectral analysis
    spec = spectral_analysis(η, t; window=:none)
    
    m₀ = spec.Pav      # Total variance
    # Hₛ = 4 * std(η)  # Significant wave height
    Hₛ = 4 * sqrt(m₀)  # Significant wave height (spectral)
    Tₚ = 1 / spec.fp   # Peak wave period
    Cₛ = spec.centroid # spectral centroid
    fₚ = 1 / Tₚᴿ

    # Significant wave height (1/3 definition)
    H₁₃, _ = Hs13(η; threshold_factor=0.05)

    # Energy-weighted wavenumber
    Nₛ = length(spec.freq)
    κⱼ = zeros(Float64,Nₛ)
    cg = zeros(Float64,Nₛ)  # Group velocity
    for j ∈ 2:Nₛ
        ωⱼ = 2π*spec.freq[j]
        λⱼ,_ = dispersion(1/spec.freq[j],d)
        κⱼ[j] = 2π/λⱼ
        cg[j] = ωⱼ/(2*κⱼ[j]) * (1 + (2*κⱼ[j]*d)/sinh(2*κⱼ[j]*d))
    end
    κ̅ = sum((spec.asp).^2 .* κⱼ) / sum((spec.asp).^2)
    Pₛₚ = 1/2*ρ*g*sum(spec.vsd*spec.df)

    # Maximum local envelope steepness
    ## Hilbert transform and envelope of surface elevation
    ## Envelope maximum from η; wavenumber from the 1st order instantaneous frequency there
    ## (bound harmonics distort the local phase of η at steep crests and inflate its ωᴴ)
    u, _, _, _ = inst_freq_extra(η,t)
    uₘₐₓ, iᵤₘ = findmax(u)
    _, _, ωᴴ¹, _ = inst_freq_extra(η¹,t)
    ωᴴₘₐₓ = ωᴴ¹[iᵤₘ]
    λₘₐₓ,_ = dispersion(2π/ωᴴₘₐₓ,d)
    κₘₐₓ = 2π/λₘₐₓ   # wavenumber
    Sₘₐₓ = κₘₐₓ*uₘₐₓ

    # Equivalent JONSWAP spectrum
    Nₛⱼ = Int(floor(1/spec.df * (1/Tᶜᵘᵗ - 1/Tₑ))+1)
    fⱼ,Sⱼ = spectrum(Hₛᴿ,Tₚᴿ,γ,Tᶜᵘᵗ,Tₑ,Nₛⱼ)  
    aⱼ = sqrt.(2*Sⱼ.*spec.df)
    m₀ⱼ = sum(Sⱼ*spec.df)
    m₂ⱼ = 0.043*(2π/Tₚᴿ)^2 * m₀ⱼ
    Tz = 2π*sqrt(m₀ⱼ/m₂ⱼ)   # Up-crossing period

    # Rayleigh Maximum Expected Wave Height 
    Nwaves = 20*2^13 / Tz   # 20 sea-states of 2^13=8192 s
    Hᵣₑₘ = Hₛᴿ * sqrt(log(Nwaves)/2) # Rayleigh distribution extreme

    # NewWave
    ηᴺᵂ, tᴺᵂ, _, NW_spec = NewWave(Hᵣₑₘ, collect(fⱼ), Sⱼ,2^3, d)

    # NewWave significant wave height (1/3 definition)
    Hᴺᵂ₁₃, _ = Hs13(ηᴺᵂ; threshold_factor=0.05)
    Eᴺᵂ = Hᴺᵂ₁₃^2 /16
    Cₛᴺᵂ = NW_spec.centroid

    # Energy-weighted wavenumber
    Nᴺᵂ = length(NW_spec.freq)
    κⱼ = zeros(Float64,Nᴺᵂ)
    cg = zeros(Float64,Nᴺᵂ)  # Group velocity
    for j ∈ 2:Nᴺᵂ
        ωⱼ = 2π*NW_spec.freq[j]
        λⱼ,_ = dispersion(1/NW_spec.freq[j],d)
        κⱼ[j] = 2π/λⱼ
        cg[j] = ωⱼ/(2*κⱼ[j]) * (1 + (2*κⱼ[j]*d)/sinh(2*κⱼ[j]*d))
    end
    κ̅ᴺᵂ = sum((NW_spec.asp).^2 .* κⱼ) / sum((NW_spec.asp).^2)
    Pᴺᵂₛₚ = 1/2*ρ*g*sum(NW_spec.vsd*NW_spec.df)

    # Maximum local envelope steepness
    ## Hilbert transform and envelope of surface elevation
    u, _, ωᴴ, _ = inst_freq_extra(ηᴺᵂ,tᴺᵂ.+tᴺᵂ[end])
    uᴺᵂ, iᵤₘ = findmax(u)
    ωᴴᴺᵂ = ωᴴ[iᵤₘ]
    λᴺᵂ,_ = dispersion(2π./ωᴴᴺᵂ,d)
    κᴺᵂ = 2π/λᴺᵂ   # wavenumber
    Sᴺᵂ = κᴺᵂ*uᴺᵂ

    # Normalized quantities
    H̅₁₃ = H₁₃ / Hₛᴿ
    T̅ₚ = Tₚ / Tₚᴿ
    ϵₛₛ = H₁₃ / Tₚ^2 * 2π / g
    ϵₛₛⱼ = Hₛᴿ / Tₚᴿ^2 * 2π / g
    ϵ̅ₛₛ = ϵₛₛ/ϵₛₛⱼ

    # Normalized energy and steepness
    E = H₁₃^2 / 16
    E̅ = E / Eᴺᵂ
    S̅ = Sₘₐₓ / Sᴺᵂ
    C̅ₛ = Cₛ/Cₛᴺᵂ
    P̅ = Pₛₚ / Pᴺᵂₛₚ

    # Initialize the plot
    plt_HGS = plot(title="Spectral comparison - Hs=$Hₛᴿ, Tp=$Tₚᴿ", xlab=L"q=f/f_p", ylab=L"A(f)~[m]", xlim=(0,Tₚᴿ/Tᶜᵘᵗ),
                    palette=[cb[11]; cb[8]; cb[4]], legend=:topright)
    # Plot the reference spectrum
    plot!(plt_HGS, fⱼ./fₚ, aⱼ, lab="JONSWAP", lw=3)
    plot!(plt_HGS, spec.freq./fₚ, spec.asp, lab="DHG", lw=3)

    norm_out = (H̅₁₃, T̅ₚ, ϵ̅ₛₛ, E̅, S̅, C̅ₛ, P̅)
    abs_out = (H₁₃, Tₚ, ϵₛₛ, E, Sₘₐₓ, Cₛ, Pₛₚ, κ̅)
    NW_out = (Hₛᴿ, Tₚᴿ, ϵₛₛⱼ, Eᴺᵂ, Sᴺᵂ, Cₛᴺᵂ, Pᴺᵂₛₚ, κ̅ᴺᵂ)

    # Return the computed statistics
    return norm_out, abs_out, NW_out, plt_HGS
end

"""
    wavenumber(ω, h, g=9.81)

Solves the linear dispersion relation ω² = g * k * tanh(k * h).
"""
function wavenumber(ω::Real, h::Real, g::Real=9.81)
    ω <= 0.0 && return 0.0
    k = ω^2 / g
    for _ in 1:10
        f = g * k * tanh(k * h) - ω^2
        df = g * tanh(k * h) + g * k * h * (1.0 - tanh(k * h)^2)
        k_next = k - f / df
        abs(k_next - k) < 1e-8 && return k_next
        k = k_next
    end
    return k
end

"""
    sharma_dean_transfer(ω1, ω2, k1, k2, h, g)

Exact Sharma & Dean (1981) transfer functions for sum (+) and difference (-) frequencies.
"""
function sharma_dean_transfer(ω1::Real, ω2::Real, k1::Real, k2::Real, h::Real, g::Real)
    (ω1 <= 0.0 || ω2 <= 0.0 || k1 <= 0.0 || k2 <= 0.0) && return 0.0, 0.0

    coth1 = 1.0 / tanh(k1 * h)
    coth2 = 1.0 / tanh(k2 * h)

    # --- Sum Frequency (+) ---
    ω_plus = ω1 + ω2
    k_plus = k1 + k2
    D_plus = g * k_plus * tanh(k_plus * h) - ω_plus^2

    if abs(D_plus) < 1e-8
        L_plus = 0.0
    else
        term1_plus = (ω1^2 + ω2^2) / (4g) - (ω1 * ω2) / (4g) * (coth1 * coth2 - 1.0)
        term2_plus = (ω_plus / (4g * D_plus)) * (
            2.0 * ω_plus * (ω1^2 * coth1 + ω2^2 * coth2) + 
            ω1 * ω2 * (ω1 * coth1 + ω2 * coth2) * (1.0 - coth1 * coth2)
        )
        L_plus = term1_plus + term2_plus
    end

    # --- Difference Frequency (-) ---
    if abs(ω1 - ω2) < 1e-8 || abs(k1 - k2) < 1e-8
        kh = k1 * h
        sh2kh = sinh(2.0 * kh)
        if sh2kh > 1e-8
            L_minus = - (k1 / (2.0 * sh2kh)) * (1.0 + (2.0 * kh) / sh2kh)
        else
            L_minus = -1.0 / (2.0 * h)
        end
    else
        ω_minus = ω1 - ω2
        k_minus = abs(k1 - k2)
        D_minus = g * k_minus * tanh(k_minus * h) - ω_minus^2

        if abs(D_minus) < 1e-8
            L_minus = 0.0
        else
            term1_minus = (ω1^2 + ω2^2) / (4g) + (ω1 * ω2) / (4g) * (coth1 * coth2 + 1.0)
            term2_minus = (ω_minus / (4g * D_minus)) * (
                2.0 * ω_minus * (ω1^2 * coth1 - ω2^2 * coth2) - 
                ω1 * ω2 * (ω1 * coth1 - ω2 * coth2) * (1.0 + coth1 * coth2)
            )
            L_minus = term1_minus + term2_minus
        end
    end

    return L_plus, L_minus
end

"""
    compute_2nd_order_surface(η_1st, t, h, g=9.81; window=:none)

Computes 2nd-order wave surface elevation and physical amplitude spectra.
"""
function compute_2nd_order_surface(
    η_1st::Vector{Float64}, 
    t::Vector{Float64}, 
    h::Real, 
    g::Real=9.81; 
    window::Symbol = :none
)
    L = length(η_1st)
    dt = (t[end] - t[1]) / (L - 1)
    fs = 1.0 / dt

    # 1. Apply Windowing
    w = ones(Float64, L)
    if window == :hann
        w = 0.5 .* (1.0 .- cos.(2π .* (0:L-1) ./ (L - 1)))
    elseif window == :hamming
        w = 0.54 .- 0.46 .* cos.(2π .* (0:L-1) ./ (L - 1))
    elseif window != :none
        error("Unknown window type. Use :none, :hann, or :hamming")
    end

    W1 = sum(w)
    x_windowed = η_1st .* w

    # 2. Compute Two-Sided Complex DFT Coefficients (C_n = H_n / W1)
    Nfft = L
    H = FFTW.fft(x_windowed)
    L1 = (Nfft ÷ 2) + 1
    f1 = range(0, fs / 2, length = L1) |> collect
    ω = 2π .* f1
    k = [wavenumber(w_i, h, g) for w_i in ω]

    C = H[1:L1] ./ W1

    # 3. Frequency Accumulation
    # Difference-frequency array matching original grid (length L1)
    C_diff = zeros(ComplexF64, L1)
    
    # Extended sum-frequency array MUST have length (N2 ÷ 2) + 1 = Nfft + 1
    N2 = 2 * Nfft
    L2_half = Nfft + 1
    C_sum = zeros(ComplexF64, L2_half)

    # Difference Frequency Loop (n >= m)
    for m in 1:L1
        for n in m:L1
            (k[n] == 0.0 || k[m] == 0.0) && continue

            k_bin = (n - m) + 1
            if k_bin <= L1
                _, L_minus = sharma_dean_transfer(ω[n], ω[m], k[n], k[m], h, g)
                if n == m
                    # DC bin (k_bin == 1): irfft does not double DC
                    C_diff[k_bin] += abs2(C[n]) * L_minus
                else
                    # Interior bins: irfft doubles interior bins, supplying pair symmetry
                    C_diff[k_bin] += C[n] * conj(C[m]) * L_minus
                end
            end
        end
    end

    # Sum Frequency Loop (n >= m)
    for m in 1:L1
        for n in m:L1
            (k[n] == 0.0 || k[m] == 0.0) && continue

            k_bin = n + m - 1
            if k_bin <= L2_half
                L_plus, _ = sharma_dean_transfer(ω[n], ω[m], k[n], k[m], h, g)
                if n == m
                    # Diagonal terms: pre-scale by 0.5 unless DC
                    scale = (k_bin == 1) ? 1.0 : 0.5
                    C_sum[k_bin] += scale * (C[n]^2) * L_plus
                else
                    # Off-diagonal: irfft doubles interior bins, supplying pair symmetry
                    C_sum[k_bin] += C[n] * C[m] * L_plus
                end
            end
        end
    end

    # 4. Inverse FFT Reconstruction
    η_diff = FFTW.irfft(C_diff .* Nfft, Nfft)[1:L]

    η_sum_ext = FFTW.irfft(C_sum .* N2, N2)
    η_sum = η_sum_ext[1:2:2Nfft][1:L] # Decimate back to original sampling rate

    η_2nd   = η_diff .+ η_sum
    η_total = η_1st .+ η_2nd

    # 5. Extract Physical Single-Sided Output Amplitude Spectra [meters]
    function to_onesided(C_spec::Vector{ComplexF64}, N_pts::Int)
        A = copy(C_spec)
        last_pos = iseven(N_pts) ? length(A) - 1 : length(A)
        if last_pos >= 2
            A[2:last_pos] .*= 2.0
        end
        return A
    end

    A_1st  = to_onesided(C, Nfft)
    A_diff = to_onesided(C_diff, Nfft)
    A_sum  = to_onesided(C_sum[1:L1], Nfft)

    return (
        η_total  = η_total,
        η_1st    = η_1st,
        η_2nd    = η_2nd,
        η_diff   = η_diff,
        η_sum    = η_sum,
        amp_1st  = abs.(A_1st),
        amp_2nd  = abs.(A_diff .+ A_sum),
        amp_diff = abs.(A_diff),
        amp_sum  = abs.(A_sum),
        f        = f1
    )
end