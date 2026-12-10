# FUNCTIONS
function tcr_cond_samp(t̅ᶜᵣ_dom, Δtᶜᵣ_Fit, NoGEEs)
    # Random selection of intervals
    wΔ = rand(Δtᶜᵣ_Fit, NoGEEs-1)
    # Number of GEEs to be placed symmetrically 
    # (i.e. NoGEEs_Sym to the left and NoGEEs_Sym to the right)
    NoGEEs_Sym = Int((NoGEEs-1)/2) 

    # Vectorized cumulative sums
    left_offsets  = cumsum(@views wΔ[1:NoGEEs_Sym])
    right_offsets = cumsum(@views wΔ[NoGEEs_Sym+1:2*NoGEEs_Sym])

    # Symmetrically calculate all left and right positions
    left_side  = t̅ᶜᵣ_dom .- left_offsets
    right_side = t̅ᶜᵣ_dom .+ right_offsets

    # Combine positions and sort the final timeline
    t̅ᶜᵣ = sort([left_side; t̅ᶜᵣ_dom; right_side])
    Δtᶜᵣ = diff(t̅ᶜᵣ)
    
    return t̅ᶜᵣ, Δtᶜᵣ
end

function A_cond_samp(t̅ᶜᵣ, tᶜᵣA_GK, tᶜᵣA_FK, tᶜᵣA_GΛ, tᶜᵣA_FΛ, NoGEEs, mpv)
    # Sampling using interpolated Weibull parameters
    A̅, κ, λ = [Vector{Float64}(undef, NoGEEs) for _ in 1:3]

    sₜₖ, K, Tₖ, sₖ = tᶜᵣA_GK
    K₀ᶠ = tᶜᵣA_FK[1][1]
    tᶜᵣA_Π₁¹ = tᶜᵣA_FK[1][2:end]
    tᶜᵣA_Π₁² = tᶜᵣA_FK[2]
    tᶜᵣA_Π₁³ = tᶜᵣA_FK[3]

    sₜₗ, Λ, Tₗ, sₗ = tᶜᵣA_GΛ
    Λ₀ᶠ = tᶜᵣA_FΛ[1][1]
    tᶜᵣA_Π₂¹ = tᶜᵣA_FΛ[1][2:end]
    tᶜᵣA_Π₂² = tᶜᵣA_FΛ[2]
    tᶜᵣA_Π₂³ = tᶜᵣA_FΛ[3]

    for i ∈ 1:NoGEEs
        gₖ = K*exp(-((t̅ᶜᵣ[i]-sₜₖ)/Tₖ)^2) + sₖ
        κ[i] = gₖ + K₀ᶠ + sum(tᶜᵣA_Π₁¹ .* cos.(tᶜᵣA_Π₁².* t̅ᶜᵣ[i] .+ tᶜᵣA_Π₁³))

        gₗ = Λ*exp(-((t̅ᶜᵣ[i]-sₜₗ)/Tₗ)^2) + sₗ
        λ[i] = gₗ + Λ₀ᶠ + sum(tᶜᵣA_Π₂¹ .* cos.(tᶜᵣA_Π₂².* t̅ᶜᵣ[i] .+ tᶜᵣA_Π₂³))

        fitted_dist = Weibull(κ[i],λ[i])

        if mpv
            A̅[i] = mode(fitted_dist) # Most probable value of Weibull(κ,λ)
        else
            A̅[i] = rand(fitted_dist) # Random A̅ value from Weibull(κ,λ)
        end
    end

    return A̅, κ, λ
end

function Tr_cond_samp(A̅, ATᵣ_Π₁ᵖ_coefs, ATᵣ_Π₂ᵖ_coefs, NoGEEs, mpv)
    # Sampling using interpolated InverseGaussian parameters
    T̅ᵣ, μᴸᴺ, σᴸᴺ = [Vector{Float64}(undef, NoGEEs) for _ in 1:3]
    c₁ = ATᵣ_Π₁ᵖ_coefs
    c₂ = ATᵣ_Π₂ᵖ_coefs

    for i ∈ 1:NoGEEs
        # Evaluate the polynomial using Horner's Method 
        # Equivalent to: c₁[1] + c₁[2]*a + c₁[3]*a^2 + c₁[4]*a^3
        a = A̅[i]
        μᴸᴺ[i] = c₁[1] + a * (c₁[2] + a * (c₁[3] + a * c₁[4]))
        σᴸᴺ[i] = c₂[1] + a * (c₂[2] + a * (c₂[3] + a * c₂[4]))

        fitted_dist = InverseGaussian(μᴸᴺ[i],σᴸᴺ[i])

        if mpv
            T̅ᵣⁱ = mode(fitted_dist)
        else
            T̅ᵣⁱ = rand(fitted_dist)
            # Reject values < cut-off period
            while T̅ᵣⁱ < Tᶜᵘᵗ/T₀ₚ || T̅ᵣⁱ > Tₑ/2/T₀ₚ
                T̅ᵣⁱ = rand(fitted_dist)
            end
        end
        T̅ᵣ[i] = T̅ᵣⁱ
    end

    return T̅ᵣ, μᴸᴺ, σᴸᴺ
end

function Omn_cond_samp(T̅ᵣ, TᵣΩₙ_Π₁ᴾ_coefs, TᵣΩₙ_Π₂ᴾ_coefs, NoGEEs, mpv)
    # Sampling using interpolated Gamma parameters
    Ωₙ, Π₁, Π₂ = [Vector{Float64}(undef, NoGEEs) for _ in 1:3]
    c₁ = TᵣΩₙ_Π₁ᴾ_coefs
    c₂ = TᵣΩₙ_Π₂ᴾ_coefs

    for i ∈ 1:NoGEEs
        # Horner's Method
        a = T̅ᵣ[i]
        Π₁[i] = c₁[1] + a * (c₁[2] + a * (c₁[3] + a * c₁[4]))
        Π₂[i] = c₂[1] + a * (c₂[2] + a * (c₂[3] + a * c₂[4]))

        fitted_dist = Gamma(Π₁[i], Π₂[i])
        if mpv
            Ωₙ[i] = mode(fitted_dist)
        else
            Ωₙ[i] = rand(fitted_dist)
        end
    end

    return Ωₙ, Π₁, Π₂
end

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

Returns a `Wave` struct (defined at the end of this file) with fields `f` [Hz], `T` [s],
`ω` [rad/s], `λ` [m], `κ` [rad/m] and the phase speed `υᶜ` [m/s].
Uses the global `g`. Same code as `wave_qnts` in `src/func/wave_theory.jl`.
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
    jonswap(Hₛ, Tₚ, γ, Tᵢ, Tₑ, N)

JONSWAP variance density spectrum of significant wave height `Hₛ` [m], peak period `Tₚ` [s]
and peak enhancement factor `γ`, on `N` equally spaced frequencies from 1/`Tₑ` to 1/`Tᵢ` [Hz].

Uses the DNV-RP-C205 form with the normalisation for arbitrary γ (Yamaguchi fit):
S(f) = C(γ) Hₛ² fₚ⁴ f⁻⁵ exp(−1.25 (fₚ/f)⁴) γʳ, with σ = 0.07 below and 0.09 above fₚ.
The spectrum is then rescaled so that its sum over the grid times Δf equals Hₛ²/16 exactly,
which compensates for the truncation at 1/`Tₑ` and 1/`Tᵢ`.

A non-positive `Tᵢ` is replaced by 0.4 s, with a warning. Gravity is fixed at 9.81 m/s².

Returns `f, S`: the frequencies (a range) [Hz] and the spectrum [m²/Hz].
"""
function jonswap(Hₛ,Tₚ,γ,Tᵢ,Tₑ,N)
    g::Float64 = 9.81
    S = zeros(Float64,N)

    if Tᵢ<=0
        print("\n -------------------- \n
        WARNING: The lowest wave period must be larger than 0.\n
        The value of Tᵢ was changed to Tᵢ=0.4 s\n")
        Tᵢ = Float64(Tᵢ)
        Tᵢ = 0.4
    end

    fₑ = 1/Tₑ;    ωᵢ = 2π/Tₑ
    fᵢ = 1/Tᵢ;    ωₑ = 2π/Tᵢ
    f = range(fₑ,fᵢ,N)
    ω = 2π*f

    ωₚ = 2π/Tₚ # Peak circular frequency
    fₚ = 1/Tₚ # Peak frequency
    υₚ = g/ωₚ # wave celerity at deep water

    # Phillips parameter α for arbitrary γ (DNV-RP-C205 / Goda / Yamaguchi fit)
    α = 0.0624 / (0.230 + 0.0336 * γ - 0.185 / (1.9 + γ)) * (fₚ^4) * (Hₛ / 4)^2 / (g^2 / (2π)^4)
    # α = ((Hₛ*ωₚ^2)/(2.227g))^2 # Only for γ=3.3

    # DNV-RP-C205 direct spectrum coefficient (Yamaguchi fit)
    # This completely replaces α and safely normalizes for any γ
    C_J = 0.0624 / (0.230 + 0.0336 * γ - 0.185 / (1.9 + γ))

    x̃ = (ωₚ/22)^-3
    U₁₉ = υₚ/1.14
    U₁₀ = U₁₉/1.026
    x = x̃*U₁₀^2/g

    m₀ = Hₛ^2/16 # m₀ = 0.31*α*g^2 / ωₚ^4
    m₋₁ = 5.655*ωₚ^-1 * m₀
    m₁ = 0.191*ωₚ * m₀
    m₂ = 0.043*ωₚ^2 * m₀
    m₃ = 0.013*ωₚ^3 * m₀

    T1 = 2π*m₀/m₁
    Tz = 2π*sqrt(m₀/m₂)

    # Compute continuous JONSWAP spectrum
    for i in 1:N
        σ = (f[i] <= fₚ) ? 0.07 : 0.09
        r = exp(-0.5 * ((f[i] - fₚ) / (σ * fₚ))^2)
        
        # Standard DNV formulation parameterized directly by Hs and Tp
        S[i] = C_J * Hₛ^2 * fₚ^4 * f[i]^(-5) * exp(-1.25 * (fₚ / f[i])^4) * (γ^r)
    end

    # 4. Discrete Grid Energy Correction (Guarantees exact Hs on grid [fₑ, fᵢ])
    df = (fᵢ - fₑ) / (N - 1)
    m₀_discrete = sum(S) * df
    SF = m₀ / m₀_discrete   # Scale factor to compensate for truncation
    S .*= SF    # Rescale S by exact missing ratio
   
    return f,S
end

function DNV_gamma(Hₛ,Tₚ)
    # Calculate Gamma per DNV-RP-C205
    phi = Tₚ / sqrt(Hₛ)

    if phi <= 3.6
        γ = 5.0
    elseif phi >= 5.0
        γ = 1.0
    else
        γ = exp(5.75 - 1.15 * phi)
    end

    return γ
end

"""
    fcsd_wg(fⱼ, Sⱼ, t, Aₒ, tᶜ, ξ)

Linear focused wave group of crest amplitude `Aₒ` [m], focused at time `tᶜ` [s], built from
the spectrum `Sⱼ` on the uniform frequency grid `fⱼ` [Hz], with NewWave-type amplitudes
η̂ₙ = Aₒ Sₙ Δf / m₀ and the common phase `ξ` [rad]:
η(t) = Σ η̂ₙ cos(−ωₙ (t − tᶜ) + ξ).

Returns `ηᶠʷᵍ, η̂`: η(t) on `t` and the component amplitudes. Same code as `fcsd_wg` in
`src/func/gausgress.jl`.
"""
function fcsd_wg(fⱼ, Sⱼ, t, Aₒ, tᶜ, ξ)
    Nₛ = length(fⱼ)
    M = length(t)

    ωⱼ = 2π * fⱼ
    dfⱼ = abs(fⱼ[end]-fⱼ[1])/(Nₛ-1)
    η̂ = zeros(Float64,Nₛ)

    # Spectrum energy through integration == Variance m₀
    m₀ = sum(Sⱼ*dfⱼ)

    ηᶠʷᵍ = zeros(Float64,M)
    for n ∈ 1:Nₛ
        η̂[n] = Aₒ/m₀ * Sⱼ[n]*dfⱼ  
        for m ∈ 1:M
        ηᶠʷᵍ[m] = ηᶠʷᵍ[m] + η̂[n] * cos(-ωⱼ[n]*(t[m].- tᶜ) + ξ)
        end
    end

    return ηᶠʷᵍ, η̂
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
[`spectral_analysis`](@ref)`(η_t, τ; window = :hann)`. Uses the global `g`. Same code as
`NewWave` in `src/func/wave_theory.jl`.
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

function max_wave_height(η,t)
    # Calculate the max wave height from a surface elevation time history
    iᵘ = findall(diff(sign.(η)) .== 2)   # Up-crossings (negative to positive)
    iᵈ = findall(diff(sign.(η)) .== -2) # Down-crossings (positive to negative)

    N = length(iᵘ)
    M = length(iᵈ)
    H = zeros(Float64,M)
    tᴴ = zeros(Float64,M)
    η⁻ₘₐₓ, η⁺ₘₐₓ ::Float64 = 0.0, 0.0
    i⁻ₘₐₓ, i⁺ₘₐₓ ::Int64 = 0, 0

    # Obtain all wave heights: max-min between two consecutive down-crossings
    ## Check whether the wave event has only a single down-crossing
    if M > 1
        for m ∈ 1:M-1
            ηᴴ, iᴴ = findmax(η[iᵈ[m]:iᵈ[m+1]])  # Max elevation
            H[m] = ηᴴ - minimum(η[iᵈ[m]:iᵈ[m+1]])
            tᴴ[m] = t[iᴴ+iᵈ[m]-1]
        end
        # Find the max wave height from all the wave heights
        Hₘₐₓ, mₘₐₓ = findmax(H)
        η⁻ₘₐₓ, i⁻ₘₐₓ = findmin(η[iᵈ[mₘₐₓ]:iᵈ[mₘₐₓ+1]])
        η⁺ₘₐₓ, i⁺ₘₐₓ = findmax(η[iᵈ[mₘₐₓ]:iᵈ[mₘₐₓ+1]])
    else
        H = maximum(η) - minimum(η)
        Hₘₐₓ, mₘₐₓ = H, 1
        η⁻ₘₐₓ, i⁻ₘₐₓ = findmin(η)
        η⁺ₘₐₓ, i⁺ₘₐₓ = findmax(η)
    end

    i⁻ₘₐₓ = i⁻ₘₐₓ + iᵈ[mₘₐₓ] - 1
    i⁺ₘₐₓ = i⁺ₘₐₓ + iᵈ[mₘₐₓ] - 1

    t⁻ₘₐₓ = t[i⁻ₘₐₓ]
    t⁺ₘₐₓ = t[i⁺ₘₐₓ]

    return H, tᴴ, Hₘₐₓ, t⁻ₘₐₓ, t⁺ₘₐₓ, η⁻ₘₐₓ, η⁺ₘₐₓ, i⁻ₘₐₓ, i⁺ₘₐₓ, iᵈ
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
    variance_spectrum = 0.5 / df .* (P1_amp .^ 2)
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

function one_side_asp(x,t)
    # FFT of time signal - Amplitude spectrum
    # x: vector of signal values
    # t: time vector
    L = length(x) # Length of the time signal
    T = (t[end]-t[1])/(L-1) # Sampling period of the signal
    fs = 1/T # Sampling frequency

    Nfft = nextpow(2,L)
    y = zeros(Float64,Nfft)
    y[1:L] = x[:]

    H = fft(real(y)) # FFT of the signal
    freq2 = fftfreq(Nfft,fs)  # frequency range
    P2 = abs.(H)/Nfft        # two sided spectrum
    ϕ₂ = angle.(H)

    # single sided spectrum 
    L1 = Int((Nfft)/2) + 1
    f1 = range(0,fs/2,L1)
    f1 = collect(f1)
    df = fs/Nfft

    P1 = P2[1:L1]       # single sided spectrum 
    P1[2:end-1] = 2*P1[2:end-1] # f > 0 

    ϕ₁ = ϕ₂[1:L1]       

    return f1, P1, ϕ₁, df, T, Nfft, H
end

"""
    spec_pars_NW_norm(spec, η, t, JP)

Wave and spectral parameters of the surface elevation `η(t)` (e.g. a DHG), normalised by
those of a reference NewWave of the target sea state.

`spec` is the output of [`spectral_analysis`](@ref) for `η`, and
`JP = (Hₛᴿ, Tₚᴿ, γ, Tᶜᵘᵗ, Tₑ, d, g)` the reference JONSWAP parameters, cut-off and
longest periods, depth and gravity.

Quantities of `η`:
- H₁₃ ([`Hs13`](@ref), ripples below 5 % ignored), the peak period Tₚ and the spectral
  centroid Cₛ;
- the energy-weighted wavenumber κ̅ (weights: squared amplitude spectrum);
- the maximum local envelope steepness Sₘₐₓ = κ u at the envelope maximum, with κ from the
  instantaneous frequency there ([`inst_freq_extra`](@ref));
- the steepness ϵₛₛ = 2π H₁₃ / (g Tₚ²) and the energy E = H₁₃²/16.

Reference: a [`NewWave`](@ref) of the JONSWAP spectrum ([`jonswap`](@ref)) on the frequency
step of `spec`, with height equal to the Rayleigh expected maximum
Hₛᴿ √(ln N / 2), N being the number of waves in 20 records of 2¹³ s (sampled at 8 Hz). Its
H₁₃, energy, envelope steepness and centroid are computed the same way.

Returns `norm_out, abs_out, NW_out, NW_spec, plt_HGS`:
- `norm_out = (H̅₁₃, T̅ₚ, ϵ̅ₛₛ, E̅, S̅, C̅ₛ)`: H₁₃/Hₛᴿ, Tₚ/Tₚᴿ, ϵₛₛ relative to the JONSWAP
  steepness, and E, Sₘₐₓ and Cₛ relative to the NewWave;
- `abs_out = (H₁₃, Tₚ, ϵₛₛ, E, Sₘₐₓ, Cₛ, κ̅)`;
- `NW_out = (Hₛᴿ, Tₚᴿ, ϵₛₛⱼ, Eᴺᵂ, Sᴺᵂ, Cₛᴺᵂ, κ̅ᴺᵂ)`;
- `NW_spec`: the NewWave spectrum; `plt_HGS`: a plot of both amplitude spectra.

Uses the global colour palette `cb`. Differs from `spec_pars_NW_norm` in
`src/func/wave_theory.jl`: that version computes `spec` itself, takes the instantaneous
frequency from an optional 1st-order elevation, also returns the spectral power ratio, and
uses `spectrum` instead of `jonswap`.
"""
function spec_pars_NW_norm(spec::NamedTuple, η::Vector{Float64}, t::Vector{Float64}, JP::Tuple)
    Hₛᴿ, Tₚᴿ, γ, Tᶜᵘᵗ, Tₑ, d, g = JP
    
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

    # Maximum local envelope steepness
    ## Hilbert transform and envelope of surface elevation
    u, _, ωᴴ, _ = inst_freq_extra(η,t)
    uₘₐₓ, iᵤₘ = findmax(u)
    ωᴴₘₐₓ = ωᴴ[iᵤₘ]
    λₘₐₓ,_ = dispersion(2π/ωᴴₘₐₓ,d)
    κₘₐₓ = 2π/λₘₐₓ   # wavenumber
    Sₘₐₓ = κₘₐₓ*uₘₐₓ

    # Equivalent JONSWAP spectrum
    Nₛⱼ = Int(floor(1/spec.df * (1/Tᶜᵘᵗ - 1/Tₑ))+1)
    fⱼ,Sⱼ = jonswap(Hₛᴿ,Tₚᴿ,γ,Tᶜᵘᵗ,Tₑ,Nₛⱼ)  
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
    for j ∈ 2:Nᴺᵂ
        λⱼ,_ = dispersion(1/NW_spec.freq[j],d)
        κⱼ[j] = 2π/λⱼ
    end
    κ̅ᴺᵂ = sum((NW_spec.asp).^2 .* κⱼ) / sum((NW_spec.asp).^2)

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

    # Initialize the plot
    plt_HGS = plot(title="Spectral comparison - Hs=$Hₛᴿ, Tp=$Tₚᴿ", xlab=L"q=f/f_p", ylab=L"A(f)~[m]", xlim=(0,Tₚᴿ/Tᶜᵘᵗ),
                    palette=[cb[11]; cb[8]; cb[4]], legend=:topright)
    # Plot the reference spectrum
    NW_lab = latexstring(
            "\\mathrm{NewWave}:~\\overline{H}_{1/3}=~", round(Hᴺᵂ₁₃/Hₛᴿ, digits=3), 
            " , E=", round(Eᴺᵂ, digits=3), 
            " , S_{max}=", round(Sᴺᵂ, digits=3)
        )
    plot!(plt_HGS, NW_spec.freq ./fₚ, NW_spec.asp, lab=NW_lab, lw=3)

    DHG_lab = latexstring(
            "\\mathrm{DHG}:~\\overline{H}_{1/3}=~", round(H̅₁₃, digits=3), 
            " , \\overline{E}=", round(E̅, digits=3), 
            " , \\overline{S}_{max}=", round(S̅, digits=3)
        )
    plot!(plt_HGS, spec.freq./fₚ, spec.asp, lab = DHG_lab, lw=3)

    norm_out = (H̅₁₃, T̅ₚ, ϵ̅ₛₛ, E̅, S̅, C̅ₛ)
    abs_out = (H₁₃, Tₚ, ϵₛₛ, E, Sₘₐₓ, Cₛ, κ̅)
    NW_out = (Hₛᴿ, Tₚᴿ, ϵₛₛⱼ, Eᴺᵂ, Sᴺᵂ, Cₛᴺᵂ,κ̅ᴺᵂ)

    # Return the computed statistics
    return norm_out, abs_out, NW_out, NW_spec, plt_HGS
end

"""
    gauss_envelope(t, a, tᶜ, T)

A single Gaussian envelope a exp(−((t − tᶜ)/T)²) on the time vector `t`.
"""
function gauss_envelope(t, a, tᶜ, T)
    g = a * exp.(-((t.-tᶜ)/T).^2)

    return g
end

# Define the Gaussian model function
function gauss_fun(t, a, tᶜ, T)
    N = length(tᶜ)
    G = sum(gauss_envelope(t, a[n], tᶜ[n], T[n]) for n in 1:N)

    return G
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

function joint_pdf_hmap(x₁, x₂, fbin)
    # fbin: Bin flag = 0: sqrt, [1:∞]: Freedman-Diaconis rule
    n₁ = length(x₁)
    n₂ = length(x₂)

    x₁ᵘᵇ = maximum(x₁) 
    x₁ˡᵇ = minimum(x₁) 
    x₂ᵘᵇ = maximum(x₂) 
    x₂ˡᵇ = minimum(x₂) 

    if fbin == 0
        # Number of bins
        N₁ = Int(floor(sqrt(n₁))+1)
        N₂ = Int(floor(sqrt(n₂))+1)
    else 
        temp_sort = sort(x₁)
        if mod(n₁,2) == 0
            Q1 = median(temp_sort[1:Int(n₁/2)])
            Q3 = median(temp_sort[Int(n₁/2+1):end])
            IQR = Q3.-Q1
        else
            Q1 = median(temp_sort[1:Int((n₁-1)/2)])
            Q3 = median(temp_sort[Int((n₁+3)/2):end])
            IQR = Q3.-Q1
        end
        wᵇ = 2*IQR*n₁^(-1/3)
        N₁ = Int(floor((x₁ᵘᵇ-x₁ˡᵇ)/wᵇ)) + 1  

        temp_sort = sort(x₂)
        if mod(n₂,2) == 0
            Q1 = median(temp_sort[1:Int(n₂/2)])
            Q3 = median(temp_sort[Int(n₂/2+1):end])
            IQR = Q3.-Q1
        else
            Q1 = median(temp_sort[1:Int((n₂-1)/2)])
            Q3 = median(temp_sort[Int((n₂+3)/2):end])
            IQR = Q3.-Q1
        end
        wᵇ = 2*IQR*n₂^(-1/3)
        N₂ = Int(floor((x₂ᵘᵇ-x₂ˡᵇ)/wᵇ)) + 1 
    end

    x₁ᵇ = range(x₁ˡᵇ, x₁ᵘᵇ, length=N₁)
    x₂ᵇ = range(x₂ˡᵇ, x₂ᵘᵇ, length=N₂)

    hist = fit(Histogram, (x₁, x₂), (x₁ᵇ,x₂ᵇ), closed=:right)
    e₁ = hist.edges[1]
    e₂ = hist.edges[2]
    Wᴴ = hist.weights
    probabs = (Wᴴ / sum(Wᴴ))'
    hmap_x1x2 = contourf(e₁[1:end-1],e₂[1:end-1], probabs*100, 
                    color=:plasma, colorbar_title="P[%]",lw=0, grid=:none, xlim=(e₁[1], e₁[end-1]), ylim=(e₂[1], e₂[end-1]))

    return hmap_x1x2, probabs, e₁, e₂, Wᴴ
end

# Function to initialize an SQLite database and table for HyperGroups if they don't exist
function initialize_database(db::SQLite.DB)
    # Create the time_histories table if it doesn't exist
    SQLite.execute(db, """
    CREATE TABLE IF NOT EXISTS time_histories (
        run_id INTEGER NOT NULL,
        time REAL NOT NULL,
        amp REAL NOT NULL,
        PRIMARY KEY (run_id, time)
    )
    """)

    # Create the gees table if it doesn't exist
    SQLite.execute(db, """
    CREATE TABLE IF NOT EXISTS gees (
        run_id INTEGER NOT NULL,
        n INTEGER,
        tcr REAL,
        Tr REAL,
        A REAL,
        Omn REAL,
        phin REAL,
        PRIMARY KEY (run_id,n)
    )
    """)

    # Create the stats table if it doesn't exist
    SQLite.execute(db, """
    CREATE TABLE IF NOT EXISTS stats (
        run_id INTEGER PRIMARY KEY,
        H̅ₛᴳ REAL,
        T̅ₚᴳ REAL,
        ϵ̅ₛₛᴳ REAL,
        E̅ᴳ REAL,
        S̅ᴳ REAL
    )
    """)
end

# Function to add a new time history as rows
function add_time_history(db::SQLite.DB, t::Vector{Float64}, ηᴳ::Vector{Float64}, run_name::Int)
    # Prepare the statement ONCE outside the loop
    stmt = SQLite.Stmt(db, """
        INSERT INTO time_histories (
        run_id, time, amp
        ) 
        VALUES (?, ?, ?)
    """)
    
    # Wrap the loop in a transaction to batch write directly to memory before dumping to disk
    SQLite.transaction(db) do
        for i ∈ eachindex(ηᴳ)
            SQLite.execute(stmt, [run_name, t[i], ηᴳ[i]])
        end
    end
end

function add_gee_pars(db::SQLite.DB, run_name::Int, data::Matrix{Float64})
    # Check dimensions
    N = size(data, 1)
    
    stmt = SQLite.Stmt(db, """
        INSERT OR REPLACE INTO gees (
            run_id, n, tcr, Tr, A, Omn, phin
        ) 
        VALUES (?, ?, ?, ?, ?, ?, ?)
    """)

    SQLite.transaction(db) do
        for i ∈ 1:N
            # Indexing directly avoids matrix slice allocations (`data[i, :]`)
            SQLite.execute(stmt, [run_name, i, data[i,1], data[i,2], data[i,3], data[i,4], data[i,5]])
        end
    end
end

function write_stats(db::SQLite.DB, t::Vector{Float64}, JP::Tuple)
    # 1. Get the total run count efficiently using the clean integer column
    result = SQLite.DBInterface.execute(db, "SELECT COUNT(DISTINCT run_id) FROM time_histories") |> first |> first
    N = Int(result)

    # Pre-allocate containers for speed
    all_Mᴳ = Vector{Vector{Float64}}(undef, N)
    all_ηᴳ = Vector{Vector{Float64}}(undef, N)
    fᴳ = Float64[]

    # Prepare database statements ONCE using raw integers.
    # Because (run_id, time) is the PRIMARY KEY, SQLite scans this query instantly!
    select_stmt = SQLite.Stmt(db, "SELECT amp FROM time_histories WHERE run_id = ? ORDER BY time")
    insert_stmt = SQLite.Stmt(db, "INSERT OR IGNORE INTO stats (run_id, H̅ₛᴳ, T̅ₚᴳ, ϵ̅ₛₛᴳ, E̅ᴳ, S̅ᴳ) VALUES (?, ?, ?, ?, ?, ?)")

    # Execute all operations inside a single, fast RAM transaction
    SQLite.transaction(db) do
        for run_id in 1:N
            # Stream the data straight from the database into a flat Float64 array 
            q_res = SQLite.DBInterface.execute(select_stmt, [run_id])
            ηᴳ = map(row -> Float64(row.amp), q_res)
            # Store elevation profile for this run
            all_ηᴳ[run_id] = ηᴳ

            # Perform spectral analysis calculations
            spec = spectral_analysis(ηᴳ, t; window=:none)
            current_fᴳ = spec.freq
            Mᴳ = spec.asp
            norm_quants, abs_quants, _ = spec_pars_NW_norm(spec, ηᴳ, t, JP)
            H̅₁₃, T̅ₚ, ϵ̅¹³ₛₛ, E̅, S̅, C̅ₛ = norm_quants

            if isempty(fᴳ)
                fᴳ = current_fᴳ
            end

            # Batch write results to the DB
            SQLite.execute(insert_stmt, [run_id, H̅₁₃, T̅ₚ, ϵ̅¹³ₛₛ, E̅, S̅])

            # Store the individual spectra vector smoothly
            all_Mᴳ[run_id] = Mᴳ
        end
    end

    # Element-wise averaging across all runs
    M_matrix = hcat(all_Mᴳ...)       # Dimension: (Length of individual Spectrum) x (N runs)
    M_mean = mean(M_matrix, dims=2)  # Calculates point-by-point average across columns
    M_mean_vec = vec(M_mean)         # Flattens back to a 1D Vector for plotting

    # Mean Surface Elevation
    η_matrix = hcat(all_ηᴳ...)       # Dimension: (length of time vector) x N
    η_mean_vec = vec(mean(η_matrix, dims=2))

    spec = spectral_analysis(η_mean_vec, t; window=:none)
    norm_quants, _, NW_out, NW_spec,_ = spec_pars_NW_norm(spec, η_mean_vec, t, JP)

    # Plot the mean spectrum in red
    fₚ = fᴳ[argmax(M_mean_vec)]
    plt_spec = plot(title="Spectral comparison - Hs=$(NW_out[1]), Tp=$(NW_out[2])", xlab=L"q=f/f_p", ylab=L"A(f)~[m]", xlim=(0,5),
                    palette=[cb[11]; cb[8]; cb[4]], legend=:topright)
    # Plot the reference spectrum
    NW_lab = latexstring(
            "\\mathrm{NewWave}:~H_s=~", round(NW_out[1], digits=3), 
            " , E=", round(NW_out[4], digits=3), 
            " , S_{max}=", round(NW_out[5], digits=3)
        )
    plot!(plt_spec, NW_spec.freq ./fₚ, NW_spec.asp, lab=NW_lab, lw=3)
    DHG_lab = latexstring(
            "\\mathrm{Mean DHG}:~\\overline{H}_{1/3}=~", round(norm_quants[1], digits=3), 
            " , \\overline{E}=", round(norm_quants[4], digits=3), 
            " , \\overline{S}_{max}=", round(norm_quants[5], digits=3)
        )
    plot!(plt_spec, fᴳ./fₚ, M_mean_vec, lab=DHG_lab, lw=3)
    # Plot mean surface elevation time series (separate plot)
    plt_eta = plot(t, η_mean_vec, 
        title = "Mean surface elevation",
        label=L"\mathrm{mean}~ \eta (t)", 
        xlabel=L"t", 
        ylabel=L"\eta", 
        lw=2, 
        palette=[cb[1]]
    )

    plt_DHG = plot(plt_eta, plt_spec, layout = @layout[a;b])

    return plt_DHG, η_mean_vec
end

# Methods Definition
mutable struct Wave 
    f::Float64
    T::Float64
    ω::Float64
    λ::Float64
    κ::Float64
    υᶜ::Float64
end