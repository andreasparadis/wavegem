"""
    spectrum(Hₛ, Tₚ, γ, Tᵢ, Tₑ, N)

JONSWAP variance spectrum (DNV-RP-C205 form, parameterised by Hₛ and Tₚ) on `N` equally
spaced frequencies from 1/`Tₑ` to 1/`Tᵢ` [Hz].

The spectrum is rescaled so that its discrete variance on this grid is exactly m₀ = Hₛ²/16,
which compensates for the energy cut off outside [1/Tₑ, 1/Tᵢ]. [`jonswap_grid`](@ref)
applies the same scaling on a given grid.

# Arguments
- `Hₛ`, `Tₚ`, `γ`: significant wave height [m], peak period [s], peak enhancement factor.
- `Tᵢ`: shortest period [s], i.e. the cut-off. A value ≤ 0 is replaced by 0.4 s, with a warning.
- `Tₑ`: longest period [s], i.e. the return period of the record.
- `N`: number of frequencies.

Returns `f, S`: frequencies [Hz] and spectral density [m²/Hz].
"""
function spectrum(Hₛ,Tₚ,γ,Tᵢ,Tₑ,N)
    g::Float64 = 9.81
    S = zeros(Float64,N)

    if Tᵢ<=0
        print("\n -------------------- \n
            WARNING: The lowest wave period must be larger than 0.\n
            The value of Tᵢ was changed to Tᵢ=0.4 s \n")
        Tᵢ = Float64(Tᵢ)
        Tᵢ = 0.4
    end

    fₑ = 1/Tₑ;    ωᵢ = 2π/Tₑ
    fᵢ = 1/Tᵢ;    ωₑ = 2π/Tᵢ
    f = collect(range(fₑ,fᵢ,N))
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
    # println("m₀_discrete/m₀ = ", round(m₀_discrete/m₀, digits=2), "(<1 => energy truncation) => scaling factor = ", SF)

    # JS_pars = []

    # println("----------------------------")
    # println("JONSWAP spectrum parameters:")
    # println("Tₚ=",Tₚ," [s]")
    # println("Hₛ=",Hₛ," [m]")
    # println("γ=",γ," [-]")
    # println("α=",α," [-]")
    # # println("x=",x," [m]")
    # # println("U₁₀=",U₁₀," [m/s]")
    # println("m₀=",m₀," [m²]")
    # # println("υₚ=",υₚ," [m/s]")
    # println("T₁=",T1,"[s]")
    # println("Tz=",Tz,"[s]")
    # println("----------------------------")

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
    height_scatter(Tᵢ, Tₑ, N)

`N` peak periods equally spaced from `Tᵢ` to `Tₑ` [s], each paired with the significant wave
height [m] of the empirical relation Hₛ = 0.101 Tₚ^1.67. The source of the relation is not
given in the code.

Returns `Tₚ, Hₛ`.
"""
function height_scatter(Tᵢ,Tₑ,N)
    Tₚ = range(Tᵢ,Tₑ,N)
    Hₛ = 0.101*Tₚ.^1.67

    return Tₚ,Hₛ
end

"""
    jonswap_grid(f::AbstractVector{<:Real}, Hₛ::Real, Tₚ::Real, γ::Real)

Evaluate the DNV-RP-C205 JONSWAP variance spectrum on an existing frequency grid `f`,
applying the same discrete-grid variance scaling (`m₀ = Hₛ² / 16`) as `spectrum`.
"""
function jonswap_grid(f::AbstractVector{<:Real}, Hₛ::Real, Tₚ::Real, γ::Real)
    γ < 1.0 && throw(ArgumentError("Peak enhancement factor γ must be >= 1.0 (got $γ)."))

    fₚ = 1.0 / Tₚ
    C_J = 0.0624 / (0.230 + 0.0336 * γ - 0.185 / (1.9 + γ))
    m₀ = Hₛ^2 / 16.0

    σ = ifelse.(f .<= fₚ, 0.07, 0.09)
    r = exp.(-0.5 .* ((f .- fₚ) ./ (σ .* fₚ)).^2)
    S = C_J .* (Hₛ^2) .* (fₚ^4) .* (f .^(-5.0)) .* exp.(-1.25 .* (fₚ ./ f).^4) .* (γ .^ r)

    # Match the discrete grid energy correction from `spectrum`
    N = length(f)
    df = N > 1 ? (f[end] - f[1]) / (N - 1) : step(f)
    m₀_discrete = sum(S) * df
    S .*= (m₀ / m₀_discrete)

    return S
end

"""
    fit_jonswap_gamma(f_psd, PSD, Hₛ, Tₚ;
                      f_range=nothing, weighting=:uniform,
                      γ_bounds=(1.0, 15.0), tol=1e-8, max_iter=100)

Fit the JONSWAP peak enhancement factor γ >= 1 to a smoothed PSD (`PSD` on `f_psd`)
for fixed `Hₛ` and `Tₚ` via bounded nonlinear least squares (damped Gauss-Newton).
"""
function fit_jonswap_gamma(
    f_psd::AbstractVector{<:Real},
    PSD::AbstractVector{<:Real},
    Hₛ::Real,
    Tₚ::Real;
    f_range::Union{Nothing,Tuple{Real,Real}} = nothing,
    weighting::Symbol = :uniform,
    γ_bounds::Tuple{Real,Real} = (1.0, 15.0),
    tol::Float64 = 1e-8,
    max_iter::Int = 100
)
    γ_min, γ_max = Float64(γ_bounds[1]), Float64(γ_bounds[2])
    γ_min = max(1.0, γ_min)

    # Optional frequency mask (e.g., around the spectral peak to avoid tail/2nd-order noise)
    mask = trues(length(f_psd))
    if f_range !== nothing
        f_lo, f_hi = f_range
        mask .&= (f_psd .>= f_lo) .& (f_psd .<= f_hi)
    end
    mask .&= (f_psd .> 0) .& isfinite.(PSD)

    f_sub = Float64.(f_psd[mask])
    y_sub = Float64.(PSD[mask])

    # Weights w_k for weighted least squares: sum(w_k * (y_obs - y_model)^2)
    w = if weighting === :uniform
        ones(length(y_sub))
    elseif weighting === :relative
        1.0 ./ max.(y_sub.^2, eps(Float64))
    else
        throw(ArgumentError("Unknown weighting: $weighting. Use :uniform or :relative."))
    end
    sqrt_w = sqrt.(w)

    # Residual vector r(γ) = sqrt(w) .* (y_obs - S_model(γ))
    residual(γ) = sqrt_w .* (y_sub .- jonswap_grid(f_sub, Hₛ, Tₚ, clamp(γ, γ_min, γ_max)))
    cost(γ) = 0.5 * sum(abs2, residual(γ))

    # Start at midpoint of bounds (or DNV rule if desired)
    γ = clamp(0.5 * (γ_min + γ_max), γ_min, γ_max)
    eps_fd = 1e-6

    for _ in 1:max_iter
        r0 = residual(γ)
        c0 = 0.5 * sum(abs2, r0)

        # Finite-difference Jacobian dr/dγ
        r_plus = residual(min(γ + eps_fd, γ_max))
        r_minus = residual(max(γ - eps_fd, γ_min))
        denom = (min(γ + eps_fd, γ_max) - max(γ - eps_fd, γ_min))
        J = (r_plus .- r_minus) ./ denom

        jtj = sum(abs2, J)
        jtj <= eps(Float64) && break

        # Gauss-Newton step with backtracking line search
        step = -dot(J, r0) / jtj
        α_step = 1.0
        accepted = false

        for _ in 1:25
            γ_cand = clamp(γ + α_step * step, γ_min, γ_max)
            if cost(γ_cand) <= c0
                Δγ = abs(γ_cand - γ)
                γ = γ_cand
                accepted = true
                Δγ < tol && return γ
                break
            end
            α_step *= 0.5
        end

        !accepted && break
    end

    return γ
end