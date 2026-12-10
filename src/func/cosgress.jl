"""
    cos_envelope(t, A, tᶜ, T)

A single cosine-lobe envelope: A |cos(2π (t − tᶜ)/T)| for |t − tᶜ| ≤ T/4, and 0 elsewhere,
i.e. one positive half-cosine of duration T/2 centred at `tᶜ`.
"""
function cos_envelope(t, A, tᶜ, T)
    θ = 2π / T * (t .- tᶜ)
    c = A * abs.(cos.(θ))

    t_rel = t .- tᶜ  # Time relative to the peak
    outside = abs.(t_rel) .> T/4
    c[outside] .= 0.0

    return c
end

"""
    sum_cos_fun(t, A, tᶜ, T)

Sum of the cosine-lobe envelopes ([`cos_envelope`](@ref)) with amplitudes `A`, centres `tᶜ`
and periods `T` (one entry per envelope).
"""
function sum_cos_fun(t, A, tᶜ, T)
    N = length(tᶜ)
    C = sum(cos_envelope(t, A[n], tᶜ[n], T[n]) for n in 1:N)
    return C
end

"""
    dCdT(t, A, tᶜ, T)

∂cₙ/∂Tₙ of each cosine-lobe envelope, as the columns of a length(t) × N matrix:
Aₙ sign(cos θ) sin θ · 2π (t − tᶜₙ)/Tₙ², with θ = 2π (t − tᶜₙ)/Tₙ. The cut-off outside
|t − tᶜₙ| ≤ Tₙ/4 is not applied, so the values there are not zero.
"""
function dCdT(t, A, tᶜ, T)
    N = length(tᶜ)
    dCdT = zeros(Float64, length(t), N)
    for n ∈ 1:N
        θ = 2π / T[n] * (t .- tᶜ[n])
        sign_cos = sign.(cos.(θ))
        sin_θ = sin.(θ)
        dCdT[:, n] = A[n] .* sign_cos .* sin_θ .* (2π * (t .- tᶜ[n]) / T[n]^2)
    end
    return dCdT
end

"""
    dTdτ(τ, T, t, A, tᶜ, u, dτ)

Intended as the steepest-descent rate of the periods `T` of the cosine-lobe envelopes in
fictitious time τ, for fitting their sum to the envelope `u(t)` (the cosine counterpart of
`dTdτ` in `gausgress.jl`): −Σₜ (C − u) ∂cₙ/∂Tₙ · `dτ`.

Note: `dCdT` returns a matrix but is indexed here as `Cder[n]`, which picks a single
element, not column n; the result is therefore not the intended gradient (see the known
issues). The sum is also weighted by `dτ` instead of the time step.

Returns a vector of N rates.
"""
function dTdτ(τ, T, t, A, tᶜ, u, dτ)
    N = length(tᶜ)
    Cder = dCdT(t, A, tᶜ, T)
    I = [(sum_cos_fun(t, A, tᶜ, T) .- u) .* Cder[n] for n ∈ 1:N]
    dTdτ = [-sum(I[n] .* dτ) for n ∈ 1:N]
    return dTdτ
end

"""
    fcsd_wg(fⱼ, Sⱼ, t, Aₒ, tᶜ, ξ)

Linear focused wave group of crest amplitude `Aₒ` [m], focused at time `tᶜ` [s], built from
the spectrum `Sⱼ` on the uniform frequency grid `fⱼ` [Hz], with NewWave-type amplitudes
η̂ₙ = Aₒ Sₙ Δf / m₀ and the common phase `ξ` [rad]:
η(t) = Σ η̂ₙ cos(−ωₙ (t − tᶜ) + ξ).

Returns `η, η̂`: η(t) on `t` and the component amplitudes.
"""
function fcsd_wg(fⱼ, Sⱼ, t, Aₒ, tᶜ, ξ)
    Nₛ = length(fⱼ)
    M = length(t)

    ωⱼ = 2π * fⱼ
    dfⱼ = abs(fⱼ[end]-fⱼ[1])/(Nₛ-1)
    η̂ = zeros(Float64,Nₛ)

    # Random.seed!(Int.(round.(rand()*1000)))
    # distr = Rayleigh(1) # Rayleigh distribution with unit scale (i.e. Rayleigh(1))
    # ξ = π/2 * rand(Uniform(-1,1))
    # α = rand(distr,Nₛ)

    # Spectrum energy through integration == Variance m₀
    m₀ = sum(Sⱼ*dfⱼ)

    η = zeros(Float64,M)
    for n ∈ 1:Nₛ
        η̂[n] = Aₒ/m₀ * Sⱼ[n]*dfⱼ  
        for m ∈ 1:M
        η[m] = η[m] + η̂[n] * cos(-ωⱼ[n]*(t[m].- tᶜ) + ξ)
        # η[m] = η[m] + α[n] * η̂[n] * cos(-ωⱼ[n]*(t[m].-tᶜ)+ξ)
        end
    end

    return η, η̂
end

"""
    recon_cos(prop, A̅ₒ, t̅ᶜ, T̅ₒ, β̃, Hₛ, Tₚ, Ω, t)

Rebuild one elementary wave group from its normalised ERGEEs parameters: an cosine-lobe envelope ([`cos_envelope`](@ref))
gₙ with amplitude `A̅ₒ`·`Hₛ`, centre `t̅ᶜ`·`Tₚ` and width `T̅ₒ`·`Tₚ`, carrying a wave of
angular frequency `Ω`·ωₚ (ωₚ = 2π/`Tₚ`).

`prop` selects how the group is formed:
- `0`: focused wave group (FWG): [`fcsd_wg`](@ref) built from the amplitude spectrum of the
  modulated carrier, with phase `β̃`;
- `1`: direct amplitude modulation (DAM): gₙ · exp(−iΩωₚt) (complex);
- `2`: double amplitude modulation (2AM): gₙ times `wave_group` of the periods `Tₚ` and
  2π/(Ωωₚ); uses the global depth `d`;
- other: alternative 2AM, centred at `t̅ᶜ`·`Tₚ`; uses the globals `ω₁`, `ω₂` and `d`.

Values with |ηₙ| < 10⁻⁶ are set to 0.

Returns `gₙ, ηᶜ, ηₙ, FR, MAG`: the envelope, the carrier, the wave group, and the one-sided
amplitude spectrum (frequencies [Hz], amplitudes [m]) of the modulated carrier (`prop = 0`)
or of the wave group (other `prop`).
"""
function recon_cos(prop, A̅ₒ, t̅ᶜ, T̅ₒ, β̃, Hₛ, Tₚ, Ω, t)
    ωₚ = 2π/Tₚ
    # Gaussian EWG envelope
    gₙ = cos_envelope(t, A̅ₒ*Hₛ, t̅ᶜ*Tₚ, T̅ₒ*Tₚ)

    # Propagated EWG
    if prop == 0
        # Focused WG (FWG)
        ηᶜ = exp.(-1im * Ω*ωₚ * t)
        FR, MAG, ang, df,_ = one_side_asp(real(gₙ.*ηᶜ),t)
        Sᵥ = 0.5/df .* MAG.^2
        ηₙ, η̂ = fcsd_wg(FR, Sᵥ, t, A̅ₒ*Hₛ, t̅ᶜ*Tₚ, β̃)
    elseif prop == 1
        # Direct Amplitude Modulation (DAM) 
        ηᶜ = exp.(-1im * Ω*ωₚ* t)
        # ηᶜ = exp.(-1im * (Ω*ωₚ .+ ωg[n]/2/π*sin.(ωg[n]*t.+π/2)) .* t)
        ηₙ = gₙ .* ηᶜ
        FR, MAG, ang, df,_ = one_side_asp(real(ηₙ) ,t)
    elseif prop == 2
        # Double Amplitude Modulation (2AM)
        ηᶜ,_,_ = wave_group(1,Tₚ,1,2π/(Ω*ωₚ),d,t,0, 0)
        ηₙ = gₙ .* ηᶜ
        FR, MAG, ang, df,_ = one_side_asp(real(ηₙ) ,t)
    else
        # Alternative 2AM
        ηᶜ,Tᵍ,Tʷ = wave_group(1,2π/ω₁,1,2π/ω₂,d,t,t̅ᶜ*Tₚ, 0)
        ηₙ = gₙ .* ηᶜ
        FR, MAG, ang, df,_ = one_side_asp(real(ηₙ) ,t)
    end

    Nₜ = length(t)

    for i ∈ 1:Nₜ
        if abs(ηₙ[i]) < 1e-6
            ηₙ[i] = 0
        end
    end    

    return gₙ, ηᶜ, ηₙ, FR, MAG
end

function dϕdτ(ϕ, τ, dτ, t, η, A, tᶜ, T)
    # Compute the focused wave group
    cₙ = cos_envelope(t, A, tᶜ, T)
    ηᶜ = cₙ.*η
    FR, MAG, ang, df,_ = one_side_asp(ηᶜ,t)
    Sᵥ = 0.5/df .* MAG.^2
    ηₙ, η̂ = fcsd_wg(FR, Sᵥ, t, A, tᶜ, ϕ)

    # Compute the derivative of η_n with respect to ϕ
    Nₛ = length(FR)
    dηdϕ = sum(η̂[m] * sin.(-2π*FR[m] * (t .- tᶜ) .+ ϕ) for m in 1:Nₛ)

    # Compute dϕ/dτ
    dϕdτ = -sum((ηₙ .- ηᶜ) .* dηdϕ) * dτ

    return dϕdτ
end