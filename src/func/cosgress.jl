function cos_envelope(t, A, tᶜ, T)
    θ = 2π / T * (t .- tᶜ)
    c = A * abs.(cos.(θ))

    t_rel = t .- tᶜ  # Time relative to the peak
    outside = abs.(t_rel) .> T/4
    c[outside] .= 0.0

    return c
end

function sum_cos_fun(t, A, tᶜ, T)
    N = length(tᶜ)
    C = sum(cos_envelope(t, A[n], tᶜ[n], T[n]) for n in 1:N)
    return C
end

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

function dTdτ(τ, T, t, A, tᶜ, u, dτ)
    N = length(tᶜ)
    Cder = dCdT(t, A, tᶜ, T)
    I = [(sum_cos_fun(t, A, tᶜ, T) .- u) .* Cder[n] for n ∈ 1:N]
    dTdτ = [-sum(I[n] .* dτ) for n ∈ 1:N]
    return dTdτ
end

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