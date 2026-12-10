## Define the Elementary Gaussian model function
function elem_wg(t, a, tᶜ, T, n)
    g = a[n] * exp.(-((t.-tᶜ[n])/T[n]).^2)

    return g
end

"""
    cgaussian(t, a, tᶜ, T)

A single Gaussian envelope a exp(−((t − tᶜ)/T)²) on the time vector `t`.
"""
function cgaussian(t, a, tᶜ, T)
    g = a * exp.(-((t.-tᶜ)/T).^2)

    return g
end

# Define the Gaussian model function
function gauss_fun(t, a, tᶜ, T)
    N = length(tᶜ)
    G = sum(elem_wg(t, a, tᶜ, T, n) for n in 1:N)

    return G
end

"""
    dGdL(t, a, tᶜ, T)

For each Gaussian envelope gₙ = aₙ exp(−((t − tᶜₙ)/Tₙ)²), the vector
−2 (t − tᶜₙ)²/Tₙ³ · gₙ(t), which is **minus** ∂gₙ/∂Tₙ. With this sign, `DTdGdL` gives the
steepest-descent rate of the widths directly.

Returns a vector of N vectors (one per envelope), each of the length of `t`.
"""
function dGdL(t, a, tᶜ, T)
    N = length(tᶜ)
    dGdL = [-2 * (t.-tᶜ[n]).^2 / T[n].^3 .* elem_wg(t, a, tᶜ, T, n) for n ∈ 1:N]

    return dGdL
end

"""
    dLdτ(τ, T, t, A, tᶜ, u, dt)

Rate of change of the widths `T` of the Gaussian envelopes in fictitious time τ for the
steepest-descent fit of their sum G to the envelope `u(t)`:
dTₙ/dτ = −∂E/∂Tₙ = ∫ (G − u)(−∂gₙ/∂Tₙ) dt, with E = ½ ∫ (G − u)² dt.

Amplitudes `A` and centres `tᶜ` are held fixed; `dt` is the time step of `t` (`τ` is not
used, it is there for the Runge–Kutta interface). Integrated with [`RK4_nln_sys`](@ref).

Returns a vector of N rates.
"""
function dLdτ(τ,T, t, A, tᶜ,u, dt)
    N = length(tᶜ)
    Gder = dGdL(t, A, tᶜ, T)
    I = [(gauss_fun(t, A, tᶜ, T) - u).*Gder[n] for n ∈ 1:N]
    dLdτ = [sum(I[n]*dt) for n ∈ 1:N]
    return dLdτ
end 

"""
    fcsd_wg(fⱼ, Sⱼ, t, Aₒ, tᶜ, ξ)

Linear focused wave group of crest amplitude `Aₒ` [m], focused at time `tᶜ` [s], built from
the spectrum `Sⱼ` on the uniform frequency grid `fⱼ` [Hz], with NewWave-type amplitudes
η̂ₙ = Aₒ Sₙ Δf / m₀ and the common phase `ξ` [rad]:
η(t) = Σ η̂ₙ cos(−ωₙ (t − tᶜ) + ξ).

Returns η(t) on `t`.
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

    ηg = zeros(Float64,M)
    for n ∈ 1:Nₛ
        η̂[n] = Aₒ/m₀ * Sⱼ[n]*dfⱼ  
        for m ∈ 1:M
        ηg[m] = ηg[m] + η̂[n] * cos(-ωⱼ[n]*(t[m].- tᶜ) + ξ)
        # ηg[m] = ηg[m] + α[n] * η̂[n] * cos(-ωⱼ[n]*(t[m].-tᶜ)+ξ)
        end
    end

    return ηg
end

"""
    recon(prop, A̅ₒ, t̅ᶜ, T̅ₒ, β̃, Hₛ, Tₚ, Ω, t)

Rebuild one elementary wave group from its normalised ERGEEs parameters: an Gaussian envelope ([`cgaussian`](@ref))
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
function recon(prop, A̅ₒ, t̅ᶜ, T̅ₒ, β̃, Hₛ, Tₚ, Ω, t)
    ωₚ = 2π/Tₚ
    # Gaussian EWG envelope
    gₙ = cgaussian(t, A̅ₒ*Hₛ, t̅ᶜ*Tₚ, T̅ₒ*Tₚ)

    # Propagated EWG
    if prop == 0
        # Focused WG (FWG)
        ηᶜ = exp.(-1im * Ω*ωₚ * t)
        # ηᶜ,_,_ = wave_group(1,2π/ω₁,1,2π/ω₂,d,t,0, 0)
        # ηᶜ,_ = wave_group(1,Tₚ,1,2π/(Ω*ωₚ),d,t,0, 0)
        FR, MAG, ang, df,_ = one_side_asp(real(gₙ.*ηᶜ),t)
        Sᵥ = 0.5/df .* MAG.^2
        ηₙ = fcsd_wg(FR, Sᵥ, t, A̅ₒ*Hₛ, t̅ᶜ*Tₚ, β̃)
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

function regress_gauss_fun(t,u,MinPeakVal,MinPeakDist,ϵ,Nτ,dτ,Tlb,Tub)
    # Regression of a curve using a sum of Gaussian functions: G=∑gₙ, gₙ=aₙ exp(-((t-tᶜₙ)/Tₙ)²)
    # Required inputs:
    #   u=u(t), t: vectors of independent and dependent variables 
    #   MinPeakVal, MinPeakDist: thresholds for peak detection
    #   ϵ,Nτ,dτ,Tlb,Tub: Runge-Kutta solution parameters = accuracy, max. No of iterations, step of fictitious time, constraints for T

    # Initialise parameter vectors
    Ø = Array{Float64}(undef,0)
    Tₒ, Aₒ, tᶜₒ = [Ø[:] for _ = 1:3]
    i⁺ₒ = Array{Int64}(undef,0)

    # Peak detection of maxima above given threshold and distance between them
    # the "true" argument sorts in descending order based on A
    A, tᶜ, i⁺, uₜ, uₜₜ = peaks_max_ext(u,t, MinPeakVal, MinPeakDist,true)
    N = length(tᶜ)

    ## Initial condition for L based on ∂ₜ²g(tᶜ) = ∂ₜ²u(tᶜ)
    T = sqrt.(abs.(2*A./uₜₜ[i⁺]))     

    # Definition of the ODE's dLₘ 
    τ = zeros(Float64,Nτ)
    [τ[i] = (i-1)*dτ for i ∈ 2:Nτ]
    println("τₑ = ", τ[end])
    fun(τ,T) = dLdτ(τ,T, t, A, tᶜ,u, dt)

    # Solve optimization problem
    Tₒₚₜ = RK4_nln_sys(τ,T,fun,Tlb,Tub,ϵ)

    # Optimal values
    pltCONV = plot(palette=:darkrainbow)

    for n ∈ 1:N
        plot!(pltCONV, Tₒₚₜ[2][:,n],xlab="i",ylab=L"T_o^i [s]",xscale=:log10,lab="To[$(n)]",lw=2,leg=:outerbottom,legendcolumns=N)
        if Tₒₚₜ[1][n] > MinPeakDist/2
            push!(Tₒ, Tₒₚₜ[1][n])
            push!(Aₒ, A[n])
            push!(tᶜₒ, tᶜ[n])
            push!(i⁺ₒ,i⁺[n])
        end
    end

    # Resulting Gaussian approximation of the envelope
    G = gauss_fun(t, Aₒ, tᶜₒ, Tₒ)

    return Tₒ, Aₒ, tᶜₒ, i⁺ₒ, G, pltCONV
end