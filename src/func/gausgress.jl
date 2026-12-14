## Define the Elementary Gaussian model function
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

"""
    dGdT(t, a, tᶜ, T)

For each Gaussian envelope gₙ = aₙ exp(−((t − tᶜₙ)/Tₙ)²), the vector
−2 (t − tᶜₙ)²/Tₙ³ · gₙ(t), which is **minus** ∂gₙ/∂Tₙ. With this sign, `dTdτ` gives the
steepest-descent rate of the widths directly.

Returns a vector of N vectors (one per envelope), each of the length of `t`.
"""
function dGdT(t, a, tᶜ, T)
    N = length(tᶜ)
    dGdT = [-2 * (t.-tᶜ[n]).^2 / T[n].^3 .* gauss_envelope(t, a[n], tᶜ[n], T[n]) for n ∈ 1:N]

    return dGdT
end

"""
    dTdτ(τ, T, t, A, tᶜ, u, dt)

Rate of change of the widths `T` of the Gaussian envelopes in fictitious time τ for the
steepest-descent fit of their sum G to the envelope `u(t)`:
dTₙ/dτ = −∂E/∂Tₙ = ∫ (G − u)(−∂gₙ/∂Tₙ) dt, with E = ½ ∫ (G − u)² dt.

Amplitudes `A` and centres `tᶜ` are held fixed; `dt` is the time step of `t` (`τ` is not
used, it is there for the Runge–Kutta interface). Integrated with [`RK4_nln_sys`](@ref).

Returns a vector of N rates.
"""
function dTdτ(τ,T, t, A, tᶜ,u, dt)
    N = length(tᶜ)
    Gder = dGdT(t, A, tᶜ, T)
    I = [(gauss_fun(t, A, tᶜ, T) - u).*Gder[n] for n ∈ 1:N]
    dTdτ = [sum(I[n]*dt) for n ∈ 1:N]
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
    recon(prop, A̅ₒ, t̅ᶜ, T̅ₒ, β̃, Hₛ, Tₚ, Ω, t)

Rebuild one elementary wave group from its normalised ERGEEs parameters: an Gaussian envelope ([`gauss_envelope`](@ref))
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

With `prop = 0` this version fails: `fcsd_wg` here returns a tuple, which is assigned to
`ηₙ` whole (see the known issues). The version in `fugees.jl` works.
"""
function recon(prop, A̅ₒ, t̅ᶜ, T̅ₒ, β̃, Hₛ, Tₚ, Ω, t)
    ωₚ = 2π/Tₚ
    # Gaussian EWG envelope
    gₙ = gauss_envelope(t, A̅ₒ*Hₛ, t̅ᶜ*Tₚ, T̅ₒ*Tₚ)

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

function dϕdτ(ϕ, τ, dτ, t, η, A, tᶜ, T)
    # Compute the focused wave group
    gₙ = gauss_envelope(t, A, tᶜ, T)
    ηᶜ = gₙ.*η
    FR, MAG, ang, df,_ = one_side_asp(ηᶜ,t)
    Sᵥ = 0.5/df .* MAG.^2
    ηₙ, η̂ = fcsd_wg(FR, Sᵥ, t, A, tᶜ, ϕ)

    # Compute the derivative of ηₙ with respect to ϕ
    Nₛ = length(FR)
    dηdϕ = sum(η̂[m] * sin.(-2π*FR[m] * (t .- tᶜ) .+ ϕ) for m in 1:Nₛ)

    # Compute dϕ/dτ
    dϕdτ = -sum((ηₙ .- ηᶜ) .* dηdϕ) * dτ

    return dϕdτ
end

function dCSdϕ(ϕ, τ, dτ, t, η, A, tᶜ, T)
    # Compute the focused wave group
    gₙ = gauss_envelope(t, 1, tᶜ, T)
    ηᶜ = gₙ.*η
    FR, MAG, ang, df,_ = one_side_asp(ηᶜ,t)
    ω̃ₙ = 2π*peak_freq(FR, MAG)     # Interpolated peak (as in ERGEEs)
    ηᶜₙ = exp.(-1im * ω̃ₙ * t)
    gₙ = gauss_envelope(t, A, tᶜ, T)
    FR, MAG, ang, df,_ = one_side_asp(real(gₙ.*ηᶜₙ),t)
    ηₙ, η̂ = fcsd_wg(FR, MAG, t, A, tᶜ, ϕ)

    # Compute the derivative of ηₙ with respect to ϕ
    Nₛ = length(FR)
    dηdϕ = sum(η̂[m] * sin.(-2π*FR[m] * (t .- tᶜ) .+ ϕ) for m in 1:Nₛ)

    # Compute the norms
    N_n = sqrt(sum(ηₙ.^2))
    N_c = sqrt(sum(ηᶜ.^2))

    # Compute the dot products
    dot_ηn_ηc = sum(ηₙ .* ηᶜ) * dτ
    dot_dηdϕ_ηc = sum(dηdϕ .* ηᶜ) * dτ
    dot_ηn_dηdϕ = sum(ηₙ .* dηdϕ) * dτ

    # Compute the cosine similarity
    CS = dot_ηn_ηc / (N_n * N_c)

    # Compute the derivative of CS with respect to ϕ
    dCSdϕ = -((dot_dηdϕ_ηc / (N_n * N_c)) - CS * (dot_ηn_dηdϕ / N_n^2))

    return dCSdϕ
end

function regress_gauss_fun(t,u,A,tᶜ,T,i⁺,Nτ,dτ,Tlb,Tub,ϵ; Tcut, fplot::Bool=true)
    # Regression of a curve using a sum of Gaussian functions: G=∑gₙ, gₙ=aₙ exp(-((t-tᶜₙ)/Tₙ)²)
    # Required inputs:
    #   u=u(t), t: vectors of independent and dependent variables
    #   MinPeakVal, MinPeakDist: thresholds for peak detection
    #   ϵ,Nτ,dτ,Tlb,Tub: Runge-Kutta solution parameters = accuracy, max. No of iterations, step of fictitious time, constraints for T
    #   Tcut (keyword): only Gaussians with optimal width Tₙ > Tcut [s] are kept (ERGEEs: Tcut = 1/fcut)
    #   fplot (keyword): build the convergence figure pltCONV (`nothing` if false; batch runs)
    #   Convergence: stops when every free width has |dTₙ/dτ|/Tₙ ≤ ϵ (see RK4_nln_sys)
    # Returns Tₒ, Aₒ, tᶜₒ, i⁺ₒ (kept Gaussians, input order), G, Lᵢₜₑᵣ, pltCONV, and kₒ: the
    # indices of the kept Gaussians in the input vectors (e.g. to carry their regression pass)
    Tlb > 0 || error("Tlb must be positive: a Gaussian of zero width is undefined (got Tlb = $Tlb).")
    dt = (t[end]-t[1])/(length(t)-1)    # Time step of the envelope (integration weight)

    # Initialise parameter vectors
    Ø = Array{Float64}(undef,0)
    Tₒ, Aₒ, tᶜₒ = [Ø[:] for _ = 1:3]
    i⁺ₒ = Array{Int64}(undef,0)
    kₒ = Array{Int64}(undef,0)
    N = length(tᶜ)

    # Definition of the ODE's dLₘ 
    τ = zeros(Float64,Nτ)
    [τ[i] = (i-1)*dτ for i ∈ 2:Nτ]
    println("τₑ = ", τ[end])
    fun(τ,T) = dTdτ(τ,T, t, A, tᶜ,u, dt)

    # Solve optimization problem
    Tₒₚₜ = RK4_nln_sys(τ,T,fun,Tlb,Tub,ϵ)

    # Optimal values
    pltCONV = fplot ? plot(palette=:darkrainbow) : nothing

    for n ∈ 1:N
        fplot && plot!(pltCONV, Tₒₚₜ[2][:,n],xlab = "Iteration",  ylab = L"T_n^i [s]", xscale=:log10,
                lab = latexstring("T_{$(n)}"), lw=2, legend=:outerright, legendcolumns=1)

        if Tₒₚₜ[1][n] > Tcut
            push!(Tₒ, Tₒₚₜ[1][n])
            push!(Aₒ, A[n])
            push!(tᶜₒ, tᶜ[n])
            push!(i⁺ₒ,i⁺[n])
            push!(kₒ, n)
        end
    end

    Lᵢₜₑᵣ = length(Tₒₚₜ[2][:,1])
    fplot && plot!(pltCONV,xlim=(1e1,ceil(Lᵢₜₑᵣ/1e3)*1e3))

    # Resulting Gaussian approximation of the envelope
    G = gauss_fun(t, Aₒ, tᶜₒ, Tₒ)

    Tₒₚₜ = nothing  # Explicitly clear the large object
    GC.gc()          # Force garbage collection

    return Tₒ, Aₒ, tᶜₒ, i⁺ₒ, G, Lᵢₜₑᵣ, pltCONV, kₒ
end