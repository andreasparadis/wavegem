module ERCEEs 
# Load necessary modules
using Plots, LaTeXStrings, LinearAlgebra, DelimitedFiles
using FFTW.AbstractFFTs,  DSP, BSplineKit
using Statistics: std, mean
using CurveFit: linear_fit

import ColorSchemes.darkrainbow
gr(fontfamily = "Computer Modern", titlefont = (11, "New Century Schoolbook Bold"))
cb = darkrainbow

# Include necessary scripts for functions
include("WAVEGEM.jl")
import .WAVEGEM
include("func/text_process.jl"); include("func/signal_processing.jl")
include("func/peak_detect.jl");  include("func/runge_kutta.jl")
include("func/cosgress.jl");  include("func/directories.jl")
include("func/wave_theory.jl");  include("func/jonswap.jl")

#############################################################################################
# Global variables
ρ, g, _, d, _, _, _, fcut = WAVEGEM.GlobInp0
T₀ₛ, T₀ₕ, T₀ₚ = WAVEGEM.FOWT[:]
CET, evID = WAVEGEM.CET, WAVEGEM.evID
#############################################################################################
# IO directories
Parent, _, _, _, _, _, _, _, Decpath, _ = WAVEGEM.GlobPaths

if CET == 1        # Fairlead tension critical event
    case_str = "MaxFair"
elseif CET == 2    # Pitch critical event
    case_str = "MaxPitch"
elseif CET == 3    # CoM extreme displacement event 
    case_str = "MaxCoM"
else                # Response to extreme wave event
    case_str = "MaxWave"
end

Eventpath = joinpath(Decpath,case_str,"EV$evID")
fid_res = joinpath(Eventpath,"ERGEEs")  
fid_1st = joinpath(Eventpath,"event_lin") # Path to event file of 1st order elevation
fpar = joinpath(Decpath,"sim_pars")       # Simulation parameters file path

make_dirs(1, fid_res)

#############################################################################################
# Module specific inputs
## Read simulation parameters from file
cont = parse_fxw(fpar, 1)  
Hₛ, Tₚ = cont[1], cont[2]
Tcut = 1/fcut

frec, ftrunc = WAVEGEM.ERGEEflags 
fcˡᵖ, std_fac, MinPeakDist, ϵ, Nτ, dτ, Tlb, Tub = WAVEGEM.ERGEEsInp

#############################################################################################
# Pre-processing of wave event
## Read event surface elevation from file
cont = parse_fxw(fid_1st, 0)

tᵢ = (cont[:,1] .- cont[1,1]) # initial time vector
ηᵢ = cont[:,2] # Surface elevation
Lᵢ = length(tᵢ)

## Shift zero time at highest peak
ηHP = findmax(ηᵢ)[1]   # η = η ./ ηHP
iHP = findmax(ηᵢ)[2]
t = tᵢ .- tᵢ[iHP]     

# Truncate event based on number of up-crossings before and after highest peak
iDᵤ = findall(diff(sign.(ηᵢ)) .== 2) # Up-crossings of surface elevation
LiDᵤ = length(iDᵤ)

istart, iend = Int(0), Int(0)
cnt = Int(iHP - minimum(abs.(iHP.-iDᵤ)))

if ftrunc
    # Select based on No of up-crossings before and after
    for i ∈ 1:LiDᵤ
        if iDᵤ[i] == cnt
            icnt = i
            global istart = iDᵤ[icnt-WAVEGEM.pNuc]
            global iend = iDᵤ[icnt+WAVEGEM.aNuc]
        end
    end
else
    # From 1st to last upcrossing
    global istart = iDᵤ[1]
    global iend = iDᵤ[LiDᵤ]
end

## Truncate event
t = t[istart:iend]
η = ηᵢ[istart:iend]
M = length(t);      Øᴹ = zeros(Float64,M) 
dt = (t[end]-t[1])/(M-1)

## Event spectral analysis and peak frequency
fr_η, mag_η, ϕ_η,_ = one_side_asp(η, t)
fᵉₚ = fr_η[findmax(mag_η)[2]]

#############################################################################################
# Original Envelope
## Hilbert transform and envelope of surface elevation
𝓗 = hilbert(η);        uᵢ = abs.(𝓗)
## Low-pass filtering of envelope
fₛˡᵖ = round(1/dt)
Ntaps = nextpow(2,fₛˡᵖ/fcˡᵖ)   # No of taps
u = low_pass_filter(uᵢ,fcˡᵖ,fₛˡᵖ,Ntaps)

plt_upass = plot(xlab=L"t~[s]", ylab=L"[m]", palette=[cb[11];cb[4];cb[4];cb[8];cb[8];cb[1];cb[1]])
plot!(plt_upass, t, u, lw=2, lab=L"u_{flt}")

Ø = Array{Float64}(undef,0)
T, A, tᶜ,i⁺ = [Ø[:] for _ = 1:4]

#############################################################################################
# 1st PASS
## Peak detection based on 2nd derivative of signal
MinPeakVal = std_fac*std(η) 
A₁ₚ, tᶜ₁ₚ, i⁺₁ₚ, uₜ, uₜₜ = peaks_max_ext(u,t, MinPeakVal, MinPeakDist,true)

## Initial condition for L based on ∂ₜ²g(tᶜ) = ∂ₜ²u(tᶜ)
N₁ₚ = length(tᶜ₁ₚ);     T₁ₚ = zeros(Float64,N₁ₚ)

for n ∈ 1:N₁ₚ
    i = i⁺₁ₚ[n]
    T₁ₚ[n] = 2π * sqrt(A₁ₚ[n] / abs(uₜₜ[i]))
end

G₁ₚ = sum_cos_fun(t, A₁ₚ, tᶜ₁ₚ, T₁ₚ) # Resulting regression
plot!(plt_upass, t, G₁ₚ, lw=2, lab=L"C_{1p}")

A = vcat(A,A₁ₚ)
T = vcat(T,T₁ₚ)
tᶜ = vcat(tᶜ,tᶜ₁ₚ)
i⁺ = vcat(i⁺,i⁺₁ₚ)

plt_etaCn = plot(t, η, xlab = "t [s]", ylab = "η [m]", lab=:false, lw=3, lc=:black, ls=:dot, legend=:outerbottom, legendcolumns=N₁ₚ)
η₁ₚ = zeros(Float64, M)

for n ∈ 1:N₁ₚ
# for n ∈ 1:1
    Cn = cos_envelope(t, 1, tᶜ₁ₚ[n], T₁ₚ[n])
    η₁ₚ .+= Cn.*η
    plot!(t, Cn.*η, lab = "η$(n)", lw=2, palette=:darkrainbow)
end

display(plt_etaCn)
plt_etaC = plot(t, η, xlab = "t [s]", ylab = "η [m]", lab=L"\eta(t)", lw=2, palette=[cb[11];cb[8]])
plot!(t, η₁ₚ, lab=L"\eta_{1p}(t)", lw=2)

FR, MAG, ang, df,_ = one_side_asp(η₁ₚ,t)
plot(FR,MAG, xlim=(0,fcut))

#############################################################################################
# 2nd PASS
u₁ₚ = low_pass_filter(u.-G₁ₚ,0.5*fcˡᵖ,fₛˡᵖ,Ntaps)
plot!(plt_upass, t, u₁ₚ, ls=:dot, lw=2, lab=L"u-C_{1p}")
display(plt_upass)

# # MinPeakVal = A₁ₚ[end] 
# MinPeakVal = minimum(u)
# A₂ₚ, tᶜ₂ₚ, i⁺₂ₚ, uₜ, uₜₜ = peaks_max_ext(u₁ₚ,t, MinPeakVal, MinPeakDist,true)

# ## Initial condition for L based on ∂ₜ²g(tᶜ) = ∂ₜ²u(tᶜ)
# N₂ₚ = length(tᶜ₂ₚ);     T₂ₚ = zeros(Float64,N₂ₚ)

# for n ∈ 1:N₂ₚ
#     i = i⁺₂ₚ[n]
#     T₂ₚ[n] = 2π * sqrt(A₂ₚ[n] / abs(uₜₜ[i]))
# end

# G₂ₚ = sum_cos_fun(t, A₂ₚ, tᶜ₂ₚ, T₂ₚ) # Resulting regression
# plot!(plt_upass, t, G₂ₚ, lw=2, lab=L"C_{2p}")

# A = vcat(A,A₂ₚ)
# T = vcat(T,T₂ₚ)
# tᶜ = vcat(tᶜ,tᶜ₂ₚ)
# i⁺ = vcat(i⁺,i⁺₂ₚ)

#############################################################################################
# # 3nd PASS
# u₂ₚ = low_pass_filter(u.- (G₁ₚ.+G₂ₚ),0.5*fcˡᵖ,fₛˡᵖ,Ntaps)
# plot!(plt_upass, t, u₂ₚ, ls=:dot, lw=2, lab=L"u-(C_{1p}+C_{2p})")
# display(plt_upass)

# MinPeakVal = A₂ₚ[end]
# A₃ₚ, tᶜ₃ₚ, i⁺₃ₚ, uₜ, uₜₜ = peaks_max_ext(u₂ₚ,t, MinPeakVal, MinPeakDist,true)

# ## Initial condition for L based on ∂ₜ²g(tᶜ) = ∂ₜ²u(tᶜ)
# N₃ₚ = length(tᶜ₃ₚ)     
# T₃ₚ = zeros(Float64,N₃ₚ)

# for n ∈ 1:N₃ₚ
#     i = i⁺₃ₚ[n]
#     T₃ₚ[n] = 2π * sqrt(A₃ₚ[n] / abs(uₜₜ[i]))
# end

# # Resulting regression of the envelope
# G₃ₚ = sum_cos_fun(t, A₃ₚ, tᶜ₃ₚ, T₃ₚ)

# plot!(t, G₃ₚ, lw=2, lab=L"C_{3p}")
# display(plt_upass)

# A = vcat(A,A₃ₚ)
# T = vcat(T,T₃ₚ)
# tᶜ = vcat(tᶜ,tᶜ₃ₚ)
# i⁺ = vcat(i⁺,i⁺₃ₚ)

#############################################################################################
# Perform the least squares fitting
N = length(tᶜ)

# Definition of the ODE's dLₘ 
τ = zeros(Float64,Nτ)
[τ[i] = (i-1)*dτ for i ∈ 2:Nτ]
println("τₑ = ", τ[end])
fun(τ,T) = dTdτ(τ,T, t, A, tᶜ,u, dτ)

# Solve optimization problem
Tₒₚₜ = RK4_nln_sys(τ,T,fun,Tlb,Tub,ϵ)

# Optimal values
Ø = Array{Float64}(undef,0)
Tₒ, Aₒ, tᶜₒ = [Ø[:] for _ = 1:3]
i⁺ₒ = Array{Int64}(undef,0)
pltCONV = plot(palette=:darkrainbow)

for n ∈ 1:N
    plot!(pltCONV, Tₒₚₜ[2][:,n], xlab = "Iteration",  ylab = L"T_o^i [s]", xscale=:log10, lab = "To[$(n)]", lw=2, legend=:outerbottom, legendcolumns=N)
    if Tₒₚₜ[1][n] > Tcut
        push!(Tₒ, Tₒₚₜ[1][n])
        push!(Aₒ, A[n])
        push!(tᶜₒ, tᶜ[n])
        push!(i⁺ₒ,i⁺[n])
    end
end

# Calculate phase information for the focused wave groups
lenT = length(Tₒ)
β̃ = zeros(Float64, lenT)
ϕlb = -π
ϕub = π
plt_ϕ_conv = plot(palette=:darkrainbow)
τ2 = zeros(Float64,1000)
dτ2 = 1e-1
[τ2[i] = (i-1)*dτ2 for i ∈ 2:1000]

for n ∈ 1:lenT
    ϕ₀ = 0
    function opt_fun(τ2, ϕ₀)
        return dϕdτ(ϕ₀, τ2, dτ2, t, η, Aₒ[n], tᶜₒ[n], Tₒ[n])
    end
    # Solve optimization problem
    println("$n: Starting phase angle optimisation.")
    ϕₒₚₜ = RK4_1V(τ2,ϕ₀,opt_fun,ϕlb,ϕub,ϵ)
    β̃[n] = ϕₒₚₜ[1]
    plot!(plt_ϕ_conv, ϕₒₚₜ[2], xlab = "Iteration",  ylab = L"\tilde{\beta}^i [s]", xscale=:log10, lab = "β̃[$(n)]", lw=2, legend=:outerbottom, legendcolumns=N)
end
display(plt_ϕ_conv)
#############################################################################################
# Resulting regression of the envelope
G = sum_cos_fun(t, Aₒ, tᶜₒ, Tₒ)

# Propagation of resulting WGs
θ = angle.(𝓗)       # θ = ϕ-ωt
eθ = exp.(1im*θ)     # exp(iθ) = exp(-iωt)*exp(iϕ)
# ηₜ = G.*eθ

## Instantaneous frequency
ωᴴ = zeros(Float64, M)
θᵤ = unwrap(θ)
for i ∈ 2:M-1
    ωᴴ[i] = (θᵤ[i+1] - θᵤ[i-1]) / (t[i+1]-t[i-1])
end

frH, mgH, angH, _,_ = one_side_asp(ωᴴ,t)

ω̅ᵢₙₛₜ = mean(ωᴴ)
expωᴴ = exp.(-1im*ω̅ᵢₙₛₜ*t)
expϕ = eθ ./ expωᴴ 
ϕᴴ = real(-1im*log.(expϕ))
ϕᴴ = unwrap(ϕᴴ)

phi_fit = linear_fit(t,ϕᴴ)
ωᶠⁱᵗ = phi_fit[2]    # ϕ = ω⁺*t + β
βᶠⁱᵗ = phi_fit[1]
ω̃ᴴ = ωᶠⁱᵗ - ω̅ᵢₙₛₜ

# plot(t, θᵤ)
# plot(t,θᵤ .- ω̃ᴴ.*(t.-t[1]))
# plot!([t[i⁺ₒ[1]]],[(θᵤ .- ω̃ᴴ.*(t.-t[1]))[i⁺ₒ[1]]], seriestype=:scatter)

ωₒ = 2π ./ Tₒ
ωᵢ = zeros(Float64, lenT)
βᵢ = zeros(Float64, lenT)
βₒ = zeros(Float64, lenT)

# for n ∈ 1:lenT
#     Trng = Int(round(Tₒ[n]/2/dt)+1)
#     thi_fit = linear_fit(t[i⁺ₒ[n]-Trng:i⁺ₒ[n]+Trng],θᵤ[i⁺ₒ[n]-Trng:i⁺ₒ[n]+Trng])
#     ωᵢ[n] = thi_fit[2]    
#     # βᵢ[n] = thi_fit[1]
#     βᵢ[n] = thi_fit[1].-(θᵤ .- ωᵢ[n]*(t.-t[1]))[i⁺ₒ[n]]
# end

for n ∈ 1:lenT
    eϕᵢ = eθ .* exp.(1im*ωₒ[n]*t)           # exp(iϕ) = exp(iθ)/exp(-iωt) = exp(iθ)*exp(iωt)
    ϕᵢ = real(-1im*log.(eϕᵢ))
    ϕᵢᵢ = unwrap(ϕᵢ)
    # ωᵢ[n] = (ϕᵢᵢ[end]-ϕᵢᵢ[1])/(t[end]-t[1])
    local fit = linear_fit(t,ϕᵢᵢ)
    ωᵢ[n] = fit[2]    # ϕ = ω⁺*t + β
    βᵢ[n] = fit[1]

    nᵦ = Int(round((tᶜₒ[n]-t[1])/dt + 1))
    βₒ[n] = ϕᵢᵢ[nᵦ]
    # βₒ[n] = ωᵢ[n]*tᶜₒ[n]+βᵢ[n]
end

ω̃ = (ωᵢ.-ωₒ)[1]
# β̃ = (βᵢ.-βₒ)

# ω̃ = ω̃ᴴ
# β̃ = βᵢ[:] .- βᶠⁱᵗ

eωt = sum(exp.(-1im*ωₒ[n]*t) for n ∈ 1:lenT)    # exp(-iωt) = ∑exp(-iωₙt)
# eωt = eωt ./ maximum(real(eωt))
ωt = unwrap(real(-1im*log.(eωt)))
f⁺ᵢ = ωᵢ/2/π
T⁺ᵢ = 1/f⁺ᵢ

eϕ = eθ ./ eωt
ϕ = real(-1im*log.(eϕ))
fit = linear_fit(t,unwrap(ϕ))
ω⁺ = fit[2]    # ϕ = ω⁺*t + β ≡ mean(ωᵢ)
β = fit[1]     # ≡ mean(βᵢ)
f⁺ = ω⁺/2/π
T⁺ = 1/f⁺

eϕ̃ = exp.(1im*(ω⁺*t .+ β))
eθ̃ = exp.(1im*(ω̃*t .+ β̃[1]))
# eθ̃ = exp.(1im*(ω⁺*t .+ β)) .* exp.(1im*ωt)
# eθ̃ = exp.(1im*(ω⁺*t .+ β)) .* eωt
# ηₜ = G.*real(eθ̃)
ηₜ = G.*real.(exp.(1im*(ω̃ᴴ*t.+βᶠⁱᵗ)))

#############################################################################################
# Up- and down-crossings
iDue = findall(diff(sign.(u.-MinPeakVal)) .== 2) # Up-crossings of envelope
iDde = findall(diff(sign.(u.-MinPeakVal)) .== -2) # Down-crossings of envelope

TIE, TDE, Tz = [0], [0], 0
if length(iDue) > 1
    TIE = [abs(t[iDue[i]] - t[iDue[i+1]]) for i ∈ 1:length(iDue)-1]
    TDE = [abs(t[iDue[i]] - t[iDde[i]]) for i ∈ 1:length(iDue)]
    Tz = mean(TIE)
else
    Tz = TIE
end
TD = (t[end]-t[1])

#############################################################################################
# Normalization
ωₚ = 2π/Tₚ
Ω = ω̃/ωₚ;      ω̅⁺ = ω⁺/ωₚ;      ω̅ᵢ = ωᵢ./ωₚ
G̅ = G ./ maximum(u)
t̅ = t ./ Tₚ
T̅z = Tz / Tₚ    
T̅IE = TIE ./ Tₚ;   T̅DE = TDE ./ Tₚ
T̅ₒ = Tₒ ./ Tₚ;     A̅ₒ = Aₒ ./ Hₛ;     t̅ᶜ = tᶜₒ ./ Tₚ

t̅ₘ = zeros(Float64, lenT)   # Peak times based on envelope intervals (from up-crossings)
t̅ₘ[1] = -T̅IE[1]
if length(TIE) > 1
    for n ∈ 1:length(TIE)-1
        t̅ₘ[n+1] = t̅ₘ[n] + T̅IE[n]
    end
end

#############################################################################################
# Propagation of individual EWGs
TOT = zeros(ComplexF64, M)  # Total surface elevation
Nₛ = Int(nextpow(2,M)/2)
SP_TOT = zeros(Float64, Nₛ) # Total spectrum of propagated Gaussian EWGs

plt_gn = plot(palette=:darkrainbow)
pltEWG = plot(palette=:darkrainbow)
pltSPEC = plot(palette=:darkrainbow)

for n ∈ 1:lenT  
    # Propagated EWG - Focused WG
    # cₙ, ηᶜ, ηₙ, FR, MAG = recon_cos(0, A̅ₒ[n], t̅ᶜ[n], T̅ₒ[n], β̃[n], Hₛ, Tₚ, Ω, t)

    cₙ = cos_envelope(t, Aₒ[n], tᶜ[n], Tₒ[n])
    ηᶜⁿ = cₙ.*η
    FR, MAG, ang, df,_ = one_side_asp(ηᶜⁿ,t)
    FRₚ = FR[findmax(MAG)[2]]
    ω̃ₙ = 2π*FRₚ 
    ηᶜ = exp.(-1im * ω̃ₙ * t)
    FR, MAG, ang, df,_ = one_side_asp(real(cₙ.*ηᶜ),t)
    Sᵥ = 0.5/df .* MAG.^2
    ηₙ, η̂ = fcsd_wg(FR, Sᵥ, t, Aₒ[n], tᶜ[n], β̃[n])

    TOT[:] = TOT[:] .+ ηₙ
    SP_TOT[:] = SP_TOT[:] .+ MAG

    plot!(plt_gn, t̅*Tₚ, cₙ, xlab = "t [s]", ylab = "A [m]", lab = "g$(n)", lw=2, legend=:outerbottom, legendcolumns=lenT)
    plot!(pltEWG, t̅*Tₚ, real(ηₙ), xlab = "t [s]", ylab = "η [m]", lab = "η$(n)", lw=2, legend=:outerbottom, legendcolumns=lenT)
    plot!(pltSPEC, FR, MAG, xlab = L"f [Hz]", ylab = L"A [m^2 s]", lab = "g$(n)", lw=2, legend=:outerbottom, legendcolumns=lenT)                            

    fid_EWG = joinpath(fid_res,"EWG_$n") # File name
    open(fid_EWG, "w")
    # writedlm(fid_EWG, [round.(t*1e6)./1e6 round.(cₙ*1e6)./1e6 round.(real(ηₙ*1e6))./1e6 round.(angle.(ηₙ)*1e6)./1e6], '\t')
    writedlm(fid_EWG, [round.(t*1e6)./1e6 round.(cₙ*1e6)./1e6 round.(ηₙ*1e6)./1e6], '\t')
end

#############################################################################################
# PLOTS
# Signal and initial envelope
plt_sigenv = plot(xlab=L"t~[s]", ylab=L"[m]", palette=[cb[11];cb[4];cb[8]])
plot!(t, [η uᵢ], lab=[L"η(t)" L"u(t)"], lw=[2 2])
plot!(t, MinPeakVal*ones(Int,M), lab="$std_fac std(η)", line=:dash)

# Filtered vs initial envelope
plt_env = plot(xlab=L"t~[s]", ylab=L"[m]", palette=[cb[11];cb[4];cb[8]])
plot!(t, [uᵢ u], lab=[L"u(t)" L"u_{flt}(t)"], lw=[2 2], line=[:solid :dashdot])
# plot!(t, [uᵢ uᵢᵢ u], lab=[L"u(t)" L"u_{ii}(t)" L"u_{flt}(t)"], lw=[2 2 2], line=[:solid :solid :solid])
# plot!(t, std_fac_u*std(uᵢᵢ)*ones(Int,M), lab="$std_fac_u std(u)", line=:dash)
plot!(t, MinPeakVal*ones(Int,M), lab="$std_fac std(η)", line=:dash)
# plot!(t, MinPeakVal*ones(Int,M), lab=L"H_s/2", line=:dash)

# Gaussian approximation against envelope and scatter plot of peaks
plt_G = plot(xlab = L"t~[s]", ylab = L"[m]", palette=[cb[4];cb[8];cb[11];cb[1]], legend=:outertop, legendcolumns=4)
plot!(t, [u real(G)], lab = [L"u_{flt}(t)" L"G(t)"], lw=[2 2])
plot!(t, MinPeakVal*ones(Int,M), lab="$std_fac std(η)", line=:dash)
# plot!(t, MinPeakVal*ones(Int,M), lab=L"H_s/2", line=:dash)
plot!(tᶜ, A, seriestype=:scatter, ms=2, mc=:red, lab = "Peaks")

# Plot EWGs
# plot!(pltEWG, t, η, lab = L"\eta(t)",lw=2, line=:dot)
plot!(pltSPEC, xlim=(0,fcut))

# Plot original and reconstructed signals
plt_eta0 = plot(xlab=L"t~[s]", ylab=L"\eta ~[m]", palette=[cb[11];cb[4]]) 
plot!(t, η, lab = L"\eta(t)",lw=2)
plot!(t, real(ηₜ), lab=L"\eta_G(t)", lw=2, line=:dot)

plt_eta1 = plot(xlab=L"t~[s]", ylab=L"\eta ~[m]", palette=[cb[11];cb[8];cb[4]]) 
plot!(t,η, lab = L"\eta(t)",lw=2)
plot!(t̅*Tₚ, real(TOT), lab = L"\sum EWGs", lw=2, line=:dot)

plt_eta2 = plot(xlab=L"t~[s]", ylab=L"\eta ~[m]", palette=[cb[4];cb[8]]) 
plot!(t, real(ηₜ), lab=L"\eta_G(t)", lw=2, line=:dot)
plot!(t̅*Tₚ, real(TOT), lab = L"\sum EWGs", lw=2)

# Spectra of resulting signals
plt_spec = plot(palette=[cb[11];cb[4];cb[8];cb[1]], legend=:topright)
plot!(fr_η, mag_η, xlab = "f [Hz]", ylab = L"A [m^2 s]", lab = "Original", lw=2)
freq, mag, _ = one_side_asp(real(ηₜ), t)
plot!(freq, mag, xlab = "f [Hz]", ylab = L"A [m^2 s]", lab = L"\eta_{new}", lw=2)
freq, mag, _ = one_side_asp(real(TOT), t̅*Tₚ)
plot!(freq, mag, xlab = "f [Hz]", ylab = L"A [m^2 s]", lab = "Sum", lw=2, line=:dot)
plot!(freq, SP_TOT, xlab = "f [Hz]", ylab = L"A [m^2 s]", lab = "SP_TOT", lw=2, line=:dashdot)
plot!(xlim=(0,fcut))

# Plot the group parameters in ascending order
plt_pars = plot(xlab = L"T_o~[s]", ylab = L"A_o~[m]")
plot!(Tₒ, Aₒ, seriestype=:scatter, ms=2, mc=:red, lab = "Group parameters (sorted)")

# Normalized envelope
plt_G̅ = plot(t̅, G̅)
plot!(plt_G̅, xlab=L"t/T_p~[-]", ylab=L"\overline{G} = G/u_{max}~[-]")

plt_ang_un = plot(xlab=L"t/T_p", ylab=L"\angle ~[rad]", palette=[cb[11];cb[4];cb[8]])
plot!(plt_ang_un, t̅, θᵤ, lab=L"\theta (t)", lw=2)
plot!(plt_ang_un, t̅, ω⁺*t .+ β .+ ωt, lab=L"\theta_{cal} (t)", lw=2)
plot!(plt_ang_un, t̅, ω⁺*t .+ β, lab=L"\phi_{cal} (t)", line=:dash)
plot!(plt_ang_un, t̅, -ωt, lab=L"ωt_{cal} (t)", line=:dash)

plt_ang = plot(xlab=L"t/T_p", ylab="Temporal term ~[-]", palette=[cb[11];cb[4];cb[8]])
plot!(plt_ang, t̅, real(eθ), lab=L"Re\{e^{\theta (t)}\}", lw=2)
plot!(plt_ang, t̅, real(eθ̃), lab=L"Re\{e^{\theta_{cal} (t)}\}", lw=2)
plot!(plt_ang, t̅, real(eϕ̃), lab=L"Re\{e^{\phi_{cal} (t)}\}", line=:dash)
plot!(plt_ang, t̅, real(exp.(1im*ωt)), lab=L"Re\{e^{ωt_{cal} (t)}\}", line=:dash)

plot!(pltCONV,xlim=(1e1,1e5))

# Display plots
display(plt_sigenv)
display(plt_env)
display(plt_G)
display(plt_gn)
display(pltEWG)
display(pltSPEC)
display(plt_eta0)
display(plt_eta1)
display(plt_eta2)
display(plt_spec)
display(plt_pars)
display(plt_G̅)
display(plt_ang_un)
display(plt_ang)
display(pltCONV)

etaG = zeros(Float64, Lᵢ)
etaG[istart:iend] = real(ηₜ)[:]
plot(tᵢ, ηᵢ, lw=2, lab=L"\eta (t)")
# plot!(tᵢ,etaG, lw=2, lab=L"G (t)")

EWGsum = zeros(Float64, Lᵢ)
EWGsum[istart:iend] = real(TOT)[:]
display(plot!(tᵢ,EWGsum, lw=2, lab=L"\sum g_i (t)"))

ηTOT,_ = fcsd_wg(freq, SP_TOT, t, Aₒ[1], 0, β̃[1])
etaFCSD = zeros(Float64, Lᵢ)
etaFCSD[istart:iend] = ηTOT[:]
# display(plot!(tᵢ, etaFCSD, lw=2, lab="Focused wave"))

# Save figures
fid = joinpath(fid_res,"envelope")
savefig(plt_sigenv, fid*".svg");  savefig(plt_sigenv, fid*".png")
fid = joinpath(fid_res,"env_Ginterp")
savefig(plt_G, fid*".svg");  savefig(plt_G, fid*".png")
fid = joinpath(fid_res,"EWGs")
savefig(pltEWG, fid*".svg");    savefig(pltEWG, fid*".png")
fid = joinpath(fid_res,"new_sig_comp")
savefig(plt_eta0, fid*".svg");   savefig(plt_eta0, fid*".png")
fid = joinpath(fid_res,"EWGpars")
savefig(plt_pars, fid*".svg");   savefig(plt_pars, fid*".png")

#############################################################################################
if frec
    # Write results in text files
    t = round.(t*1e6)./1e6
    ηₜ = round.(ηₜ*1e6)./1e6
    TOT = round.(TOT*1e6)./1e6
    tᶜₒ = round.(tᶜₒ*1e6)./1e6
    Aₒ = round.(Aₒ*1e6)./1e6
    Tₒ = round.(Tₒ*1e6)./1e6

    fid = joinpath(fid_res,"etaG")
    open(fid, "w")
    writedlm(fid, [tᵢ etaG], '\t')
    # writedlm(fid, [t real(ηₜ) angle.(ηₜ)], '\t')

    fid = joinpath(fid_res,"EWGsum")
    open(fid, "w")
    writedlm(fid, [tᵢ EWGsum], '\t')
    # writedlm(fid, [t real(TOT) angle.(TOT)], '\t')

    fid = joinpath(fid_res,"etaFCSD")
    open(fid, "w")
    writedlm(fid, [tᵢ etaFCSD], '\t')

    fid = joinpath(fid_res,"EWGpars")
    head = ["tᶜₒ [s]" "Tₒ [s]" "Aₒ [m]"]
    open(fid, "w")
    writedlm(fid, [head; tᶜₒ Tₒ Aₒ], '\t')    

    fid = joinpath(fid_res,"EWG_norm_pars")
    # head = ["t̅ᶜ [-]" "T̅ₒ [-]" "A̅ₒ [-]" "βᵢ [rad]" "ω̅ᵢ [-]" "T̅DE [-]" "t̅ₘ"]
    head = ["t̅ᶜ [-]" "T̅ₒ [-]" "A̅ₒ [-]" "β̃ [rad]" "ω̅ᵢ [-]" "T̅ₛ" "T̅ₕ" "T̅ₚ"]
    open(fid, "w")
    # row = round.([t̅ᶜ T̅ₒ A̅ₒ β̃ ω̅ᵢ T̅DE t̅ₘ]*1e6)./1e6
    row = round.([t̅ᶜ T̅ₒ A̅ₒ β̃ ω̅ᵢ Tₒ./T₀ₛ Tₒ./T₀ₕ Tₒ./T₀ₚ]*1e6)./1e6
    writedlm(fid, [head; row], '\t')

    fid = joinpath(fid_res,"G_pars")
    head = ["Hₛ [m]" "Tₚ [s]" "Ω [-]" "β [rad]" "$std_fac*σₙ" "ηₘₐₓ [m]" "uₘₐₓ [m]" "t̅ₑᵥ [-]" "ω̅⁺ [-]" "T̅z [-]"]
    open(fid, "w")
    row = round.([Hₛ Tₚ Ω β MinPeakVal ηHP maximum(u) t̅[end]-t̅[1] ω̅⁺ T̅z]*1e6)./1e6
    writedlm(fid, [head; row], '\t')
end

end