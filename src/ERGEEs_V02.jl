module ERGEEs_V02
# Load necessary modules
using Plots, PGFPlotsX, LaTeXStrings, LinearAlgebra, DelimitedFiles
using FFTW.AbstractFFTs,  DSP, BSplineKit
using Statistics: std, mean, var
using Polynomials
import Polynomials: fit as polyfit
import ColorSchemes.darkrainbow

# Include necessary scripts for functions
include("WAVEGEM.jl")
import .WAVEGEM
include("func/text_process.jl"); include("func/signal_processing.jl")
include("func/peak_detect.jl");  include("func/runge_kutta.jl")
include("func/gausgress.jl");  include("func/directories.jl")
include("func/wave_theory.jl");  include("func/jonswap.jl")

# Set up pgfplots
push!(PGFPlotsX.CUSTOM_PREAMBLE, "\\usepackage{amsmath}")
pgfplotsx()
default(
    size = (630, 540),
    titlefontsize = 11,
    guidefontsize = 11,
    tickfontsize = 10,
    legendfontsize = 10,
    legendposition =:topright,
    fontfamily = "serif"
)
cb = darkrainbow

#############################################################################################
# Global variables
ρ, g, _, d, _, _, _, fcut = WAVEGEM.GlobInp0
T₀ₛ, T₀ₕ, T₀ₚ = WAVEGEM.FOWT[:]
CET = WAVEGEM.CET
evID = WAVEGEM.evID
## IO directories
Parent, _, _, _, _, _, _, _, Decpath, _ = WAVEGEM.GlobPaths   # If called from WAVEGEM
# evID, Parent, Decpath = Main.evID, Main.Parent, Main.Decpath    # If called from BatchERGEEs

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
fid_res = joinpath(Eventpath,"ERGEEs_V02")  
fid_1st = joinpath(Eventpath,"event_lin") # Path to event file of 1st order elevation
fpar = joinpath(Decpath,"sim_pars")       # Simulation parameters file path

make_dirs(1, fid_res)

#############################################################################################
# Module specific inputs
## Read simulation parameters from file
cont = parse_fxw(fpar, 1)  
Hₛ, Tₚ = cont[1], cont[2]
Tcut = 1/fcut
ωₚ = 2π/Tₚ

frec, ftrunc = WAVEGEM.ERGEEflags 
fcˡᵖ, std_fac, MinPeakDist, ϵ, Nτ, dτ, Tlb, Tub = WAVEGEM.ERGEEsInp

#############################################################################################
# Pre-processing of wave event
select_stmt = SQLite.Stmt(db, "SELECT time, elev FROM lin_elev WHERE run_id = ? AND local_id = ?")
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
uᵢ, θ, ωᴴ, ω̅ᵢₙₛₜ,_ = inst_freq_extra(η,t)

## Low-pass filtering of envelope
fₛˡᵖ = round(1/dt)
Ntaps = nextpow(2,fₛˡᵖ/fcˡᵖ)   # No of taps
u = low_pass_filter(uᵢ,fcˡᵖ,fₛˡᵖ,Ntaps)

plt_upass = plot(xlab=L"t~[s]", ylab=L"[m]", palette=[cb[11];cb[4];cb[4];cb[8];cb[8];cb[1];cb[1]])
plot!(plt_upass, t, u, lw=2, lab=L"u_{flt}")

Ø = Array{Float64}(undef,0)
Aₒ, Tₒ, tᶜₒ, i⁺ₒ = [Ø[:] for _ = 1:4]

#############################################################################################
# 1st PASS
## Peak detection based on 2nd derivative of signal (the "true" argument sorts in descending order based on A)
MinPeakVal = std_fac*std(η) 
A, tᶜ, i⁺,_, uₜₜ = peaks_max_ext(u,t, MinPeakVal, MinPeakDist,true)

## Initial condition for T based on ∂ₜ²g(tᶜ) = ∂ₜ²u(tᶜ)
T = sqrt.(2*A./abs.(uₜₜ[i⁺]))  

## Perform the least squares fitting of the envelope
T₁ₚ, A₁ₚ, tᶜ₁ₚ, i⁺₁ₚ, G₁ₚ, Lᵢₜₑᵣ, pltCONV = regress_gauss_fun(t,u,A,tᶜ,T,i⁺,Nτ,dτ,Tlb,Tub,ϵ)

G₁ₚ = gauss_fun(t, A₁ₚ, tᶜ₁ₚ, T₁ₚ) # Resulting regression
plot!(plt_upass, t, G₁ₚ, lw=2, lab=L"G_{1p}")

# Compute remainder envelope
u₁ₚ = low_pass_filter(u.-G₁ₚ,0.5*fcˡᵖ,fₛˡᵖ,Ntaps)
plot!(plt_upass, t, u₁ₚ, ls=:dot, lw=2, lab=L"u-G_{1p}")

#############################################################################################
# 2nd PASS
## Check if a 2nd pass is needed
A₂ₚ, T₂ₚ, tᶜ₂ₚ, i⁺₂ₚ = [Ø[:] for _ = 1:4]
# L, _ = maxima(u₁ₚ,t, A₁ₚ[end])    # Option 1: 2nd pass MinPeakValue = A₁ₚ[end]
L, _ = maxima(u₁ₚ,t, minimum(u))    # Option 2: 2nd pass MinPeakValue = minimum(u)

if L > 0
    ## Peak detection based on 2nd derivative of signal (the "true" argument sorts in descending order based on A)
    # A₂ₚ, tᶜ₂ₚ, i⁺₂ₚ, _, uₜₜ = peaks_max_ext(u₁ₚ,t, A₁ₚ[end], MinPeakDist,true)
    A₂ₚ, tᶜ₂ₚ, i⁺₂ₚ, _, uₜₜ = peaks_max_ext(u₁ₚ,t, minimum(u), MinPeakDist,true)
    
    ## Initial condition for T based on ∂ₜ²g(tᶜ) = ∂ₜ²u(tᶜ)
    T₂ₚ = sqrt.(2*A₂ₚ ./ abs.(uₜₜ[i⁺₂ₚ]))

    G₂ₚ = gauss_fun(t, A₂ₚ, tᶜ₂ₚ, T₂ₚ) # Resulting regression
    plot!(plt_upass, t, G₂ₚ, lw=2, lab=L"G_{2p}")

    A = vcat(A₁ₚ, A₂ₚ)
    T = vcat(T₁ₚ,T₂ₚ)
    tᶜ = vcat(tᶜ₁ₚ,tᶜ₂ₚ)
    i⁺ = vcat(i⁺₁ₚ,i⁺₂ₚ)

    ## Perform the least squares fitting of the envelope
    Tₒ, Aₒ, tᶜₒ, i⁺ₒ, G, L²ᵢₜₑᵣ, pltCONV = regress_gauss_fun(t,u,A,tᶜ,T,i⁺,Nτ,dτ,Tlb,Tub,ϵ)
else
    G, Tₒ, Aₒ, tᶜₒ, i⁺ₒ = G₁ₚ, T₁ₚ[:], A₁ₚ[:], tᶜ₁ₚ[:], i⁺₁ₚ[:]
end
MSEᵤ = sum((u.-G).^2) / length(t)
NMSEᵤ = MSEᵤ/var(u)
println("NMSEᵤ: $(NMSEᵤ)")

#############################################################################################
# Calculate phase information for the focused wave groups
lenT = length(Tₒ)
ϕ̃ₙ = zeros(Float64, lenT)
plt_ϕ_conv = plot(palette=:darkrainbow)

ϕlb = -π
ϕub = π
dτ2 = 1e-0
τ2 = zeros(Float64,1000)
[τ2[i] = (i-1)*dτ2 for i ∈ 2:1000]

for n ∈ 1:lenT
    ϕ₀ = 0
    # Maximisation of Cosine Similarity
    function opt_fun(τ2, ϕ₀)
        return dCSdϕ(ϕ₀, τ2, dτ2, t, η, Aₒ[n], tᶜₒ[n], Tₒ[n])
    end

    ## Solve optimization problem
    println("$n: Starting phase angle optimisation.")
    ϕₒₚₜ = RK4_1V(τ2,ϕ₀,opt_fun,ϕlb,ϕub,1e-3)
    ϕ̃ₙ[n] = ϕₒₚₜ[1]

    plot!(plt_ϕ_conv, ϕₒₚₜ[2], xlab = "Iteration",  ylab = L"\mathrm{\tilde{\phi}_n^i ~[rad]}", lab = latexstring(raw"\tilde{\phi}"*"_{$(n)}"), 
            lw=2, legend=:outerright, legendcolumns=1)
end

#############################################################################################
# Linear fit of Hilbert angle
th_fit = polyfit(t,unwrap(θ), 1)
ω̃ = th_fit.coeffs[2]  # slope   
ϕ̃ = th_fit.coeffs[1]  # intercept

ηᴴ = G.*real.(exp.(1im*(ω̃*t.+ϕ̃)))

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
# Propagation of individual EWGs
ηᵣ = zeros(Float64, M)  # Reconstructed surface elevation
Nₛ = Int(nextpow(2,M)/2)
ω̃ₙ = zeros(Float64, lenT)

plt_gn = plot(xlab = "t [s]", ylab = "A [m]", palette=:darkrainbow)
plot!(t, [u real(G)], lab = [L"u(t)" L"G(t)"], lw=[2 2], ls=[:solid :dot], lc=[:grey :grey])
plot!(tᶜ, A, seriestype=:scatter, ms=3, mc=:red, lab="Peaks")

pltEWG = plot(xlab = "t [s]", ylab = "η [m]", palette=:darkrainbow)
pltSPEC = plot(xlab = "f [Hz]", ylab = "A [m]", xlim=(0,fcut), palette=:darkrainbow)
plt_IWG = plot(title="Isolation of Wave Groups", xlab = "t [s]", ylab = "η [m]", palette=:darkrainbow)

for n ∈ 1:lenT  
    # Propagated Focused WGs
    gₙ = gauss_envelope(t, 1, tᶜₒ[n], Tₒ[n])
    ηᶜⁿ = gₙ.*η
    FR, MAG, ang, df,_ = one_side_asp(ηᶜⁿ,t)
    FRₚ = FR[findmax(MAG)[2]]
    ω̃ₙ[n] = 2π*FRₚ 
    ηᶜ = exp.(-1im * ω̃ₙ[n] * t)
    gₙ = gauss_envelope(t, Aₒ[n], tᶜₒ[n], Tₒ[n])
    FR, MAG, ang, df,_ = one_side_asp(real(gₙ.*ηᶜ),t)
    ηₙ, η̂ = fcsd_wg(FR, MAG, t, Aₒ[n], tᶜₒ[n], ϕ̃ₙ[n])
    
    ηᵣ[:] = ηᵣ[:] .+ ηₙ

    plot!(plt_gn, t, gₙ, lab = latexstring("g_{$(n)}"), lw=1.5, legend=:outerright, legendcolumns=1)
    plot!(pltEWG, t, ηₙ, lab = latexstring(raw"\eta"*"_{$(n)}"), lw=2, legend=:outerright, legendcolumns=1)
    plot!(pltSPEC, FR, MAG, lab = latexstring("g_{$(n)}"), lw=2, legend=:outerright, legendcolumns=1)
    plot!(plt_IWG,t,ηᶜⁿ, lw=2, lab = latexstring(raw"\eta"*"_{$(n)}"))
end
# Spectral analysis of reconstructed surface elevation
FRᵣ, Sᵣ, ϕᵣ, _ = one_side_asp(ηᵣ, t)

plot!(plt_IWG,t,η, lc=:gray, ls=:dot, lw=2, lab=L"\eta")
display(plt_IWG)
# Shifted surface elevations (starting from 0 s)
etaG = zeros(Float64, Lᵢ)
etaG[istart:iend] = real(ηᴴ)[:]

EWGsum = zeros(Float64, Lᵢ)
EWGsum[istart:iend] = ηᵣ[:]

#############################################################################################
# Normalization
Ω = ω̃/ωₚ;   Ωₙ = ω̃ₙ./ωₚ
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
# PLOTS
# Signal and initial envelope
plt_sigenv = plot(xlab=L"t~[s]", ylab=L"[m]", palette=[cb[11];cb[4]])
plot!(t, [η uᵢ], lab=[L"η(t)" L"u(t)"], lw=[2 3])

plt_etaH = plot(xlab=L"t~[s]", ylab=L"\eta ~[m]", palette=[cb[11];cb[8];cb[4]]) 
plot!(t,η, lab = L"\eta(t)",lw=3)
plot!(t, ηᵣ, lab = L"\sum \eta_n", lw=2)
plot!(t, ηᴴ, lab = L"\eta^H", lw=2)

plt_ang_un = plot(xlab=L"t/T_p", ylab=L"\angle ~[rad]", palette=[cb[11];cb[4];cb[8]])
plot!(plt_ang_un, t̅, unwrap(θ), lab=L"\theta (t)", lw=2)
plot!(plt_ang_un, t̅, ω̃*t .+ ϕ̃, lab=L"\tilde{\theta} (t)", lw=2)

# Filtered vs initial envelope
plt_env = plot(xlab=L"t~[s]", ylab=L"[m]", palette=[cb[4];cb[8]])
plot!(t, [uᵢ u], lab=[L"u(t)" L"u_{flt}(t)"], lw=[3 2])

# Gaussian approximation against envelope and scatter plot of peaks
plt_G = plot(xlab = L"t~[s]", ylab = L"[m]", palette=[cb[4];cb[8];cb[11];cb[1]], legend=:outertop, legendcolumns=4)
plot!(t, [u G], lab = [L"u_{flt}(t)" L"G(t)"], lw=[2 2])
plot!(tᶜ₁ₚ, A₁ₚ, seriestype=:scatter, ms=3, lab = "Pass 1")
if maximum(u₁ₚ) > minimum(u)
    plot!(tᶜ₂ₚ, A₂ₚ, seriestype=:scatter, ms=3, lab = "Pass 2")
end

# plot!(pltSPEC, xlim=(0,fcut))

# Plot original and reconstructed signals
plt_eta1 = plot(xlab=L"t~[s]", ylab=L"\eta ~[m]", palette=[cb[11];cb[8]]) 
plot!(t,η, lab = L"\eta(t)",lw=2)
plot!(t̅*Tₚ, ηᵣ, lab = L"\sum \eta_n", lw=2)

# Spectra of resulting signals
plt_spec = plot(palette=[cb[11];cb[4];cb[8];cb[1]], legend=:topright)
plot!(fr_η, mag_η, xlab = "f [Hz]", ylab = L"A [m^2 s]", lab = L"\mathrm{S(\eta)}", lw=2)
plot!(FRᵣ, Sᵣ, xlab = "f [Hz]", ylab = L"A [m]", lab = L"\mathrm{S(\sum \eta_n)}", lw=2, line=:dot)
plot!(xlim=(0,fcut))

# Plot GEE parameters
plt_pars_TA = plot(xlab = L"\mathrm{T_{opt}~[s]}", ylab = L"\mathrm{A~[m]}")
plot!(Tₒ, Aₒ, seriestype=:scatter, ms=5, mc=:red, lab=:false)

plt_pars_Tomn = plot(xlab = L"\mathrm{T_{opt}~[s]}", ylab = L"\mathrm{2\pi/\tilde{\omega}_n~[s]}")
plot!(Tₒ, 2π./ω̃ₙ, seriestype=:scatter, ms=5, mc=:red, lab=:false)
plot!(Tₒ, 2π/ω̃*ones(Float64,lenT), ls=:dot, lab=:false)

# test = ϕ̃ .+ (ω̃ .- 2π./Tₒ).*tᶜₒ
# test = mod.(test .+ π, 2π) .- π
ϕ̃ = mod.(ϕ̃ .+ π, 2π) .- π
plt_pars_beta = plot(xlab = L"\mathrm{t~[s]}", ylab = L"\mathrm{\tilde{\phi}~[rad]}")
plot!(tᶜₒ,ϕ̃ₙ, seriestype=:scatter, ms=5, mc=:red, lab=:false)
plot!(tᶜₒ, ϕ̃*ones(Float64,lenT), ls=:dot, lab=:false)
# plot!(tᶜₒ,test, seriestype=:scatter, ms=5, mc=:blue, lab=:false)

plot!(pltCONV,xlim=(1e1,1e5))

# Display plots
PlotsToSave = [plt_gn pltEWG plt_eta1 pltCONV plt_ϕ_conv]
PlotNames = ["gees" "FWGs" "new_sig_comp" "Tn_conv" "phi_conv"]
SecondaryPlots = [plt_sigenv plt_upass plt_G plt_env plt_etaH pltSPEC plt_spec plt_ang_un plt_pars_TA plt_pars_Tomn plt_pars_beta]

for i ∈ PlotsToSave
    display(i)
end
# for i ∈ SecondaryPlots
#     display(i)
# end

# Save figures
for i ∈ 1:length(PlotsToSave)
    savefig(PlotsToSave[i],joinpath(fid_res,"$(PlotNames[i]).pdf"))
end

plt_a = plot(t̅, [η uᵢ], lab=[L"η(\overline{t})" L"u(\overline{t})"], lw=[2 3], xlab="", ylab=L"[m]", palette=[cb[11];cb[4]])
plt_b = plot(t̅, ωᴴ, xlab="", ylab=L"\omega_{\mathcal{H}} ~[rad/s]", lw=2, lab=:false, ylim=(0, maximum(ωᴴ)))

plt_d = plot(plt_gn, xlab="", leg=:false)
plt_e = plot(pltEWG, xlab="", leg=:false)
plt_f = plot(t̅, η, xlab=L"t/T_p", ylab=L"\eta ~[m]", lab=L"\eta(t)", palette=[cb[11];cb[8]], lw=2) 
plot!(t̅, ηᵣ, lab = L"\sum \eta_n", lw=2)

plt_not1 = plot(plt_a, plt_b, plt_f, layout=@layout [a;b;c])
savefig(plt_not1,joinpath(fid_res,"notation_1.svg"))
plt_not2 = plot(plt_d, plt_e, plt_f, layout=@layout [a;b;c])
savefig(plt_not2,joinpath(fid_res,"notation_2.svg"))

#############################################################################################
if frec
    # Write results in text files
    t = round.(t*1e6)./1e6
    ηᴴ = round.(ηᴴ*1e6)./1e6
    ηᵣ = round.(ηᵣ*1e6)./1e6
    tᶜₒ = round.(tᶜₒ*1e6)./1e6
    Aₒ = round.(Aₒ*1e6)./1e6
    Tₒ = round.(Tₒ*1e6)./1e6
    ω̃ₙ = round.(ω̃ₙ*1e6)./1e6
    ϕ̃ₙ = round.(ϕ̃ₙ*1e6)./1e6

    fid = joinpath(fid_res,"etaG")
    open(fid, "w")
    writedlm(fid, [tᵢ etaG], '\t')
    # writedlm(fid, [t real(ηᴴ) angle.(ηᴴ)], '\t')

    fid = joinpath(fid_res,"ReFoGWs")
    open(fid, "w")
    writedlm(fid, [tᵢ EWGsum], '\t')
    # writedlm(fid, [t real(ηᵣ) angle.(ηᵣ)], '\t')

    fid = joinpath(fid_res,"GEE_pars")
    head = ["tᶜₒ [s]" "Tₒ [s]" "Aₒ [m]" "ω̃ₙ [rad/s]" "ϕ̃ₙ [rad]"]
    open(fid, "w")
    writedlm(fid, [head; tᶜₒ Tₒ Aₒ ω̃ₙ ϕ̃ₙ], '\t')    

    fid = joinpath(fid_res,"GEE_norm_pars")
    head = ["t̅ᶜ [-]" "T̅ₒ [-]" "A̅ₒ [-]" "Ωₙ [-]" "ϕ̃ₙ [rad]"]
    open(fid, "w")
    row = round.([t̅ᶜ T̅ₒ A̅ₒ Ωₙ ϕ̃ₙ]*1e6)./1e6
    writedlm(fid, [head; row], '\t')

    fid = joinpath(fid_res,"G_pars")
    head = ["Hₛ [m]" "Tₚ [s]" "Ω [-]" "ϕ̃ [rad]" "$std_fac*σₙ" "ηₘₐₓ [m]" "uₘₐₓ [m]" "t̅ₑᵥ [-]" "T̅z [-]"]
    open(fid, "w")
    row = round.([Hₛ Tₚ Ω ϕ̃ MinPeakVal ηHP maximum(u) t̅[end]-t̅[1] T̅z]*1e6)./1e6
    writedlm(fid, [head; row], '\t')
end

export Lᵢₜₑᵣ
end