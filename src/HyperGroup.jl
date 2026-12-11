module HyperGroup
# Load necessary modules
using SpecialFunctions, LinearAlgebra, Statistics, FFTW, DSP, BSplineKit, Optim   # Low-level packages
using Distributions, StatsBase # Core data and stats packages
using Copulas, ExtremeStats, HypothesisTests, InformationMeasures # additional stats packages
# Plotting packages (Plots first, then backends, then extensions)
using LaTeXStrings, Plots, PGFPlotsX, StatsPlots  # Extensions for Plots
using DelimitedFiles, SQLite, DataFrames    # Database packages
import ColorSchemes.darkrainbow
import Polynomials: fit as pfit

# Plotting backend
gr(
    fontfamily = "Computer Modern", 
    titlefont  = (16, "New Century Schoolbook Bold"),
    guidefont  = 14,  
    tickfont   = 14,
    legendfont = 12
)

# # Set global defaults for PGFPlotsX
# push!(PGFPlotsX.CUSTOM_PREAMBLE, "\\usepackage{amsmath}")
# pgfplotsx()

# default(
#     size = (630, 540),
#     titlefontsize = 11,
#     guidefontsize = 11,
#     tickfontsize = 11,
#     legendfontsize = 10,
#     legend_position = :topright,
#     fontfamily = "serif"
# )
cb = darkrainbow

include("WAVEGEM.jl")
import .WAVEGEM
include("SingleRun.jl")     # selected case and run
import .SingleRun

# Include necessary scripts for functions
include("func/text_process.jl"); include("func/signal_processing.jl")
include("func/peak_detect.jl");  include("func/runge_kutta.jl")
include("func/fugees.jl");       include("func/directories.jl")
include("func/wave_theory.jl");  include("func/jonswap.jl")
include("func/stat_process.jl"); include("func/gausgress.jl")
include("func/SQLiteQueries.jl")

#############################################################################################
# Global Variables
fgee::Int = 1  # flag for GEEs - fgee=1 : 1st pass only, =2 : 2nd pass only, =12 : all GEEs
## Paths
case_id, _, rundir = SingleRun.GlobPaths[2:4]
OFASTpath = SingleRun.GlobPaths[end]
## Other
stats_path, gen_method, wout = SingleRun.HyperGroupInp[1:3]
ρ, g, _, _, Hₛⱼ, Tₚⱼ, γ, fᶜᵘᵗ = SingleRun.GlobInp0
Tₑ = WAVEGEM.Tₑ
T₀ₛ, T₀ₕ, T₀ₚ = WAVEGEM.FOWT[:]

Tᶜᵘᵗ = 1/fᶜᵘᵗ   # Cut-off period
ϵₛₛ = Hₛⱼ/Tₚⱼ^2 * 2π/g  # Effective steepness

# Some initialisations
Ø = Array{Float64}(undef,0)
Øᵃⁿʸ = Array{Any}(undef,0)
AllPlots = Øᵃⁿʸ[:]
plt_img_names = Array{String}(undef,0)

#############################################################################################
# Load the total, clean datasets
libpath = joinpath(pwd(),"library","SE")
tot_path = joinpath(libpath,"TotStatsV02","P$(fgee)")
allclean_db_path = joinpath(tot_path,"CleanDsets.db")
allergees_db_path = joinpath(tot_path,"ERGEEsStats.db")
log_file_path = joinpath(stats_path,"HyperGroup","logfile.txt")

GEE_dsets, CWE_dsets, Δt_dsets, Fmoor = read_combined_clean_db(allclean_db_path)

allA̅, allT̅, allT̅ᵣ, allT̅ₑ, allt̅ᶜ, allt̅ᶜᵣ,  allt̅ᶜₑ, allΩₙ, allϕₙ = [GEE_dsets[:,i] for i ∈ 1:9]
allΩ, allϕ̃, allΔT̅ₑᵥ, allN̅ᴳᴱᴱ, maxA̅ = [CWE_dsets[:,i] for i ∈ 1:5]
allΔt̅ᶜ, allΔt̅ᶜᵣ, allΔt̅ᶜₑ = [Δt_dsets[:,i] for i ∈ 1:3]
maxA̅ = maximum(allA̅);   maxT̅ᵣ = maximum(allT̅ᵣ) 

# Read Distribution parameters
dist2p_map = read_distributions(allergees_db_path)
GEV_vname, GEV_pars = read_GEV_distros(allergees_db_path)
tdist_map = read_TDist(allergees_db_path)

## Define fiitted distributions
# A̅_Fit = GeneralizedExtremeValue(GEV_pars[2,3],GEV_pars[2,2], GEV_pars[2,1])
t̅ᶜ_Fit = LocationScale(tdist_map["tc"][1],  tdist_map["tc"][2],  TDist(tdist_map["tc"][3]))
t̅ᶜᵣ_Fit = LocationScale(tdist_map["tcd"][1],  tdist_map["tcd"][2],  TDist(tdist_map["tcd"][3]))
t̅ᶜₑ_Fit = LocationScale(tdist_map["tce"][1],  tdist_map["tce"][2],  TDist(tdist_map["tce"][3]))

info = dist2p_map["A"]
A̅_Fit = string_to_distribution(info.distribution, info.par1, info.par2)
info = dist2p_map["Td"]
T̅ᵣ_Fit = string_to_distribution(info.distribution, info.par1, info.par2)
info = dist2p_map["Te"]
T̅ₑ_Fit = string_to_distribution(info.distribution, info.par1, info.par2)
info = dist2p_map["Om_n"]
Ωₙ_Fit = string_to_distribution(info.distribution, info.par1, info.par2)
info = dist2p_map["phi_n"]
ϕₙ_Fit = string_to_distribution(info.distribution, info.par1, info.par2)
info = dist2p_map["Om"]
Ω_Fit = string_to_distribution(info.distribution, info.par1, info.par2)
info = dist2p_map["phi_tld"]
ϕ̃_Fit = string_to_distribution(info.distribution, info.par1, info.par2)
info = dist2p_map["DTev"]
ΔTₑᵥ_Fit = string_to_distribution(info.distribution, info.par1, info.par2)
info = dist2p_map["N"]
N̅_Fit = string_to_distribution(info.distribution, info.par1, info.par2)

info = dist2p_map["Dtcd"]
Δtᶜᵣₛ_Fit = string_to_distribution(info.distribution, info.par1, info.par2)
Δtᶜᵣ_shift = 4*Tᶜᵘᵗ/T₀ₚ
Δtᶜᵣ_Fit = LocationScale(Δtᶜᵣ_shift, 1.0, Δtᶜᵣₛ_Fit)

#############################################################################################
# Joint probability distribution of (ΔT̅ₑᵥ, N̅)
println("P(ΔT̅ₑᵥ, N̅)")
hplt_ΔT̅ₑᵥN̅, P₁₂, e₁, e₂, W¹² = joint_pdf_hmap(allΔT̅ₑᵥ, allN̅ᴳᴱᴱ, 1)
plot!(hplt_ΔT̅ₑᵥN̅, title=L"\mathrm{P(\overline{\Delta T}_{ev} , \overline{N})}", xlab = L"\Delta\overline{T}_{ev}", ylab = L"\overline{N}", 
    xlim=(e₁[1],e₁[end-1]), ylim=(e₂[1],e₂[end-1]), size = (630, 540))
push!(AllPlots,hplt_ΔT̅ₑᵥN̅);    push!(plt_img_names,"DT_N_conditional")

Pmax, pos_max = findmax(P₁₂)
ΔT̅ₑᵥ_mpv = e₁[pos_max[2]]
N̅_mpv = e₂[pos_max[1]]
println("Most Probable Values: ΔT̅ₑᵥ = $ΔT̅ₑᵥ_mpv , N̅ = $N̅_mpv")

# Determine number of Gaussian Elementary Envelopes
ΔTₑᵥᴴ = nextpow(2,ΔT̅ₑᵥ_mpv*(ϵₛₛ*T₀ₛ)) / (ϵₛₛ*T₀ₛ)
NoGEEs = Int(floor(N̅_mpv * ΔTₑᵥᴴ * ϵₛₛ) + 1)
if mod(NoGEEs,2) == 0
    NoGEEs -= 1
end

# Time vector (non-dimensional)
pow2 = log(nextpow(2,ΔT̅ₑᵥ_mpv*(ϵₛₛ*T₀ₛ)))/log(2) + 1
t̅ₑ = 2^pow2/T₀ₚ        # Duration
Nₜ::Int64 = 2^12    # No of time steps

dt = t̅ₑ/(Nₜ-1)  # Time step
t̅ = zeros(Float64,Nₜ)   # Initialise non-dimensional time vector
[t̅[i] = (i-1)*dt-t̅ₑ/2 for i ∈ 1:Nₜ] # Non-dimensional time vector
t = t̅*T₀ₚ   # Dimensional time vector

#############################################################################################
# Heatmaps
## 1: P(t̅ᵣ,A̅)
println("P(t̅ᵣ,A̅)")
hplt_tᵣA, P₁₂, e₁, e₂, W₁₂ = joint_pdf_hmap(allt̅ᶜᵣ, allA̅, 1)
plot!(hplt_tᵣA, title=L"\mathrm{P(\overline{t}^c_d,\overline{A})}", xlab = L"\overline{t}_d", ylab = L"\overline{A}")
hemp_tᵣA = deepcopy(hplt_tᵣA)
plot!(hplt_tᵣA, xlim=(-t̅ₑ,t̅ₑ), ylim=(minimum(allA̅),1))
plot!(hemp_tᵣA, xlim=(-t̅ₑ/2,t̅ₑ/2), ylim=(minimum(allA̅),1))

max_values = maximum.(eachcol(P₁₂))
max_indices = argmax.(eachcol(P₁₂))
plot!(hplt_tᵣA, e₁[2:end-1], e₂[max_indices[2:end]], lw=2, lc=:green, lab="MPVs")

Pmax, pos_max = findmax(P₁₂)
t̅ᶜᵣ_mpv = e₁[pos_max[2]]
A̅_mpv = e₂[pos_max[1]]
println("Most Probable Values: t̅ᶜᵣ = $t̅ᶜᵣ_mpv , A̅ = $A̅_mpv")

## 2: P(A̅,T̅ᵣ)
println("P(A̅,T̅ᵣ)")
hplt_ATᵣ, P₂₃, e₂, e₃,W₂₃ = joint_pdf_hmap(allA̅, allT̅ᵣ, 1)
plot!(hplt_ATᵣ, title=L"\mathrm{P(\overline{A}, \overline{T}_d)}", xlab = L"\overline{A}", ylab=L"\overline{T}_d")
hemp_ATᵣ = deepcopy(hplt_ATᵣ)

max_values = maximum.(eachcol(P₂₃))
max_indices = argmax.(eachcol(P₂₃))
plot!(hplt_ATᵣ, e₂[2:end-1], e₃[max_indices[2:end]], lw=2, lc=:green, lab="MPVs")

## 3: P(T̅ᵣ|A̅)|t̅ᵣ
CM_At = conditional_matrix(W₁₂')
CM_TA = conditional_matrix(W₂₃')
hmap_PTAt = contourf(e₁[1:end-1],e₃[1:end-1],(CM_TA*CM_At)*100, show_empty_bins=true, color=:plasma, colorbar_title="P[%]",lw=0)
plot!(hmap_PTAt, title=L"\mathrm{P(\overline{T}_d|\overline{t}^c_d) = E_A[P(\overline{T}_d|\overline{A})|\overline{t}^c_d]}", xlab=L"\overline{t}_d", ylab=L"\overline{T}_d",
    xlim=(e₁[1],e₁[end]), ylim=(e₃[1],e₃[end]), size = (630, 540), grid=:false)
push!(AllPlots,hmap_PTAt);    push!(plt_img_names,"TAt_conditional")

## 4: P(T̅ᵣ,A̅)
println("P(T̅ᵣ,A̅)")
hplt_TᵣA,P₃₂, e₂, e₃, _ = joint_pdf_hmap(allT̅ᵣ, allA̅, 1)
plot!(xlab = L"\overline{T}_d", ylab = L"\overline{A}", title=L"\mathrm{P(\overline{T}_d,\overline{A})}", xlim=(minimum(allT̅ᵣ),maximum(allT̅ᵣ)), ylim=(minimum(allA̅),1))

## 5: P(t̅ᵣ,T̅ᵣ)
println("P(t̅ᵣ,T̅ᵣ)")
hplt_tᵣTᵣ,P₁₃,B₁,B₃,_ = joint_pdf_hmap(allt̅ᶜᵣ, allT̅ᵣ, 1)
plot!(hplt_tᵣTᵣ, title=L"\mathrm{P(\overline{t}_d,\overline{T}_d)}", xlab = L"\overline{t}_d", ylab = L"\overline{T}_d")
hemp_tᵣTᵣ = deepcopy(hplt_tᵣTᵣ)
plot!(hplt_tᵣTᵣ, xlim=(-t̅ₑ,t̅ₑ), ylim=(minimum(allT̅ᵣ),maximum(allT̅ᵣ)))
plot!(hemp_tᵣTᵣ, xlim=(-t̅ₑ/2,t̅ₑ/2), ylim=(minimum(allT̅ᵣ),maximum(allT̅ᵣ)))
push!(AllPlots,hplt_tᵣTᵣ);    push!(plt_img_names,"tcd_Td_hmap")

Pmax, pos_max = findmax(P₁₃)
t̅ᶜᵣ_mpv = B₁[pos_max[2]]
T̅_mpv = B₃[pos_max[1]]
println("Most Probable Values: t̅ᶜᵣ = $t̅ᶜᵣ_mpv , T̅ = $T̅_mpv")

## 6: P(A̅|T̅ᵣ)|t̅ᵣ
hmap_PATt = contourf(e₁[1:end-1],e₃[1:end-1],(P₃₂*100)*(P₁₃*100), show_empty_bins=true, color=:plasma, colorbar_title="P[%]",lw=0)
plot!(hmap_PATt, title=L"\mathrm{P(\overline{A}|\overline{t}^c_d) =  E_T[P(\overline{A}|\overline{T}_d)|\overline{t}^c_d]}", xlab=L"\overline{t}_d", ylab=L"\overline{A}", 
    xlim=(e₁[1],e₁[end]), ylim=(minimum(allA̅),1), size = (630, 540), grid=:false)
push!(AllPlots,hmap_PATt);    push!(plt_img_names,"ATt_coinditional")

## 7: P(t̅,A̅)
println("P(t̅,A̅)")
hemp_tA,_ = joint_pdf_hmap(allt̅ᶜ, allA̅, 1) 
plot!(hemp_tA, xlab = L"\overline{t}", ylab = L"\overline{A}", xlim=(-t̅ₑ/2*T₀ₚ/Tₚⱼ, t̅ₑ/2*T₀ₚ/Tₚⱼ), ylim=(minimum(allA̅),1))

## 8: P(t̅ₑ,A̅)
println("P(t̅ₑ,A̅)")
hemp_tₑA,_ = joint_pdf_hmap(allt̅ᶜₑ, allA̅, 1) 
plot!(hemp_tₑA,xlab = L"\overline{t}_{ev}", ylab = L"\overline{A}", xlim=(-1/2,1/2), ylim=(minimum(allA̅),1))

## 9: P(t̅,T̅ᵣ)
println("P(t̅,T̅ᵣ)")
hemp_tTᵣ,_ = joint_pdf_hmap(allt̅ᶜ, allT̅ᵣ, 1)
plot!(hemp_tTᵣ, xlab = L"\overline{t}", ylab = L"\overline{T}_d", xlim=(-t̅ₑ/2*T₀ₚ/Tₚⱼ,t̅ₑ/2*T₀ₚ/Tₚⱼ), ylim=(minimum(allT̅ᵣ),maximum(allT̅ᵣ)))

## 10: P(t̅ₑ,T̅ᵣ)
println("P(t̅ₑ,T̅ᵣ)")
hemp_tₑTᵣ,_ = joint_pdf_hmap(allt̅ᶜₑ, allT̅ᵣ, 1)
plot!(hemp_tₑTᵣ, xlab = L"\overline{t}_{ev}", ylab = L"\overline{T}_d", xlim=(-1/2,1/2), ylim=(minimum(allT̅ᵣ),maximum(allT̅ᵣ)))

## 11: P(t̅ᵣ,Ωₙ)
println("P(t̅ᵣ,Ωₙ)")
hplt_tᵣΩₙ,_ = joint_pdf_hmap(allt̅ᶜᵣ, allΩₙ, 1) 
plot!(hplt_tᵣΩₙ, ylab = L"\Omega_n", title=L"\mathrm{P(\overline{t}^c_d,\Omega_n)}", 
    xlim=(-t̅ₑ,t̅ₑ), ylim=(minimum(allΩₙ),maximum(allΩₙ)), size = (630, 540), grid=:false)
push!(AllPlots,hplt_tᵣΩₙ);    push!(plt_img_names,"tdOmn_hmap")

## 12: P(A̅,Ωₙ)
println("P(A̅,Ωₙ)")
hplt_AΩₙ,_ = joint_pdf_hmap(allA̅, allΩₙ, 1) 
plot!(hplt_AΩₙ, ylab = L"\Omega_n", title=L"\mathrm{P(\overline{A},\Omega_n)}", 
    xlim=(minimum(allA̅),maximum(allA̅)), ylim=(minimum(allΩₙ),maximum(allΩₙ)), size = (630, 540), grid=:false)
push!(AllPlots,hplt_AΩₙ);    push!(plt_img_names,"AOmn_hmap")

## 13: P(T̅ᵣ,Ωₙ)
println("P(T̅ᵣ,Ωₙ)")
hplt_TᵣΩₙ, P₄₃, _, e₄, W₄₃ = joint_pdf_hmap(allT̅ᵣ, allΩₙ, 1) 
plot!(hplt_TᵣΩₙ, xlab = L"\overline{T}_d", ylab = L"\Omega_n", title=L"\mathrm{P(\overline{T}_d,\Omega_n)}", 
    xlim=(minimum(allT̅ᵣ),maximum(allT̅ᵣ)), ylim=(minimum(allΩₙ),maximum(allΩₙ)), size = (630, 540), grid=:false)
push!(AllPlots,hplt_TᵣΩₙ);    push!(plt_img_names,"TdOmn_hmap")

## 14: P(Ωₙ|(T̅ᵣ|A̅))|t̅ᵣ
CM_OmT = conditional_matrix(W₄₃')
hmap_PΩTAt = contourf(e₁[1:end-1],e₄[1:end-1],(CM_OmT*CM_TA*CM_At)*100, show_empty_bins=true, color=:plasma, colorbar_title="P[%]",lw=0)
plot!(hmap_PΩTAt, title=L"\mathrm{P(\Omega_n|\overline{t}^c_d) = E_A[P(\Omega_n|(\overline{T}_d|\overline{A}))|\overline{t}^c_d]}", xlab=L"\overline{t}_d", ylab=L"\Omega_n",
    xlim=(e₁[1],e₁[end]), ylim=(e₄[1],e₄[end]), size = (630, 540), grid=:false)
push!(AllPlots,hmap_PΩTAt);    push!(plt_img_names,"OmnTAt_conditional")

## 15: P(t̅,ϕₙ)
println("P(t̅,ϕₙ)")
hplt_tᶜϕₙ, P₁₂, e₁, e₂, W¹² = joint_pdf_hmap(allt̅ᶜ, allϕₙ, 1)
plot!(hplt_tᶜϕₙ, xlab = L"\overline{t}", ylab = L"\phi_n", title=L"\mathrm{P(\overline{t},\phi_n)}", 
        xlim=(-t̅ₑ/2*T₀ₚ/Tₚⱼ,t̅ₑ/2*T₀ₚ/Tₚⱼ), ylim=(-π,π))

## ϕₙ(t̅)
plt_ϕₙ_scat = plot(xlab=L"\overline{t}=\frac{t}{T_p}", ylab=L"\phi_n", xlim=(-3,3), size = (630, 270))
plot!(plt_ϕₙ_scat, allt̅ᶜ, allϕₙ, seriestype=:scatter, ms=2, mc=:black, lab=:none)
# tmap = mod.(allt̅ᶜ .+ 1/2, 1) .- 1/2
tmap = collect(range(-0.5,0.5,100))
plot!(plt_ϕₙ_scat, tmap.-1, -π*erf.(exp(1)*tmap), lw=3, lc=:red, lab=:none)
plot!(plt_ϕₙ_scat, tmap.+1, -π*erf.(exp(1)*tmap), lw=3, lc=:red, lab=:none)
plot!(plt_ϕₙ_scat, tmap.-2, -π*erf.(exp(1)*tmap), lw=3, lc=:red, lab=:none)
plot!(plt_ϕₙ_scat, tmap.+2, -π*erf.(exp(1)*tmap), lw=3, lc=:red, lab=:none)
plot!(plt_ϕₙ_scat, [-0.5;-0.5], [-π,π], ls=:dot, lw=1, lc=:red, lab=:none)
plot!(plt_ϕₙ_scat, [0.5;0.5], [-π,π], ls=:dot, lw=1, lc=:red, lab=:none)
plot!(plt_ϕₙ_scat, [-1.5;-1.5], [-π,π], ls=:dot, lw=1, lc=:red, lab=:none)
plot!(plt_ϕₙ_scat, [1.5;1.5], [-π,π], ls=:dot, lw=1, lc=:red, lab=:none)
plot!(plt_ϕₙ_scat, tmap, -π*erf.(exp(1)*tmap), lw=3, lc=:red, lab=L"\phi_n=-\pi ~\mathrm{erf}(e \overline{t})")
push!(AllPlots,plt_ϕₙ_scat);    push!(plt_img_names,"t_phin_scat")

#############################################################################################
Nᵇ = 2^16
t_rsmp = rand(t̅ᶜᵣ_Fit,Nᵇ)
A_rsmp = rand(A̅_Fit,Nᵇ)
Tᵣ_rsmp = rand(T̅ᵣ_Fit,Nᵇ)
Ωₙ_rsmp = rand(Ωₙ_Fit,Nᵇ)
# Distributions of Ωₙ by binning joint probability distribution P(T̅ᵣ,Ωₙ)
TᵣΩₙ_dist_type = Gamma
# Π₁ᴾ, Π₂ᴾ, Π₁ᴾ_coefs, Π₂ᴾ_coefs, FuncPlots = poly_interp_jpd(x₁, x₂, x₁_Fit, dist_type, lab_x₁, lab_x₂, Π₁_pd, Π₂_pd)
TᵣΩₙ_Π₁ᴾ, TᵣΩₙ_Π₂ᴾ, TᵣΩₙ_Π₁ᴾ_coefs, TᵣΩₙ_Π₂ᴾ_coefs, TᵣΩₙ_FuncPlots = poly_interp_jpd(allT̅ᵣ, allΩₙ, T̅ᵣ_Fit, TᵣΩₙ_dist_type, raw"\overline{T}_d", raw"\Omega_n", 3, 3)
# TᵣΩₙ_Π₁ᴾ, TᵣΩₙ_Π₂ᴾ, TᵣΩₙ_Π₁ᴾ_coefs, TᵣΩₙ_Π₂ᴾ_coefs, TᵣΩₙ_FuncPlots = poly_interp_jpd(Tᵣ_rsmp, Ωₙ_rsmp, T̅ᵣ_Fit, TᵣΩₙ_dist_type, raw"\overline{T}_d", raw"\Omega_n", 3, 3)

push!(AllPlots,TᵣΩₙ_FuncPlots[1]);    push!(plt_img_names,"TdOmn_Dpars_poly")
push!(AllPlots,TᵣΩₙ_FuncPlots[2]);    push!(plt_img_names,"TdOmn_Bins")
push!(AllPlots,TᵣΩₙ_FuncPlots[3]);    push!(plt_img_names,"OmnTd_Gamma_BinDists")
push!(AllPlots,TᵣΩₙ_FuncPlots[4]);    push!(plt_img_names,"TdOmn_NMSEs")
mplt_TᵣΩₙ_smooth = plot(hplt_TᵣΩₙ, TᵣΩₙ_FuncPlots[3], layout=@layout[a; b])
push!(AllPlots,mplt_TᵣΩₙ_smooth);    push!(plt_img_names,"comp_hmap_TdΩn_smooth")

#############################################################################################
# Distributions of Ωₙ by binning joint probability distribution P(A̅,Ωₙ)
AΩₙ_dist_type = LogNormal
# Π₁ᴾ, Π₂ᴾ, Π₁ᴾ_coefs, Π₂ᴾ_coefs, FuncPlots = poly_interp_jpd(x₁, x₂, x₁_Fit, dist_type, lab_x₁, lab_x₂, Π₁_pd, Π₂_pd)
AΩₙ_Π₁ᴾ, AΩₙ_Π₂ᴾ, AΩₙ_Π₁ᴾ_coefs, AΩₙ_Π₂ᴾ_coefs, AΩₙ_FuncPlots = poly_interp_jpd(allA̅, allΩₙ, A̅_Fit, AΩₙ_dist_type, raw"\overline{A}", raw"\Omega_n", 5, 3)
# AΩₙ_Π₁ᴾ, AΩₙ_Π₂ᴾ, AΩₙ_Π₁ᴾ_coefs, AΩₙ_Π₂ᴾ_coefs, AΩₙ_FuncPlots = poly_interp_jpd(A_rsmp, Ωₙ_rsmp, A̅_Fit, AΩₙ_dist_type, raw"\overline{A}", raw"\Omega_n", 5, 3)

push!(AllPlots,AΩₙ_FuncPlots[1]);    push!(plt_img_names,"AOmn_Dpars_poly")
push!(AllPlots,AΩₙ_FuncPlots[3]);    push!(plt_img_names,"Omn_LogNorm_BinDists")
push!(AllPlots,AΩₙ_FuncPlots[4]);    push!(plt_img_names,"Omn_LogNorm_NMSEs")
mplt_AΩₙ_smooth = plot(hplt_AΩₙ, AΩₙ_FuncPlots[3], layout=@layout[a; b])
push!(AllPlots,mplt_AΩₙ_smooth);    push!(plt_img_names,"comp_hmap_AΩₙ_smooth")

#############################################################################################
# Distributions of T̅ᵣ by binning joint probability distribution P(A̅,T̅ᵣ)
ATᵣ_dist_type = InverseGaussian
# Π₁ᴾ, Π₂ᴾ, Π₁ᴾ_coefs, Π₂ᴾ_coefs, FuncPlots = poly_interp_jpd(x₁, x₂, x₁_Fit, dist_type, lab_x₁, lab_x₂, Π₁_pd, Π₂_pd)
ATᵣ_Π₁ᴾ, ATᵣ_Π₂ᴾ, ATᵣ_Π₁ᴾ_coefs, ATᵣ_Π₂ᴾ_coefs, ATᵣ_FuncPlots = poly_interp_jpd(allA̅, allT̅ᵣ, A̅_Fit, ATᵣ_dist_type, raw"\overline{A}", raw"\overline{T}_d", 3, 3)
# ATᵣ_Π₁ᴾ, ATᵣ_Π₂ᴾ, ATᵣ_Π₁ᴾ_coefs, ATᵣ_Π₂ᴾ_coefs, ATᵣ_FuncPlots = poly_interp_jpd(A_rsmp, Tᵣ_rsmp, A̅_Fit, ATᵣ_dist_type, raw"\overline{A}", raw"\overline{T}_d", 3, 2)

push!(AllPlots,ATᵣ_FuncPlots[1]);    push!(plt_img_names,"ATr_Dpars_poly")
push!(AllPlots,ATᵣ_FuncPlots[2]);    push!(plt_img_names,"ATr_Bins")

A̅_bins, _ = distros_from_jpd(allA̅, allT̅ᵣ, InverseGaussian, raw"\overline{A}")
T_smodes = Ø[:]
for i ∈ eachindex(A̅_bins)
    Π₁_tmp = ATᵣ_Π₁ᴾ(A̅_bins[i])
    Π₂_tmp = ATᵣ_Π₂ᴾ(A̅_bins[i])
    fitted_dist = InverseGaussian(Π₁_tmp,Π₂_tmp)
    push!(T_smodes, mode(fitted_dist))
end

plot!(ATᵣ_FuncPlots[3], A̅_bins, T_smodes, lw=2, lc=:green, lab="MPVs")
push!(AllPlots,ATᵣ_FuncPlots[3]);    push!(plt_img_names,"Tr_LogNorm_BinDists")
push!(AllPlots,ATᵣ_FuncPlots[4]);    push!(plt_img_names,"Tr_LogNorm_NMSEs")
mplt_ATd_smooth = plot(hplt_ATᵣ, ATᵣ_FuncPlots[3], layout=@layout[a; b], size = (630, 540))
push!(AllPlots,mplt_ATd_smooth);    push!(plt_img_names,"comp_hmap_ATd_smooth")

#############################################################################################
# Distributions of A̅ by binning joint probability distribution P(T̅ᵣ,A̅)
# Π₁ᴾ, Π₂ᴾ, Π₁ᴾ_coefs, Π₂ᴾ_coefs, FuncPlots = poly_interp_jpd(x₁, x₂, x₁_Fit, dist_type, lab_x₁, lab_x₂, Π₁_pd, Π₂_pd)
TᵣA_Π₁ᴾ, TᵣA_Π₂ᴾ, TᵣA_Π₁ᴾ_coefs, TᵣA_Π₂ᴾ_coefs, TᵣA_FuncPlots = poly_interp_jpd(allT̅ᵣ, allA̅, T̅ᵣ_Fit, Weibull, raw"\overline{T}_d", raw"\overline{A}", 5, 4)
# TᵣA_Π₁ᴾ, TᵣA_Π₂ᴾ, TᵣA_Π₁ᴾ_coefs, TᵣA_Π₂ᴾ_coefs, TᵣA_FuncPlots = poly_interp_jpd(Tᵣ_rsmp, A_rsmp, T̅ᵣ_Fit, Weibull, raw"\overline{T}_d", raw"\overline{A}", 5, 4)

push!(AllPlots,TᵣA_FuncPlots[1]);    push!(plt_img_names,"TdA_Dpars_poly")
push!(AllPlots,TᵣA_FuncPlots[3]);    push!(plt_img_names,"TdA_BinDists")
push!(AllPlots,TᵣA_FuncPlots[4]);    push!(plt_img_names,"TdA_NMSEs")

#############################################################################################
# Distributions of A̅ by binning joint probability distribution P(t̅ᵣ,A̅)
t̅ᵣ_bins, A̅_WeiFits, A̅_WeiModes, plt_tcbins, plt_BinDist, plt_NMSEs = distros_from_jpd(allt̅ᶜᵣ, allA̅, Weibull, L"\overline{t}_d")
# t̅ᵣ_bins, A̅_WeiFits, A̅_WeiModes, plt_tcbins, plt_BinDist = distros_from_jpd(t_rsmp, A_rsmp, Weibull, L"\overline{t}_d")

plot!(plt_tcbins, xlab = L"\overline{t}_d", ylab = L"\overline{A}", title=L"\mathbf{P(\overline{t}_d,\overline{A})}",
    xlim=(t̅ᵣ_bins[1],t̅ᵣ_bins[end]), ylim=(minimum(allA̅),maximum(allA̅)))
plot!(plt_BinDist, xlab=L"\overline{A}", ylab=L"P(\overline{A})", palette=:darkrainbow)
push!(AllPlots,plt_BinDist);    push!(plt_img_names,"Atr_BinDists")
push!(AllPlots,plt_NMSEs);    push!(plt_img_names,"Atr_NMSEs")

# Interpolation of shape and scale parameters of resulting Weibull distributions per bin
Nᴮ = length(t̅ᵣ_bins)
## B-spline interpolation for κ
κ_itp = interpolate(t̅ᵣ_bins, A̅_WeiFits[:,1], BSplineOrder(4))    
# t̅ᵣ_range = range(t̅ᵣˡᵇ+wᴮ/2,t̅ᵣᵘᵇ-wᴮ/2,1000)
t̅ᵣ_range = range(t̅ᵣ_bins[1],t̅ᵣ_bins[end],1000)
κⁱ = κ_itp.(t̅ᵣ_range)  

plt_kw = plot(title=L"\mathbf{\overline{A}|\overline{t}^c_d~Distributions:~Weibull~parameters}", 
    ylab=L"\kappa", palette=[cb[11];cb[8];cb[4]], size = (630, 540))
plot!(plt_kw, t̅ᵣ_bins, A̅_WeiFits[:,1], seriestype=:scatter, lab=L"\kappa"*"(bins)")
plot!(plt_kw, t̅ᵣ_range, κⁱ, lab=L"\kappa (\overline{t}_d)"*" B-Spline", lw=2)

## Interpolation with Gaussian function
# sₜ =  t̅ᵣ_bins[Int(floor(Nᴮ/2))+1] # x-axis shift 
sₜₖ =  t̅ᵣ_range[findmax(κⁱ)[2]] # x-axis shift 
sₖ = median(A̅_WeiFits[:,1])     # y-axis shift
# K =  A̅_WeiFits[Int(floor(Nᴮ/2))+1,1] - sₖ   # Peak value of function
K =  maximum(κⁱ) - sₖ   # Peak value of function
# Dispersion
p1 = findall(diff(sign.(κⁱ.-sₖ.-K*exp(-1/4))) .== 2)
p2 = findall(diff(sign.(κⁱ.-sₖ.-K*exp(-1/4))) .== -2)
Tₖ = abs(t̅ᵣ_range[p2[1]] - t̅ᵣ_range[p1[1]])  

tᶜᵣA_k_pars1 = [sₜₖ; K; Tₖ; sₖ]; tᶜᵣA_k_pars1 = round.(tᶜᵣA_k_pars1.*1e6)./1e6

gᵏ = cgaussian(t̅ᵣ_range, K, sₜₖ, Tₖ) .+ sₖ
plot!(plt_kw, t̅ᵣ_range, gᵏ, lw=2, lab=L"\kappa (\overline{t}_d)"*" Gaussian")

# Improved regression with addition of Fourier components
Nᶠᵗ = 4
k_rec, K₀ᶠ, FRk_sort, MAGk_sort, ϕk_sort = fourier_approx(κⁱ.-gᵏ, t̅ᵣ_range, Nᶠᵗ)
k_rec = K₀ᶠ .+ k_rec .+ gᵏ

K₁ᶠ, K₂ᶠ, K₃ᶠ, K₄ᶠ = MAGk_sort[1], MAGk_sort[2], MAGk_sort[3], MAGk_sort[4]
ω₁ᶠᵏ, ω₂ᶠᵏ, ω₃ᶠᵏ, ω₄ᶠᵏ = 2π*FRk_sort[1], 2π*FRk_sort[2], 2π*FRk_sort[3], 2π*FRk_sort[4]
ϕ₁ᶠᵏ, ϕ₂ᶠᵏ, ϕ₃ᶠᵏ, ϕ₄ᶠᵏ = ϕk_sort[1], ϕk_sort[2], ϕk_sort[3], ϕk_sort[4]

tᶜᵣA_k_pars2 = [K₁ᶠ; K₂ᶠ; K₃ᶠ; K₄ᶠ];   tᶜᵣA_k_pars2 = round.(tᶜᵣA_k_pars2.*1e6)./1e6
tᶜᵣA_k_pars3 = [ω₁ᶠᵏ; ω₂ᶠᵏ; ω₃ᶠᵏ; ω₄ᶠᵏ];    tᶜᵣA_k_pars3 = round.(tᶜᵣA_k_pars3.*1e6)./1e6
tᶜᵣA_k_pars4 = [ϕ₁ᶠᵏ; ϕ₂ᶠᵏ; ϕ₃ᶠᵏ; ϕ₄ᶠᵏ];    tᶜᵣA_k_pars4 = round.(tᶜᵣA_k_pars4.*1e6)./1e6

plot!(plt_kw, t̅ᵣ_range, k_rec, lab=L"\kappa (\overline{t}_d)"*" Gaussian + Fourier", lw=2, ls=:dash)

## B-spline interpolation for λ
λ_itp = interpolate(t̅ᵣ_bins, A̅_WeiFits[:,2], BSplineOrder(4))    
λⁱ = λ_itp.(t̅ᵣ_range)

plt_λw = plot(xlab=L"\overline{t}_d", ylab=L"\lambda", palette=[cb[11];cb[8];cb[4]], size = (630, 540))
plot!(plt_λw, t̅ᵣ_bins, A̅_WeiFits[:,2], seriestype=:scatter, lab=L"\lambda"*"(bins)")
plot!(plt_λw, t̅ᵣ_range, λⁱ, lab=L"\lambda (\overline{t}_d)"*" B-Spline interpolation", lw=2)

## Interpolation with Gaussian function
sₜₗ =  t̅ᵣ_range[findmax(λⁱ)[2]] # x-axis shift 
sₗ = median(A̅_WeiFits[:,2]) # y-axis shift 
# Λ =  A̅_WeiFits[Int(floor(Nᴮ/2))+1,2] - sₗ # Peak value of function
Λ =  maximum(λⁱ) - sₗ # Peak value of function
p1 = findall(diff(sign.(λⁱ.-sₗ.-Λ*exp(-1/4))) .== 2)
p2 = findall(diff(sign.(λⁱ.-sₗ.-Λ*exp(-1/4))) .== -2)
# Dispersion
Tₗ = abs(t̅ᵣ_range[p2[1]] - t̅ᵣ_range[p1[1]])

tᶜᵣA_Λ_pars1 = [sₜₗ; Λ; Tₗ; sₗ]; tᶜᵣA_Λ_pars1 = round.(tᶜᵣA_Λ_pars1.*1e6)./1e6

gˡ = cgaussian(t̅ᵣ_range, Λ, sₜₗ, Tₗ) .+ sₗ
plot!(plt_λw, t̅ᵣ_range, gˡ, lw=2, lab=L"\lambda (\overline{t}_d)"*" Gaussian")

# Improved regression with addition of Fourier components
Nᶠᵗ = 4
λ_rec, Λ₀ᶠ, FRλ_sort, MAGλ_sort, ϕλ_sort = fourier_approx(λⁱ.-gˡ, t̅ᵣ_range, Nᶠᵗ)
λ_rec = Λ₀ᶠ .+ λ_rec .+ gˡ

Λ₁ᶠ, Λ₂ᶠ, Λ₃ᶠ, Λ₄ᶠ = MAGλ_sort[1], MAGλ_sort[2], MAGλ_sort[3], MAGλ_sort[4]
ω₁ᶠˡ, ω₂ᶠˡ, ω₃ᶠˡ, ω₄ᶠˡ = 2π*FRλ_sort[1], 2π*FRλ_sort[2], 2π*FRλ_sort[3], 2π*FRλ_sort[4]
ϕ₁ᶠˡ, ϕ₂ᶠˡ, ϕ₃ᶠˡ, ϕ₄ᶠˡ = ϕλ_sort[1], ϕλ_sort[2], ϕλ_sort[3], ϕλ_sort[4]

tᶜᵣA_Λ_pars2 = [Λ₁ᶠ; Λ₂ᶠ; Λ₃ᶠ; Λ₄ᶠ];   tᶜᵣA_Λ_pars2 = round.(tᶜᵣA_Λ_pars2.*1e6)./1e6
tᶜᵣA_Λ_pars3 = [ω₁ᶠˡ; ω₂ᶠˡ; ω₃ᶠˡ; ω₄ᶠˡ];    tᶜᵣA_Λ_pars3 = round.(tᶜᵣA_Λ_pars3.*1e6)./1e6
tᶜᵣA_Λ_pars4 = [ϕ₁ᶠˡ; ϕ₂ᶠˡ; ϕ₃ᶠˡ; ϕ₄ᶠˡ];    tᶜᵣA_Λ_pars4 = round.(tᶜᵣA_Λ_pars4.*1e6)./1e6

plot!(plt_λw, t̅ᵣ_range, λ_rec, lab=L"\lambda (\overline{t}_d)"*" Gaussian + Fourier", lw=2, ls=:dash)

plt_tᶜᵣA_Dpars = plot(plt_kw, plt_λw, layout=@layout [a;b])
push!(AllPlots,plt_tᶜᵣA_Dpars);    push!(plt_img_names,"tcdA_Dpars_fr")

# Smoothed joint probability distribution
# samp_rand = rand(t̅ᶜₑ_Fit,2^16)
# t_samp = samp_rand*t̅ₑ
t_samp = rand(t̅ᶜᵣ_Fit,2^16)
A_samp = Ø[:]
for i ∈ 1:2^16
    gₖ = K*exp(-((t_samp[i]-sₜₖ)/Tₖ)^2) + sₖ
    κ = gₖ + K₀ᶠ + sum(tᶜᵣA_k_pars2 .* cos.(tᶜᵣA_k_pars3*t_samp[i] .- tᶜᵣA_k_pars4))
    gₗ = Λ*exp(-((t_samp[i]-sₜₗ)/Tₗ)^2) + sₗ
    λ = gₗ + Λ₀ᶠ + sum(tᶜᵣA_Λ_pars2 .* cos.(tᶜᵣA_Λ_pars3*t_samp[i] .- tᶜᵣA_Λ_pars4))
    fitted_dist = Weibull(κ,λ)
    push!(A_samp, rand(fitted_dist))
end

hmap_smooth,_ = joint_pdf_hmap(t_samp, A_samp, 1)
plot!(hmap_smooth, xlab = L"\overline{t}_d", ylab = L"\overline{A}", title=L"\mathbf{Smoothed~-~P(\overline{t}_d,\overline{A})}", 
    xlim=(t̅ᵣ_bins[1],t̅ᵣ_bins[end]), ylim=(minimum(allA̅),1), size = (630, 540))

plot!(hplt_tᵣA, xlab=" ", ylab = L"\overline{A}", title=L"\mathbf{P(\overline{t}_d,\overline{A})}", 
    xlim=(t̅ᵣ_bins[1],t̅ᵣ_bins[end]), ylim=(minimum(allA̅),1), size = (630, 540))
mplt_tA_smooth = plot(hplt_tᵣA, hmap_smooth, layout=@layout[a; b], size = (630, 540))

A_smodes = Ø[:]
for i ∈ eachindex(t̅ᵣ_bins)
    gₖ = K*exp(-((t̅ᵣ_bins[i]-sₜₖ)/Tₖ)^2) + sₖ
    κ = gₖ + K₀ᶠ + sum(tᶜᵣA_k_pars2 .* cos.(tᶜᵣA_k_pars3*t̅ᵣ_bins[i] .- tᶜᵣA_k_pars4))
    gₗ = Λ*exp(-((t̅ᵣ_bins[i]-sₜₗ)/Tₗ)^2) + sₗ
    λ = gₗ + Λ₀ᶠ + sum(tᶜᵣA_Λ_pars2 .* cos.(tᶜᵣA_Λ_pars3*t̅ᵣ_bins[i] .- tᶜᵣA_Λ_pars4))
    fitted_dist = Weibull(κ,λ)
    push!(A_smodes, mode(fitted_dist))
end

plot!(hmap_smooth, t̅ᵣ_bins, A_smodes, lw=2, lc=:green, lab="MPVs")
push!(AllPlots,hmap_smooth);    push!(plt_img_names,"hmap_tdA_smooth")
push!(AllPlots,mplt_tA_smooth);    push!(plt_img_names,"comp_hmap_tdA_smooth")

#############################################################################################
# Sampling of A,T and tᶜ parameters for NoGEEs number of Gaussian Elementary Envelopes 
T̅ᵣ, A̅ = [Ø[:] for _ = 1:2]
u = zeros(Float64,Nₜ)
pltCONV = plot()

t̅ᶜᵣ = [t̅ᶜᵣ_mpv]
# t̅ᶜᵣ = [-rand(Δtᶜᵣ_Fit)]
wΔ = rand(Δtᶜᵣ_Fit,NoGEEs-1)
for i ∈ 1:Int((NoGEEs-1)/2)
    Σₗ = t̅ᶜᵣ[1]-sum(wΔ[1:i])
    Σᵣ = t̅ᶜᵣ[1] + sum(wΔ[Int((NoGEEs-1)/2)+1:Int((NoGEEs-1)/2)+i])
    push!(t̅ᶜᵣ,Σₗ)
    push!(t̅ᶜᵣ,Σᵣ)
end
t̅ᶜᵣ = sort(t̅ᶜᵣ)
t̅ᶜ = t̅ᶜᵣ.*(T₀ₚ./Tₚⱼ)
tᶜ = t̅ᶜ.*Tₚⱼ
t̅ᶜₑ = tᶜ/(ΔTₑᵥᴴ * ϵₛₛ*T₀ₛ)

#############################################################################################
# Conditional sampling for A̅
A̅_range = range(0, maxA̅, length=2^9)
# plt_weibs = plot3d(xlab=L"\overbar{t}^c", ylab=L"\overbar{A}" ,zlab="Density")
plt_weibs = plot(xlab=L"\overline{A}" ,ylab="Density", palette=:darkrainbow)

for i ∈ 1:NoGEEs
    # 1: Sampling from dataset by binning using interpolated Weibull parameters
    gₖ = K*exp(-((t̅ᶜᵣ[i]-sₜₖ)/Tₖ)^2) + sₖ
    κ = gₖ + K₀ᶠ + sum(tᶜᵣA_k_pars2 .* cos.(tᶜᵣA_k_pars3*t̅ᶜᵣ[i] .+ tᶜᵣA_k_pars4))
    gₗ = Λ*exp(-((t̅ᶜᵣ[i]-sₜₗ)/Tₗ)^2) + sₗ
    λ = gₗ + Λ₀ᶠ + sum(tᶜᵣA_Λ_pars2 .* cos.(tᶜᵣA_Λ_pars3*t̅ᶜᵣ[i] .+ tᶜᵣA_Λ_pars4))
    fitted_dist = Weibull(κ,λ)
    pdf_A̅ = pdf.(fitted_dist, A̅_range)

    # # 2: Sampling from dataset by binning using interpolated Weibull parameters
    # κ = k_poly(T̅ᵣ[i])
    # λ = λ_poly(T̅ᵣ[i])
    # fitted_dist = Weibull(κ,λ)
    # pdf_A̅ = pdf.(fitted_dist, A̅_range)

    push!(A̅, rand(fitted_dist))
    # plot3d!(plt_weibs, ones(2^9)*t̅ᶜᵣ[i], A̅_range,pdf_A̅, lw=2, lab=L"P(A̅)"*"for GEE $i")
    plot!(plt_weibs, A̅_range,pdf_A̅, lw=2, lab=L"P(\overline{A})"*"for GEE $i")
end
push!(AllPlots,plt_weibs);    push!(plt_img_names,"A_Weibs_sampled")

# Dimensionalise based on given Hₛ, Tₚ
A = A̅.*Hₛⱼ

#############################################################################################
## Determination of T
# Conditional sampling for T̅ᵣ
T̅ᵣ_range = range(0, maxT̅ᵣ, length=2^9)
plt_LogNorms = plot(xlab=L"\overline{T}_d" ,ylab="Density", palette=:darkrainbow)

for i ∈ 1:NoGEEs
    # A: Sampling from dataset by binning using interpolated LogNormal parameters
    Π₁_tmp = ATᵣ_Π₁ᴾ(A̅[i])
    Π₂_tmp = ATᵣ_Π₂ᴾ(A̅[i])

    ATᵣ_dist_name = nameof(ATᵣ_dist_type) |> string
    fitted_dist = string_to_distribution(ATᵣ_dist_name, Π₁_tmp, Π₂_tmp)

    # B: Conditional on t̅ᶜᵣ
    # μᴸᴺ = μ_poly_t̅ᵣT̅ᵣ(t̅ᶜᵣ[i])
    # σᴸᴺ = σ_poly_t̅ᵣT̅ᵣ(t̅ᶜᵣ[i])
    # fitted_dist = LogNormal(μᴸᴺ,σᴸᴺ)

    pdf_T̅ᵣ = pdf.(fitted_dist, T̅ᵣ_range)

    T̅ᵣⁱ = rand(fitted_dist)
    while T̅ᵣⁱ < Tᶜᵘᵗ/T₀ₚ
        T̅ᵣⁱ = rand(fitted_dist)
    end
    push!(T̅ᵣ, T̅ᵣⁱ)
    plot!(plt_LogNorms, T̅ᵣ_range,pdf_T̅ᵣ, lw=2, lab=L"P(\overline{T}_d)"*"for GEE $i")
end
push!(AllPlots,plt_LogNorms);    push!(plt_img_names,"Tr_LogNorms_sampled")

# Dimensionalise based on given Tₚ
T̅ = T̅ᵣ.*(T₀ₚ./Tₚⱼ)
T = T̅ .* Tₚⱼ
G = gauss_fun(t, A, tᶜ, T)

#############################################################################################
## Determination of Ωₙ
# Conditional sampling for Ωₙ
Ωₙ = Ø[:]
Ωₙ_range = range(minimum(allΩₙ), maximum(allΩₙ), length=2^9)
plt_ΩₙGammas = plot(xlab=L"\Omega_n" ,ylab="Density", palette=:darkrainbow)

for i ∈ 1:NoGEEs
    # Sampling from dataset by binning using interpolated LogNormal parameters
    Π₁_tmp = AΩₙ_Π₁ᴾ(A̅[i])
    Π₂_tmp = AΩₙ_Π₂ᴾ(A̅[i])

    AΩₙ_dist_name = nameof(AΩₙ_dist_type) |> string
    fitted_dist = string_to_distribution(AΩₙ_dist_name, Π₁_tmp, Π₂_tmp)

    pdf_Ωₙ = pdf.(fitted_dist, Ωₙ_range)

    push!(Ωₙ, rand(fitted_dist))
    plot!(plt_ΩₙGammas, Ωₙ_range, pdf_Ωₙ, lw=2, lab=L"P(\Omega_n)"*"for GEE $i")
end
push!(AllPlots,plt_ΩₙGammas);    push!(plt_img_names,"AOmn_hmap_sampled")

plot!(AΩₙ_FuncPlots[3], A̅, Ωₙ, seriestype=:scatter, lab="Sampled")
push!(AllPlots,AΩₙ_FuncPlots[3]);    push!(plt_img_names,"AOMn_Bins_wsamp")

#############################################################################################
# Reconstruction
Nₛ₂ = Int(nextpow(2,Nₜ)/2)
ηᵣ = zeros(Float64, Nₜ)  # Total surface elevation

plt_gn = plot(title="Gaussian Elementary Envelopes (GEEs)", xlab = "t [s]", ylab = "A [m]", palette=:darkrainbow, size = (630, 540))
pltEWG = plot(title="Focused Wave Groups", xlab="t [s]", ylab="η [m]", palette=:darkrainbow, size = (630, 540))
pltSPEC = plot(title="FWG Amplitude Spectra", xlab="f [Hz]", ylab="A [m]", xlim=(0,fᶜᵘᵗ), palette=:darkrainbow, size = (630, 540))
plt_demo = plot(title="Amplitude Modulation", palette=[cb[8];cb[11];cb[4]], size = (630, 540))

# Peak wave frequency
ωₚ = 2π/Tₚⱼ
ω̃ₙ = Ωₙ*ωₚ
# Sampling of ϕₙ
t̅ₙ = mod.(tᶜ./Tₚⱼ .+ 1/2, 1) .- 1/2  # Map time t̅ᶜ ∈ [-0.5,0.5] (≡ [-Tₚ/2, Tₚ/2])
ϕₙ = -π*erf.(exp(1)*t̅ₙ)

for n ∈ 1:NoGEEs
    gₙ = gauss_envelope(t, A[n], tᶜ[n], T[n])
    ηᶜ = exp.(-1im * ω̃ₙ[n] * t)
    FR, MAG, ang, df,_ = one_side_asp(real(gₙ.*ηᶜ),t)
    ηₙ, η̂ = fcsd_wg(FR, MAG, t, A[n], tᶜ[n], ϕₙ[n])

    ηᵣ[:] = ηᵣ[:] .+ ηₙ

    plot!(plt_gn, t, gₙ, lab = latexstring("g_{$(n)}"), lw=3, legend=:outerright, legendcolumns=1)
    plot!(pltEWG, t, ηₙ, lab = latexstring(raw"\eta"*"_{$(n)}"), lw=2, legend=:outerright, legendcolumns=1)
    plot!(pltSPEC, FR, MAG, lab = latexstring("g_{$(n)}"), lw=2, legend=:outerright, legendcolumns=1)

    if n == (NoGEEs+1)/2
        plot!(plt_demo, t, gₙ, xlab = "t [s]", ylab = "[m]", lab = L"g_1", lw=2)
        plot!(plt_demo, t, real(ηᶜ), lab=L"\eta_c", lw=2)
        plot!(plt_demo, t, real(ηₙ), lab=L"\eta_n", lw=2)
        plot!(plt_demo, xlim=(tᶜ[n]-4*T[n],tᶜ[n]+4*T[n]))
    end                         
end

plot!(plt_gn, t, G, lab = L"G(t)", lw=2, lc=:grey)
plot!(plt_gn, tᶜ, A, seriestype=:scatter, ms=3, mc=:red, lab="Peaks")

push!(AllPlots,plt_gn);    push!(plt_img_names,"EGEs")
push!(AllPlots,pltEWG);    push!(plt_img_names,"GFWGs")
push!(AllPlots,pltSPEC);    push!(plt_img_names,"Gspectra")
push!(AllPlots,plt_demo);    push!(plt_img_names,"Modulation")

# HyperGroup plot
uᴳ, u̇ᴳ = derivatives(ηᵣ,t)
plt_etaG = plot(t, ηᵣ, title="Hyper-Group", ylab="η [m]", 
    lw=2, lab=L"\eta(t)", size = (630, 540), palette=[cb[11]])
plt_udotG = plot(t, u̇ᴳ./g,xlab="t [s]", ylab=L"\ddot{\eta}~[g]", 
    lw=2, lab=L"\ddot{\eta}~(t)", palette=[cb[11]])
plt_DHG = plot(plt_etaG, plt_udotG, layout=@layout [a;b])
push!(AllPlots,plt_DHG);    push!(plt_img_names,"HyperGroup")

fᴳ, Sₐᴳ, θᴳ, df,_ = one_side_asp(ηᵣ ,t)
Sᴳ = 0.5/df .* Sₐᴳ.^2
Eᴳ = sum(Sᴳ*df)     # Spectral energy
Hₛᴳ = 4*std(ηᵣ)
Tₚᴳ = 1/fᴳ[findmax(Sᴳ)[2]]
H̅ₛᴳ = Hₛᴳ/Hₛⱼ  # Normalised significant wave height
T̅ₚᴳ =  Tₚᴳ/Tₚⱼ   # Normalised peak wave period
ϵₛₛᴳ = Hₛᴳ/Tₚᴳ^2 * 2π/g  # Effective steepness

# dfⱼ = (fᶜᵘᵗ-1/Tₑ)/(Nₛ₂-1)
# fⱼ,Sⱼ = spectrum(Hₛⱼ,Tₚⱼ,3.3,Tᶜᵘᵗ,Tₑ,Nₛ₂)
# Eⱼ = sum(Sⱼ*dfⱼ) 
# Eⱼ = Hₛⱼ^2 / 16
fⱼ,Sⱼ = spectrum(Hₛᴳ,Tₚⱼ,3.3,Tᶜᵘᵗ,Tₑ,Nₛ₂)
Eⱼ = Hₛᴳ^2 / 16

#############################################################################################
# Plots
plt_HGS = plot(title=latexstring(raw"\mathbf{","Spectral~comparison ~-~ T_p=$Tₚⱼ ~s}"), 
    xlab = L"f [Hz]", ylab = L"S(f)~[m^2 s]", size = (630, 540), palette=[cb[11];cb[4];cb[8]])
plot!(plt_HGS, fᴳ, Sᴳ, lab = L"S_G:~H_s="*"$(round(4*std(ηᵣ)*1000)/1000) , E=$(round(Eᴳ*1000)/1000)", xlim=(0, fᶜᵘᵗ), lw=2)
# plot!(plt_HGS, fⱼ, Sⱼ, lab = L"S_j:~H_s="*"$Hₛⱼ , E=$(round(Eⱼ*1000)/1000)", xlim=(0, fᶜᵘᵗ), lw=2, ls=:dash)
plot!(plt_HGS, fⱼ, Sⱼ, lab = L"S_j:~H_s="*"$(round(4*std(ηᵣ)*1000)/1000) , E=$(round(Eⱼ*1000)/1000)", xlim=(0, fᶜᵘᵗ), lw=2, ls=:dash)
push!(AllPlots,plt_HGS);    push!(plt_img_names,"HG_spectrum")

mplt_emp = plot(hemp_tᵣA, hemp_tᵣTᵣ, hplt_tᶜϕₙ, hemp_ATᵣ, layout=@layout[a b; c d], size = (630, 540))
push!(AllPlots,mplt_emp);    push!(plt_img_names,"multi_hmap_emp")
mplt_emp2 = plot(hemp_tᵣTᵣ, hplt_TᵣΩₙ, hemp_ATᵣ, hplt_ΔT̅ₑᵥN̅, layout=@layout[a b; c d], size = (630, 540))
push!(AllPlots,mplt_emp2);    push!(plt_img_names,"multi_hmap_emp2")

mplt_tA = plot(hemp_tA, hemp_tᵣA, hemp_tₑA, layout=@layout[a; b; c], size = (630, 540))
# push!(AllPlots,mplt_tA);    push!(plt_img_names,"multi_tA")

mplt_tT = plot(hemp_tTᵣ, hemp_tᵣTᵣ, hemp_tₑTᵣ, layout=@layout[a; b; c], size = (630, 540))
# push!(AllPlots,mplt_tT);    push!(plt_img_names,"multi_tT")

# # Copulas
# ## Copula: C[F(Tᵣ),F(A)]
# JPD_TᵣA, cop_TᵣA, plt_cop_TᵣA, plt_cop_TᵣA_OG = copula2d_fit_eval(GumbelCopula,allT̅ᵣ,allA̅,T̅ᵣ_Fit,A̅_Fit,2^16,100)
# ### Add labels to the copula density plots
# plot!(plt_cop_TᵣA_OG, xlabel=L"\overline{T}", ylabel=L"\overline{A}")
# plot!(plt_cop_TᵣA, xlabel=L"P(\overline{T})", ylabel=L"P(\overline{A})")
# cop_h2D_TᵣA,_ = copula_2D_hmap(JPD_TᵣA,2^16)
# plot!(cop_h2D_TᵣA, xlab = L"\overline{T}_d", ylab = L"\overline{A}", title="Copula Density", xlim=(minimum(allT̅ᵣ),maximum(allT̅ᵣ)), ylim=(minimum(allA̅),1))

# ## Copula: C[F(A),F(Tᵣ)]
# JPD_ATᵣ, Cop_ATᵣ, plt_cop_ATᵣ, plt_cop_ATᵣ_OG = copula2d_fit_eval(GumbelCopula,allA̅,allT̅ᵣ,A̅_Fit,T̅ᵣ_Fit,2^16,100)
# ### Add labels to the copula density plots
# plot!(plt_cop_ATᵣ_OG, xlabel=L"\overline{A}", ylabel=L"\overline{T}_d")
# plot!(plt_cop_ATᵣ, xlabel=L"P(\overline{A})", ylabel=L"P(\overline{T}_d)")

# ## Copula: C[F(tᶜᵣ),F(Aₒ)]
# JPD_tᶜᵣA, Cop_tᶜᵣA, plt_cop_tᶜᵣA, plt_cop_tᶜᵣA_OG = copula2d_fit_eval(GumbelCopula,allt̅ᶜᵣ,allA̅,t̅ᶜᵣ_Fit,A̅_Fit,2^16,100)
# ### Add labels to the copula density plots
# plot!(plt_cop_tᶜᵣA_OG, xlabel=L"\overline{t}_d", ylabel=L"\overline{A}")
# plot!(plt_cop_tᶜᵣA, xlabel=L"P(\overline{t}_d)", ylabel=L"P(\overline{A})")
# _,x₁_samp, x₂_samp = copula_2D_histogram(JPD_tᶜᵣA,2^16)
# i_out = findall(abs.(x₁_samp) .< 5*std(allt̅ᶜᵣ));    tᶜᵣ_samp = x₁_samp[i_out];  A_samp = x₂_samp[i_out]
# cop_h2D_tᶜᵣA,_ = joint_pdf_hmap(tᶜᵣ_samp, A_samp, 1)
# plot!(cop_h2D_tᶜᵣA, xlab = L"\overline{t}_d", ylab = L"\overline{A}", title="Copula Density", xlim=(-t̅ₑ,t̅ₑ), ylim=(0,1))

# ## Copula: C[F(tᶜₑ),F(A)]
# JPD_tᶜₑA, Cop_tᶜₑA, plt_cop_tᶜₑA, plt_cop_tᶜₑA_OG = copula2d_fit_eval(FrankCopula,allt̅ᶜₑ,allA̅,t̅ᶜₑ_Fit,A̅_Fit,2^16,100)
# ### Add labels to the copula density plots
# plot!(plt_cop_tᶜₑA_OG, xlabel=L"\overline{t}_{ev}", ylabel=L"\overline{A}")
# plot!(plt_cop_tᶜₑA, xlabel=L"P(\overline{t}_{ev})", ylabel=L"P(\overline{A})")
# cop_h2D_tᶜₑA,_ = copula_2D_hmap(JPD_tᶜₑA,2^16)
# plot!(cop_h2D_tᶜₑA, xlab = L"\overline{t}_{ev}", ylab = L"\overline{A}", title="Copula Density", xlim=(-1,1), ylim=(0,1))

# ## Copula: C[F(tᶜᵣ),F(Tᵣ)]
# JPD_tᶜᵣTᵣ, Cop_tᶜᵣTᵣ, plt_cop_tᶜᵣTᵣ, plt_cop_tᶜᵣTᵣ_OG = copula2d_fit_eval(FrankCopula,allt̅ᶜᵣ,allT̅ᵣ,t̅ᶜᵣ_Fit,T̅ᵣ_Fit,2^16,100)
# ### Add labels to the copula density plots
# plot!(plt_cop_tᶜᵣTᵣ_OG, xlabel=L"\overline{t}_d", ylabel=L"\overline{T}_d")
# plot!(plt_cop_tᶜᵣTᵣ, xlabel=L"P(\overline{t}_d)", ylabel=L"P(\overline{T}_d)")
# _,x₁_samp, x₂_samp = copula_2D_histogram(JPD_tᶜᵣTᵣ,2^16)
# i_out = findall(abs.(x₁_samp) .< 5*std(allt̅ᶜᵣ));    tᶜᵣ_samp = x₁_samp[i_out];  Tᵣ_samp = x₂_samp[i_out]
# cop_h2D_tᶜᵣTᵣ,_ = joint_pdf_hmap(tᶜᵣ_samp, Tᵣ_samp, 1)
# plot!(cop_h2D_tᶜᵣTᵣ, xlab = L"\overline{t}_d", ylab = L"\overline{T}_d", title="Copula Density", xlim=(-t̅ₑ,t̅ₑ), ylim=(minimum(allT̅ᵣ),maximum(allT̅ᵣ)))

# mplt_tᶜᵣTᵣA = plot(hplt_TᵣA, cop_h2D_TᵣA, hplt_tᵣA, cop_h2D_tᶜᵣA, layout=@layout[a b; c d], size = (630, 540))
# push!(AllPlots,mplt_tᶜᵣTᵣA);    push!(plt_img_names,"multi_hmap1")

# mplt_tT = plot(hplt_tᵣTᵣ, cop_h2D_tᶜᵣTᵣ, layout=@layout[a b], size = (630, 540))
# push!(AllPlots,mplt_tT);    push!(plt_img_names,"multi_hmap2")

# mplt_tA = plot(hplt_tᵣA, cop_h2D_tᶜᵣA, hemp_tₑA, cop_h2D_tᶜₑA, layout=@layout[a b; c d], size = (630, 540))
# push!(AllPlots,mplt_tA);    push!(plt_img_names,"multi_hmap3")

#############################################################################################
## Plot sampled values on top of corresponding joint pdfs
plot!(hplt_TᵣA, [T̅ᵣ], [A̅], seriestype=:scatter, lab="Sampled")
push!(AllPlots,hplt_TᵣA);    push!(plt_img_names,"TrA_samp_on_hist")
plot!(plt_tcbins, t̅ᶜᵣ, A̅, seriestype=:scatter, lab="Sampled", color=:green)
push!(AllPlots,plt_tcbins);    push!(plt_img_names,"tc_bins_wsamp")
plot!(ATᵣ_FuncPlots[2], A̅, T̅ᵣ, seriestype=:scatter, lab="Sampled")
push!(AllPlots,ATᵣ_FuncPlots[2]);    push!(plt_img_names,"A_Bins_wsamp")

for i ∈ 1:length(AllPlots)
    display(AllPlots[i])
    savefig(AllPlots[i],joinpath(stats_path,"HyperGroup","$(plt_img_names[i]).pdf"))
    savefig(AllPlots[i],joinpath(stats_path,"HyperGroup","$(plt_img_names[i]).svg"))
end

#############################################################################################
# Write Outputs
if wout
    wpath = joinpath(OFASTpath,"ExtElev",case_id)
    # List all files in the directory
    files_ExtElev = readdir(wpath)
    # Filter files that start with "DWE_" and count them
    HG_fcount = count(file -> startswith(file, "HG_"), files_ExtElev)
    # Write the HyperGroup file
    fid = joinpath(wpath,"HG_$(HG_fcount+1).Elev")
    open(fid, "w")
    writedlm(fid, [t.+t[end] ηᵣ], '\t')

    fid = joinpath(stats_path,"HyperGroup","HG_$(HG_fcount+1)_parameters")
    head = ["t̅ᶜᵣ [-]" "T̅ᵣ [-]" "A̅ [-]" "Ωₙ [-]" "ϕₙ [rad]" ""]
    head2 = ["Ω" "T̅ₚᴳ" "H̅ₛᴳ" "Eᴳ" "ϵₛₛᴳ" "ΔTₑᵥᴳ"]
    row = round.([t̅ᶜᵣ T̅ᵣ A̅ Ωₙ ϕₙ]*1e3)./1e3
    ∅ₛ = ["" for _ in 1:NoGEEs]
    empty_row = ["" for _ in 1:6]
    row = [row ∅ₛ]
    row2 = round.([Ω T̅ₚᴳ H̅ₛᴳ Eᴳ ϵₛₛᴳ ΔTₑᵥᴴ]*1e3)./1e3
    open(fid, "w")
    writedlm(fid, [head; row; reshape(empty_row,1,:); head2; row2], '\t')
end

# Open the log file for writing
open(log_file_path, "w") do log_file
    # Redirect println to write to the log file
    function log_println(args...)
        println(log_file, args...)
    end

    # Most Probable Values
    log_println("Most Probable Values:")
    log_println("ΔT̅ₑᵥ \t N̅")
    log_println(ΔT̅ₑᵥ_mpv, "\t", N̅_mpv)

    log_println("t̅ᶜᵣ \t A̅ \t T̅")
    log_println(t̅ᶜᵣ_mpv, "\t", A̅_mpv, "\t", T̅_mpv)

    # Weibull parameters
    log_println("P(t̅ᵣ,A̅) - Interpolation of Weibull parameters:")
    log_println("sₜ \t K \t Tₖ \t sₖ")
    log_println(join(tᶜᵣA_k_pars1, "\t"))

    # Grouped variables (labels on one line, values on the next)
    log_println("K₀ᶠ \t K₁ᶠ \t K₂ᶠ \t K₃ᶠ \t K₄ᶠ")
    log_println(K₀ᶠ, "\t", join(tᶜᵣA_k_pars2, "\t"))

    log_println("ω₁ᶠᵏ \t ω₂ᶠᵏ \t ω₃ᶠᵏ \t ω₄ᶠᵏ")
    log_println(join(tᶜᵣA_k_pars3, "\t"))

    log_println("ϕ₁ᶠᵏ \t ϕ₂ᶠᵏ \t ϕ₃ᶠᵏ \t ϕ₄ᶠᵏ")
    log_println(join(tᶜᵣA_k_pars4, "\t"))

    log_println("sₜ \t Λ \t Tₗ \t sₗ")
    log_println(join(tᶜᵣA_Λ_pars1, "\t"))

    log_println("Λ₀ᶠ \t Λ₁ᶠ \t Λ₂ᶠ \t Λ₃ᶠ \t Λ₄ᶠ")
    log_println(Λ₀ᶠ, "\t", join(tᶜᵣA_Λ_pars2, "\t"))

    log_println("ω₁ᶠˡ \t ω₂ᶠˡ \t ω₃ᶠˡ \t ω₄ᶠˡ")
    log_println(join(tᶜᵣA_Λ_pars3, "\t"))

    log_println("ϕ₁ᶠˡ \t ϕ₂ᶠˡ \t ϕ₃ᶠˡ \t ϕ₄ᶠˡ")
    log_println(join(tᶜᵣA_Λ_pars4, "\t"))

    # Arrays (e.g., AΩₙ_Π₁ᴾ_coefs)
    log_println("AΩₙ_Π₁ᴾ_coefs:")
    log_println(join(round.(AΩₙ_Π₁ᴾ_coefs.*1e6)./1e6, "\t"))

    log_println("AΩₙ_Π₂ᴾ_coefs:")
    log_println(join(round.(AΩₙ_Π₂ᴾ_coefs.*1e6)./1e6, "\t"))

    log_println("TᵣΩₙ_Π₁ᴾ_coefs:")
    log_println(join(round.(TᵣΩₙ_Π₁ᴾ_coefs.*1e6)./1e6, "\t"))

    log_println("TᵣΩₙ_Π₂ᴾ_coefs:")
    log_println(join(round.(TᵣΩₙ_Π₂ᴾ_coefs.*1e6)./1e6, "\t"))

    log_println("ATᵣ_Π₁ᴾ_coefs:")
    log_println(join(round.(ATᵣ_Π₁ᴾ_coefs.*1e6)./1e6, "\t"))

    log_println("ATᵣ_Π₂ᴾ_coefs:")
    log_println(join(round.(ATᵣ_Π₂ᴾ_coefs.*1e6)./1e6, "\t"))
end

end