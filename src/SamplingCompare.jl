# Load necessary modules
using Plots, LaTeXStrings, LinearAlgebra, DelimitedFiles
using FFTW, DSP, Statistics, BSplineKit, StatsBase, Distributions, Copulas, Optim
using CurveFit: linear_fit
using Polynomials: Polynomial
using StatsPlots
import ColorSchemes.darkrainbow

gr(fontfamily = "Computer Modern", titlefont = (11, "New Century Schoolbook Bold"))
cb = darkrainbow

include("WAVEGEM.jl")
import .WAVEGEM

# Include necessary scripts for functions
include("func/text_process.jl"); include("func/signal_processing.jl")
include("func/peak_detect.jl");  include("func/runge_kutta.jl")
include("func/fugees.jl");       include("func/directories.jl")
include("func/wave_theory.jl");  include("func/jonswap.jl")
include("func/stat_process.jl")

#############################################################################################
# Global Variables
const T₀ₛ, T₀ₚ, T₀ₕ::Float64 = 113.764, 26.253, 17.354 # FOWT eigenfrequencies (surge, pitch, heave)
Hₛⱼ, Tₚⱼ::Float64 = 8.0, 12.0    # Significant wave height [m], Peak wave period [m]
## Paths
stats_path = joinpath(pwd(),"library","SE","TotStats")
## Other
Ø = Array{Float64}(undef,0)

#############################################################################################
# Load GEE datasets
fid = joinpath(stats_path,"summary_GEE_datasets")
GEE_dsets = parse_fxw(fid, 1) 
## Assign
allA̅, allT̅, allT̅ᵣ, allt̅ᶜ, allβ = [GEE_dsets[:,i] for i ∈ 1:5]
allt̅ᶜᵣ = allt̅ᶜ.*(Tₚⱼ/T₀ₚ)
maxA̅ = maximum(allA̅);   maxT̅ᵣ = maximum(allT̅ᵣ)

# Load Δt datasets
fid = joinpath(stats_path,"summary_Δt_datasets")
Δt_dsets = parse_fxw(fid, 1) 
## Assign
allΔt̅ᶜ, allΔt̅ᶜᵣ = [Δt_dsets[:,i] for i ∈ 1:2]

# Read Distribution parameters
fid = joinpath(stats_path,"Dist_stats")
dist_stats = parse_txt_flex(fid, 1, 2) 
## Assign
A̅_dist,T̅_dist,T̅ᵣ_dist = [dist_stats[i,:] for i ∈ 1:3]  # GEE distributions
Ω_dist, β̇_dist, ΔTₑᵥ_dist, N̅_dist = [dist_stats[i,:] for i ∈ 6:9]  # CWE distributions
Δtᶜ_dist, Δtᶜᵣ_dist = [dist_stats[i,:] for i ∈ 12:13]

_,t̅ᶜ_Fit,_ = dist_fit(allt̅ᶜ, Cauchy, 2^9)

## Define fiitted distributions
A̅_Fit = Weibull(A̅_dist[1],A̅_dist[2])
T̅_Fit = LogNormal(T̅_dist[1],T̅_dist[2])
T̅ᵣ_Fit = LogNormal(T̅ᵣ_dist[1],T̅ᵣ_dist[2])
# t̅ᶜ_Fit = Normal(t̅ᶜ_dist[1],t̅ᶜ_dist[2])
Ω_Fit = LogNormal(Ω_dist[1],Ω_dist[2])
β̇_Fit = Normal(β̇_dist[1],β̇_dist[2])
ΔTₑᵥ_Fit = LogNormal(ΔTₑᵥ_dist[1],ΔTₑᵥ_dist[2])
N̅_Fit = LogNormal(N̅_dist[1],N̅_dist[2])
Δtᶜ_Fit = LogNormal(Δtᶜ_dist[1],Δtᶜ_dist[2])
Δtᶜᵣ_Fit = LogNormal(Δtᶜᵣ_dist[1],Δtᶜᵣ_dist[2])

#############################################################################################
## Copula: C[F(Tₒ),F(Aₒ)]
JPD_TA, Cop_TA, plt_cop_TA, plt_cop_TA_OG = copula2d_fit_eval(GaussianCopula,allT̅ᵣ,allA̅,T̅ᵣ_Fit,A̅_Fit,2^16,100)
### Add labels to the copula density plots
plot!(plt_cop_TA_OG, xlabel=L"\overline{T}", ylabel=L"\overline{A}")
plot!(plt_cop_TA, xlabel=L"P(\overline{T})", ylabel=L"P(\overline{A})")

## Copula: C[F(Aₒ),F(Tₒ)]
JPD_AT, Cop_AT, plt_cop_AT, plt_cop_AT_OG = copula2d_fit_eval(GaussianCopula,allA̅,allT̅,A̅_Fit,T̅_Fit,2^16,100)
### Add labels to the copula density plots
plot!(plt_cop_AT_OG, xlabel=L"\overline{A}", ylabel=L"\overline{T}")
plot!(plt_cop_AT, xlabel=L"P(\overline{A})", ylabel=L"P(\overline{T})")

## Copula: C[F(tᶜ),F(Aₒ)]
JPD_tᶜA, Cop_tᶜA, plt_cop_tᶜA, plt_cop_tᶜA_OG = copula2d_fit_eval(GumbelCopula,allt̅ᶜ,allA̅,t̅ᶜ_Fit,A̅_Fit,2^16,100)
### Add labels to the copula density plots
plot!(plt_cop_tᶜA_OG, xlabel=L"\overline{t}^c", ylabel=L"\overline{A}_o")
plot!(plt_cop_tᶜA, xlabel=L"P(\overline{t}^c)", ylabel=L"P(\overline{A}_o)")

#############################################################################################
### Sample from resulting joint probability distribution P(t̅,A̅)
# Binning of of the conditioning variable t̅
## Range for t̅ (lower and upper bound)   
t̅ᶜᵣ_hrange = mean(allt̅ᶜᵣ)+std(allt̅ᶜᵣ)   

σᴮ = std(Δtᶜᵣ_Fit)    # Use of standard deviation Δt̅ᶜᵣ to determine width of bin
wᴮ = 2*σᴮ   # Width of bin

t̅ᵣˡᵇ = -(Int(floor(t̅ᶜᵣ_hrange/wᴮ))+0.5)*wᴮ   
t̅ᵣᵘᵇ = (Int(floor(t̅ᶜᵣ_hrange/wᴮ))+0.5)*wᴮ 
Nᴮ = Int(floor((t̅ᵣᵘᵇ-t̅ᵣˡᵇ)/wᴮ)) + 1 # Number of bins
t̅ᵣ_bins = range(t̅ᵣˡᵇ,t̅ᵣᵘᵇ,Nᴮ)   # Central values of bins for the t̅ range

plt_tcbins = plot(xlab=L"t̅ᵣ", ylab=L"A̅")
for i ∈ 1:Nᴮ
    plot!(plt_tcbins, [t̅ᵣ_bins[i]; t̅ᵣ_bins[i]], [0; maxA̅], ls=:dash, leg=:false)
end

# Compute the distribution in each tᶜ bin based on the A samples that belong to it
A̅_WeiFits = zeros(Float64,Nᴮ,2)
A̅_WeiModes = zeros(Float64,Nᴮ)
# plt_BinDist = plot(xlab=L"\overline{t}^c_r", ylab=L"\overline{A}", zlab=L"P(\overline{A})")
plt_BinDist = plot(xlab=L"\overline{A}", ylab=L"P(\overline{A})")
# Distribution of Aₒ per tᶜ bin
for j ∈ 1:Nᴮ
    t̅ᶜᵣ = t̅ᵣˡᵇ + j*wᴮ - wᴮ/2 # Which bin?
    t̅ᶜᵣ_samp, A̅_samp = Ø[:], Ø[:]
    for i ∈ 1:length(allA̅)
        if allt̅ᶜᵣ[i] < (t̅ᶜᵣ+wᴮ/2) && allt̅ᶜᵣ[i] > (t̅ᶜᵣ-wᴮ/2)
            push!(t̅ᶜᵣ_samp,allt̅ᶜᵣ[i])
            push!(A̅_samp,allA̅[i])
        end
    end
    println("Number of samples in this bin: $(length(A̅_samp))")

    dataset = A̅_samp;   dist_type = Weibull;  Nbins = 2^9
    pdf_values, fitted_dist, dist_params, samp_params, hst_plt, QQplt, A̅_Wrang = dist_fit(dataset, dist_type, Nbins)
    # plot3d!(plt_BinDist, t̅ᶜᵣ*ones(Nbins), A̅_Wrang, pdf_values, lw=2, lab="t̅ᵣ= $(round(t̅ᶜᵣ*1000)/1000)")
    plot!(plt_BinDist, A̅_Wrang, pdf_values, lw=2, lab="t= $(round(t̅ᶜᵣ*1000)/1000)")
    # plot3d!(hst_plt,  title="PDF - P(A̅ₒ|t̅ᶜᵣ bin = $(round(t̅ᶜᵣ*1000)/1000)", xlab=L"\overline{A}", ylab=L"P(\overline{A})")
    # display(hst_plt)

    A̅_WeiFits[j,:] = dist_params[:]
    kʷ = dist_params[1]
    λʷ = dist_params[2]
    mode_value = λʷ*((kʷ-1)/kʷ)^(1/kʷ)
    A̅_WeiModes[j] = mode_value
    # println("Weibull Mode Value: $mode_value")
end
# display(plt_BinDist)

#############################################################################################
### Sample from resulting joint probability distribution P(A̅,T̅ᵣ)
# Binning of of the conditioning variable A̅
## Range for A̅ (lower and upper bound)   
A̅_hrange = maxA̅#-std(A̅_Fit)   
 
σᴮ = std(A̅_Fit)    # Use of standard deviation Δt̅ᶜᵣ to determine width of bin
wᴮ = σᴮ/2   # Width of bin

A̅ˡᵇ = 0.0   
A̅ᵘᵇ = (Int(floor(A̅_hrange/wᴮ))+0.5)*wᴮ 
Nᴮ = Int(floor((A̅ᵘᵇ-A̅ˡᵇ)/wᴮ)) + 1  # Number of bins
A̅_bins = range(A̅ˡᵇ,A̅ᵘᵇ,Nᴮ)   # Central values of bins for the A̅ range

plt_Abins = plot(xlab=L"A̅", ylab=L"T̅ᵣ")
for i ∈ 1:Nᴮ
    plot!(plt_Abins, [A̅_bins[i]; A̅_bins[i]], [0; maxT̅ᵣ], ls=:dash, leg=:false)
end

# Compute the distribution in each tᶜ bin based on the A samples that belong to it
T̅ᵣ_LogNormFits = zeros(Float64,Nᴮ,2)
T̅ᵣ_LogNormModes = zeros(Float64,Nᴮ)
# plt_BinDist = plot(xlab=L"\overline{A}", ylab=L"\overline{T}_r", zlab=L"P(\overline{T}_r)")
plt_BinDist2 = plot(xlab=L"\overline{T}_r", ylab=L"P(\overline{T}_r)")
# Distribution of T̅ᵣ per A̅ bin
for j ∈ 1:Nᴮ
    A̅ = A̅ˡᵇ + j*wᴮ - wᴮ/2 # Which bin?
    A̅_samp, T̅ᵣ_samp = Ø[:], Ø[:]
    for i ∈ 1:length(allT̅ᵣ)
        if allA̅[i] < (A̅+wᴮ/2) && allA̅[i] > (A̅-wᴮ/2)
            push!(A̅_samp,allA̅[i])
            push!(T̅ᵣ_samp,allT̅ᵣ[i])
        end
    end
    println("Number of samples in this bin: $(length(T̅ᵣ_samp))")

    dataset = T̅ᵣ_samp;   dist_type = LogNormal;  Nbins = 2^9
    pdf_values, fitted_dist, dist_params, samp_params, hst_plt, QQplt, T̅ᵣ_LNrang = dist_fit(dataset, dist_type, Nbins)
    # plot3d!(plt_BinDist2, A̅*ones(Nbins), T̅ᵣ_LNrang, pdf_values, lw=2, lab="A̅= $(round(A̅*1000)/1000)")
    plot!(plt_BinDist2, T̅ᵣ_LNrang, pdf_values, lw=2, lab="A̅= $(round(A̅*1000)/1000)")
    # plot3d!(hst_plt,  title="PDF - P(T̅ᵣ|A̅ bin = $(round(A̅*1000)/1000)", xlab=L"\overline{T}_r", ylab=L"P(\overline{T}_r)")
    # display(hst_plt)

    T̅ᵣ_LogNormFits[j,:] = dist_params[:]
    μᴸᴺ = dist_params[1]
    σᴸᴺ = dist_params[2]
    mode_value = σᴸᴺ*((μᴸᴺ-1)/μᴸᴺ)^(1/μᴸᴺ)
    T̅ᵣ_LogNormModes[j] = mode_value
    # println("LogNormal Mode Value: $mode_value")
end
# display(plt_BinDist2)

#############################################################################################
# Some histograms
hplt_TA = histogram2d(allT̅, allA̅, normalize=:pdf, bins=:sqrt, show_empty_bins=true, color=:plasma, xlab = L"\overline{T}", ylab = L"\overline{A}")
hplt_tcA = histogram2d(allt̅ᶜ, allA̅, normalize=:pdf, bins=:sqrt, show_empty_bins=true, color=:plasma, xlab = L"\overline{t}", ylab = L"\overline{A}")
hplt_tcrA = histogram2d(allt̅ᶜᵣ, allA̅, normalize=:pdf, bins=:sqrt, show_empty_bins=true, color=:plasma, xlab = L"\overline{t}_r", ylab = L"\overline{A}")

#############################################################################################
# Sampling of A,T and tᶜ parameters for NoGEEs number of Gaussian Elementary Envelopes 
T̅, A̅, t̅ᶜ = [Ø[:] for _ = 1:3]
A̅_range = range(0, maxA̅, length=2^9)
T̅_range = range(0, maximum(allT̅), length=2^9)
NoGEEs = 10000

for i ∈ 1:NoGEEs
    t̅ᶜᵢ = rand(t̅ᶜ_Fit)
    while t̅ᶜᵢ > (mean(allt̅ᶜ)+std(allt̅ᶜ)) || t̅ᶜᵢ < (mean(allt̅ᶜ)-std(allt̅ᶜ))
        t̅ᶜᵢ = rand(t̅ᶜ_Fit)
    end
    push!(t̅ᶜ, t̅ᶜᵢ)
end

# Conditional sampling for A̅
wᴮ = 2*std(Δtᶜ_Fit)

# A: Sampling from copula 
plt_weibs_cop = plot(xlab=L"\overbar{A}" ,ylab="Density")
for i ∈ 1:NoGEEs
    t̅ᶜ_samp, A̅_samp, _ = conditional_sampling(JPD_tᶜA,1000,t̅ᶜ[i],wᴮ)
    pdf_A̅, fitted_dist, _ = dist_fit(A̅_samp, Weibull, 2^9)
    push!(A̅, rand(fitted_dist))
    plot!(plt_weibs_cop, A̅_range,pdf_A̅, lw=2, lab=L"P(A̅)"*"for GEE $i")
end
plot!(hplt_tcA, [t̅ᶜ], [A̅], seriestype=:scatter, lab="Copula Sampled")

# Conditional sampling for T̅
wᴮ = 0.5*std(A̅_Fit)

# A: Sampling from copula 
plt_log_cop = plot(xlab=L"\overbar{T}" ,ylab="Density")
for i ∈ 1:NoGEEs
    A̅_samp, T̅_samp,_ = conditional_sampling(JPD_AT,1000,A̅[i],wᴮ)
    pdf_T̅, fitted_dist, _ = dist_fit(T̅_samp, LogNormal, 2^9)
    push!(T̅, rand(fitted_dist))
    plot!(plt_log_cop, T̅_range,pdf_T̅, lw=2, lab=L"P(T̅)"*"for GEE $i")
end
plot!(hplt_TA, [T̅], [A̅], seriestype=:scatter, lab="Copula Sampled")

#############################################################################################
# Plots
# plot!(hplt_TA, [T̅], [A̅], seriestype=:scatter, lab="Sampled")

display(hplt_tcA)
hplt1 = histogram2d(t̅ᶜ,A̅,bins=:sqrt, show_empty_bins=true, color=:plasma, xlab = L"\overline{t}^c", ylab = L"\overline{A}")
display(hplt1)
hplt_tcA = histogram2d(allt̅ᶜ, allA̅, normalize=:pdf, bins=:sqrt, show_empty_bins=true, color=:plasma, xlab = L"\overline{t}", ylab = L"\overline{A}")
plot!(xlim=(-15,15))
display(hplt_tcA)

display(hplt_TA)
hplt2 = histogram2d(T̅,A̅,bins=:sqrt, show_empty_bins=true, color=:plasma, xlab = L"\overline{T}", ylab = L"\overline{A}")
display(hplt2)