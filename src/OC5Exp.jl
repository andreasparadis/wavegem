# Load necessary modules
using Plots, LaTeXStrings, LinearAlgebra, DelimitedFiles
using FFTW, DSP, BSplineKit
using Statistics, StatsBase, Distributions, Optim, ExtremeStats
using CurveFit: linear_fit
using StatsPlots
import ColorSchemes.darkrainbow

gr(fontfamily = "Computer Modern", titlefont = (11, "New Century Schoolbook Bold"))
cb = darkrainbow

# Include necessary scripts for functions
include("func/text_process.jl")
include("func/signal_processing.jl")
include("func/peak_detect.jl") 
include("func/directories.jl")
include("func/stat_process.jl")
include("func/jonswap.jl")

#############################################################################################
# PATHS
libpath = joinpath(pwd(),"library","SE","OFAST_FOWT")
outpath = "/run/media/data_storage/UCY/TETHYS/DISSEMINATION/TORQUE/AP_Revision/Figures/"

## OC5 - Phase 2 - Experimental mooring line tension - Hs=7.1m, Tp=12.1s (Only for case 7m,12s)
oc5_fid = joinpath(libpath, "oc5_phase2_experiment_lc33") 
Exp_oc5 = parse_fxw(oc5_fid, 2)
toc5 = Exp_oc5[3395:end,1]
RespVarOC5 = Exp_oc5[3395:end,29]

## Simulations
# oc5_fid = joinpath(libpath, "3_OC4Semi_OG","oc5_phase2_experiment","lc33","postOFAST","outD_") 
oc5_fid = joinpath(libpath, "1_OC4Semi","oc5_phase2_experiment","lc33_lin","postOFAST","outD_") 
# oc5_fid = joinpath(libpath, "3_OC4Semi_OG","JONSWAP","Hs7_1Tp12_1g2_2","postOFAST","outD_")
# oc5_fid = "/home/andreasp/WAVEGEM/library/SE/LEH/14/0/postOFAST/outD_"
Exp_oc5 = parse_fxw(oc5_fid, 5)
toc5 = Exp_oc5[3395:end,1]
RespVarOC5 = Exp_oc5[3395:end,8]

RefVarOC5 = rms(RespVarOC5)
# RefVarOC5 = RespVarOC5[1]
RespVarOC5_Peaks, tOC5_Peaks,_ = peaks_max_ext(RespVarOC5,toc5, rms(RespVarOC5), 0, false)
SampVarOC5 = RespVarOC5_Peaks./RefVarOC5 .-1  # Sample

plt_timeseries = plot(toc5,RespVarOC5, xlab="t [s]", ylab="F [kN]", title="OC5 - Phase 2 experiments - FairTen2")
plot!(plt_timeseries, tOC5_Peaks, RespVarOC5_Peaks, seriestype=:scatter, mc=:red, markersize=1)

# Spectral Analysis
freq, mag, phi, df, _, Nfft, _ = one_side_asp(RespVarOC5, toc5)
## JONSWAP peak spectral amplitude
dfⱼ = df # dfⱼ = fsp[2]-fsp[1]
Ncut = Nfft # Ncut = Int(round((fcut - fsp[2])/dfⱼ + 1))
fⱼ,Sⱼ = spectrum(7.1,12.1,2.2,1/freq[end],1/freq[2],Ncut) # Generate JONSWAP spectrum
η̂ = sqrt.(2*Sⱼ*dfⱼ)

plt_asp = plot(title="Spectral analysis", ylab=L"A~[m]",palette=[cb[11];cb[4];cb[8]])
plot!(freq,mag,lab="OC5")
plot!(fⱼ,η̂, lab="JONSWAP", lw=2, lc=:yellow)
plot!(xlim=(0,0.6))

plt_ang = plot(ylab=L"\phi~[rad]",palette=[cb[11];cb[4];cb[8]])
plot!(freq,unwrap(phi), lab="OC5")
# plot!(xlim=())

plt_spectral = plot(plt_asp, plt_ang, layout=@layout [a;b])
display(plt_spectral)

# # Generalised Extreme Value distribution fitting
# fitted_dist_OC5, ξ_fit_OC5, σ_fit_OC5, μ_fit_OC5, Pfit_OC5, Φfit_OC5, Qfit_OC5, Φemp_OC5, Qemp_OC5, hplt_OC5, QQ_Fit_OC5, xrangeOC5 = GEV_fit(SampVarOC5)

# Exponential fit
Pfit_OC5, fitted_dist_OC5, dist_params_OC5, samp_params_OC5, hplt_OC5, QQ_Fit_OC5 = dist_fit(SampVarOC5, Exponential, 2^9)
# k = fitted_dist_OC5.α;    λ = fitted_dist_OC5.θ 
λ = dist_params_OC5[1]
xrangeOC5 = range(minimum(SampVarOC5), maximum(SampVarOC5), 2^9)
Φfit_OC5 = cdf.(fitted_dist_OC5, xrangeOC5)
Qfit_OC5 = 1.0 .- Φfit_OC5   # Theoretical quantile function
SortSampVarOC5 = sort(SampVarOC5)
Φemp_OC5 = (1:length(SampVarOC5)) ./ length(SampVarOC5)   # Empirical cdf
Qemp_OC5 = 1.0 .- Φemp_OC5

plt_OC5 = plot(hplt_OC5, QQ_Fit_OC5, layout=@layout [a;b])

# Exceedance probability - OC5 experiment
# plt_lab = "OC5: Q(ξ=$(round(ξ_fit_OC5*1e3)/1e3), σ=$(round(σ_fit_OC5*1e3)/1e3), μ=$(round(μ_fit_OC5*1e3)/1e3))"
plt_lab = "OC5: Q(λ=$(round(λ*1e3)/1e3))"
plt_exceed = plot(title="Probability of exceedance - Mooring line tension", xlab=L"\overline{F}_{moor}^{i}", ylab=L"P_{exceed}", 
    palette=[cb[11]; cb[11]; cb[8]; cb[8]; cb[4]; cb[4]; cb[1]; cb[1];])
plot!(xrangeOC5, Qfit_OC5, yscale=:log10, ylim=(1e-4,1), 
    lab=plt_lab, lw=1, ls=:dot)
plot!(sort(SampVarOC5), Qemp_OC5, yscale=:log10, ylim=(1e-4,1), lab=L"\mathrm{OC5:~Q_{empirical}}", lw=2)

display(plt_OC5)
display(plt_exceed)
# savefig(plt_OC5,joinpath(outpath,"OC5_FairTen_Fit_Fi.svg"))
# savefig(plt_exceed,joinpath(outpath,"FairTen_Fi_Exceed.svg"))

# plt_all = plt_exceed
# plot!(plt_all, xrangeOC5, Qfit_OC5, yscale=:log10, ylim=(1e-4,1), 
#     lab="Sim-100m: Q(λ=$(round(λ*1e3)/1e3))", lw=1, ls=:dot)
# plot!(plt_all, sort(SampVarOC5), Qemp_OC5, yscale=:log10, ylim=(1e-4,1), lab=L"\mathrm{Sim-100m:~Q_{empirical}}", lw=2)
# display(plt_all)
# savefig(plt_exceed,joinpath(outpath,"FairTen_Fi_Exceed_altcomp.svg"))