# Load necessary modules
using Plots, PGFPlotsX, LaTeXStrings, DelimitedFiles
using LinearAlgebra, FFTW, DSP, BSplineKit
using Statistics, StatsBase, StatsPlots, Distributions 
using HypothesisTests, Copulas, Optim, ExtremeStats, InformationMeasures
using GaussianMixtures, Clustering
using SQLite, DataFrames
import ColorSchemes.darkrainbow
import ColorSchemes.nipy_spectral

# gr(fontfamily = "Computer Modern", titlefont = (11, "New Century Schoolbook Bold"))

push!(PGFPlotsX.CUSTOM_PREAMBLE, "\\usepackage{amsmath}")
pgfplotsx()

# Set global defaults for PGFPlotsX
default(
    # size = (500, 400),
    titlefontsize = 16,
    guidefontsize = 14,
    tickfontsize = 14,
    legendfontsize = 12,
    legend_position = :topright,
    fontfamily = "serif"
)
cb = darkrainbow

# Include necessary scripts for functions
include("func/text_process.jl"); include("func/signal_processing.jl")
include("func/peak_detect.jl");  include("func/runge_kutta.jl")
include("func/fugees.jl");       include("func/directories.jl")
include("func/wave_theory.jl");  include("func/jonswap.jl")
include("func/stat_process.jl"); include("func/SQLiteQueries.jl")
include("func/cet.jl")
include("WAVEGEM.jl")              # Settings (docs/plan.md, step R1)
import .WAVEGEM

#############################################################################################
# INPUT
# Settings (FOWT, its natural periods, library paths, CET, reference tension) come from
# WAVEGEM.jl, and what depends on the case (case names, paths) from WAVEGEM.case(Hₛ, Tₚ).
# Only the choices of this script are here.
const T₀ₛ, T₀ₕ, T₀ₚ = WAVEGEM.FOWT   # FOWT natural periods [s] (surge, heave, pitch)

# TO RUN ISOLATED CASE OF Hₛ,Tₚ, RESTART THE LANGUAGE SERVER (Alt+J > Alt+R), i.e. CLEAN MAIN SCOPE
Hₛⱼ, Tₚⱼ::Float64 = 8.0, 12.0    # Significant wave height [m], Peak wave period [m]
Nbins::Int = 2^9
cs = WAVEGEM.case(Hₛⱼ, Tₚⱼ)

# FLAGS
fgee::Int = 1    # GEEs of the 1st (1) or the 2nd (2) pass; statistics treat the passes apart
wtot = true      # Write total stats - Use to store the summarised datasets from multiple cases
fplot = true    # Save plots

# PATHS
case_id, case_label = cs.case_id, cs.case_label
case_str = cet_info(WAVEGEM.CET).label
case_str == "MaxFair" || error("StatsERGEEs normalises by the initial fairlead tension: set WAVEGEM.CET = 1 (MaxFair)")

CasePath = joinpath(cs.summ_dir, WAVEGEM.FOWT_mdl)   # <case>/<dstr>/0/<FOWT>
# Outputs of this script: per case <FOWT>/StatsERGEEs/P<fgee>/, pooled TotStats/StatsERGEEs/P<fgee>/
stats_path = WAVEGEM.stage_dir(cs, WAVEGEM.FOWT_mdl, "StatsERGEEs"; fgee)
tot_path = WAVEGEM.totstats_dir(WAVEGEM.stats_path, "StatsERGEEs"; fgee)
mkpath(stats_path); mkpath(tot_path)

ofast_db_path = joinpath(CasePath,"OFastResp_$(case_label).db")  # OFastResp db path
clean_db_path = WAVEGEM.clean_db_file(cs, WAVEGEM.FOWT_mdl, fgee)  # CleanDsets db (BatchCleanDatasets.jl)
ergeestats_db_path = joinpath(stats_path,"ERGEEsStats_$(case_label).db") # ERGEEsStats db path
allclean_db_path = joinpath(WAVEGEM.totstats_dir(WAVEGEM.stats_path, "AggregateCleanDBs"; fgee), "CleanDsets.db")
allergees_db_path = joinpath(tot_path,"ERGEEsStats.db")

#############################################################################################
GEE_dsets_clean, CWE_dsets_clean, Δt_datasets, FairTen = read_clean_dbs(clean_db_path)
all_GEE_dsets, all_CWE_dsets, all_Δt_dsets, all_Fmoor = read_combined_clean_db(allclean_db_path)

#############################################################################################
## GEV distribution fitting & Fairlead tension exceedance probability
if wtot
    SampVar = all_Fmoor[:]
else
    SampVar = FairTen[:]
end

fitted_dist, ξ_fit, σ_fit, μ_fit, Pfit, Φfit, Qfit, Φemp, Qemp, GEV_CCDF, hplt, QQplt, CCDFplt, xrange, metrics = GEV_fit(SampVar)
### Reference variable for normalisation (initial or rrms)
RefVar = WAVEGEM.Fᵢʳᵉᶠ[WAVEGEM.whichFOWT] # Initial fairlead tension [kN]
F̅₁ₚ = quantile(fitted_dist, 0.99); F₁ₚ = (F̅₁ₚ+1)*RefVar  # Threshold for the top 1%
GEV_pars = ("Fi_moor", ξ_fit, σ_fit, μ_fit, F̅₁ₚ, metrics["NMSE"], metrics["AIC"], metrics["BIC"], metrics["KS_Stat"])

### Multiplot
plot!(hplt, title= L"\text{PDF - }\mathrm{f(\overline{F}_{moor}^{i})}", xlab=L"\overline{F}_{moor}^{i}", ylab=L"f(\overline{F}_{moor}^{i})")
plot!(CCDFplt, title="Exceedance Probability", xlab=L"\overline{F}_{moor}^{i}", ylab=L"P_{exceed}")
plt_FmoorFit = plot(hplt, QQplt, CCDFplt, layout=@layout [a ; b c])

# Write to databases
if wtot
    init_ergees_stats_db(allergees_db_path)
    add_gev_distr(allergees_db_path, GEV_pars)
    add_gev_quantiles(allergees_db_path, GEV_CCDF)

    display(plt_FmoorFit)
    savefig(plt_FmoorFit,joinpath(tot_path,"Fi_moor_Fit.pdf"))
    savefig(CCDFplt,joinpath(tot_path,"GEV_FairTen_Exceed.pdf"))
else
    init_ergees_stats_db(ergeestats_db_path)
    add_gev_distr(ergeestats_db_path, GEV_pars)
    add_gev_quantiles(ergeestats_db_path, GEV_CCDF)

    savefig(plt_FmoorFit,joinpath(stats_path,"Fi_moor_Fit.pdf"))
    savefig(CCDFplt,joinpath(stats_path,"GEV_FairTen_Exceed_$case_id.pdf"))
end

#############################################################################################
# FITTING STATISTICAL DISTRIBUTIONS
## Clean datasets
A̅, T̅, T̅ᵣ, t̅ᶜ, t̅ᶜᵣ, Ωₙ, ϕₙ = [GEE_dsets_clean[:,i] for i ∈ 1:7]
Ω, ϕ̃, ΔT̅ₑᵥ, N̅ᴳᴱᴱ, maxA̅_cl = [CWE_dsets_clean[:,i] for i ∈ 1:5]
Δt̅ᶜ, Δt̅ᶜᵣ = [Δt_datasets[:,i] for i ∈ 1:2]

# Express ϕ̃ ∈ [0,1] for Beta fit
CWE_dsets_clean[:,2] = (CWE_dsets_clean[:,2] .+ π) ./ (2π)
all_CWE_dsets[:,2] = (all_CWE_dsets[:,2] .+ π) ./ (2π)
# Shift Δt̅ᶜ marginal distributions
Δt̅ᶜ_shift = floor(minimum(all_Δt_dsets[:,1]), digits=3) 
Δt̅ᶜₛ = all_Δt_dsets[:,1] .- Δt̅ᶜ_shift   # shifted Δt̅ᶜ
Δt̅ᶜᵣ_shift = floor(minimum(all_Δt_dsets[:,2]), digits=3) 
Δt̅ᶜᵣₛ = all_Δt_dsets[:,2] .- Δt̅ᶜᵣ_shift    # shifted Δt̅ᶜᵣ

## GEV distribution fit for A̅
if wtot
    SampVar = all_GEE_dsets[:,1]
else
    SampVar = A̅[:]
end
fitted_dist, ξ_fit, σ_fit, μ_fit, Pfit, Φfit, Qfit, Φemp, Qemp, GEV_CCDF, hplt, QQplt, CCDFplt, xrange, metrics = GEV_fit(SampVar)
A̅₁ₚ = quantile(fitted_dist, 0.99)
GEV_pars = ("A", ξ_fit, σ_fit, μ_fit, A̅₁ₚ, metrics["NMSE"], metrics["AIC"], metrics["BIC"], metrics["KS_Stat"])

plot!(hplt, title= latexstring(raw"\text{PDF - }\mathrm{f(\overline{A})}"), xlab=latexstring(raw"\overline{A}"), ylab=latexstring(raw"f(\overline{A})"))
plot!(CCDFplt, title= latexstring(raw"\text{CCDF - }\mathrm{S(\overline{A})}"), xlab=latexstring(raw"\overline{A}"), ylab=latexstring(raw"S(\overline{A})"))
plt_Anorm = plot(hplt, QQplt, CCDFplt, layout=@layout [a ; b c])

if wtot
    add_gev_distr(allergees_db_path, GEV_pars)
    display(plt_Anorm); savefig(plt_Anorm,joinpath(tot_path,"A_dist.pdf"))
else
    add_gev_distr(ergeestats_db_path, GEV_pars)
    display(plt_Anorm); savefig(plt_Anorm,joinpath(stats_path,"A_dist.pdf"))
end

## GEV distribution fit for maxA̅
if wtot
    SampVar = all_CWE_dsets[:,end]
else
    SampVar = maxA̅_cl[:]
end
fitted_dist, ξ_fit, σ_fit, μ_fit, Pfit, Φfit, Qfit, Φemp, Qemp, GEV_CCDF, hplt, QQplt, CCDFplt, xrange, metrics = GEV_fit(SampVar)
maxA̅₁ₚ = quantile(fitted_dist, 0.99)
GEV_pars = ("maxA", ξ_fit, σ_fit, μ_fit, maxA̅₁ₚ, metrics["NMSE"], metrics["AIC"], metrics["BIC"], metrics["KS_Stat"])

plot!(hplt, title= latexstring(raw"\text{PDF - }\mathrm{f(\overline{A}_{max})}"), xlab=latexstring(raw"\overline{A}_{max}"), ylab=latexstring(raw"f(\overline{A}_{max})"))
plot!(CCDFplt, title= latexstring(raw"\text{CCDF - }\mathrm{S(\overline{A}_{max})}"), xlab=latexstring(raw"\overline{A}_{max}"), ylab=latexstring(raw"S(\overline{A}_{max})"))
plt_Anorm = plot(hplt, QQplt, CCDFplt, layout=@layout [a ; b c])

if wtot
    add_gev_distr(allergees_db_path, GEV_pars)
    display(plt_Anorm); savefig(plt_Anorm,joinpath(tot_path,"maxA_dist.pdf"))
else
    add_gev_distr(ergeestats_db_path, GEV_pars)
    display(plt_Anorm); savefig(plt_Anorm,joinpath(stats_path,"maxA_dist.pdf"))
end

## Student's distribution fit for t̅ᶜᵣ
if wtot
    SampVar = all_GEE_dsets[:,5]
else
    SampVar = t̅ᶜᵣ[:]
end
# Initial parameter guesses: [μ, σ, ν]
initial_params = [0.183, 2.918, 10]
lower_bounds = [mean(SampVar)-5*std(SampVar); 0.0; 2.0]
upper_bounds = [mean(SampVar)+5*std(SampVar); 20.0; 100.0]
# Fit
fitted_params, fitted_dist, hst_tcd, QQ_tcd, CCDF_tcd, metrics = student_fit(SampVar, initial_params, lower_bounds, upper_bounds)
# Metrics
TDist_pars = ("tcd", fitted_params[1], fitted_params[2], fitted_params[3], metrics["NMSE"], metrics["AIC"], metrics["BIC"], metrics["KS_Stat"])

plot!(hst_tcd, title= latexstring(raw"\text{PDF - }\mathrm{f(\overline{t}^c_{d})}"), xlab=latexstring(raw"\overline{t}^c_{d}"), ylab=latexstring(raw"f(\overline{t}^c_{d})"))
plot!(CCDF_tcd, title= latexstring(raw"\text{CCDF - }\mathrm{S(\overline{t}^c_{d})}"), xlab=latexstring(raw"\overline{t}^c_{d}"), ylab=latexstring(raw"S(\overline{t}^c_{d})"))
plt_tcd = plot(hst_tcd, QQ_tcd, CCDF_tcd, layout=@layout [a ; b c])

if wtot
    add_TDist(allergees_db_path, TDist_pars)
    display(plt_tcd); savefig(plt_tcd,joinpath(tot_path,"tcd_Tdist.pdf"))
else
    add_TDist(ergeestats_db_path, TDist_pars)
    display(plt_tcd); savefig(plt_tcd,joinpath(stats_path,"tcd_Tdist.pdf"))
end

## Gaussian Mixture Model Clustering
# GMMPlots = []
# GMM_img_names = []
### Δt̅ᶜᵣ
_,_,_,_,Δt̅ᶜᵣ₁, Δt̅ᶜᵣ₂,R₁_stats, R₂_stats,_ = gmm_cluster(Δt̅ᶜᵣ, "Δt̅ᶜᵣ", 0)
FitFuncs, EmpFuncs, fitted_dist, _, _, _, StatPlots, _ = mixture_dist_fit(Δt̅ᶜᵣ, R₁_stats, R₂_stats, 2^9)
FitPlot = plot(StatPlots[1], StatPlots[2], StatPlots[3], layout = @layout[a; b c])
# push!(GMMPlots, FitPlot);    push!(GMM_img_names, "Dtcd_GMM")
#### Mapping the low regime ∈ [0,1] for Beta distribution
# Tlb = Tcut/T₀ₚ;  Tub = Tₑ/T₀ₚ
# Δt̅ᶜᵣ₁ = (Δt̅ᶜᵣ₁ .- Tlb) ./ (Tub-Tlb)
#### Shifting of high regime to enable the fit
Δt̅ᶜᵣ₂_shift = floor(minimum(Δt̅ᶜᵣ₂), digits=3) 
Δt̅ᶜᵣ₂ = Δt̅ᶜᵣ₂ .- Δt̅ᶜᵣ₂_shift
Δt_datasets_append = (Δt̅ᶜ, Δt̅ᶜᵣ, Δt̅ᶜᵣ₁, Δt̅ᶜᵣ₂)

GMMPlots = []
GMM_img_names = []
all_Δt_dsets_append = if wtot 
    # Δt̅ᶜᵣ
    _,_,Δt̅ᶜᵣ₁, Δt̅ᶜᵣ₂,_,_,R₁_stats, R₂_stats,_ = gmm_cluster(all_Δt_dsets[:,2], "Δt̅ᶜᵣ", 0)
    FitFuncs, EmpFuncs, fitted_dist, _, _, _, StatPlots, _ = mixture_dist_fit(all_Δt_dsets[:,2], R₁_stats, R₂_stats, 2^9)
    FitPlot = plot(StatPlots[1], StatPlots[2], StatPlots[3], layout = @layout[a; b c])
    push!(GMMPlots, FitPlot);    push!(GMM_img_names, "Dtcd_GMM")

    #### Mapping the low regime ∈ [0,1] for Beta distribution
    # Tlb = Tcut/T₀ₚ;  Tub = Tₑ/T₀ₚ
    # Δt̅ᶜᵣ₁ = (Δt̅ᶜᵣ₁ .- Tlb) ./ (Tub-Tlb)
    ## Shifting of high regime to enable the fit
    Δt̅ᶜᵣ₂_shift = floor(minimum(Δt̅ᶜᵣ₂), digits=3)
    println("Δt̅ᶜᵣ₂_shift = ", Δt̅ᶜᵣ₂_shift)
    Δt̅ᶜᵣ₂ = Δt̅ᶜᵣ₂ .- Δt̅ᶜᵣ₂_shift
    (Δt̅ᶜₛ, Δt̅ᶜᵣₛ, Δt̅ᶜᵣ₁, Δt̅ᶜᵣ₂)
end

## Rest of fits
Nvar_GEE = size(GEE_dsets_clean)[2]
Nvar_CWE = size(CWE_dsets_clean)[2]

## Variable labels for LaTeX notation
GEE_fvars = (raw"\overline{A}", raw"\overline{T}",raw"\overline{T}_d",
    raw"\overline{t}^c",raw"\overline{t^c}_d", raw"\Omega_n", raw"\phi_n")
CWE_fvars = (raw"\Omega", raw"\tilde{\phi}", raw"\Delta\overline{T}_{ev}", raw"\overline{N}", raw"\overline{A}_{max}")
Δt_fvars = (raw"(\overline{\Delta t^c})_s", raw"(\overline{\Delta t^c}_d)_s",
            raw"\overline{\Delta t^c}_{d1})", raw"(\overline{\Delta t^c}_{d2})_s")
## Filenames of figures to save
GEE_ffnames = ("A_dist2","T_dist","Td_dist","tc_dist","tcd_dist","Omn_dist","phin_dist")
CWE_ffnames = ("Om_dist","phi_tld_dist","DTev_dist","N_dist","maxA_dist2")
Δt_ffnames = ("Dtc_dist_shift", "Dtcd_dist_shift", "Dtcd_dist_1_map", "Dtcd_dist_2_shift")

GEE_dist_types = (Weibull, InverseGaussian, InverseGaussian, Normal, Normal, Gamma, Uniform)
CWE_dist_types = (LogNormal, Beta, Gamma, Normal, Normal)
Δt_dist_types = (Weibull, Weibull, Uniform, Weibull)

IndexFitVar = 0
NoFitVars = length(GEE_fvars) + length(CWE_fvars) + length(Δt_fvars)
Dist_stats = zeros(Float64,NoFitVars,12) # [Π₁ Π₂ μ σ med() modes() skew() kurt() NMSE AIC BIC KS_Stat]
Øᵃⁿʸ = Array{Any}(undef,0)
AllFitPlots, GEE_fit_dist, CWE_fit_dist, Δt_fit_dist = [Øᵃⁿʸ[:] for _ = 1:4]
DistTypes, plt_img_names = Array{String}(undef,0), Array{String}(undef,0)

# metrics = distr_fit_metrics(CWE_dsets_clean[:,3], Gamma(3.281,10.589), 2^9)
# println(metrics)

for i ∈ 1:Nvar_GEE
    global IndexFitVar += 1
    dataset = GEE_dsets_clean[:,i]; dist_type = GEE_dist_types[i]
    if wtot
        dataset = all_GEE_dsets[:,i]
    end

    FitFuncs, EmpFuncs, fit_dist, dist_params, samp_params, metrics, StatPlots = dist_fit(dataset, dist_type, Nbins)

    plot!(StatPlots[1], title= latexstring(raw"\text{PDF - }\mathrm{f(", GEE_fvars[i], ")}"), xlab=latexstring(GEE_fvars[i]), ylab=latexstring("f(", GEE_fvars[i], ")"))
    plot!(StatPlots[3], title= latexstring(raw"\text{CCDF - }\mathrm{S(", GEE_fvars[i], ")}"), xlab=latexstring(GEE_fvars[i]), ylab=latexstring("S(", GEE_fvars[i], ")"))
    FitPlot = plot(StatPlots[1], StatPlots[2], StatPlots[3], layout = @layout[a; b c])
    push!(AllFitPlots, FitPlot);    push!(plt_img_names, GEE_ffnames[i])
    push!(DistTypes,string(dist_type))

    Dist_stats[IndexFitVar,:] = extract_fit_summary(fit_dist, metrics)
    push!(GEE_fit_dist, fit_dist)
end
Aₒ_Fit, Tₒ_Fit, Tₒᵣ_Fit, tᶜ_Fit, tᶜᵣ_Fit = [GEE_fit_dist[i] for i ∈ 1:5]

for i ∈ 1:Nvar_CWE
    global IndexFitVar += 1
    dataset = CWE_dsets_clean[:,i];   dist_type = CWE_dist_types[i]
    if wtot
        dataset = all_CWE_dsets[:,i]
    end

    FitFuncs, EmpFuncs, fit_dist, dist_params, samp_params, metrics, StatPlots = dist_fit(dataset, dist_type, Nbins)

    plot!(StatPlots[1], title=latexstring(raw"\text{PDF - }\mathrm{f(", CWE_fvars[i], ")}"), xlab=latexstring(CWE_fvars[i]), ylab=latexstring("f(", CWE_fvars[i], ")"))
    plot!(StatPlots[3], title= latexstring(raw"\text{CCDF - }\mathrm{S(", CWE_fvars[i], ")}"), xlab=latexstring(CWE_fvars[i]), ylab=latexstring("S(", CWE_fvars[i], ")"))
    FitPlot = plot(StatPlots[1], StatPlots[2], StatPlots[3], layout = @layout[a; b c])
    push!(AllFitPlots, FitPlot);    push!(plt_img_names, CWE_ffnames[i])
    push!(DistTypes,string(dist_type))

    Dist_stats[IndexFitVar,:] = extract_fit_summary(fit_dist, metrics)
    push!(CWE_fit_dist, fit_dist)
end
ΩFit, ϕ̃_Fit, ΔTₑᵥ_Fit, N̅_Fit = [CWE_fit_dist[i] for i ∈ 1:4]

for i ∈ 1:length(Δt_fvars)
    global IndexFitVar += 1
    dataset = Δt_datasets_append[i];   dist_type = Δt_dist_types[i]
    if wtot
        dataset = all_Δt_dsets_append[i]
    end

    FitFuncs, EmpFuncs, fit_dist, dist_params, samp_params, metrics, StatPlots = dist_fit(dataset, dist_type, Nbins)

    plot!(StatPlots[1], title=latexstring(raw"\text{PDF - }\mathrm{f(", Δt_fvars[i], ")}"), xlab=latexstring(Δt_fvars[i]), ylab=latexstring("f(", Δt_fvars[i], ")"))
    plot!(StatPlots[3], title= latexstring(raw"\text{CCDF - }\mathrm{S(", Δt_fvars[i], ")}"), xlab=latexstring(Δt_fvars[i]), ylab=latexstring("S(", Δt_fvars[i], ")"))
    FitPlot = plot(StatPlots[1], StatPlots[2], StatPlots[3], layout = @layout[a; b c])
    push!(AllFitPlots, FitPlot);    push!(plt_img_names, Δt_ffnames[i])
    push!(DistTypes,string(dist_type))

    Dist_stats[IndexFitVar,:] = extract_fit_summary(fit_dist, metrics)
    push!(Δt_fit_dist, fit_dist)
end
Δtᶜ_Fit, Δtᶜᵣ_Fit, Δtᶜᵣ_Fit_1, Δtᶜᵣ_Fit_2 = [Δt_fit_dist[i] for i ∈ 1:4]

rhead_D = ["A";"T";"Td";"tc";"tcd";"Om_n";"phi_n";"Om"; "phi_tld";"DTev";"N";"maxA";"Dtc";"Dtcd";"Dtcd_1"; "Dtcd_2"]  # Row header
DistRes = (rhead_D, DistTypes, round.(Dist_stats, digits=3))

if wtot
    add_distributions(allergees_db_path, DistRes)
else
    add_distributions(ergeestats_db_path, DistRes)
end

## Pearsons correlation coefficient (T̅_d, A̅)
cvar = cov(hcat(GEE_dsets_clean[:,3],GEE_dsets_clean[:,1]))
sigA = std(GEE_dsets_clean[:,3])
sigB = std(GEE_dsets_clean[:,1])
rho = cvar ./ (sigA * sigB)

#############################################################################################
# Histograms
## Time vector (non-dimensional)
t̅ₑ = 2^9/T₀ₚ        # Duration
Nₜ = 2^12    # No of time steps
dt = t̅ₑ/(Nₜ-1)  # Time step
t̅ = zeros(Float64,Nₜ)   # Initialise
[t̅[i] = (i-1)*dt-t̅ₑ/2 for i ∈ 1:Nₜ] # Non-dimensional time vector

### Tᵣ-A
hplt_TdA, _ = joint_pdf_hmap(all_GEE_dsets[:,3], all_GEE_dsets[:,1], 1)
plot!(xlab = L"\overline{T}_d", ylab = L"\overline{A}")
### tᶜᵣ-Aₒ
hplt_tdA, probabs, etc, eA, Wᴴ = joint_pdf_hmap(all_GEE_dsets[:,5], all_GEE_dsets[:,1], 1)
plot!(xlab = L"\overline{t}_d", ylab = L"\overline{A}")
### tᶜᵣ-T
hplt_tdTd, _ = joint_pdf_hmap(all_GEE_dsets[:,5], all_GEE_dsets[:,3], 1)
plot!(xlab = L"\overline{t}_d", ylab = L"\overline{T}_d")

# Interpolation of most probable envelope shape from t-A heatmap
Aint = zeros(Float64, size(probabs)[2])

for i ∈ 1:size(probabs)[2]
    j = findmax(probabs[:,i])[2]
    Aint[i] = eA[j]
end

A_itp = interpolate(etc[1:end-1], Aint, BSplineOrder(4))    # B-spline interpolation
Aᵢ = A_itp.(t̅)  # Interpolation for entire t̅ range
# Truncate interpolation for subset of t̅ range
Aₒᵢ = zeros(Float64,Nₜ)
Aₒᵢ[Int(Nₜ/2-2^10):Int(Nₜ/2+2^10)] = Aᵢ[Int(Nₜ/2-2^10):Int(Nₜ/2+2^10)]

#############################################################################################
# PLOTS
HistPlots = (hplt_TdA, hplt_tdA, hplt_tdTd)
HistPlotsNames = ["hist_Td-A" "hist_td-A" "hist_td-Td"]

for i ∈ AllFitPlots
    display(i)
end
for i ∈ GMMPlots
    display(i)
end
for i ∈ HistPlots
    display(i)
end

if fplot 
    for i ∈ eachindex(AllFitPlots)
        if wtot
            savefig(AllFitPlots[i],joinpath(tot_path,"$(plt_img_names[i]).pdf"))
        else
            savefig(AllFitPlots[i],joinpath(stats_path,"$(plt_img_names[i]).pdf"))
        end
    end

    for i ∈ eachindex(GMMPlots)
        if wtot
            savefig(GMMPlots[i],joinpath(tot_path,"$(GMM_img_names[i]).pdf"))
        else
            savefig(GMMPlots[i],joinpath(stats_path,"$(GMM_img_names[i]).pdf"))
        end
    end
end

# if wtot && fplot
#     for i ∈ eachindex(HistPlots)
#         savefig(HistPlots[i],joinpath(tot_path,"$(HistPlotsNames[i]).pdf"))
#     end
# end

# MeanPlotsNames = ["M_env" "M_sp1" "M_sp2" "M_sp12"]
# for i ∈ 1:length(MeanPlots)
#     display(MeanPlots[i])
#     savefig(MeanPlots[i],joinpath(stats_path,"$(MeanPlotsNames[i]).pdf"))
# end

# cases = [5.0 8.0; 6.0 8.0; 6.0 10.0; 7.0 10.0; 8.0 10.0; 7.0 12.0; 8.0 12.0]
# Nc = size(cases)[1]
# plt_excd = plot(title=L"\text{\textbf{Probability of exceedance - Mooring line tension}}", 
#                         xlab=L"\overline{F}_{moor}^{i}", 
#                         ylab=L"P_{exceed}",
#                         xlim = (0.5,3))

# cb = nipy_spectral
# lcols = [cb[95];cb[80];cb[65];cb[50];cb[35];cb[20];cb[5]]

# for i ∈ 1:Nc
#     Hₛ = cases[i,1]
#     Tₚ = cases[i,2]
#     local case_id = js_case(Hₛ, Tₚ, 3.3, true)
#     local case_label = "Hs$(Int(Hₛ))_Tp$(Int(Tₚ))"
#     local CasePath = joinpath(libpath, case_id,"0")
#     local VersionPath = joinpath(CasePath,"V02")
#     local stats_path = joinpath(VersionPath,"P$(fgee)")
#     local ergeestats_db_path = joinpath(stats_path,"ERGEEsStats_$(case_label).db") # ERGEEsStats db path

#     # Exceedance probability
#     F̅ₜₕ, Qₜₕ, F̅ₑₘₚ, Qₑₘₚ = read_fmoor_quants(ergeestats_db_path)
#     plot!(plt_excd, F̅ₜₕ, Qₜₕ, yscale=:log10, ylim=(1e-4,1), lab=L"\mathrm{Q_{th}^{%$i}}", lw=1.5, palette=[lcols[i]; lcols[i]])
#     plot!(plt_excd, F̅ₑₘₚ, Qₑₘₚ, yscale=:log10, ylim=(1e-4,1), lab=L"\mathrm{Q_{emp}^{%$i}}", lw=1, ls=:dot)
# end

# F̅ₜₕ, Qₜₕ, F̅ₑₘₚ, Qₑₘₚ = read_fmoor_quants(allergees_db_path)
# plot!(plt_excd, F̅ₜₕ[1:512], Qₜₕ[1:512], yscale=:log10, ylim=(1e-4,1), lab=L"\mathrm{Q_{th}^{1-7}}", lw=3, lc=:black)
# plot!(plt_excd, F̅ₑₘₚ[1:930], Qₑₘₚ[1:930], yscale=:log10, ylim=(1e-4,1), lab=L"\mathrm{Q_{emp}^{1-7}}", lw=2, ls=:dot, lc=:black)

# display(plt_excd)
# savefig(plt_excd,joinpath(tot_path,"Pexceed_comb.pdf"))