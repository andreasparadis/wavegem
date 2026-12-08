# Load necessary modules
using Plots, PGFPlotsX, LaTeXStrings, DelimitedFiles
using LinearAlgebra, FFTW, DSP
using Statistics, StatsBase, StatsPlots, Distributions, Optim, HypothesisTests
using SQLite, DataFrames
import ColorSchemes.darkrainbow

push!(PGFPlotsX.CUSTOM_PREAMBLE, "\\usepackage{amsmath}")
pgfplotsx()

# Set global defaults for PGFPlotsX
default(
    # size = (500, 400),
    titlefontsize = 11,
    guidefontsize = 11,
    tickfontsize = 11,
    legendfontsize = 10,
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

#############################################################################################
# INPUT
const ρ, g, d::Float64 = 1025.0, 9.81, 100.0  # density [kg/m³], gravity [m/s²], depth [m]
const T₀ₛ, T₀ₚ, T₀ₕ::Float64 = 102.338, 26.253, 17.354 # FOWT eigenfrequencies (surge, pitch, heave)
const Tₑ, Tcut::Float64 = 32.0, 32/17  # Return and cut-off period [s] (lower and upper bounds of freq)

Hₛⱼ, Tₚⱼ::Float64 = 8.0, 12.0    # Significant wave height [m], Peak wave period [m]
fgee::Int = 1    # flag for GEEs - fgee=1 : 1st pass only, =2 : 2nd pass only, =12 : all GEEs
wtot = true    # Write total stats - Use to store the summarised datasets from multiple cases

fcut = 1/Tcut   # Cut-off frequency

# PATHS
## Labels
case_id = js_case(Hₛⱼ, Tₚⱼ, 3.3, true)
case_label = "Hs$(Int(Hₛⱼ))_Tp$(Int(Tₚⱼ))"
case_str = "MaxFair"
## Database paths 
libpath = joinpath(pwd(),"library","SE")
CasePath = joinpath(libpath, case_id,"0")
VersionPath = joinpath(CasePath,"V02")
stats_path = joinpath(VersionPath,"P$(fgee)")
tot_path = joinpath(libpath,"TotStatsV02","P$(fgee)")
### Input databases
reevent_db_path = joinpath(VersionPath,"ReEvent_$(case_label).db")    # ReEvent db path
ofast_db_path = joinpath(CasePath,"OFastResp_$(case_label).db")  # OFastResp db path
### Output Databases
clean_db_path = joinpath(stats_path,"CleanDsets_$(case_label).db") # CleanDsets db path
allclean_db_path = joinpath(tot_path,"CleanDsets.db")

#############################################################################################
# Read OpenFAST simulation results, event and Gaussian Elementary Envelopes' (GEEs) parameters
CWE_datasets, GEE_datasets, Δt_datasets, recon_stats, Δt_evID, ScatterPlots = read_reevent_db(reevent_db_path,case_str,case_id, fgee)
Nᴿ, Nᶜʷᵉ, TotGEEs, TotGEEs_1p, TotGEEs_2p, CWEsPerRun, GEEsPerCWE, GEEsPerCWE_1p, GEEsPerCWE_2p = read_reeventdb_stats(reevent_db_path)
Hₛᴿ, Tₚᴿ, ϵₛₛ, tᶠ, FairTen = read_max_fair_99th(reevent_db_path)  # OpenFAST peak stats

# Δt_pairs = zeros(length(Δt_evID),2)
# cnt_gees = 1
# cnt_diff = 1
# for i ∈ 1:Nᶜʷᵉ
#     L = GEEsPerCWE_1p[i]
#     tc = GEE_datasets[cnt_gees:cnt_gees+L-1,6]
#     tc_sorted = sort(tc)
#     Δt_pairs[cnt_diff:cnt_diff+L-2,1] = tc_sorted[2:end]
#     Δt_pairs[cnt_diff:cnt_diff+L-2,2] = Δt_datasets[cnt_diff:cnt_diff+L-2,2]
#     cnt_gees += L
#     cnt_diff += L-1
# end

# plot(xlab = L"\overline{t}^c_d", ylab = L"\Delta \overline{t}^c_d", legend=:false)
# plot!(Δt_pairs[:,1], Δt_pairs[:,2], seriestype=:scatter, ms=1, mc=:grey)

# ratios = calculate_ratios(reevent_db_path)
# plot(ratios[:,2], ratios[:,3], seriestype=:scatter)
# plot(ratios[:,2], ratios[:,4], seriestype=:scatter)

# Normalisations 
## Energy
E̅,_ = wave_energy(median(Hₛᴿ), median(Tₚᴿ),d)
## Mooring line tension
F̅ₘ = FairTen ./ (E̅/1e3) 
RMSvals = read_fairten2_rms(ofast_db_path)  # RMS values of case runs
### Reference variable for normalisation (initial or rrms)
RefVar = 611.389 # Initial fairlead tension [kN]
# RefVar = mean(RMSvals)    # Median of RMS values
F̅ₘₒₒᵣ = FairTen./RefVar .-1 # Normalised Fmoor

#############################################################################################
# SAMPLE STATISTICS
CWE_stats = sample_stats_multi(CWE_datasets)
GEE_stats = sample_stats_multi(GEE_datasets)
Δt_stats = sample_stats_multi(Δt_datasets)
refog_stats = sample_stats_multi(recon_stats)
Fmoor_stats = sample_stats(F̅ₘₒₒᵣ)

## Summarise sample statistics (pre-cleaning) & write to database
samp_stats = round.(1000*[Fmoor_stats; CWE_stats; GEE_stats; Δt_stats; refog_stats])./1000
rhead = ["Fi_norm";"Om"; "phi_tld";"DTev";"N";"max_A";"A";"T";"Td";"Te";"tc";"tcd";"tce";"Om_n";"phi_n";
            "Dtc";"Dtcd";"Dtce"; "u_NMSE"; "t_NMSE"; "t_CCR"; "t_CS"; "s_NMSE"; "s_CS"]  # Row header
samp_data = (rhead, samp_stats)

# Create Clean Database
init_clean_db(clean_db_path)
add_samples(clean_db_path, samp_data)

#############################################################################################
# DATASET CLEANING 
allA̅, allT̅, allT̅ᵣ, allT̅ₑ, allt̅ᶜ, allt̅ᶜᵣ, allt̅ᶜₑ, allΩₙ, allϕₙ = [GEE_datasets[:,i] for i ∈ 1:9]
allΩ, allϕ̃, allΔT̅ₑᵥ, allN̅ᴳᴱᴱ, maxA̅ = [CWE_datasets[:,i] for i ∈ 1:5]
allΔt̅ᶜ, allΔt̅ᶜᵣ, allΔt̅ᶜₑ = [Δt_datasets[:,i] for i ∈ 1:3]

# Clean GEE_datasets based on outliers of T̅ᵣ, t̅ᶜᵣ and Ωₙ
_, T_in_id = remove_outliers_iqr(allT̅ᵣ)
_, t_in_id = remove_outliers_iqr(allt̅ᶜᵣ)
_, Ω_in_id = remove_outliers_iqr(allΩₙ)
tmp_inter = intersect(T_in_id, t_in_id)
GEE_in_id = intersect(tmp_inter, Ω_in_id)
# Indices that should remain in GEE_datasets
GEE_dsets_clean = GEE_datasets[GEE_in_id,:]
CleanNoGEEs = length(GEE_in_id)
println("$CleanNoGEEs out of $(length(allA̅)) GEEs retained")

# Clean CWE_datasets based on outliers of ΔT̅ₑᵥ and N̅ᴳᴱᴱ
_, ΔT_in_id = remove_outliers_iqr(allΔT̅ₑᵥ)
_, N_in_id = remove_outliers_iqr(allN̅ᴳᴱᴱ)
CWE_in_id = intersect(ΔT_in_id, N_in_id)
# Indices that should remain in CWE_datasets
CWE_dsets_clean = CWE_datasets[CWE_in_id,:]
CleanNoCWEs = length(CWE_in_id)
println("$CleanNoCWEs out of $Nᶜʷᵉ CWEs retained")

# Clean Δt_datasets based on outliers of Δt̅ᶜ
_, Δt_in1_id = remove_outliers_iqr(allΔt̅ᶜ)
Δt_in_id2 = findall(x -> x >= 4*Tcut/Tₚⱼ, allΔt̅ᶜ)
Δt_in_id = intersect(Δt_in1_id, Δt_in_id2)
# Indices that should remain in CWE_datasets
Δt_dsets_clean = Δt_datasets[Δt_in_id,:]
CleanNoΔt = length(Δt_in_id)
println("$CleanNoΔt out of $(length(allΔt̅ᶜ)) Δt retained")

FairTen_clean = F̅ₘₒₒᵣ[CWE_in_id]
A̅, T̅, T̅ᵣ, T̅ₑ, t̅ᶜ, t̅ᶜᵣ, t̅ᶜₑ, Ωₙ, ϕₙ = [GEE_dsets_clean[:,i] for i ∈ 1:9]
Ω, ϕ̃, ΔT̅ₑᵥ, N̅ᴳᴱᴱ, maxA̅_cl = [CWE_dsets_clean[:,i] for i ∈ 1:5]
Δt̅ᶜ, Δt̅ᶜᵣ, Δt̅ᶜₑ = [Δt_dsets_clean[:,i] for i ∈ 1:3]

# Add clean datasets
gee_data = (GEE_in_id, GEE_dsets_clean)
add_gee_clean(clean_db_path, gee_data)

cwe_data = (CWE_in_id, CWE_dsets_clean)
add_cwe_clean(clean_db_path, cwe_data)

dt_data = (Δt_evID[Δt_in_id], Δt_dsets_clean)
add_dt_clean(clean_db_path, dt_data)

fair_data = (CWE_in_id, FairTen_clean)
add_fmoor_clean(clean_db_path, fair_data)

#############################################################################################
# JOINT DATABASE IF CLEAN CASE DATABASES EXIST
if wtot
    cases = [5.0 8.0; 6.0 8.0; 6.0 10.0; 7.0 10.0; 8.0 10.0; 7.0 12.0; 8.0 12.0]
    Nc = size(cases)[1]

    init_allclean_db(allclean_db_path)

    for i ∈ 1:Nc
        Hₛ = cases[i,1]
        Tₚ = cases[i,2]
        local case_id = js_case(Hₛ, Tₚ, 3.3, true)
        local case_label = "Hs$(Int(Hₛ))_Tp$(Int(Tₚ))"
        loc_path = joinpath(libpath, case_id,"0","V02","P$(fgee)")
        
        local clean_db_path = joinpath(loc_path,"CleanDsets_$(case_label).db") # CleanDsets db path
        combine_clean_dbs(clean_db_path,allclean_db_path)
    end

    all_gee_data, all_cwe_data, all_Dt_data, all_Fmoor = read_combined_clean_db(allclean_db_path)
    # Summarise sample statistics & write database
    CWE_stats = sample_stats_multi(all_cwe_data)
    GEE_stats = sample_stats_multi(all_gee_data)
    Δt_stats = sample_stats_multi(all_Dt_data)
    refog_stats = sample_stats_multi(recon_stats)
    Fmoor_stats = sample_stats(all_Fmoor)

    # Total sample statistics after cleaning
    samp_stats = round.(1000*[Fmoor_stats; CWE_stats; GEE_stats; Δt_stats; refog_stats])./1000
    samp_data = (rhead, samp_stats)

    add_samples(allclean_db_path, samp_data)
end 

#############################################################################################
# PLOTS
## Create box plots
run_lab = L"H^j_s,T^j_p= (%$(Hₛⱼ),%$(Tₚⱼ))"

if !@isdefined(box_Hs)
    global box_Hs, box_Tp, box_steep, box_FairTen
    box_Hs = plot(ylabel=L"H_s~[m]")
    box_Tp = plot(ylabel=L"T_p~[s]")
    box_steep = plot(ylabel=L"\epsilon_{ss}")
    box_FairTen = plot(ylabel=L"F_{moor}~[kN]")
end
boxplot!(box_Hs, Hₛᴿ, label=run_lab, leg=:outerright)
boxplot!(box_Tp, Tₚᴿ, label=run_lab, leg=:outerright)
boxplot!(box_steep, ϵₛₛ, label=run_lab, leg=:outerright)
boxplot!(box_FairTen, FairTen, label=run_lab, leg=:outerright)

# Create box plots
if !@isdefined(box_A)
    global box_A, box_T, box_Tᵣ, box_Ω, box_ϕ, box_ΔTₑᵥ, box_N, 
            box_Δtᶜ, box_Δtᶜᵣ, box_NMSEu, box_NMSEs, box_CSt, box_Ωₙ, box_ϕₙ

    box_A = plot(ylabel=L"\overline{A}")
    box_T = plot(ylabel=L"\overline{T}")
    box_Tᵣ = plot(ylabel=L"\overline{T}_d")
    box_Ω = plot(ylabel=L"\Omega")
    box_ϕ = plot(ylabel=L"\tilde{\phi}")
    box_ΔTₑᵥ = plot(ylabel=L"\overline{\Delta T}_{ev}")
    box_N = plot(ylabel=L"\overline{N}")
    box_Δtᶜ = plot(ylabel=L"\overline{\Delta t}^c")
    box_Δtᶜᵣ = plot(ylabel=L"\overline{\Delta t}^c_d")
    box_NMSEu = plot(ylabel=L"NMSE_u")
    box_NMSEs = plot(ylabel=L"NMSE_s")
    box_CSt = plot(ylabel=L"CS_t")
    box_Ωₙ = plot(ylabel=L"\Omega_n")
    box_ϕₙ = plot(ylabel=L"\phi_n")
end
boxplot!(box_A, allA̅, label=run_lab, leg=:outerright)
boxplot!(box_T, allT̅, label=run_lab, leg=:outerright)
boxplot!(box_Tᵣ, allT̅ᵣ, label=run_lab, leg=:outerright)
boxplot!(box_Ωₙ, allΩₙ, label=run_lab, leg=:outerright)
boxplot!(box_ϕₙ, allϕₙ, label=run_lab, leg=:outerright)
boxplot!(box_Ω, allΩ, label=run_lab, leg=:outerright)
boxplot!(box_ϕ, allϕ̃, label=run_lab, leg=:outerright)
boxplot!(box_ΔTₑᵥ, allΔT̅ₑᵥ, label=run_lab, leg=:outerright)
boxplot!(box_N, allN̅ᴳᴱᴱ, label=run_lab, leg=:outerright)
boxplot!(box_Δtᶜ, allΔt̅ᶜ, label=run_lab, leg=:outerright)
boxplot!(box_Δtᶜᵣ, allΔt̅ᶜᵣ, label=run_lab, leg=:outerright)
boxplot!(box_NMSEu, recon_stats[:,1], label=run_lab, leg=:outerright)
boxplot!(box_CSt, recon_stats[:,4], label=run_lab, leg=:outerright)
boxplot!(box_NMSEs, recon_stats[:,5], label=run_lab, leg=:outerright)
box_t = boxplot(GEE_datasets[:,5:7], label=[L"\overline{t^c}" L"\overline{t^c}_d" L"\overline{t^c}_{ev}"], ylab="Dimensionless time")

AllBoxPlots = (box_Hs, box_Tp, box_steep, box_FairTen, 
                box_A, box_T, box_Tᵣ, box_Ωₙ, box_ϕₙ, 
                box_Ω, box_ϕ, box_ΔTₑᵥ, box_N, box_Δtᶜ, box_Δtᶜᵣ, 
                box_NMSEu, box_NMSEs, box_CSt, box_t)

BoxPlotNames = ("box_Hs", "box_Tp", "box_steep", "box_Fair", 
                "box_A", "box_T", "box_Tr", "box_Ωn", "box_phin", 
                "box_Ω", "box_betadot", "box_DTev", "box_N", "box_Dtc", "box_Dtcr", 
                "box_NMSE_u", "box_NMSE_s", "box_CS_t", "box_t")

if wtot
    for i ∈ 1:length(AllBoxPlots)
        display(AllBoxPlots[i])
        savefig(AllBoxPlots[i],joinpath(tot_path,"$(BoxPlotNames[i]).pdf"))
    end
end

pltFair = plot(xlab = L"max(\overline{A})", ylab = L"\overline{F}^i_{moor}", legend=:false)
plot!(pltFair, maxA̅, F̅ₘₒₒᵣ, seriestype=:scatter, ms=1, mc=:grey)
push!(ScatterPlots, pltFair)

ScatterPlotsNames = ["sc_Td_A" "sc_tcd_Td" "sc_tcd_A" "sc_A_Omn" "sc_DT_N" "sc_DT_Om" "sc_maxA_Fimoor"]
plot!(ScatterPlots[1], T̅ᵣ, A̅, seriestype=:scatter, ms=2, mc=:transparent, markerstrokecolor=:red)
plot!(ScatterPlots[2], t̅ᶜᵣ, T̅ᵣ, seriestype=:scatter, ms=2, mc=:transparent, markerstrokecolor=:red)
plot!(ScatterPlots[3], t̅ᶜᵣ, A̅, seriestype=:scatter, ms=2, mc=:transparent, markerstrokecolor=:red)
plot!(ScatterPlots[4], A̅, Ωₙ, seriestype=:scatter, ms=2, mc=:transparent, markerstrokecolor=:red)
plot!(ScatterPlots[5], ΔT̅ₑᵥ, N̅ᴳᴱᴱ, seriestype=:scatter, ms=2, mc=:transparent, markerstrokecolor=:red)
plot!(ScatterPlots[6], ΔT̅ₑᵥ, Ω, seriestype=:scatter, ms=2, mc=:transparent, markerstrokecolor=:red)
plot!(ScatterPlots[7], maxA̅_cl, FairTen_clean, seriestype=:scatter, ms=2, mc=:transparent, markerstrokecolor=:red)

for i ∈ 1:length(ScatterPlots)
    display(ScatterPlots[i])
    savefig(ScatterPlots[i],joinpath(stats_path,"$(ScatterPlotsNames[i]).pdf"))
end

ScatterPlots =:nothing

##############################################################################
cases = [5.0 8.0; 6.0 8.0; 6.0 10.0; 7.0 10.0; 8.0 10.0; 7.0 12.0; 8.0 12.0]
# clear_case_databases(libpath, fgee, cases)
Nc = size(cases)[1]
tcr = Array{Float64}(undef,0)
Dtcr_pre = Array{Float64}(undef,0)

for i ∈ 1:Nc
    Hₛ = cases[i,1]
    Tₚ = cases[i,2]
    local case_id = js_case(Hₛ, Tₚ, 3.3, true)
    local case_label = "Hs$(Int(Hₛ))_Tp$(Int(Tₚ))"
    CasePath = joinpath(libpath, case_id,"0")
    VersionPath = joinpath(CasePath,"V02")
    reevent_db_path = joinpath(VersionPath,"ReEvent_$(case_label).db")

    tcr_case = read_tcr_dom(reevent_db_path)
    tcr = vcat(tcr,tcr_case)

    Dtcr_pre_case = extract_preceding_intervals(reevent_db_path)
    Dtcr_pre = vcat(Dtcr_pre,Dtcr_pre_case)
end

tcr_d1, _ = remove_outliers_iqr(tcr)
tcr_dom, _ = remove_outliers_iqr(tcr_d1)

Dtcr_pre,_ = remove_outliers_iqr(Dtcr_pre)

SampVar = tcr_dom[:]

# TDist Fit
## Initial parameter guesses: [μ, σ, ν]
initial_params = [mean(SampVar), std(SampVar), 10]
lower_bounds = [mean(SampVar)-5*std(SampVar); 0.0; 0.0]
upper_bounds = [mean(SampVar)+5*std(SampVar); 20.0; 100.0]

fitted_params, fitted_dist, hst_tcd, QQ_tcd, CCDF_tcd, metrics = student_fit(SampVar, initial_params, lower_bounds, upper_bounds)

plot!(hst_tcd, title= latexstring(raw"\text{PDF - }\mathrm{f(\overline{t}^c_{d,dom})}"), xlab=latexstring(raw"\overline{t}^c_{d,dom}"), ylab=latexstring(raw"f(\overline{t}^c_{d,dom})"))
plot!(CCDF_tcd, title= latexstring(raw"\text{CCDF - }\mathrm{S(\overline{t}^c_{d,dom})}"), xlab=latexstring(raw"\overline{t}^c_{d,dom}"), ylab=latexstring(raw"S(\overline{t}^c_{d,dom})"))
plt_tcd_dom = plot(hst_tcd, QQ_tcd, CCDF_tcd, layout=@layout [a ; b c])
display(plt_tcd_dom)
savefig(plt_tcd_dom,joinpath(tot_path,"tcd_dom_TDist.pdf"))

## Normal Fit
FitFuncs, EmpFuncs, fit_dist, dist_params, samp_params, metrics, StatPlots = dist_fit(SampVar, Normal, 2^9)
dist_stats = extract_fit_summary(fit_dist, metrics)

plot!(StatPlots[1], title= latexstring(raw"\text{PDF - }\mathrm{f(\overline{t}^c_{d,dom})}"), xlab=latexstring(raw"\overline{t}^c_{d,dom}"), ylab=latexstring(raw"f(\overline{t}^c_{d,dom})"))
plot!(StatPlots[3], title= latexstring(raw"\text{CCDF - }\mathrm{S(\overline{t}^c_{d,dom})}"), xlab=latexstring(raw"\overline{t}^c_{d,dom}"), ylab=latexstring(raw"S(\overline{t}^c_{d,dom})"))
FitPlot = plot(StatPlots[1], StatPlots[2], StatPlots[3], layout = @layout[a; b c])

display(FitPlot)
savefig(FitPlot,joinpath(tot_path,"tcd_dom_Norm.pdf"))

Δt̅ᶜᵣ_dom_shift = floor(minimum(Dtcr_pre), digits=3) 
SampVar = Dtcr_pre .- Δt̅ᶜᵣ_dom_shift
## Fit
FitFuncs, EmpFuncs, fit_dist, dist_params, samp_params, metrics, StatPlots = dist_fit(SampVar, Weibull, 2^9)
dist_stats = extract_fit_summary(fit_dist, metrics)

plot!(StatPlots[1], title= latexstring(raw"\text{PDF - }\mathrm{f(\overline{\Delta t}^c_{d,dom})}"), xlab=latexstring(raw"\overline{\Delta t}^c_{d,dom}"), ylab=latexstring(raw"f(\overline{\Delta t}^c_{d,dom})"))
plot!(StatPlots[3], title= latexstring(raw"\text{CCDF - }\mathrm{S(\overline{\Delta t}^c_{d,dom})}"), xlab=latexstring(raw"\overline{\Delta t}^c_{d,dom}"), ylab=latexstring(raw"S(\overline{\Delta t}^c_{d,dom})"))
FitPlot = plot(StatPlots[1], StatPlots[2], StatPlots[3], layout = @layout[a; b c])

display(FitPlot)

