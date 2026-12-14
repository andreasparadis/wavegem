module PostOFastValidation
using Plots, PGFPlotsX, LaTeXStrings, DelimitedFiles, Dates, LinearAlgebra
using FFTW, DSP, Statistics, BSplineKit, StatsBase, Distributions, StatsPlots
using HypothesisTests, Optim, ExtremeStats
using SQLite, DataFrames, DBInterface
import Polynomials: fit as pfit

# Include necessary scripts for functions
include("func/directories.jl")
include("func/signal_processing.jl")
include("func/text_process.jl")
include("func/peak_detect.jl")
include("func/jonswap.jl")
include("func/event_proc.jl")
include("func/stat_process.jl")
include("func/wave_theory.jl")
include("func/jonswap.jl")
include("func/SQLiteQueries.jl")
include("WAVEGEM.jl")              # Settings (docs/plan.md, step R1)
import .WAVEGEM

import ColorSchemes.darkrainbow
gr(fontfamily = "Computer Modern", titlefont = (11, "New Century Schoolbook Bold"))
push!(PGFPlotsX.CUSTOM_PREAMBLE, "\\usepackage{amsmath}")
# pgfplotsx()

# # Set global defaults for PGFPlotsX
# default(
#     # size = (500, 400),
#     titlefontsize = 16,
#     guidefontsize = 16,
#     tickfontsize = 16,
#     legendfontsize = 14,
#     legend_position = :topright,
#     fontfamily = "serif"
# )
cb = darkrainbow

## ###########################################################################################
# Global Variables
# Settings (FOWT and its depth, ρ, g, fₛ, Tₑ, reference tension, library paths) come from
# WAVEGEM.jl; fcut, case names and paths from case_setup with the validation settings
# (fcut = 5/Tₚ). Only the choices and case data of this script are here.
const VSETTINGS = merge(WAVEGEM.SETTINGS, (fcoff = false, fgamma = true))  # Validation cases
const ρ, g = WAVEGEM.ρ, WAVEGEM.g   # globals read by wave_theory.jl (NewWave, …)
const fₛ, Tₑ = WAVEGEM.fₛ, WAVEGEM.Tₑ
const whichFOWT = WAVEGEM.whichFOWT # 1: OC4 semi-sub, 2: Mikes, 3: NREL OC4 semi-sub, 4: IEA Semi-sub
const d = WAVEGEM.d                 # depth [m]: follows the FOWT
const depth = d == 100 ? 1 : 2      # depth group of the case tables: 1 -> 100 m, 2 -> 200 m
const Fᵢʳᵉᶠ = WAVEGEM.Fᵢʳᵉᶠ
const case_no::Int64 = 10

# FLAGS
fgee::Int = 1    # flag for GEEs - fgee=1 : 1st pass only, =2 : 2nd pass only, =12 : all GEEs
fsave = true   # Flag to save plots

## ###########################################################################################
# Nominal JONSWAP Hs, Tp
cases_d100m = ([5.0 8.0], [6.0 8.0], [6.0 10.0], [7.0 10.0], [8.0 10.0], [7.0 12.0], [8.0 12.0], [6.0 12.0], [10.0 14.0], [12.0 16.0])  
cases_d200m = ([6.0 10.0], [6.0 12.0], [10.0 14.0], [12.0 16.0])
cases = (cases_d100m, cases_d200m) 
# Actual Hs, Tp (20-run medians)
actual_d100m = ([4.629 8.0], [5.338 8.0], [5.767 10.0], [6.616 10.0], [7.438 10.0], [6.811 12.0], [7.732 12.0], [5.863 12.0], [9.719 14.0], [12.075 16.0]) 
actual_d200m = ([5.789 10.0], [5.872 12.0], [9.829 14.0], [11.782 16.0])
actual = (actual_d100m, actual_d200m)
# 99th case threshold of line tension from exponential fit of long simulations
case_F₉₉ₜₕ_OC4 =  (1.021e3, 1.145e3, 9.481e2, 1.057e3, 1.170e3, 1.084e3, 1.226e3, 9.720e2, 1.774e3, 2.483e3)
case_F₉₉ₜₕ_Mikes = (NaN, NaN, NaN, NaN, NaN, NaN, NaN)
case_F₉₉ₜₕ_OC4_OG =  (1.431e3, 1.423e3, 2.252e3, 2.814e3)
case_F₉₉ₜₕ_IEA15MW =  (2.755e3, 2.678e3, 2.897e3, 3.043e3)
case_F₉₉ₜₕ = (case_F₉₉ₜₕ_OC4, case_F₉₉ₜₕ_Mikes, case_F₉₉ₜₕ_OC4_OG, case_F₉₉ₜₕ_IEA15MW)

F₉₉ₜₕ = case_F₉₉ₜₕ[whichFOWT][case_no]
Hₛⱼ, Tₚⱼ = cases[depth][case_no]
Hₛᴿ, Tₚᴿ = actual[depth][case_no]

cs = WAVEGEM.case_setup(Hₛⱼ, Tₚⱼ, VSETTINGS)   # fcut, case names and paths of the nominal case
fcut = cs.fcut              # 5/Tₚ
γ = DNV_gamma(Hₛᴿ,Tₚᴿ)       # DNV γ of the 20-run medians (not cs.γ, from the nominal Hₛ, Tₚ)

JP = (Hₛᴿ, Tₚᴿ, γ, 1/fcut, Tₑ, d, g) # JONSWAP parameters
F̅ⁱ₉₉ₜₕ = F₉₉ₜₕ/Fᵢʳᵉᶠ[whichFOWT].-1   # Normalised 99th threshold of sea-state case

## ###########################################################################################
## Paths
libpath = joinpath(pwd(),"library",WAVEGEM.pdir)
case_id, case_label = cs.case_id, cs.case_label
casedir = cs.paths[3]
case_info = (case_no, case_id)
case_str = "MaxFair"

# For long simulations
CasePath = joinpath(cs.summ_dir, WAVEGEM.FOWT_mdl)   # <case>/<dstr>/0/<FOWT>
VersionPath = joinpath(CasePath,"V02")
stats_path = joinpath(VersionPath,"P$(fgee)")
clean_db_path = joinpath(stats_path,"CleanDsets_$(case_label).db") # CleanDsets db path
# For DHGs
db_path = WAVEGEM.hgresp_db_file(cs, WAVEGEM.FOWT_mdl)   # <FOWT>/HyperGroupsResponse/
mkpath(dirname(db_path))
res_path = joinpath(CasePath, "V02","postOFAST","MaxFair")
tot_stats_db = joinpath(libpath,"TotStats",WAVEGEM.FOWT_mdl,"DHGs_post.db")
# For HGs
# db_path = joinpath(casedir,"10","0", "postOFAST", "MaxFair", "HG_Resp_P1.db")
# res_path = joinpath(casedir,"10","0","postOFAST","MaxFair")

## ###########################################################################################
# Equivalent JONSWAP spectrum
Δf = 2^(-8)    # frequency resolution
Nₛⱼ = Int(floor(1/Δf * (fcut - 1/JP[5]))+1)
fⱼ,Sⱼ = spectrum(Hₛᴿ,Tₚᴿ,JP[3],JP[4],JP[5],Nₛⱼ)  
m₀ⱼ = sum(Sⱼ*Δf)
m₂ⱼ = 0.043*(2π/Tₚᴿ)^2 * m₀ⱼ
Tz = 2π*sqrt(m₀ⱼ/m₂ⱼ)   # Up-crossing period

# Rayleigh Maximum Expected Wave Height 
Nwaves = 20*2^13 / Tz   # 20 sea-states of 2^13=8192 s
Hᵣₑₘ = Hₛᴿ * sqrt(log(Nwaves)/2) # Rayleigh distribution extreme
# Hᵣₑₘ = Hₛᴿ

# Equivalent NewWave
ηᴺᵂ, tᴺᵂ, _, NW_spec = NewWave(Hᵣₑₘ, collect(fⱼ), Sⱼ, fₛ, d)
_, NW_abs_quants,_ = spec_pars_NW_norm(ηᴺᵂ, tᴺᵂ, JP)
Eᴺᵂ, Sᴺᵂₘₐₓ, Cₛᴺᵂ = NW_abs_quants[4:6]
_,_, Hᴺᵂ, _ = max_wave_height(ηᴺᵂ, tᴺᵂ)
Hᴺᵂ₁₃, _ = Hs13(ηᴺᵂ; threshold_factor=0.05)

# Write OpenFAST .Elev file (only if it doesn't exist)
NW_Elev_path = joinpath(res_path,"NewWave.Elev")
if !isfile(NW_Elev_path)
    writedlm(NW_Elev_path, [tᴺᵂ.+tᴺᵂ[end] ηᴺᵂ], '\t')
end
# Read max tension from NewWave's OpenFAST sim
contNW = parse_fxw(joinpath(res_path,"outD_NewWave"), 5)
FTEN2_NW = contNW[:,8]
Fᴺᵂₘₐₓ = maximum(FTEN2_NW)
F̅ᴺᵂₘₐₓ = Fᴺᵂₘₐₓ/Fᵢʳᵉᶠ[whichFOWT]-1

## ###########################################################################################
# Loop through DHGs (or CWEs or HGs)
res_dir = readdir(res_path)
HG_fcount = count(file -> startswith(file, "outD_HG"), res_dir) # For DHGs
# HG_fcount = count(file -> startswith(file, "outD_EV"), res_dir) # For HGs
# HG_fcount = count(file -> endswith(file, "_P1"), res_dir) # For HGs-P1
heads = readdlm(joinpath(res_path,"dataHdr"))

## Initialisation
Øᵃⁿʸ = Array{Any}(undef,0)
AllPlots, SavePlots, save_names = [Øᵃⁿʸ[:] for _ = 1:3]
∅ᴴᴳ = zeros(Float64,HG_fcount)

H̅ⁿˡⁿₘₐₓ, H̅ⁿˡⁿ₁₃, T̅ⁿˡⁿₚ, ϵ̅ⁿˡⁿₛₛ, E̅ⁿˡⁿ, S̅ⁿˡⁿₘₐₓ, C̅ⁿˡⁿₛ  = [∅ᴴᴳ[:] for _ = 1:7]
H̅¹ₘₐₓ, H̅¹₁₃, T̅ₚ₁, ϵ̅¹ₛₛ, E̅¹, S̅¹ₘₐₓ, C̅¹ₛ = [∅ᴴᴳ[:] for _ = 1:7]
Sⁿˡⁿₘₐₓ, S¹ₘₐₓ, tᴴₘₐₓ, ẇₙₗₙ, ẇ₁ = [∅ᴴᴳ[:] for _ = 1:6]
Fₘₐₓ, tₘₐₓ, F̅ᵢ, E̅₂ₘ, E̅₂ₚ = [∅ᴴᴳ[:] for _ = 1:5]

for i ∈ 1:HG_fcount
    # Open and read files
    OFASTout = joinpath(res_path,"outD_HG$i")   # OpenFAST output file / DHG
    # OFASTout = joinpath(res_path,"outD_EV$(i)_CHG_P1")   # OpenFAST output file / HG
    cont = parse_fxw(OFASTout, 5)

    #############################################################################################
    # Assign Variables
    NoRows = size(cont)[2]

    # t, Surge, Heave, Pitch, Wave1Elev, Wave1Elev1, FAIRTEN1, FAIRTEN2, 
    # HydroFxi, HydroFzi, HydroMyi, PtfmTAxt, PtfmTAzt = [cont[:,i] for i = 1:NoRows]

    t, Surge, Heave, Pitch, Wave1Elev, Wave1Elev1, FAIRTEN1, FAIRTEN2 = [cont[:,i] for i = 1:8]

    Nₜ = length(t)       
    dt = t[2]-t[1]

    #############################################################################################
    # Spectral Analysis of Wave Events 

    # ----------------------------------------------------#
    # Response variable
    # ----------------------------------------------------#
    RespVar = FAIRTEN2[:]   
    if whichFOWT == 4 
        RespVar = FAIRTEN1[:] 
    end

    # Maximum response value
    # Fₘₐₓ[i] = findmax(RespVar)[1]
    # tₘₐₓ[i] = t[findmax(RespVar)[2]]    # Peak time
    Fₘₐₓ[i] = findmax(RespVar[512:end])[1]
    tₘₐₓ[i] = t[findmax(RespVar[512:end])[2]]    # Peak time
    F̅ᵢ[i] = Fₘₐₓ[i]/Fᵢʳᵉᶠ[whichFOWT]-1     # Normalisation

    # ----------------------------------------------------#
    # Nonlinear surface elevation
    # ----------------------------------------------------#
    ## Maximum wave height
    _, _, Hₘₐₓ, _, tᴴₘₐₓ[i],_ = max_wave_height(Wave1Elev,t)
    H̅ⁿˡⁿₘₐₓ[i] = Hₘₐₓ ./ Hₛᴿ

    ## Vertical acceleration
    _, acc_nln = derivatives(Wave1Elev,t)
    ẇₙₗₙ[i] = maximum(acc_nln)

    ## Wave Spectra
    norm_quants, abs_quants, _, plt_DHGS = spec_pars_NW_norm(Wave1Elev, t, JP; η¹ = Wave1Elev1)
    H̅ⁿˡⁿ₁₃[i], T̅ⁿˡⁿₚ[i], ϵ̅ⁿˡⁿₛₛ[i], E̅ⁿˡⁿ[i], S̅ⁿˡⁿₘₐₓ[i], C̅ⁿˡⁿₛ[i] = norm_quants
    # Maximum local envelope steepness
    Sⁿˡⁿₘₐₓ[i] = abs_quants[5]

    # ----------------------------------------------------#
    # 1st-order surface elevation
    # ----------------------------------------------------#
    ## Maximum wave height
    _, _, H¹ₘₐₓ, _ = max_wave_height(Wave1Elev1,t)
    H̅¹ₘₐₓ[i] = H¹ₘₐₓ ./ Hₛᴿ
    
    ## Vertical acceleration
    _, acc_lin = derivatives(Wave1Elev1,t)
    ẇ₁[i] = maximum(acc_lin)

    ## Wave Spectra - 1st order
    norm_quants_1, abs_quants_1, _ = spec_pars_NW_norm(Wave1Elev1, t, JP)
    H̅¹₁₃[i], T̅ₚ₁[i], ϵ̅¹ₛₛ[i], E̅¹[i], S̅¹ₘₐₓ[i], C̅¹ₛ[i] = norm_quants_1
    # Maximum local envelope steepness
    S¹ₘₐₓ[i] = abs_quants_1[5]

    # ----------------------------------------------------#
    # 2nd-order surface elevation
    # ----------------------------------------------------#
    # For the decomposition to 1st and 2nd order waves
    spec1 = spectral_analysis(Wave1Elev1, t; window=:hann)
    m₀₁ = sum(spec1.psd) * spec1.df * (t[end] - t[1])

    ## Wave Spectra - 2nd order, Energy of 2nd minus and plus components
    spec2 = spectral_analysis(Wave1Elev .- Wave1Elev1, t; window=:hann)
    jₚ = findfirst(x -> x>spec1.fp, spec2.freq)
    m₀ₘ = sum(spec2.psd[1:jₚ]) * spec2.df * (t[end] - t[1])
    m₀ₚ = sum(spec2.psd[jₚ+1:end]) * spec2.df * (t[end] - t[1])

    E̅₂ₘ[i] = m₀ₘ/m₀₁
    E̅₂ₚ[i] = m₀ₚ/m₀₁

    # norm_quants_2, _ = spec_pars_NW_norm(Wave1Elev .- Wave1Elev1, t, JP)
    # E̅₂[i] = norm_quants_2[4]

    # # PLOTS
    # ## Linear surface elevation
    # plt_Wave1Elev = plot(xlab =L"t~[s]", ylab=L"\eta~[m]", title = "$(heads[5])", legend=:topleft, palette=[cb[11]])
    # plot!(t, cont[:,5], lw=2, lab = "HyperGroup")
    # ## Fairlead tension
    # plt_FAIRTEN2 = plot(xlab =L"t~[s]", ylab=L"F~[kN]", title = "$(heads[8])", legend=:topleft, palette=[cb[11]])
    # plot!(t, cont[:,8], lw=2, lab = "HyperGroup")

    # plt_WF = plot(plt_Wave1Elev, plt_FAIRTEN2, layout = @layout[a; b])
    # push!(AllPlots, plt_WF)
end

# Write to database
init_hypergroupsresp_db(db_path)
ref_vars = (Fᵢʳᵉᶠ[whichFOWT], Hₛᴿ, Tₚᴿ, Eᴺᵂ, Sᴺᵂₘₐₓ, Cₛᴺᵂ)

tab_name = "dhg_nln_resp"
dhg_nln_stats = (F̅ᵢ, H̅ⁿˡⁿₘₐₓ, H̅ⁿˡⁿ₁₃, T̅ⁿˡⁿₚ, ϵ̅ⁿˡⁿₛₛ, E̅ⁿˡⁿ, S̅ⁿˡⁿₘₐₓ, C̅ⁿˡⁿₛ)
add_dhg_resp(db_path, tab_name, case_id, dhg_nln_stats, ref_vars)

tab_name = "dhg_lin_resp"
dhg_lin_stats = (F̅ᵢ, H̅¹ₘₐₓ, H̅¹₁₃, T̅ₚ₁, ϵ̅¹ₛₛ, E̅¹, S̅¹ₘₐₓ, C̅¹ₛ)
add_dhg_resp(db_path, tab_name, case_id, dhg_lin_stats, ref_vars)

## ###########################################################################################
box_F = boxplot(F̅ᵢ, ylab=L"\overline{F}^i", lab=:false, palette=[cb[11]; cb[8]], leg=:bottomright)
boxplot!(box_F, [F̅ᴺᵂₘₐₓ], st=:scatter, m=:diamond, ms=5, lab=L"\overline{F}_{NW}=%$(round(Fᴺᵂₘₐₓ/Fᵢʳᵉᶠ[whichFOWT].-1 ,digits=3))")

box_Hmax = boxplot(H̅¹ₘₐₓ, ylab=L"\overline{H}_{max} \quad [m]", lab=:false, palette=[cb[11]; cb[8]], leg=:bottomright)
boxplot!(box_Hmax, [Hᴺᵂ/Hₛᴿ], st=:scatter, m=:diamond, ms=5, lab=L"\overline{H}_{NW} = %$(round(Hᴺᵂ./Hₛᴿ, digits=3))", lw=2)

boxplts = plot(box_F, box_Hmax, layout=@layout [a b])
push!(AllPlots, boxplts)
push!(SavePlots, boxplts);    push!(save_names, case_id*"_boxplots")

sct_EF = plot(E̅ⁿˡⁿ, F̅ᵢ, seriestype=:scatter, xlab=L"\overline{E}", ylab=L"\overline{F}_i", lab=:false, ms=2, mc=:red)
push!(AllPlots, sct_EF)
push!(SavePlots, sct_EF);    push!(save_names, case_id*"_scatter_EF")

### Regression of 1st order energy
EF_poly = pfit(log.(E̅¹), log.(F̅ᵢ), 1)
a = exp(EF_poly[0]);    b = EF_poly[1]
EFᴾ = a .* sort(E̅¹) .^ b
a_str = round(a,digits=3)
b_str = round(b,digits=3)

log_fitted = EF_poly.(log.(E̅¹))
log_residuals = log.(F̅ᵢ) .- log_fitted
σ_log = std(log_residuals) # Standard deviation of errors
# Calculate upper and lower bounds in real space
EF_upper = EFᴾ .* exp(σ_log)
EF_lower = EFᴾ .* exp(-σ_log)
# Calculate asymmetric ribbon distances for Plots.jl
ribbon_upper = EF_upper .- EFᴾ
ribbon_lower = EFᴾ .- EF_lower

sct_EF_1 = plot(E̅¹, F̅ᵢ, seriestype=:scatter, xlab=L"\overline{E}_1", ylab=L"\overline{F}_i", lab=:false, ms=2, mc=:red, legend = :outerright)
plot!(sct_EF_1, sort(E̅¹), EFᴾ, lw=2, lc=:black, lab=L"\overline{F}_i = %$a_str \overline{E}_1^{%$b_str}",
        ribbon = (ribbon_lower, ribbon_upper), fillalpha = 0.3, fillcolor = :gray)
push!(AllPlots, sct_EF_1)
push!(SavePlots, sct_EF_1);    push!(save_names, case_id*"_scatter_EF1")

sct_EF_2m = plot(E̅₂ₘ, F̅ᵢ, seriestype=:scatter, xlab=L"\overline{E}_{2^-}", ylab=L"\overline{F}_i", lab=:false, ms=2, mc=:red)
push!(AllPlots, sct_EF_2m)
# push!(SavePlots, sct_EF_2m);    push!(save_names, case_id*"_scatter_EF2m")

sct_EF_2p = plot(E̅₂ₚ, F̅ᵢ, seriestype=:scatter, xlab=L"\overline{E}_{2^+}", ylab=L"\overline{F}_i", lab=:false, ms=2, mc=:red)
push!(AllPlots, sct_EF_2p)
# push!(SavePlots, sct_EF_2p);    push!(save_names, case_id*"_scatter_EF2p")

# Define threshold based on spectral energy power law
## Number of DHGs with E̅¹ ≥ E̅₉₉ₜₕ
E̅₉₉ₜₕ = (F̅ⁱ₉₉ₜₕ/a)^(1/b)  
i₉₉ₜₕ = findall(x -> x ≥ E̅₉₉ₜₕ, E̅¹)
L₉₉ₜₕ = length(i₉₉ₜₕ)

# Number of DHGs with F̅ᵢ ≥ F̅ⁱ₉₉ₜₕ
iᶠ₉₉ₜₕ = findall(x -> x ≥ F̅ⁱ₉₉ₜₕ, F̅ᵢ)
Lᶠ₉₉ₜₕ = length(iᶠ₉₉ₜₕ)
# Number of false positives
Lfp = length(findall(x -> x ≤ F̅ⁱ₉₉ₜₕ, F̅ᵢ[i₉₉ₜₕ]))
# Number of false negatives
ineg = findall(x -> x ≤ E̅₉₉ₜₕ, E̅¹)
Lfn = length(findall(x -> x ≥ F̅ⁱ₉₉ₜₕ, F̅ᵢ[ineg]))

plot!(sct_EF_1, [E̅₉₉ₜₕ; E̅₉₉ₜₕ], [0; maximum(F̅ᵢ)], lw=0.5, ls=:dash, lc=:gold, lab=L"\overline{E}_{99th} = %$(round(E̅₉₉ₜₕ, digits=3))")
plot!(sct_EF_1, [minimum(E̅¹); maximum(E̅¹)], [F̅ⁱ₉₉ₜₕ; F̅ⁱ₉₉ₜₕ], lw=0.5, ls=:dash, lc=:green, lab=L"\overline{F}^i_{99th} = %$(round(F̅ⁱ₉₉ₜₕ, digits=3))")
plot!(sct_EF_1, [E̅₉₉ₜₕ, maximum(E̅¹)], [F̅ⁱ₉₉ₜₕ, F̅ⁱ₉₉ₜₕ], fillrange = 0, fillalpha = 0.1, fillcolor = :green, lc = :transparent, lab = "False positives")
plot!(sct_EF_1, [0, E̅₉₉ₜₕ], [maximum(F̅ᵢ), maximum(F̅ᵢ)], fillrange = [F̅ⁱ₉₉ₜₕ, F̅ⁱ₉₉ₜₕ], fillalpha = 0.1, fillcolor = :gold, lc = :transparent, lab = "False negatives")
plot!(sct_EF_1, [0, E̅₉₉ₜₕ], [F̅ⁱ₉₉ₜₕ, F̅ⁱ₉₉ₜₕ], fillrange = 0, fillalpha = 0.1, fillcolor = :red, lc = :transparent, lab = "Rejected")

# Rest of scatter plots
sct_HsF = plot(H̅ⁿˡⁿ₁₃, F̅ᵢ, seriestype=:scatter, xlab=L"\overline{H}_{1/3}", ylab=L"\overline{F}_i", lab=L"NLN", ms=2, mc=:red)
plot!(H̅¹₁₃, F̅ᵢ, seriestype=:scatter, m=:diamond, lab=L"DHG", ms=2, mc=:green)
push!(AllPlots, sct_HsF)

plt_HmaxE = plot(H̅¹ₘₐₓ, E̅¹.*(Hₛᴿ^2 /16), seriestype=:scatter, xlab=L"\overline{H}_{max}", ylab=L"E_1", lab=:false, ms=2, mc=:red)
plot!(sort(H̅¹₁₃), 1/16*sort(H̅¹₁₃.*Hₛᴿ).^2 , lab=L"E_{1,max}(H_{1/3}) = \frac{1}{16}H_{1/3}^2", lc=cb[8], lw=2)
plot!(sort(H̅¹₁₃), Hᴺᵂ₁₃^-2*sort(H̅¹₁₃.*Hₛᴿ).^2 , lab=L"E_{1,min}(H_{1/3}) = \frac{1}{H_{1/3,NW}^2}H_{1/3}^2", lc=cb[4], lw=2)
push!(AllPlots, plt_HmaxE)
push!(SavePlots, plt_HmaxE);    push!(save_names, case_id*"_HmaxE")

sct_SF = plot(S̅ⁿˡⁿₘₐₓ, F̅ᵢ, seriestype=:scatter, xlab=L"\overline{S}_k", ylab=L"\overline{F}_i", lab="NLN", ms=2, mc=:red)
plot!(S̅¹ₘₐₓ, F̅ᵢ, seriestype=:scatter, m=:diamond, lab=L"DHG", ms=2, mc=:green)
push!(AllPlots, sct_SF)

sct_SmaxF = plot(Sⁿˡⁿₘₐₓ, F̅ᵢ, seriestype=:scatter, xlab=L"S_{max}", ylab=L"\overline{F}_i", lab="NLN", ms=2, mc=:red)
plot!(S¹ₘₐₓ, F̅ᵢ, seriestype=:scatter, m=:diamond, lab=L"DHG", ms=2, mc=:green)
plot!(sct_SmaxF, [0.3, 0.5], [maximum(F̅ᵢ), maximum(F̅ᵢ)], fillrange = 0, fillalpha = 0.1, fillcolor = :gray, lc = :transparent, lab = "SB")
plot!(sct_SmaxF, [0.5, maximum(Sⁿˡⁿₘₐₓ)], [maximum(F̅ᵢ), maximum(F̅ᵢ)], fillrange = 0, fillalpha = 0.2, fillcolor = :gray, lc = :transparent, lab = "PB")
push!(AllPlots, sct_SmaxF)
push!(SavePlots, sct_SmaxF);    push!(save_names, case_id*"_Smax")

sct_Smax = plot(Sⁿˡⁿₘₐₓ./S¹ₘₐₓ, F̅ᵢ, seriestype=:scatter, xlab=L"\frac{S_{max,nln}}{S_{max,DHG}}", ylab=L"\overline{F}_i", lab=:false, ms=2, mc=:red)
push!(AllPlots, sct_Smax)
push!(SavePlots, sct_Smax);    push!(save_names, case_id*"_Smax_ratio")

sct_acc = plot(ẇₙₗₙ ./ g, F̅ᵢ, seriestype=:scatter, xlab=L"\overline{\dot{w}} = \frac{1}{g}\frac{\partial \eta}{\partial t}", ylab=L"\overline{F}_i", lab="NLN", ms=2, mc=:red)
plot!(sct_acc, ẇ₁ ./ g, F̅ᵢ, seriestype=:scatter, m=:diamond, lab=L"DHG", ms=2, mc=:green)
plot!(sct_acc, [0.3, 0.5], [maximum(F̅ᵢ), maximum(F̅ᵢ)], fillrange = 0, fillalpha = 0.1, fillcolor = :gray, lc = :transparent, lab = "SB")
plot!(sct_acc, [0.5, maximum(ẇₙₗₙ ./ g)], [maximum(F̅ᵢ), maximum(F̅ᵢ)], fillrange = 0, fillalpha = 0.2, fillcolor = :gray, lc = :transparent, lab = "PB")
push!(AllPlots, sct_acc)
push!(SavePlots, sct_acc);    push!(save_names, case_id*"_acc")

sct_acc_ratio = plot(ẇₙₗₙ./ẇ₁, F̅ᵢ, seriestype=:scatter, xlab=L"\frac{w_{nln}}{w_{DHG}}", ylab=L"\overline{F}_i", lab=:false, ms=2, mc=:red)
push!(AllPlots, sct_acc_ratio)
push!(SavePlots, sct_acc_ratio);    push!(save_names, case_id*"_acc_ratio")

# DHGs below Spilling Breaking
## Using Smax
iˢ₉₉ₜₕ_sb = findall(x -> x ≤ 0.3, S¹ₘₐₓ)
Lˢ₉₉ₜₕ_sb = length(iˢ₉₉ₜₕ_sb)

## Using ẇ
iʷ₉₉ₜₕ_sb = findall(x -> x ≤ 0.3, ẇ₁ ./ g)
Lʷ₉₉ₜₕ_sb = length(iʷ₉₉ₜₕ_sb)

# DHGs below Plunge Breaking
## Using Smax
iˢ₉₉ₜₕ = findall(x -> x ≤ 0.5, S¹ₘₐₓ)
Lˢ₉₉ₜₕ = length(iˢ₉₉ₜₕ)
# Qualified peaks considering all constraints
Lqlf = length(intersect(iˢ₉₉ₜₕ, i₉₉ₜₕ))

## Using ẇ
iʷ₉₉ₜₕ = findall(x -> x ≤ 0.5, ẇ₁ ./ g)
Lʷ₉₉ₜₕ = length(iʷ₉₉ₜₕ)

## ###########################################################################################
pgfplotsx()

# Set global defaults for PGFPlotsX
default(
    # size = (500, 400),
    titlefontsize = 14,
    guidefontsize = 14,
    tickfontsize = 12,
    legendfontsize = 10,
    legend_position = :topright,
    fontfamily = "serif"
)

# Fₘₐₓ, iᵢₙ = remove_outliers_iqr(Fₘₐₓ)
_, iᵢₙ = remove_outliers_iqr(Fₘₐₓ)

iₒᵤₜ = findall(x -> x ∉ iᵢₙ, 1:HG_fcount)
for i ∈ iₒᵤₜ
    OFASTout = joinpath(res_path,"outD_HG$i")   # OpenFAST output file / DHG
    cont = parse_fxw(OFASTout, 5)

    t = cont[:,1]
    Wave1Elev = cont[:,5]
    Wave1Elev1 = cont[:,6]
    FAIRTEN2 = cont[:,8]

    _,_,_, plt_DHGS = spec_pars_NW_norm(Wave1Elev, t, JP; η¹ = Wave1Elev1)
    plot!(plt_DHGS, xlab="", title="DHG spectrum")

    SPEC = spectral_analysis(Wave1Elev, t; window=:hann)           # OpenFAST - spectrum of surface elevation
    SPEC_1st = spectral_analysis(Wave1Elev1, t; window=:hann)      # OpenFAST - spectrum of 1st order elevation
    SPEC_2nd = spectral_analysis(Wave1Elev .- Wave1Elev1, t; window=:hann)   # OpenFAST - spectrum 2nd order

    FR = SPEC.freq
    MAG = SPEC.asp
    MAG_1st = SPEC_1st.asp
    MAG_2nd = SPEC_2nd.asp
    ϕ_1st = SPEC_1st.phi
    fₚ = 1/Tₚᴿ

    # waves2nd = compute_2nd_order_surface(Wave1Elev1, t, d, g, window=:hann)

    plt_Wave1Elev = plot(ylab=L"\eta~[m]", title = "Surface elevation", legend=:topleft, palette=[cb[11];cb[8]])
    plot!(t, Wave1Elev, lw=1.5, lab ="NLN DHG")
    plot!(t, Wave1Elev1, lw=1, lab ="DHG")
    ## Twin axis for the right y-axis
    # plt_twn = twinx(plt_Wave1Elev)
    # plot!(plt_twn, t, u̇ᴳ./g, ylab=L"\ddot{\eta}~[g]", 
    #     lw=2, lab=L"\ddot{\eta}~(t)", 
    #     palette=[cb[1]],
    #     guidefontcolor=cb[1],
    #     tickfontcolor=cb[1])

    plt_FAIRTEN2 = plot(xlab =L"t~[s]", ylab=L"\overline{F}^i_{moor}", title = "Mooring line tension", legend=:topleft, palette=[cb[11]])
    plot!(t, FAIRTEN2./Fᵢʳᵉᶠ[whichFOWT].-1, lw=1.5, lab =:false)

    ## Plot OpenFAST surface elevation spectra
    plt_Spectra = plot(xlab = L"q=f/f_p", ylab = L"A(f)~[m]", title="Elevation decomposition", palette=[cb[11];cb[8];cb[4]]) 
    plot!(FR./fₚ, MAG, lw=3, lab = "NLN DHG", yscale=:log10)
    plot!(FR./fₚ, MAG_1st, lw=1.5, lab = L"1^{st}~\mathrm{order}", yscale=:log10)
    plot!(FR./fₚ, MAG_2nd, lw=1.5,  lab = L"2^{nd}~\mathrm{order}", yscale=:log10)
    plot!(xlim=(0,fcut/fₚ), ylim=(1e-6,10), minorgrid=true)
    
    plt_WF = plot(plt_Wave1Elev, plt_DHGS, plt_FAIRTEN2, plt_Spectra, layout = @layout[a b; c d])
    push!(AllPlots, plt_WF)
    push!(SavePlots, plt_WF);    push!(save_names, "Wave_Fair_$i")
end

## ###########################################################################################
## Print results
println("Case: ", case_label)
println("Tension 99th threshold from long simulations: F̅ⁱ₉₉ₜₕ = ", F̅ⁱ₉₉ₜₕ)
println(Lᶠ₉₉ₜₕ, " out of ", HG_fcount, " values are ≥ F̅ⁱ₉₉ₜₕ.")
println("From power law regression F̅ⁱ=aE̅ᵇ with a=", round(a, digits=3), " and b=", round(b, digits=3), " :")
println(L₉₉ₜₕ," out of ",HG_fcount, " values satisfy E̅¹ ≥ E̅₉₉ₜₕ.")
println("Rayleigh maximum expected wave height H̅ᵣₑₘ = ", round(Hᵣₑₘ/Hₛᴿ, digits=3), " for ", Int(round(Nwaves, digits=0)), " number of waves.")
println("Corresponding NewWave:") 
println("Max wave height H̅ᴺᵂ = ",round(Hᴺᵂ/Hₛᴿ, digits=3), " , spectral energy Eᴺᵂ = ", round(Eᴺᵂ, digits=3), " , max local envelope steepness Sᴺᵂₘₐₓ = ", round(Sᴺᵂₘₐₓ, digits=3))
println("NewWave induced tension F̅ᴺᵂₘₐₓ = ", round(Fᴺᵂₘₐₓ/Fᵢʳᵉᶠ[whichFOWT].-1, digits=3))

## GEV Fitting 
### Apply threshold before fitting (optional)
# Fₘₐₓ = Fₘₐₓ[i₉₉ₜₕ] # Select only values above E99th threshold
# Fₘₐₓ = Fₘₐₓ[iᶠ₉₉ₜₕ] # Select only values above F99th threshold

### DHG GEV fit
SampVar = F̅ᵢ
Nbins = 2^9

fitted_dist, ξ_fit, σ_fit, μ_fit, Pfit, Φfit, Qfit, Φemp, Qemp, GEV_CCDF, hplt, QQplt, CCDFplt, xrange, metrics = GEV_fit(SampVar)
Sfit = 1 .- Φfit
Q₂_dhg = median(fitted_dist)
F̅₉₉ₜₕ = quantile(fitted_dist, 0.99)  # Threshold of the top 1%
F̅₁ₛₜ = quantile(fitted_dist, 0.01); F₁ₛₜ = (F̅₁ₛₜ+1)*Fᵢʳᵉᶠ[whichFOWT]  # Threshold of the bottom 1%
println("F̅₁ₛₜ=",round(F̅₁ₛₜ, digits=3), ", F̅₉₉ₜₕ=",round(F̅₉₉ₜₕ, digits=3))

plot!(hplt, title= L"\text{PDF - }\mathrm{f(\overline{F}_{moor}^{i})}", xlab=L"\overline{F}_{moor}^{i}", ylab=L"f(\overline{F}_{moor}^{i})")
plot!(hplt, [F₉₉ₜₕ/Fᵢʳᵉᶠ[whichFOWT]-1; F₉₉ₜₕ/Fᵢʳᵉᶠ[whichFOWT]-1], [minimum(Pfit); maximum(Pfit)], lab=L"\overline{F}_{99^{th}}", ls=:dash, lc=:red)

plot!(CCDFplt, title="Exceedance Probability", xlab=L"\overline{F}_{moor}^{i}", ylab=L"P_{exceed}")

FitPlot = plot(hplt, QQplt, CCDFplt, layout=@layout [a ; b c])
push!(AllPlots, FitPlot)
push!(SavePlots, FitPlot);    push!(save_names, case_id*"_Fmax_hist")

## Write to database
init_dhgs_post_db(tot_stats_db)

GEV_pars_dhg = (ξ_fit, σ_fit, μ_fit)
GEV_quants_dhg = (Q₂_dhg, F̅₁ₛₜ, F̅₁ₛₜ)
GEV_metrics_dhg = (metrics["NMSE"], metrics["AIC"], metrics["BIC"], metrics["KS_Stat"])
GEV_dhg_data =  (round.(GEV_pars_dhg,digits=3), round.(GEV_quants_dhg,digits=3), round.(GEV_metrics_dhg,digits=3))

table_name = "GEV_DHGs_Fi_norm"
add_GEV_pars(tot_stats_db, table_name, case_info, GEV_dhg_data)

# Write E₁ power law info to database
add_E1_power_law(tot_stats_db, case_info, round(a, digits=3), round(b, digits=3), 
        round(E̅₉₉ₜₕ, digits=3), round(F̅ⁱ₉₉ₜₕ,digits=3), L₉₉ₜₕ, Lfp, Lfn, Lᶠ₉₉ₜₕ)

# Write breaking criteria stats
add_breaking(tot_stats_db, case_info, Lˢ₉₉ₜₕ_sb, Lˢ₉₉ₜₕ, Lʷ₉₉ₜₕ_sb, Lʷ₉₉ₜₕ)

# Write the NewWave stats
add_NewWave(tot_stats_db, case_info, round(Hᵣₑₘ/Hₛᴿ,digits=3), Int(round(Nwaves)), 
        round(Hᴺᵂ/Hₛᴿ,digits=3), round(Hᴺᵂ₁₃/Hₛᴿ,digits=3), round(Sᴺᵂₘₐₓ,digits=3), round(F̅ᴺᵂₘₐₓ,digits=3))

# Write the statistics from the long simulations
add_long_stats(tot_stats_db, case_info, Hₛᴿ, Tₚᴿ, round(Hₛᴿ/Tₚᴿ^2 * 2π/g,digits=3), round(F̅ⁱ₉₉ₜₕ,digits=3), Fᵢʳᵉᶠ[whichFOWT])

println("Number of qualified peaks (≥ E̅₉₉ₜₕ and Sⁿˡⁿₘₐₓ ≤ 0.5) :", Lqlf)
#############################################################################################
# PLOTS
## Plot OpenFast results
for i ∈ AllPlots
    display(i)
end

if fsave
    for i ∈ eachindex(SavePlots)
        savefig(SavePlots[i], joinpath(res_path,"$(save_names[i]).svg"))
        savefig(SavePlots[i], joinpath(res_path,"$(save_names[i]).png"))
    end
end

end