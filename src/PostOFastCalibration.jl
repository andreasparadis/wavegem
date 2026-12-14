module PostOFastCalibration
using Plots, PGFPlotsX, LaTeXStrings, DelimitedFiles, Dates, LinearAlgebra
using FFTW, DSP, Statistics, BSplineKit, StatsBase, Distributions, StatsPlots
using HypothesisTests, Optim, ExtremeStats
using SQLite, DataFrames, DBInterface
import Polynomials: fit as pfit

include("WAVEGEM.jl")
import .WAVEGEM

# Include necessary scripts for functions
include("func/directories.jl")
include("func/openfast.jl")
include("func/signal_processing.jl")
include("func/text_process.jl")
include("func/peak_detect.jl")
include("func/jonswap.jl")
include("func/event_proc.jl")
include("func/stat_process.jl")
include("func/wave_theory.jl")
include("func/SQLiteQueries.jl")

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
# Import Global Variables & Module specific inputs
# Settings (FOWT, depth, ρ, g, Tₑ, fₛ, natural periods, reference tension, library paths)
# come from WAVEGEM.jl, and what depends on the case (γ, fcut, case names, paths) from
# WAVEGEM.case(Hₛ, Tₚ). Only the choices and case data of this script are here.
const ρ, g = WAVEGEM.ρ, WAVEGEM.g   # globals read by wave_theory.jl (NewWave, …)
Wave = WAVEGEM.Wave
T₀ₛ, T₀ₕ, T₀ₚ = WAVEGEM.FOWT[:]

const whichFOWT = WAVEGEM.whichFOWT
const d = WAVEGEM.d
const Fᵢʳᵉᶠ = WAVEGEM.Fᵢʳᵉᶠ
const case_no::Int64 = 6

# FLAGS
wt_type::Int = 1 # Type of wave train? 0: DHG, 1: ReFoGWs, 2: ReFoGWs_P1
screen::Int = 0  # Screening DHGs? 0: No screening, 1: > F₉₉ₜₕ (post-), 2: > E₉₉ₜₕ (pre-)
fgee::Int = 1    # flag for GEEs - fgee=1 : 1st pass only, =2 : 2nd pass only, =12 : all GEEs
fsave = true   # Flag to save plots

## ###########################################################################################
# Nominal JONSWAP Hs, Tp
cases_d100m = WAVEGEM.cases   # Calibration cases
cases_d200m = ([6.0 12.0], [10.0 14.0], [12.0 16.0])
cases = (cases_d100m, cases_d200m) 
# Actual Hs, Tp (20-run medians)
actual_d100m = ([4.629 8.00], [5.338 8.00], [5.767 10.00], [6.616 10.00], [7.438 10.00], [6.811 12.00], [7.732 12.00]) 
actual_d200m = ([5.872 12.00], [9.829 14.00], [11.782 16.00])
actual = (actual_d100m, actual_d200m)
# 99th case threshold of line tension from exponential fit of long simulations
case_F₉₉ₜₕ_OC4 =  (1.021e3, 1.145e3, 9.481e2, 1.057e3, 1.170e3, 1.084e3, 1.226e3)
case_F₉₉ₜₕ_Mikes = (NaN, NaN, NaN, NaN, NaN, NaN, NaN)
case_F₉₉ₜₕ_OC4_OG =  (1.437e3, 2.213e3, 2.614e3)
case_F₉₉ₜₕ_IEA15MW =  (2.666e3, 2.882e3, 3.046e3)
case_F₉₉ₜₕ = (case_F₉₉ₜₕ_OC4, case_F₉₉ₜₕ_OC4_OG, case_F₉₉ₜₕ_IEA15MW)

F₉₉ₜₕ = case_F₉₉ₜₕ[whichFOWT][case_no]
Hₛⱼ, Tₚⱼ = cases[whichFOWT][case_no]
Hₛᴿ, Tₚᴿ = actual[whichFOWT][case_no]
cs = WAVEGEM.case(Hₛⱼ, Tₚⱼ)   # γ, fcut, case names and paths of the nominal case
γ = cs.γ        # JONSWAP peakedness parameter (γ₀, or DNV for fgamma or d = 200 m)
fcut = cs.fcut  # Cut-off frequency
# γ = DNV_gamma(Hₛᴿ,Tₚᴿ)

JP = (Hₛᴿ, Tₚᴿ, γ, 1/fcut, WAVEGEM.Tₑ, d, g) # JONSWAP parameters
F̅ⁱ₉₉ₜₕ = F₉₉ₜₕ/Fᵢʳᵉᶠ[whichFOWT]-1   # Normalised 99th threshold of sea-state case

## ###########################################################################################
## Paths
case_id, case_label = cs.case_id, cs.case_label
case_info = (case_no, case_id)
case_str = "MaxFair"

CasePath = joinpath(cs.summ_dir, WAVEGEM.FOWT_mdl)   # <case>/<dstr>/0/<FOWT>
clean_db_path = WAVEGEM.clean_db_file(cs, WAVEGEM.FOWT_mdl, fgee)   # CleanDsets db (BatchCleanDatasets.jl)
# Responses of the case: one database, a table pair per set of wave trains
# (init_hypergroupsresp_db), and the OpenFAST outputs under HyperGroupsResponse/MaxFair/
db_path = WAVEGEM.hgresp_db_file(cs, WAVEGEM.FOWT_mdl)
response_path = joinpath(dirname(db_path), case_str)
# Statistics of all cases: TotStats/PostOFastCalibration/P<fgee>/
tot_dir = WAVEGEM.totstats_dir(WAVEGEM.stats_path, "PostOFastCalibration"; fgee)
mkpath(tot_dir)

# Set of wave trains: table prefix in HyperGroupsResp_<case>.db, folder of the OpenFAST
# outputs, statistics database, output file names
if wt_type == 0 && screen == 2
    resp_set = "dhg"
    res_path = response_path
    tot_stats_db = joinpath(tot_dir,"DHGs_post.db")
    fname_prefix, fname_suffix = "outD_HG", ""
elseif wt_type == 0
    resp_set = "ncdhg"
    res_path = joinpath(response_path,"NonCondDHGs")
    tot_stats_db = joinpath(tot_dir, screen == 0 ? "NCDHGs_post.db" : "NCDHGs_F99_post.db")
    fname_prefix, fname_suffix = "outD_HG", ""
elseif wt_type == 1 || wt_type == 2
    resp_set = wt_type == 1 ? "refogws" : "refogws_p1"
    sfx = wt_type == 1 ? "ReFoGWs" : "ReFoGWs_P1"
    res_path = joinpath(response_path, sfx)   # gather_outD destination
    tot_stats_db = joinpath(tot_dir,"$(sfx)_post.db")
    fname_prefix, fname_suffix = "outD_EV", "_$(sfx)"
    # Event of each global file number (outD_EV<global_id>_<sfx>)
    evmap = DataFrame(WAVEGEM.read_evmap(joinpath(res_path, "EVmap.txt")))
else
    error("wt_type = $(wt_type): choose 0 (DHG), 1 (ReFoGWs) or 2 (ReFoGWs_P1)")
end

# Loop through wave train files
res_dir = readdir(res_path)
heads = readdlm(joinpath(response_path,"dataHdr"))
HG_fcount = count(file -> startswith(file, fname_prefix), res_dir)  # Counter/number of files
# HG_fcount = count(file -> endswith(file, "_P1"), res_dir) # For HGs-P1

## ###########################################################################################
# NewWave definition for normalisation
## Equivalent JONSWAP spectrum
Δf = 2^(-8)    # frequency resolution
Nₛⱼ = Int(floor(1/Δf * (fcut - 1/JP[5]))+1)
fⱼ,Sⱼ = spectrum(Hₛᴿ,Tₚᴿ,JP[3],JP[4],JP[5],Nₛⱼ)  
m₀ⱼ = sum(Sⱼ*Δf)
m₂ⱼ = 0.043*(2π/Tₚᴿ)^2 * m₀ⱼ
Tz = 2π*sqrt(m₀ⱼ/m₂ⱼ)   # Up-crossing period

## Rayleigh Maximum Expected Wave Height 
Nwaves = 20*2^13 / Tz   # 20 sea-states of 2^13=8192 s
Hᵣₑₘ = Hₛᴿ * sqrt(log(Nwaves)/2) # Rayleigh distribution extreme
# Hᵣₑₘ = Hₛᴿ

## Equivalent NewWave
ηᴺᵂ, tᴺᵂ, _, NW_spec = NewWave(Hᵣₑₘ, collect(fⱼ), Sⱼ, WAVEGEM.fₛ, d)
_, NW_abs_quants,_ = spec_pars_NW_norm(ηᴺᵂ, tᴺᵂ, JP)
Eᴺᵂ, Sᴺᵂₘₐₓ, Cₛᴺᵂ = NW_abs_quants[4:6]
_,_, Hᴺᵂ, _ = max_wave_height(ηᴺᵂ, tᴺᵂ)
Hᴺᵂ₁₃, _ = Hs13(ηᴺᵂ; threshold_factor=0.05)

## Write OpenFAST .Elev file (only if it doesn't exist)
NW_Elev_path = joinpath(response_path,"NewWave.Elev")
if !isfile(NW_Elev_path)
    writedlm(NW_Elev_path, [tᴺᵂ.+tᴺᵂ[end] ηᴺᵂ], '\t')
end
## Read max tension from NewWave's OpenFAST sim
contNW = parse_fxw(joinpath(response_path,"outD_NewWave"), 5)
FTEN2_NW = contNW[:,8]
Fᴺᵂₘₐₓ = maximum(FTEN2_NW)
F̅ᴺᵂₘₐₓ = Fᴺᵂₘₐₓ/Fᵢʳᵉᶠ[whichFOWT]-1

## ###########################################################################################
## Initialisation
Øᵃⁿʸ = Array{Any}(undef,0)
AllPlots, SavePlots, save_names = [Øᵃⁿʸ[:] for _ = 1:3]
∅ᴴᴳ = zeros(Float64,HG_fcount)

H̅ⁿˡⁿ₁₃, T̅ⁿˡⁿₚ, ϵ̅ⁿˡⁿₛₛ, E̅ⁿˡⁿ, S̅ⁿˡⁿₘₐₓ, C̅ⁿˡⁿₛ, P̅ⁿˡⁿ  = [∅ᴴᴳ[:] for _ = 1:7]
H̅¹₁₃, T̅ₚ₁, ϵ̅¹ₛₛ, E̅¹, S̅¹ₘₐₓ, C̅¹ₛ,  P̅¹ = [∅ᴴᴳ[:] for _ = 1:7]

spec_nln = Vector{Tuple}(undef, HG_fcount)
spec_lin = Vector{Tuple}(undef, HG_fcount)
max_heights = zeros(Float64,HG_fcount,3)
tensions = zeros(Float64,HG_fcount,3)
break_crit = zeros(Float64,HG_fcount,4)
enrg_2nd = zeros(Float64,HG_fcount,2)

# Function for the analysis of the wave trains and corresponding response
max_heights, tensions, spec_nln, spec_lin, break_crit, enrg_2nd = extreme_event_process(HG_fcount, res_path, fname_prefix, fname_suffix, whichFOWT, 
                                                                Fᵢʳᵉᶠ, spec_nln, spec_lin, max_heights, tensions, break_crit)

tᴴₘₐₓ, H̅ⁿˡⁿₘₐₓ, H̅¹ₘₐₓ = collect.(eachcol(max_heights))
tₘₐₓ, Fₘₐₓ, F̅ᵢ = collect.(eachcol(tensions))
ẇₙₗₙ, ẇ₁, Sⁿˡⁿₘₐₓ, S¹ₘₐₓ = collect.(eachcol(break_crit))
E̅₂ₘ, E̅₂ₚ = collect.(eachcol(enrg_2nd))

for i ∈ 1:HG_fcount
    H̅ⁿˡⁿ₁₃[i], T̅ⁿˡⁿₚ[i], ϵ̅ⁿˡⁿₛₛ[i], E̅ⁿˡⁿ[i], S̅ⁿˡⁿₘₐₓ[i], C̅ⁿˡⁿₛ[i], P̅ⁿˡⁿ[i] = spec_nln[i]
    H̅¹₁₃[i], T̅ₚ₁[i], ϵ̅¹ₛₛ[i], E̅¹[i], S̅¹ₘₐₓ[i], C̅¹ₛ[i], P̅¹[i] = spec_lin[i]
end

# Write to database 
tab_nln_name = "$(resp_set)_nln_resp"
tab_lin_name = "$(resp_set)_lin_resp"
tab_name_wt_GEV = "GEV_DHGs_Fi_norm"
tab_name_GEV_long = "GEV_long_Fi_norm"

# tab_nln_name = "";  tab_lin_name = "";  tab_name_wt_GEV = "";

# if wt_type == 0
#     tab_nln_name = "dhg_nln_resp"
#     tab_lin_name = "dhg_lin_resp"
#     tab_name_wt_GEV = "GEV_DHGs_Fi_norm"
# elseif wt_type == 1
#     tab_nln_name = "refogws_nln_resp"
#     tab_lin_name = "refogws_lin_resp"
#     tab_name_wt_GEV = "GEV_refogws_Fi_norm"
# elseif wt_type == 2
#     tab_nln_name = "refogws_p1_nln_resp"
#     tab_lin_name = "refogws_p1_lin_resp"
#     tab_name_wt_GEV = "GEV_refogws_p1_Fi_norm"
# else
#     println("Choose a valid wave train type.")
# end

init_hypergroupsresp_db(db_path)
ref_vars = (Fᵢʳᵉᶠ[whichFOWT], Hₛᴿ, Tₚᴿ, Eᴺᵂ, Sᴺᵂₘₐₓ, Cₛᴺᵂ)

nln_stats = (F̅ᵢ, H̅ⁿˡⁿₘₐₓ, H̅ⁿˡⁿ₁₃, T̅ⁿˡⁿₚ, ϵ̅ⁿˡⁿₛₛ, E̅ⁿˡⁿ, S̅ⁿˡⁿₘₐₓ, C̅ⁿˡⁿₛ)
lin_stats = (F̅ᵢ, H̅¹ₘₐₓ, H̅¹₁₃, T̅ₚ₁, ϵ̅¹ₛₛ, E̅¹, S̅¹ₘₐₓ, C̅¹ₛ)
if wt_type == 0
    add_dhg_resp(db_path, tab_nln_name, case_id, nln_stats, ref_vars)
    add_dhg_resp(db_path, tab_lin_name, case_id, lin_stats, ref_vars)
else
    # Keyed by the event: file i is outD_EV<i>_<sfx>, global_id i of EVmap.txt
    nrow(evmap) == HG_fcount && evmap.global_id == 1:HG_fcount ||
        error("EVmap.txt of $(res_path) does not list the $(HG_fcount) output files in order")
    ev_keys = DataFrame(run_id = evmap.run_id, local_id = evmap.local_id, t_Fmax = tₘₐₓ)
    add_refogws_resp(db_path, tab_nln_name, ev_keys, nln_stats, ref_vars)
    add_refogws_resp(db_path, tab_lin_name, ev_keys, lin_stats, ref_vars)
end

## ###########################################################################################
box_F = boxplot(F̅ᵢ, ylab=L"\overline{F}^i", lab=:false, palette=[cb[11]; cb[8]], leg=:bottomright)
boxplot!(box_F, [F̅ᴺᵂₘₐₓ], st=:scatter, m=:diamond, ms=5, lab=L"\overline{F}_{NW}=%$(round(F̅ᴺᵂₘₐₓ, digits=3))")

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
push!(SavePlots, sct_EF_2m);    push!(save_names, case_id*"_scatter_EF2m")

sct_EF_2p = plot(E̅₂ₚ, F̅ᵢ, seriestype=:scatter, xlab=L"\overline{E}_{2^+}", ylab=L"\overline{F}_i", lab=:false, ms=2, mc=:red)
push!(AllPlots, sct_EF_2p)
push!(SavePlots, sct_EF_2p);    push!(save_names, case_id*"_scatter_EF2p")

sct_PF = plot(P̅ⁿˡⁿ, F̅ᵢ, seriestype=:scatter, xlab=L"\overline{P}", ylab=L"\overline{F}_i", lab=:false, ms=2, mc=:red)
push!(AllPlots, sct_PF)
push!(SavePlots, sct_PF);    push!(save_names, case_id*"_scatter_PF")

sct_P1F = plot(P̅¹, F̅ᵢ, seriestype=:scatter, xlab=L"\overline{P}_1", ylab=L"\overline{F}_i", lab=:false, ms=2, mc=:red)
push!(AllPlots, sct_P1F)
push!(SavePlots, sct_P1F);    push!(save_names, case_id*"_scatter_P1F")

plot(P̅¹, E̅¹, seriestype=:scatter, xlab=L"\overline{P}_1", ylab=L"\overline{E}_1", lab=:false, ms=2, mc=:red)
plot(P̅¹, H̅¹₁₃, seriestype=:scatter, xlab=L"\overline{P}_1", ylab=L"\overline{H}_{1/3}", lab=:false, ms=2, mc=:red)
plot(E̅¹, S¹ₘₐₓ, F̅ᵢ, seriestype=:scatter, xlab=L"\overline{E}_1", ylab=L"\overline{S}_{max}", zlab=L"\overline{F}^i")
plot(sqrt.(E̅¹.^2 .+ S¹ₘₐₓ.^2), F̅ᵢ, seriestype=:scatter, xlab=L"\overline{E}_1", ylab=L"\overline{F}^i")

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
    OFASTout = joinpath(res_path, fname_prefix * "$i" * fname_suffix)   # OpenFAST output file / DHG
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
println("NewWave induced tension F̅ᴺᵂₘₐₓ = ", round(F̅ᴺᵂₘₐₓ, digits=3))

## GEV Fitting 
#### Optional (just as validation check of the energy pre-screening)
# Fₘₐₓ = Fₘₐₓ[i₉₉ₜₕ] # Select only values above E99th threshold

### Wave trains - GEV fit
SampVar = F̅ᵢ
### Apply threshold before fitting 
if screen == 1  # Only values above F99th threshold
    Fₘₐₓ = Fₘₐₓ[iᶠ₉₉ₜₕ] 
    # SampVar = F̅ᵢ[iᶠ₉₉ₜₕ]
    SampVar,_ = remove_outliers_iqr(F̅ᵢ[iᶠ₉₉ₜₕ])
end
Nbins = 2^9

fitted_dist, ξ_fit, σ_fit, μ_fit, Pfit, Φfit, Qfit, Φemp, Qemp, GEV_CCDF, hplt, QQplt, CCDFplt, xrange, metrics = GEV_fit(SampVar)
Sfit = 1 .- Φfit
Q₂_wt = median(fitted_dist)
F̅₉₉ₜₕ = quantile(fitted_dist, 0.99)  # Threshold of the top 1%
F̅₁ₛₜ = quantile(fitted_dist, 0.01); F₁ₛₜ = (F̅₁ₛₜ+1)*Fᵢʳᵉᶠ[whichFOWT]  # Threshold of the bottom 1%
println("F̅₁ₛₜ=",round(F̅₁ₛₜ, digits=3), ", F̅₉₉ₜₕ=",round(F̅₉₉ₜₕ, digits=3))

plot!(hplt, title= L"\text{PDF - }\mathrm{f(\overline{F}_{moor}^{i})}", xlab=L"\overline{F}_{moor}^{i}", ylab=L"f(\overline{F}_{moor}^{i})")
plot!(hplt, [F̅ⁱ₉₉ₜₕ; F̅ⁱ₉₉ₜₕ], [minimum(Pfit); maximum(Pfit)], lab=L"\overline{F}_{99^{th}}", ls=:dash, lc=:red)

plot!(CCDFplt, title="Exceedance Probability", xlab=L"\overline{F}_{moor}^{i}", ylab=L"P_{exceed}")

FitPlot = plot(hplt, QQplt, CCDFplt, layout=@layout [a ; b c])
push!(AllPlots, FitPlot)
push!(SavePlots, FitPlot);    push!(save_names, case_id*"_Fmax_hist")

## Write to database
init_dhgs_post_db(tot_stats_db)

GEV_pars_wt = (ξ_fit, σ_fit, μ_fit)
GEV_quants_wt = (Q₂_wt, F̅₁ₛₜ, F̅₁ₛₜ)
GEV_metrics_wt = (metrics["NMSE"], metrics["AIC"], metrics["BIC"], metrics["KS_Stat"])
GEV_wt_data =  (round.(GEV_pars_wt,digits=3), round.(GEV_quants_wt,digits=3), round.(GEV_metrics_wt,digits=3))

add_GEV_pars(tot_stats_db, tab_name_wt_GEV, case_info, GEV_wt_data)

## Comparison with long simulations
### Long GEV fit
_, _, _, FairTen = read_clean_dbs(clean_db_path)
long = GEV_fit(FairTen)
plot!(long[11], title= L"\text{PDF - }\mathrm{f(\overline{F}_{moor}^{i})}", xlab=L"\overline{F}_{moor}^{i}", ylab=L"f(\overline{F}_{moor}^{i})")
plot!(long[11], [F̅ⁱ₉₉ₜₕ; F̅ⁱ₉₉ₜₕ], [minimum(long[5]); maximum(long[5])], lab=L"\overline{F}_{99^{th}}", ls=:dash, lc=:green)
plot!(long[13], title="Exceedance Probability", xlab=L"\overline{F}_{moor}^{i}", ylab=L"P_{exceed}")
LongPlot = plot(long[11], long[12], long[13], layout=@layout [a ; b c])
push!(AllPlots, LongPlot)
push!(SavePlots, LongPlot);    push!(save_names, case_id*"_Fmax_hist_long")

## Long simulation functions
Pfit_long = pdf.(long[1], xrange)   # Probability Density Function
Φfit_long = cdf.(long[1], xrange)   # Cumulative Distribution Function
Sfit_long = 1.0 .- Φfit_long        # Complementary CDF (Survival function)
Q₂_long = median(long[1])

hist_long, _ = histogram_fit_1d(FairTen)    # Long
hist_dhg, _ = histogram_fit_1d(SampVar)    # DHGs

cplt_hst = plot(title="Histograms",  xlab=L"\overline{F}_{moor}^{i}", ylab=L"f(\overline{F}_{moor}^{i})", palette=[cb[11]; cb[8]])
plot!(cplt_hst, hist_long, lab="Long")
plot!(cplt_hst, hist_dhg, lab="DHGs", ls=:dot, alpha = 0.6)
plot!(cplt_hst, xrange, Pfit_long, lw=2, lab="GEV - Long")
plot!(cplt_hst, xrange, Pfit, lw=2, ls=:dot, lab="GEV- DHGs")
plot!(cplt_hst, xlim=(0, 3))
push!(AllPlots, cplt_hst)
push!(SavePlots, cplt_hst);    push!(save_names, "cmpr_hist")

cplt_pdf = plot(title= L"\text{PDF - }\mathrm{f(\overline{F}_{moor}^{i})}", xlab=L"\overline{F}_{moor}^{i}", ylab=L"f(\overline{F}_{moor}^{i})", palette=[cb[11]; cb[8]; cb[4]])
plot!(cplt_pdf, xrange, Pfit_long, lw=2, lab="Long")
plot!(cplt_pdf, xrange, Pfit, lw=2, lab="DHGs")
plot!(cplt_pdf, [F̅ⁱ₉₉ₜₕ; F̅ⁱ₉₉ₜₕ], [minimum(long[5]); maximum(long[5])], lab=L"\overline{F}_{99^{th}}", ls=:dashdot, lw=1)
plot!(cplt_pdf, [median(long[1]); median(long[1])], [minimum(long[5]); maximum(long[5])], lab=L"Q_{2,long}", ls=:dash, lw=1)
plot!(cplt_pdf, [median(fitted_dist); median(fitted_dist)], [minimum(long[5]); maximum(long[5])], lab=L"Q_{2,DHG}", ls=:dash, lw=1)
plot!(cplt_pdf, xlim=(0, 3))
push!(AllPlots, cplt_pdf)
push!(SavePlots, cplt_pdf);    push!(save_names, case_id*"_cmpr_pdfs")

cplt_QQ = plot(xlab=L"Q(p)", ylab=L"\hat{Q}_p", title="Quantile Plot", palette=[cb[11]; cb[8]; cb[5]], leg=:topleft)
plot!(cplt_QQ, long[7], long[9], lw=2, lab="Long")
plot!(cplt_QQ, Qfit, Qemp, lw=2, lab="DHG")
plot!(cplt_QQ, Qfit, Qfit, lw=1, ls=:dash, lab=L"45^{\circ}")
push!(AllPlots, cplt_QQ)
push!(SavePlots, cplt_QQ);    push!(save_names, case_id*"_cmpr_quants")

cplt_exceed = plot(title="Exceedance Probability", xlab=L"\overline{F}_{moor}^{i}", ylab=L"P_{exc}", palette=[cb[11]; cb[8]],
                    legend_position = :bottomleft,
                    legend_column = 2)
plot!(cplt_exceed, long[9], 1 .- long[8], lw=2, lab="Long (emp)", yscale=:log10, ylim=(1e-4,1), ls=:dot)
plot!(cplt_exceed, Qemp, 1 .- Φemp, lw=2, lab="DHG (emp)", yscale=:log10, ylim=(1e-4,1), ls=:dot)
plot!(cplt_exceed, xrange, Sfit_long, lw=2, lab="Long (th)", yscale=:log10, ylim=(1e-4,1))
plot!(cplt_exceed, xrange, Sfit, lw=2, lab="DHG (th)", yscale=:log10, ylim=(1e-4,1))
push!(AllPlots, cplt_exceed)
push!(SavePlots, cplt_exceed);    push!(save_names, case_id*"_cmpr_exceed")

multi_cmpr = plot(cplt_hst, cplt_QQ, cplt_pdf, cplt_exceed, layout=@layout [a b; c d])
push!(AllPlots, multi_cmpr)
push!(SavePlots, multi_cmpr);    push!(save_names, case_id*"_cmpr_multi")

Pover = Sfit[findfirst(x -> x>F̅ⁱ₉₉ₜₕ, xrange)]
println("Probability of exceedance for DHGs for Fᴰᴴᴳ>F₉₉ₜₕ: ", round(Pover, digits=3))
println("Underestimation of F̅₉₉ₜₕ=", round(F̅ⁱ₉₉ₜₕ,digits=3)," threshold by a factor of: ", round(1/Pover, digits=3))

ΔQ2 = (Q₂_wt - Q₂_long)/Q₂_long * 100
println("Q₂ DHG = ", Q₂_wt, " , Q₂ long = ", Q₂_long)
println("Relative difference (%) between medians (long vs DHGs): ", round(ΔQ2, digits=3))

## Write to database
GEV_pars_long = (long[2], long[3], long[4])
GEV_quants_long = (Q₂_long, quantile(long[1], 0.01), quantile(long[1], 0.99))
GEV_metrics_long = (long[15]["NMSE"], long[15]["AIC"], long[15]["BIC"], long[15]["KS_Stat"])
GEV_long_data =  (round.(GEV_pars_long,digits=3), round.(GEV_quants_long,digits=3), round.(GEV_metrics_long,digits=3))

add_GEV_pars(tot_stats_db, tab_name_GEV_long, case_info, GEV_long_data)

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

fig_path = res_path
if wt_type == 0 
    if screen == 1
        fig_path = joinpath(fig_path,"F99th_scr")
    elseif screen == 2
        fig_path = joinpath(res_path,"E99th_scr")
    end
else
    fig_path = joinpath(res_path,"figures")
end

if !isdir(fig_path)
    mkdir(fig_path)
end

if fsave
    for i ∈ eachindex(SavePlots)
        savefig(SavePlots[i], joinpath(fig_path,"$(save_names[i]).svg"))
        savefig(SavePlots[i], joinpath(fig_path,"$(save_names[i]).png"))
    end
end

end