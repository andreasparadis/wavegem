using SpecialFunctions, LinearAlgebra, Statistics, FFTW, DSP, BSplineKit, Optim   # Low-level packages
using Distributions, StatsBase # Core data and stats packages
using Copulas, ExtremeStats, HypothesisTests, InformationMeasures # additional stats packages
# Plotting packages (Plots first, then backends, then extensions)
using LaTeXStrings, Plots, PGFPlotsX, StatsPlots  # Extensions for Plots
using DelimitedFiles, SQLite, DataFrames    # Database packages
using Plots.PlotMeasures
import ColorSchemes.darkrainbow
import Polynomials: fit as pfit

# Plotting backend
gr(
    fontfamily = "Computer Modern", 
    titlefont  = (16, "New Century Schoolbook Bold"),
    guidefont  = 14,  
    tickfont   = 12,
    legendfont = 10
)

cb = darkrainbow

# Include necessary scripts for functions
include("func/text_process.jl"); include("func/signal_processing.jl")
include("func/peak_detect.jl");  include("func/runge_kutta.jl")
include("func/fugees.jl");       include("func/directories.jl")
include("func/wave_theory.jl");  include("func/jonswap.jl")
include("func/stat_process.jl"); include("func/gausgress.jl")
include("func/SQLiteQueries.jl")
include("WAVEGEM.jl")              # Settings (docs/plan.md, step R1)
import .WAVEGEM

#############################################################################################
# Globals
# Settings (FOWT and its depth, ρ, g, fₛ, Tₑ, natural periods, reference tension, library
# paths) come from WAVEGEM.jl; fcut, case names and paths from case_setup with the
# validation settings (fcut = 5/Tₚ). Only the choices and case data of this script are here.
const VSETTINGS = merge(WAVEGEM.SETTINGS, (fcoff = false, fgamma = true))  # Validation cases
const ρ, g = WAVEGEM.ρ, WAVEGEM.g   # globals read by wave_theory.jl (wave_qnts, NewWave)
const fₛ, Tₑ = WAVEGEM.fₛ, WAVEGEM.Tₑ
const whichFOWT = WAVEGEM.whichFOWT # 1: OC4 semi-sub, 2: Mikes, 3: NREL OC4 semi-sub, 4: IEA Semi-sub
const d = WAVEGEM.d                 # depth [m]: follows the FOWT
const depth = d == 100 ? 1 : 2      # depth group of the case tables: 1 -> 100 m, 2 -> 200 m
const Wave = WAVEGEM.Wave           # read by wave_qnts
const Fᵢʳᵉᶠ = WAVEGEM.Fᵢʳᵉᶠ

# Flags
conditioned = false     # Screened DHGs (a-priori energy screening, set dhg_e99)? false: unscreened (dhg)

# Nominal JONSWAP Hs, Tp
cases_d100m = ([5.0 8.0], [6.0 8.0], [6.0 10.0], [7.0 10.0], [8.0 10.0], [7.0 12.0], [8.0 12.0], [6.0 12.0], [10.0 14.0], [12.0 16.0])  
cases_d200m = ([6.0 10.0], [6.0 12.0], [10.0 14.0], [12.0 16.0])
cases = (cases_d100m, cases_d200m) 
# Actual Hs, Tp (20-run medians)
actual_d100m = ([4.629 8.0], [5.338 8.0], [5.767 10.0], [6.616 10.0], [7.438 10.0], [6.811 12.0], [7.732 12.0], [5.863 12.0], [9.719 14.0], [12.075 16.0]) 
actual_d200m = ([5.789 10.0], [5.872 12.0], [9.829 14.0], [11.782 16.0])
actual = (actual_d100m, actual_d200m)

T₀ₚ = WAVEGEM.FOWT[3]   # Pitch natural period [s] of the FOWT

# From long simulations
## 99th case threshold of line tension from exponential fit of long simulations
case_F₉₉ₜₕ_OC4 =  (1.021e3, 1.145e3, 9.481e2, 1.057e3, 1.170e3, 1.084e3, 1.226e3, 9.720e2, 1.774e3, 2.483e3)
case_F₉₉ₜₕ_Mikes = (NaN, NaN, NaN, NaN, NaN, NaN, NaN)
case_F₉₉ₜₕ_OC4_OG = (1.431e3, 1.423e3, 2.252e3, 2.814e3)
case_F₉₉ₜₕ_IEA15MW =  (2.755e3, 2.678e3, 2.897e3, 3.043e3)
case_F₉₉ₜₕ = (case_F₉₉ₜₕ_OC4, case_F₉₉ₜₕ_Mikes, case_F₉₉ₜₕ_OC4_OG, case_F₉₉ₜₕ_IEA15MW)
F₉₉ₜₕ = case_F₉₉ₜₕ[whichFOWT]

F̅ⁱ₉₉ₜₕ = collect(F₉₉ₜₕ./Fᵢʳᵉᶠ[whichFOWT].-1)   # Normalised 99th threshold of sea-state case

Nₚʳᵐˢ = [24067; 22116; 22050; 21133; 20112; 17937; 17609]   # Number of peaks above rms
Nₚ⁹⁹ᵗʰ = [88; 161; 200; 252; 276; 258; 293]     # Number of peaks above 99th threshold
Nᶜʷᵉ = [48; 76; 144; 169; 189; 185; 217]   # Number of CWEs
Nʷᵉ = [2160; 1785; 2467; 2248; 1987; 2638; 2530]    # Number of wave events
Nᵣ = 20     # Number of runs per case
Lᵣ = 7851.625   # Duration of each run [s] (2^13 s truncated for NLN mixing)

λ₀ = Nₚʳᵐˢ./(Nᵣ*Lᵣ)   # Baseline arrival rate of mooring tension peaks over rms
P₉₉ₜₕ = Nₚ⁹⁹ᵗʰ./Nₚʳᵐˢ    # Probability  P(F > F99th | F > Frms) 
Cᶜʷᵉ = Nᶜʷᵉ./Nₚ⁹⁹ᵗʰ  # Declustering ratio (grouping of extreme peaks to CWEs, clustering ratio = 1/Cᶜʷᵉ)
λᶜʷᵉ = λ₀.*Cᶜʷᵉ.*P₉₉ₜₕ  # CWE arrival rate
λᶜʷᵉ₃ₕᵣ = 3600*3 * round.(λᶜʷᵉ, digits=3)

# Paths
libpath = joinpath(pwd(),"library")
tot_path = WAVEGEM.totstats_dir(WAVEGEM.stats_path, WAVEGEM.FOWT_mdl, "PostOFastValidation")   # *_post.db
tot_stats_db = joinpath(tot_path, conditioned ? "DHGs_E99_post.db" : "DHGs_post.db")
proc_path = joinpath(libpath,"DHGs",WAVEGEM.FOWT_mdl,"Processing")

Nc = length(cases[depth])

# Read DHG summary tables
db = SQLite.DB(tot_stats_db)
query = "SELECT xi, sigma, mu, Q2, Q1st, Q99th FROM GEV_DHGs_Fi_norm ORDER BY case_no"
df_GEV_dhgs = DBInterface.execute(db, query) |> DataFrame
query = "SELECT a, b, E1_norm_99th, gt_E1_99th, false_pos, gt_F99th_long FROM E1_power_law ORDER BY case_no"
df_power_law = DBInterface.execute(db, query) |> DataFrame
query = "SELECT SB_Smax, PB_Smax, SB_wdot, PB_wdot FROM breaking ORDER BY case_no"
df_break = DBInterface.execute(db, query) |> DataFrame
query = "SELECT Hs, Tp, ess, Fi_norm_99th FROM long_stats ORDER BY case_no"
df_long_stats = DBInterface.execute(db, query) |> DataFrame
SQLite.close(db)
# NewWave of each case: newwave table of HyperGroupsResp_<case>.db (in the post database until
# 2026-12-14); missing where it was not processed
df_NewWave = DataFrame(Fi_norm = Union{Missing,Float64}[], Hmax_norm = Union{Missing,Float64}[],
                       H13_norm = Union{Missing,Float64}[], Smax = Union{Missing,Float64}[])
for c ∈ cases[depth]
    local cs = WAVEGEM.case_setup(c[1], c[2], VSETTINGS)
    local p = WAVEGEM.hgresp_db_file(cs, WAVEGEM.FOWT_mdl)
    local r = isfile(p) ? read_newwave(p, cs.case_id) : nothing
    push!(df_NewWave, r === nothing ? (missing, missing, missing, missing) : (r.Fi_nrm[1], r.Hmax_nrm[1], r.H13_nrm[1], r.Smax[1]))
end

# ############################################################################################
# Initialise
N = Vector{Integer}(undef,Nc)
M = Vector{Integer}(undef,Nc)
∅ = Array{Float64}(undef,0)
t̅ᶜᵣ, A̅, T̅ᵣ, Ωₙ, ϕₙ, Δt̅ᶜᵣ, t̅ᶜ, Gₛ, Nᴰᴴᴳᵢ = [∅[:] for _ = 1:9]

AllPlots = Array{Any}(undef,0)
plt_img_names = Array{String}(undef,0)
box_F = plot(ylab=L"\overline{F}^i")
box_Hmax = plot(ylab=L"\overline{H}_{max}")
box_H13 = plot(ylab=L"\overline{H}_{1/3}")
box_eps = plot(ylab=L"\overline{\epsilon}_{ss}")
box_E = plot(ylab=L"\overline{E}")
box_Smax = plot(ylab=L"S_{max}")

# Loop through DHG database for each case and aggregate parameters
# for i ∈ eachindex(cases[depth])
for i ∈ 8:Nc
    global t̅ᶜᵣ, A̅, T̅ᵣ, Ωₙ, ϕₙ, Δt̅ᶜᵣ, t̅ᶜ, Gₛ, Nᴰᴴᴳᵢ  # Declare global access

    Hₛ, Tₚ = cases[depth][i]
    Hₛᴿ, Tₚᴿ = actual[depth][i]

    cs = WAVEGEM.case_setup(Hₛ, Tₚ, VSETTINGS)   # fcut, case names and paths of the nominal case
    fᶜᵘᵗ = cs.fcut   # 5/Tₚ
    Tᶜᵘᵗ = 1/fᶜᵘᵗ    # Cut-off period
    γ = DNV_gamma(Hₛᴿ,Tₚᴿ)   # DNV γ of the 20-run medians (not cs.γ, from the nominal Hₛ, Tₚ)
    JP = (Hₛᴿ, Tₚᴿ, γ, 1/fᶜᵘᵗ, Tₑ, d, g) # JONSWAP parameters

    local case_id, case_label = cs.case_id, cs.case_label
    run_lab = L"%$(round(Hₛᴿ, digits=2))~\mathrm{m},%$(round(Tₚᴿ, digits=2))~\mathrm{s}"

    hgresp_db_path = WAVEGEM.hgresp_db_file(cs, WAVEGEM.FOWT_mdl)   # <FOWT>/HyperGroupsResponse/

    db = SQLite.DB(hgresp_db_path)
    query = "SELECT Fi_nrm, Hmax_nrm, H13_nrm, ess_nrm, E_nrm, Smax_nrm, Smax_JS FROM $(conditioned ? "dhg_e99_lin_resp" : "dhg_lin_resp") ORDER BY dhg_id"
    df = DBInterface.execute(db, query) |> DataFrame
    SQLite.close(db)

    append!(Nᴰᴴᴳᵢ, length(df.Fi_nrm))
    println("Number of DHGs = ", length(df.Fi_nrm), " for case $i : ", case_label)

    boxplot!(box_F, df.Fi_nrm, label=run_lab, leg=:outerright, color=get(cb, i/Nc), size = (420, 270))
    boxplot!(box_Hmax, df.Hmax_nrm, label=run_lab, leg=:outerright, color=get(cb, i/Nc), size = (420, 270))
    boxplot!(box_H13, df.H13_nrm, label=run_lab, leg=:outerright, color=get(cb, i/Nc), size = (420, 270))
    boxplot!(box_E, df.E_nrm, label=run_lab, leg=:outerright, color=get(cb, i/Nc), size = (420, 270))
    boxplot!(box_Smax, df.Smax_nrm .* df.Smax_JS, label=run_lab, leg=:outerright, color=get(cb, i/Nc), size = (420, 270))

    # Equivalent JONSWAP spectrum
    Δf = 2^(-8)    # frequency resolution
    Nₛⱼ = Int(floor(1/Δf * (fᶜᵘᵗ - 1/JP[5]))+1)
    fⱼ,Sⱼ = spectrum(Hₛᴿ,Tₚᴿ,JP[3],JP[4],JP[5],Nₛⱼ)  
    aⱼ = sqrt.(2*Sⱼ.*Δf)
    m₀ⱼ = sum(Sⱼ*Δf)

    κⱼ = zeros(Float64,Nₛⱼ)
    for j ∈ 2:Nₛⱼ
        wave_j = wave_qnts(1/fⱼ[j],d)
        κⱼ[j] = wave_j.κ
    end
    append!(Gₛ,sum(aⱼ.*κⱼ))

    case_db_path = joinpath(libpath,"DHGs",WAVEGEM.FOWT_mdl,"DHG_CC_$(case_label).db")
    if whichFOWT == 1 && i < 8
        case_db_path = joinpath(libpath,"DHGs",WAVEGEM.FOWT_mdl,"DHG_$(case_label).db")
    end

    println(case_db_path)
    dhg_pars = read_dhg_pars(case_db_path)

    t̅ᶜᵣ = vcat(t̅ᶜᵣ, dhg_pars.tcr)
    A̅ = vcat(A̅, dhg_pars.A)
    T̅ᵣ = vcat(T̅ᵣ, dhg_pars.Tr)
    Ωₙ = vcat(Ωₙ, dhg_pars.Omn)
    ϕₙ = vcat(ϕₙ, dhg_pars.phin)
    Δt̅ᶜᵣ = vcat(Δt̅ᶜᵣ, dhg_pars.Dtcr)

    t̅ᶜ = vcat(t̅ᶜ, dhg_pars.tcr .* T₀ₚ ./ Tₚᴿ) # (not exactly right, Tp should be that from the runs)
    
    N[i] = dhg_pars.N 
    M[i] = dhg_pars.M 
end

Δt̅ᶜᵣ_shift = floor(minimum(Δt̅ᶜᵣ), digits=3) 
Δt̅ᶜᵣₛ = Δt̅ᶜᵣ .- Δt̅ᶜᵣ_shift    # shifted Δt̅ᶜᵣ

boxplot!(box_F, df_NewWave.Fi_norm, st=:scatter, m=:square, mc=:black, ms=4, lab="NewWave")
boxplot!(box_F, F̅ⁱ₉₉ₜₕ, st=:scatter, m=:diamond, mc=:red, ms=4, lab=L"\overline{F}^i_{99th}")

boxplot!(box_Hmax, df_NewWave.Hmax_norm, st=:scatter, m=:square, mc=:black, ms=4, lab="NewWave")
boxplot!(box_H13, df_NewWave.H13_norm, st=:scatter, m=:square, mc=:black, ms=4, lab="NewWave")
boxplot!(box_Smax, df_NewWave.Smax, st=:scatter, m=:square, mc=:black, ms=4, lab="NewWave")

plt_box_set1 = plot(box_Hmax, box_H13, box_F, layout=@layout [a b c])
plot!(plt_box_set1, size = (1260, 270), left_margin = 8mm, bottom_margin = 5mm)
push!(AllPlots,plt_box_set1);    push!(plt_img_names,"box_set1")

plt_box_set2 = plot(box_E, box_Smax, layout=@layout [a b c]) 
plot!(plt_box_set2, size = (1260, 270), left_margin = 8mm, bottom_margin = 5mm)
push!(AllPlots,plt_box_set2);    push!(plt_img_names,"box_set2")

## ###########################################################################################
# CWE stats
plt_λ₀ = plot(λ₀, xlab= "Case", ylab=L"\lambda_0", lab=:false, palette=[cb[11]], lw=2)
plot!(λ₀, st=:scatter, lab=:false, palette=[cb[11]])
plt_Cᶜʷᵉ = plot(Cᶜʷᵉ, xlab= "Case", ylab=L"C_{cwe}", ylim=(0,1), lab=:false, palette=[cb[11]], lw=2)
plot!(Cᶜʷᵉ, st=:scatter, lab=:false, palette=[cb[11]])
plt_P₉₉ₜₕ = plot(P₉₉ₜₕ, xlab= "Case", ylab=L"P_{99^{th}}", lab=:false, palette=[cb[11]], lw=2)
plot!(P₉₉ₜₕ, st=:scatter, lab=:false, palette=[cb[11]], yformatter = :scientific)
plt_λᶜʷᵉ = plot(λᶜʷᵉ, xlab= "Case", ylab=L"\lambda_{cwe}", lab=:false, palette=[cb[11]], lw=2)
plot!(λᶜʷᵉ, st=:scatter, lab=:false, palette=[cb[11]], yformatter = :scientific)
plt_CWE = plot(plt_λ₀, plt_Cᶜʷᵉ, plt_P₉₉ₜₕ, plt_λᶜʷᵉ, layout=@layout [a b c d])
plot!(size = (1260, 270))
push!(AllPlots,plt_CWE);    push!(plt_img_names,"CWE_stats")

## ###########################################################################################
ΔQ1st = (df_GEV_dhgs.Q1st .- df_long_stats.Fi_norm_99th)./df_long_stats.Fi_norm_99th * 100

Nᵉ = df_power_law.gt_E1_99th
Nᶠ = df_power_law.gt_F99th_long
Nᶠᵖ = df_power_law.false_pos
EL₀ = Nᶠ./Nᴰᴴᴳᵢ * 100
ELₜ = (Nᵉ.-Nᶠᵖ)./Nᵉ * 100

plt_med_ess = plot(xlab=L"\epsilon_{ss}", ylab="Relative difference [%]", palette=[cb[11];cb[8];cb[4]]) 
plot!(df_long_stats.ess, ΔQ1st, lw=2, lab=L"\Delta Q_{1st}")
plot!(df_long_stats.ess, ΔQ1st, st=:scatter, lab=:false)
push!(AllPlots,plt_med_ess);    push!(plt_img_names,"Dmed_ess")

plt_median = plot(xlab= "Case", ylab="[%]", palette=[cb[11];cb[8];cb[4]]) 
plot!(ΔQ1st, st=:scatter, m=:diamond, lab=L"\Delta Q_{1st}")
plot!(ΔQ1st, lw=2, m=:diamond, lab=:false)

plt_EL = plot(xlab= "Case", ylab="EL [%]", ylim=(0,100), palette=[cb[11];cb[8]])
plot!(plt_EL, EL₀, lab=L"EL_0", st=:scatter)
plot!(plt_EL, ELₜ, lab=L"EL_t", st=:scatter)
plot!(plt_EL, EL₀, lw=2, lab=:false)
plot!(plt_EL, ELₜ, lw=2, lab=:false)

plt_eff = plot(plt_median, plt_EL, layout=@layout [a b])
push!(AllPlots,plt_eff);    push!(plt_img_names,"efficiency")

plt_pl_coeffs = plot(df_power_law.a, xlab="Case", ylab="coefficient", lab= "a", lw=2, palette=[cb[11];cb[8]])
plot!(df_power_law.b, lab="b", lw=2)
plot!(df_power_law.a, st=:scatter, lab=:false)
plot!(df_power_law.b, st=:scatter, lab=:false)
push!(AllPlots,plt_pl_coeffs);    push!(plt_img_names,"pl_coeffs")

#############################################################################################
# Heatmaps
## 1: P(t̅ᵣ,A̅)
println("P(t̅ᵣ,A̅)")
hplt_tᵣA, P₁₂, e₁, e₂, W₁₂ = joint_pdf_hmap(t̅ᶜᵣ, A̅, 1)
plot!(hplt_tᵣA, title=L"\mathrm{P(\overline{t}^c_d,\overline{A})}", xlab = L"\overline{t}_d", ylab = L"\overline{A}")
# plot!(hplt_tᵣA, xlim=(-t̅ₑ,t̅ₑ), ylim=(minimum(A̅),1))

# max_values = maximum.(eachcol(P₁₂))
# max_indices = argmax.(eachcol(P₁₂))
# plot!(hplt_tᵣA, e₁[2:end-1], e₂[max_indices[2:end]], lw=2, lc=:green, lab="MPVs")

push!(AllPlots,hplt_tᵣA);    push!(plt_img_names,"hmap_tdA_dhg")

function jpmd(x₁, x₂, x₁ᵇ,x₂ᵇ)
    hist = fit(Histogram, (x₁, x₂), (x₁ᵇ,x₂ᵇ), closed=:right)
    e₁ = hist.edges[1]
    e₂ = hist.edges[2]
    Wᴴ = hist.weights
    probabs = (Wᴴ / sum(Wᴴ))'
    hmap_x1x2 = contourf(e₁[1:end-1],e₂[1:end-1],probabs*100, 
                color=:plasma, colorbar_title="P [%]", lw=0, size = (630, 540), grid=:false)
    
    return hmap_x1x2, probabs, e₁, e₂, Wᴴ
end

## 2: P(A̅,T̅ᵣ)
println("P(A̅,T̅ᵣ)")
hplt_ATᵣ, P₂₃, e₂, e₃,W₂₃ = joint_pdf_hmap(A̅, T̅ᵣ, 1)
plot!(hplt_ATᵣ, title=L"\mathrm{P(\overline{A}, \overline{T}_d)}", xlab = L"\overline{A}", ylab=L"\overline{T}_d")

# max_values = maximum.(eachcol(P₂₃))
# max_indices = argmax.(eachcol(P₂₃))
# plot!(hplt_ATᵣ, e₂[2:end-1], e₃[max_indices[2:end]], lw=2, lc=:green, lab="MPVs")

push!(AllPlots,hplt_ATᵣ);    push!(plt_img_names,"hmap_ATd_dhg")

## 3: P(T̅ᵣ,Ωₙ)
println("P(T̅ᵣ,Ωₙ)")
hplt_TᵣΩₙ, P₄₃, _, e₄, W₄₃ = joint_pdf_hmap(T̅ᵣ, Ωₙ, 1) 
plot!(hplt_TᵣΩₙ, xlab = L"\overline{T}_d", ylab = L"\Omega_n", title=L"\mathrm{P(\overline{T}_d,\Omega_n)}", 
    xlim=(minimum(T̅ᵣ),maximum(T̅ᵣ)), ylim=(mean(Ωₙ)-3*std(Ωₙ),mean(Ωₙ)+3*std(Ωₙ)), size = (630, 540), grid=:false)
push!(AllPlots,hplt_TᵣΩₙ);    push!(plt_img_names,"hmap_TdOmn_dhg")


## 4: ϕₙ(t̅)
plt_ϕₙ_scat = plot(xlab=L"\overline{t}=t/T_p", ylab=L"\phi_n", xlim=(-4,4), size = (630, 270))
plot!(plt_ϕₙ_scat, t̅ᶜ, ϕₙ, seriestype=:scatter, ms=2, mc=:black, lab=:none)
plot!(plt_ϕₙ_scat, t̅ᶜ, -π*erf.(exp(1)*t̅ᶜ), lw=2, lab=L"-\pi ~\mathrm{erf}(e \overline{t})", seriestype=:line)
plot!(plt_ϕₙ_scat, [-0.5;-0.5], [-π,π], ls=:dot, lw=1, lc=:red, lab=:none)
plot!(plt_ϕₙ_scat, [0.5;0.5], [-π,π], ls=:dot, lw=1, lc=:red, lab=:none)
push!(AllPlots,plt_ϕₙ_scat);    push!(plt_img_names,"t_phin_dhg")

## 5: 
_, _, fit_dist, dist_params, samp_params, metrics, _ = dist_fit(Δt̅ᶜᵣₛ[findall(x -> x > 0, Δt̅ᶜᵣₛ)], Weibull, 2^9)

param_lab = generate_param_label(Weibull, dist_params)
Pfit = pdf.(fit_dist, sort(Δt̅ᶜᵣₛ[findall(x -> x > 0, Δt̅ᶜᵣₛ)]))   # Probability Density Function

hist_norm, Wᴴ, edges = histogram_fit_1d(Δt̅ᶜᵣ[findall(x -> x > 0, Δt̅ᶜᵣₛ)])
hst_plt = plot(hist_norm, lab=false, palette=[cb[8]; cb[11]; cb[5]], size = (630, 540))
plot!(hst_plt, sort(Δt̅ᶜᵣ[findall(x -> x > 0, Δt̅ᶜᵣₛ)]), Pfit, lw=2, label=param_lab*(", shift=$(Δt̅ᶜᵣ_shift)"))

plot!(hst_plt, title=latexstring(raw"\mathrm{PDF-f(\overline{\Delta t}^c_d)}"), xlab=L"\overline{\Delta t}^c_d", ylab=L"f(\overline{\Delta t}^c_d)")
push!(AllPlots, hst_plt);    push!(plt_img_names, "dist_Dtcr_dhg")

# 6: Comparative
comp_plt = plot(hplt_tᵣA, hplt_ATᵣ, hplt_TᵣΩₙ, layout=@layout [a b c])
plot!(comp_plt, size = (1260, 270))
push!(AllPlots, comp_plt);    push!(plt_img_names, "comp_plt")

for i ∈ AllPlots
    display(i)
end

for i ∈ eachindex(AllPlots)
    savefig(AllPlots[i], joinpath(proc_path,"$(plt_img_names[i]).svg"))
    savefig(AllPlots[i], joinpath(proc_path,"$(plt_img_names[i]).png"))
end