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
# Settings (FOWT, depth, ρ, g, Tₑ, natural periods, reference tension, calibration cases,
# library paths) come from WAVEGEM.jl, and γ, fcut, case names and paths from
# WAVEGEM.case(Hₛ, Tₚ). The case data below (medians, thresholds, counts) are FOWT 1's.
WAVEGEM.whichFOWT == 1 || error("PostDHGsCalibration holds the data of FOWT 1: set WAVEGEM.whichFOWT = 1")
const ρ, g, d = WAVEGEM.ρ, WAVEGEM.g, WAVEGEM.d   # ρ, g: globals read by wave_theory.jl (wave_qnts)
const T₀ₛ, T₀ₚ = WAVEGEM.FOWT[1], WAVEGEM.FOWT[3] # FOWT natural periods (surge, pitch)
const Fᵢʳᵉᶠ = WAVEGEM.Fᵢʳᵉᶠ[WAVEGEM.whichFOWT]    # Initial fairlead tension [kN]
const Tₑ = WAVEGEM.Tₑ    # Return period
const Wave = WAVEGEM.Wave   # read by wave_qnts

# FLAGS
conditioned = true  # Screened DHGs (a-priori energy screening, set dhg_e99)? false: unscreened (dhg)

cases = WAVEGEM.cases   # Hs,Tp calibration cases
actual = ([4.6285 7.992], [5.3375 7.93], [5.767 10.0575], [6.616 9.929], [7.438 9.966], [6.811 11.941], [7.732 11.787]) # "NLN" values of Hs,Tp cases
# From long simulations
F₉₉ₜₕ =  [1.021e3; 1.145e3; 9.481e2; 1.057e3; 1.170e3; 1.084e3; 1.226e3] # 99th case threshold of line tension
Nₚʳᵐˢ = [24067; 22116; 22050; 21133; 20112; 17937; 17609]   # Number of peaks above rms
Nₚ⁹⁹ᵗʰ = [88; 161; 200; 252; 276; 258; 293]     # Number of peaks above 99th threshold
Nᶜʷᵉ = [48; 76; 144; 169; 189; 185; 217]   # Number of CWEs
Nʷᵉ = [2160; 1785; 2467; 2248; 1987; 2638; 2530]    # Number of wave events
Nᵣ = 20     # Number of runs per case
Lᵣ = 7851.625   # Duration of each run [s] (2^13 s truncated for NLN mixing)

F̅₉₉ₜₕ = F₉₉ₜₕ./Fᵢʳᵉᶠ.-1
λ₀ = Nₚʳᵐˢ./(Nᵣ*Lᵣ)   # Baseline arrival rate of mooring tension peaks over rms
P₉₉ₜₕ = Nₚ⁹⁹ᵗʰ./Nₚʳᵐˢ    # Probability  P(F > F99th | F > Frms) 
Cᶜʷᵉ = Nᶜʷᵉ./Nₚ⁹⁹ᵗʰ  # Declustering ratio (grouping of extreme peaks to CWEs, clustering ratio = 1/Cᶜʷᵉ)
λᶜʷᵉ = λ₀.*Cᶜʷᵉ.*P₉₉ₜₕ  # CWE arrival rate
λᶜʷᵉ₃ₕᵣ = 3600*3 * round.(λᶜʷᵉ, digits=3)

# Paths
libpath = joinpath(pwd(),"library")
tot_path = WAVEGEM.totstats_dir(WAVEGEM.stats_path, WAVEGEM.FOWT_mdl, "PostOFastCalibration"; fgee = 1)   # *_post.db
allclean_db_path = joinpath(WAVEGEM.totstats_dir(WAVEGEM.stats_path, WAVEGEM.FOWT_mdl, "AggregateCleanDBs"; fgee = 1), "CleanDsets.db")
tot_stats_db = joinpath(tot_path,"DHGs_E99_post.db")
figpath = joinpath(libpath,"DHGs",WAVEGEM.FOWT_mdl,"Processing","Conditioned")

if !conditioned
    tot_stats_db = joinpath(tot_path,"DHGs_post.db")
    figpath = joinpath(libpath,"DHGs",WAVEGEM.FOWT_mdl,"Processing","NonCondDHGs")
end

GEE_dsets, _ = read_combined_clean_db(allclean_db_path)
allA̅, allT̅, allT̅ᵣ, allt̅ᶜ, allt̅ᶜᵣ, allΩₙ, allϕₙ = [GEE_dsets[:,i] for i ∈ 1:7]

Nc = length(cases)

# Read DHG summary tables
db = SQLite.DB(tot_stats_db)
query = "SELECT xi, sigma, mu, Q2, Q1st, Q99th FROM GEV_DHGs_Fi_norm ORDER BY case_no"
df_GEV_dhgs = DBInterface.execute(db, query) |> DataFrame
query = "SELECT xi, sigma, mu, Q2, Q1st, Q99th FROM GEV_long_Fi_norm ORDER BY case_no"
df_GEV_long = DBInterface.execute(db, query) |> DataFrame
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
for c ∈ cases
    local cs = WAVEGEM.case(c[1], c[2])
    local p = WAVEGEM.hgresp_db_file(cs, WAVEGEM.FOWT_mdl)
    local r = isfile(p) ? read_newwave(p, cs.case_id) : nothing
    push!(df_NewWave, r === nothing ? (missing, missing, missing, missing) : (r.Fi_nrm[1], r.Hmax_nrm[1], r.H13_nrm[1], r.Smax[1]))
end

# ############################################################################################
# Initialise
N = Vector{Integer}(undef,Nc)
M = Vector{Integer}(undef,Nc)
∅ = Array{Float64}(undef,0)
t̅ᶜᵣ, A̅, T̅ᵣ, Ωₙ, ϕₙ, Δt̅ᶜᵣ, t̅ᶜ, Gₛ, Nᴰᴴᴳᵢ, w, eₛₛᴺᵂ = [∅[:] for _ = 1:11]

AllPlots = Array{Any}(undef,0)
plt_img_names = Array{String}(undef,0)
box_F = plot(ylab=L"\overline{F}^i")
box_Hmax = plot(ylab=L"\overline{H}_{max}")
box_H13 = plot(ylab=L"\overline{H}_{1/3}")
box_eps = plot(ylab=L"\overline{\epsilon}_{ss}")
box_E = plot(ylab=L"\overline{E}")
box_Smax = plot(ylab=L"S_{max}")

# Loop through DHG database for each case and aggregate parameters
for i ∈ eachindex(cases)
    global t̅ᶜᵣ, A̅, T̅ᵣ, Ωₙ, ϕₙ, Δt̅ᶜᵣ, t̅ᶜ, Gₛ, Nᴰᴴᴳᵢ, w, eₛₛᴺᵂ  # Declare global access

    Hₛ, Tₚ = cases[i]
    Hₛᴿ, Tₚᴿ = actual[i]
    cs = WAVEGEM.case(Hₛ, Tₚ)   # γ, fcut, case names and paths
    local case_id, case_label = cs.case_id, cs.case_label
    Tᶜᵘᵗ = 1/cs.fcut    # Cut-off period
    γ = cs.γ
    run_lab = L"%$(round(Hₛᴿ, digits=2))~\mathrm{m},%$(round(Tₚᴿ, digits=2))~\mathrm{s}"

    append!(w, sqrt(Hₛᴿ)/(1 - (Tₚᴿ/T₀ₚ)^2))
    append!(eₛₛᴺᵂ, 2π/g * df_NewWave.H13_norm[i] ./ Tₚᴿ^2)

    # One response database per case; the screened and the unscreened DHGs in their own tables
    hgresp_db_path = WAVEGEM.hgresp_db_file(cs, WAVEGEM.FOWT_mdl)
    resp_tab = conditioned ? "dhg_e99_lin_resp" : "dhg_lin_resp"

    db = SQLite.DB(hgresp_db_path)
    query = "SELECT Fi_nrm, Hmax_nrm, H13_nrm, ess_nrm, E_nrm, Smax_nrm, Smax_JS FROM $(resp_tab) ORDER BY dhg_id"
    df = DBInterface.execute(db, query) |> DataFrame
    SQLite.close(db)

    append!(Nᴰᴴᴳᵢ, length(df.Fi_nrm))
    println("Number of DHGs = ", length(df.Fi_nrm), "for case $i :", case_label)

    boxplot!(box_F, df.Fi_nrm, label=run_lab, leg=:outerright, color=get(cb, i/Nc), size = (420, 270))
    boxplot!(box_Hmax, df.Hmax_nrm, label=run_lab, leg=:outerright, color=get(cb, i/Nc), size = (420, 270))
    boxplot!(box_H13, df.H13_nrm, label=run_lab, leg=:outerright, color=get(cb, i/Nc), size = (420, 270))
    boxplot!(box_E, df.E_nrm, label=run_lab, leg=:outerright, color=get(cb, i/Nc), size = (420, 270))
    boxplot!(box_Smax, df.Smax_nrm .* df.Smax_JS, label=run_lab, leg=:outerright, color=get(cb, i/Nc), size = (420, 270))

    # Equivalent JONSWAP spectrum
    Δf = 2^(-8)
    Nₛⱼ = Int(floor(1/Δf * (1/Tᶜᵘᵗ - 1/Tₑ) + 1))
    fⱼ,Sⱼ = spectrum(Hₛᴿ,Tₚᴿ,γ,Tᶜᵘᵗ,Tₑ,Nₛⱼ)  
    aⱼ = sqrt.(2*Sⱼ.*Δf)
    m₀ⱼ = sum(Sⱼ*Δf)

    κⱼ = zeros(Float64,Nₛⱼ)
    for j ∈ 2:Nₛⱼ
        wave_j = wave_qnts(1/fⱼ[j],d)
        κⱼ[j] = wave_j.κ
    end
    append!(Gₛ,sum(aⱼ.*κⱼ))

    case_db_path = joinpath(libpath,"DHGs",WAVEGEM.FOWT_mdl,"DHG_$(case_label).db")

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
boxplot!(box_F, F̅₉₉ₜₕ, st=:scatter, m=:diamond, mc=:red, ms=4, lab=L"\overline{F}^i_{99th}")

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

Δμ = (df_GEV_dhgs.mu .- df_GEV_long.mu)./df_GEV_long.mu * 100
ΔQ₂ = (df_GEV_dhgs.Q2 .- df_GEV_long.Q2)./df_GEV_long.Q2 * 100
ΔNW = (df_NewWave.Fi_norm .- df_GEV_long.Q2)./df_GEV_long.Q2 * 100

Nᵉ = df_power_law.gt_E1_99th
Nᶠ = df_power_law.gt_F99th_long
Nᶠᵖ = df_power_law.false_pos
EL₀ = Nᶠ./Nᴰᴴᴳᵢ * 100
ELₜ = (Nᵉ.-Nᶠᵖ)./Nᵉ * 100

plt_med_ess = plot(xlab=L"\epsilon_{ss}", ylab="[%]", palette=[cb[11];cb[8];cb[4]]) 
plot!(df_long_stats.ess, Δμ, lw=2, lab=L"\Delta \mu")
plot!(df_long_stats.ess, ΔQ₂, lw=2, lab=L"\Delta Q_2")
plot!(df_long_stats.ess, ΔNW, lw=2, lab=L"\Delta F_{NW}")
plot!(df_long_stats.ess, Δμ, st=:scatter, lab=:false)
plot!(df_long_stats.ess, ΔQ₂, st=:scatter, lab=:false)
plot!(df_long_stats.ess, ΔNW, st=:scatter, lab=:false)
push!(AllPlots,plt_med_ess);    push!(plt_img_names,"Dmed_ess")

plt_median = plot(xlab= "Case", ylab="Relative difference [%]", palette=[cb[11];cb[8];cb[4]]) 
plot!(Δμ, st=:scatter, m=:square, lab=L"\Delta \mu")
plot!(ΔQ₂, st=:scatter, m=:diamond, lab=L"\Delta Q_2")
plot!(ΔNW, st=:scatter, lab=L"\Delta F_{NW}")
plot!(Δμ, lw=2, m=:square, lab=:false)
plot!(ΔQ₂, lw=2, m=:diamond, lab=:false)
plot!(ΔNW, lw=2, lab=:false)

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

# a,b polynomial fits 
a_fit = pfit(F̅₉₉ₜₕ .* w, df_power_law.a, 1)
λ = a_fit.coeffs[2]  # slope   
β = a_fit.coeffs[1]  # intercept

df_sort = DataFrame(ess=df_long_stats.ess, b=df_power_law.b)
df_sorted = sort(df_sort, :ess)
b_fit = pfit(df_sorted.ess, df_sorted.b, 2)
a₀ = b_fit.coeffs[1] 
a₁ = b_fit.coeffs[2]  
a₂ = b_fit.coeffs[3]

plt_pl_a = plot(F̅₉₉ₜₕ .* w, df_power_law.a, st=:scatter, xlab=L"W \cdot \overline{F}^i_{99th}", ylab="a", lab=:false, lw=2, palette=[cb[11];cb[8]])
plot!(F̅₉₉ₜₕ .* w, λ * F̅₉₉ₜₕ .* w .+ β, lc=:black, ls=:dot, lw=1.5, 
    lab=L"a(W \cdot \overline{F}^i_{99th}) = %$(round(λ,digits=2)) (W \cdot \overline{F}^i_{99th})^2 + %$(round(β,digits=2))")

# plt_pl_a = plot(F̅₉₉ₜₕ .* λᶜʷᵉ, df_power_law.a, st=:scatter, xlab=L"\lambda_{cwe} \cdot \overline{F}^i_{99th}", ylab="a", lab=:false, lw=2, palette=[cb[11];cb[8]])
# plot!(F̅₉₉ₜₕ .* λᶜʷᵉ, λ * F̅₉₉ₜₕ .* λᶜʷᵉ .+ β, lc=:black, ls=:dot, lw=1.5, 
#     lab=L"a(\lambda_{cwe} \cdot \overline{F}^i_{99th}) = %$(round(λ,digits=2)) (\lambda_{cwe} \cdot \overline{F}^i_{99th})^2 + %$(round(β,digits=2))")

ess_rng = collect(range(minimum(df_sorted.ess), maximum(df_sorted.ess),100))
plt_pl_b = plot(df_long_stats.ess, df_power_law.b, st=:scatter, xlab=L"\epsilon_{ss}", ylab="b", lab=:false, lw=2, palette=[cb[11];cb[8]])
plot!(ess_rng, a₂*ess_rng.^2 .+ a₁*ess_rng .+ a₀, lc=:black, ls=:dot, lw=1.5, 
    lab=L"b(\epsilon_{ss}) = %$(round(a₂,digits=2)) \epsilon_{ss}^2 + %$(round(a₁,digits=2)) \epsilon_{ss} + %$(round(a₀,digits=2))")

plt_power_law = plot(plt_pl_a, plt_pl_b, layout=@layout [a; b])
push!(AllPlots,plt_power_law);    push!(plt_img_names,"power_law")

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

hemp_tᵣA, P₁₂_emp, _ = jpmd(allt̅ᶜᵣ, allA̅, e₁, e₂)
plot!(hemp_tᵣA, ylab = L"\overline{A}")
tᵣA_metrics = compare_jpmds(P₁₂_emp, P₁₂)

## 2: P(A̅,T̅ᵣ)
println("P(A̅,T̅ᵣ)")
hplt_ATᵣ, P₂₃, e₂, e₃,W₂₃ = joint_pdf_hmap(A̅, T̅ᵣ, 1)
plot!(hplt_ATᵣ, title=L"\mathrm{P(\overline{A}, \overline{T}_d)}", xlab = L"\overline{A}", ylab=L"\overline{T}_d")

# max_values = maximum.(eachcol(P₂₃))
# max_indices = argmax.(eachcol(P₂₃))
# plot!(hplt_ATᵣ, e₂[2:end-1], e₃[max_indices[2:end]], lw=2, lc=:green, lab="MPVs")

push!(AllPlots,hplt_ATᵣ);    push!(plt_img_names,"hmap_ATd_dhg")

hemp_ATᵣ, P₂₃_emp, _ = jpmd(allA̅, allT̅ᵣ, e₂, e₃)
plot!(hemp_ATᵣ, ylab=L"\overline{T}_d")
ATᵣ_metrics = compare_jpmds(P₂₃_emp, P₂₃)

## 3: P(T̅ᵣ,Ωₙ)
println("P(T̅ᵣ,Ωₙ)")
hplt_TᵣΩₙ, P₄₃, _, e₄, W₄₃ = joint_pdf_hmap(T̅ᵣ, Ωₙ, 1) 
plot!(hplt_TᵣΩₙ, xlab = L"\overline{T}_d", ylab = L"\Omega_n", title=L"\mathrm{P(\overline{T}_d,\Omega_n)}", 
    xlim=(minimum(T̅ᵣ),maximum(T̅ᵣ)), ylim=(mean(Ωₙ)-3*std(Ωₙ),mean(Ωₙ)+3*std(Ωₙ)), size = (630, 540), grid=:false)
push!(AllPlots,hplt_TᵣΩₙ);    push!(plt_img_names,"hmap_TdOmn_dhg")

hemp_TᵣΩₙ, P₄₃_emp, _ = jpmd(allT̅ᵣ, allΩₙ, e₃, e₄) 
plot!(hemp_TᵣΩₙ, ylab = L"\Omega_n", xlim=(minimum(T̅ᵣ),maximum(T̅ᵣ)), ylim=(mean(Ωₙ)-3*std(Ωₙ),mean(Ωₙ)+3*std(Ωₙ)), grid=:false)
TᵣΩₙ_metrics = compare_jpmds(P₄₃_emp, P₄₃)

## 4: ϕₙ(t̅)
plt_ϕₙ_scat = plot(xlab=L"\overline{t}=t/T_p", ylab=L"\phi_n", xlim=(-4,4), size = (630, 270))
plot!(plt_ϕₙ_scat, t̅ᶜ, ϕₙ, seriestype=:scatter, ms=2, mc=:black, lab=:none)
plot!(plt_ϕₙ_scat, t̅ᶜ, -π*erf.(exp(1)*t̅ᶜ), lw=2, lab=L"-\pi ~\mathrm{erf}(e \overline{t})", seriestype=:line)
plot!(plt_ϕₙ_scat, [-0.5;-0.5], [-π,π], ls=:dot, lw=1, lc=:red, lab=:none)
plot!(plt_ϕₙ_scat, [0.5;0.5], [-π,π], ls=:dot, lw=1, lc=:red, lab=:none)
push!(AllPlots,plt_ϕₙ_scat);    push!(plt_img_names,"t_phin_dhg")

## 5: 
_, _, fit_dist, dist_params, samp_params, metrics, _ = dist_fit(Δt̅ᶜᵣₛ, Weibull, 2^9)

param_lab = generate_param_label(Weibull, dist_params)
Pfit = pdf.(fit_dist, sort(Δt̅ᶜᵣₛ))   # Probability Density Function

hist_norm, Wᴴ, edges = histogram_fit_1d(Δt̅ᶜᵣ)
hst_plt = plot(hist_norm, lab=false, palette=[cb[8]; cb[11]; cb[5]], size = (630, 540))
plot!(hst_plt, sort(Δt̅ᶜᵣ), Pfit, lw=2, label=param_lab*(", shift=$(Δt̅ᶜᵣ_shift)"))

plot!(hst_plt, title=latexstring(raw"\mathrm{PDF-f(\overline{\Delta t}^c_d)}"), xlab=L"\overline{\Delta t}^c_d", ylab=L"f(\overline{\Delta t}^c_d)")
push!(AllPlots, hst_plt);    push!(plt_img_names, "dist_Dtcr_dhg")

# 6: Comparative
comp_plt = plot(hplt_tᵣA, hplt_ATᵣ, hplt_TᵣΩₙ, hemp_tᵣA, hemp_ATᵣ, hemp_TᵣΩₙ, layout=@layout [a b c; d e f])
plot!(comp_plt, size = (1260, 540))
push!(AllPlots, comp_plt);    push!(plt_img_names, "comp_plt")

for i ∈ AllPlots
    display(i)
end
for i ∈ eachindex(AllPlots)
    savefig(AllPlots[i], joinpath(figpath,"$(plt_img_names[i]).svg"))
    savefig(AllPlots[i], joinpath(figpath,"$(plt_img_names[i]).png"))
end