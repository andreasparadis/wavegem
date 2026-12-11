module PostOpenFast
using Plots, LaTeXStrings, DelimitedFiles, Dates, LinearAlgebra
using FFTW, DSP, BSplineKit
using Statistics, StatsBase, StatsPlots, Distributions 
using HypothesisTests, Optim, ExtremeStats, InformationMeasures
import Polynomials: fit as pfit

include("WAVEGEM.jl")
import .WAVEGEM
include("SingleRun.jl")     # selected case and run
import .SingleRun

# Include necessary scripts for functions
include("func/openfast.jl")
include("func/signal_processing.jl")
include("func/text_process.jl")
include("func/peak_detect.jl")
include("func/jonswap.jl")
include("func/event_proc.jl")
include("func/stat_process.jl")
include("func/directories.jl")

import ColorSchemes.darkrainbow
gr(fontfamily = "Computer Modern", titlefont = (11, "New Century Schoolbook Bold"))
cb = darkrainbow
#############################################################################################
# Import Global Variables & Module specific inputs
ρ, g, _, d, _, _, γ, fcut = SingleRun.GlobInp0
runstr, case_id, casedir, rundir, phipath, OW3Dcdir, OW3Drdir, OW3Dphipath, 
            Decpath, DecEvs, DecFigs, postOFpath, postOW3Dpath, OFASTpath = SingleRun.GlobPaths
Wave = WAVEGEM.Wave
full, fev = WAVEGEM.POFflags
CET, evID = WAVEGEM.CET, SingleRun.evID
T₀ₛ, T₀ₕ, T₀ₚ = WAVEGEM.FOWT[:]
whichFOWT = WAVEGEM.whichFOWT

FOWTs = ("1_OC4Semi","2_Mikes","3_OC4Semi_OG","4_IEA_UMaineSemi")
dstr = "d" * string(Int(d)) * "m" 

# FLAGS
fplot = false   # Display plots
fsave = false   # Save plots

#############################################################################################
# Open and read files
## Full simulation
OFASTout = joinpath(postOFpath,"outD_")   # OpenFAST output file
cont = parse_fxw(OFASTout, 5)
heads = readdlm(joinpath(postOFpath,"dataHdr"))

## Surface elevations for comparative plots
sefname = joinpath(Decpath,"eta_nln")      # Surface elevation from OW3D (0 phase shift)
ηOW3D = parse_fxw(sefname, 0)

#############################################################################################
# Assign Variables
NoRows = size(cont)[2]

t, Surge, Heave, Pitch, Wave1Elev, Wave1Elev1, FAIRTEN1, FAIRTEN2, 
HydroFxi, HydroFzi, HydroMyi = [cont[:,i] for i = 1:11]

# t, Surge, Heave, Pitch, Wave1Elev, Wave1Elev1, FAIRTEN1, FAIRTEN2, 
# HydroFxi, HydroFzi, HydroMyi, PtfmTAxt, PtfmTAzt = [cont[:,i] for i = 1:NoRows]

# aCoM = sqrt.(PtfmTAxt.^2 .+ PtfmTAzt.^2)  # CoM acceleration

Nₜ = length(t)       
dt = t[2]-t[1]

# dt = 0.01;     Nₜ = size(cont)[1];   t = zeros(Float64,Nₜ)
# [t[i] = (i-1)*dt for i ∈ 1:Nₜ]  
# Surge, Heave, Pitch, Wave1Elev, Wave1Elev1, FAIRTEN1, FAIRTEN2, AnchTen1, AnchTen2, HydroFxi, HydroFzi = [cont[:,i] for i = 1:NoRows]
# t, Surge, Heave, Pitch, Wave1Elev, Wave1Elev1, FAIRTEN1, FAIRTEN2, HydroFxi, HydroFzi, HydroMyi = [cont[:,i] for i = 1:NoRows]

#############################################################################################
# Critical Event statistics & selection
TargetVar = zeros(Float64,Nₜ) # The target response variable to be analysed

if CET == 1        # Fairlead tension critical event
    if whichFOWT == 4
        TargetVar[:] = FAIRTEN1[:]
    else
        TargetVar[:] = FAIRTEN2[:]
    end
    case_str = "MaxFair"
    varname = "Fairlead tension"
elseif CET == 2    # Pitch critical event
    TargetVar[:] = Pitch[:]
    case_str = "MaxPitch"
    varname = "Pitch"
elseif CET == 3    # CoM extreme displacement event 
    TargetVar[:] = disp[:]
    case_str = "MaxCoM"
    varname = "Centre of mass"
else                # Response to extreme wave event
    TargetVar[:] = Wave1Elev[:]
    case_str = "MaxWave"
    varname = "Surface elevation"
end
figOF = joinpath(postOFpath,case_str)
## Make directory for specified event if it doesn't exist
if !isdir(figOF)
    mkdir(figOF)
end

# Clip initial transient when identifying response peaks
iₜᵣ = Int(round(T₀ₛ/dt))   # Transient range
sup_rng = clamp.(TargetVar[1:iₜᵣ], mean(TargetVar)-3*std(TargetVar), mean(TargetVar)+3*std(TargetVar)) # Transient clipped ∈ mean±3*std
RespVar = [sup_rng; TargetVar[iₜᵣ+1:end]]  # Signal with suppressed transient

#############################################################################################
# Calculate max/min envelopes for mooring line tension response vs various variables
plt_FD, _, _, FD_poly, _, _ = moor_tens_proc(t,Surge,Heave,Pitch,TargetVar)
println("Quasi-static FairTen(FairDisp) relation: $FD_poly")
AllRunPlots = [plt_FD]
RunPlotNames = ["FairTen_Disp"]

#############################################################################################
# Response Statistics
data_stats = sample_stats(RespVar)  # [μ σ med IQR skew exkurt]
StatMetrics = [data_stats[1:3]; rms(RespVar); data_stats[5:6]]
RefVar = StatMetrics[4]   # Reference/normalisation variable (rms, median, mean, RespVar[1])
# RefVar = RespVar[1]   # Reference/normalisation variable (rms, median, mean, RespVar[1])

## Find all maxima above a given threshold of the selected response time history
ptile = 1/100 # Percentile for peak threshold
RespVar_Peaks, tpeaks, _ = peaks_max_ext(RespVar,t, RefVar, 0, false)
println("Number of peaks above RMS = ", length(RespVar_Peaks))
SampVar = RespVar_Peaks./RefVar .- 1   # Sample variable

# Define empirical quantiles
Q1 = quantile(SampVar, 0.25)
Q3 = quantile(SampVar, 0.75)
Q₉₉ = quantile(SampVar, 0.99)   # Empirical 99th percentile (normalised)
IQR = Q3 - Q1
out_ub = Q3 + 1.5 * IQR # Empirical outlier bound based on IQR (normalised)

plt_RMSpeaks = plot(t, RespVar)
plot!(tpeaks, RespVar_Peaks, seriestype=:scatter, mc=:red, markersize=1)

## Definition of 99th percentile from fitted distribution
### Fit distribution of normalised peaks by the reference value 
FitFuncs, EmpFuncs, fitted_dist, pars, samp_params, metrics, StatPlots, value_range = dist_fit(SampVar, Exponential, 2^9)

# Threshold value based on fitted distribution
F̅₁ₚ = quantile(fitted_dist, 1-ptile)
F₁ₚ = (F̅₁ₚ+1)*RefVar

plot!(StatPlots[1], title= latexstring(raw"\text{PDF - }\mathrm{f(\overline{F}^{rms})}"), xlab=L"\overline{F}^{rms}", ylab=L"f(\overline{F}^{rms})")
plot!(StatPlots[1],[F̅₁ₚ; F̅₁ₚ], [0; maximum(FitFuncs[1])], ls=:dashdot, lab="Q($(ptile*100)%)")
plot!(StatPlots[3], title= latexstring(raw"\text{CCDF - }\mathrm{S(\overline{F}^{rms})}"), xlab=L"\overline{F}^{rms}", ylab=L"S(\overline{F}^{rms})")
FitPlot = plot(StatPlots[1], StatPlots[2], StatPlots[3], layout = @layout[a; b c])

# Write statistics
## Sample statistics
StatMetrics = round.(StatMetrics.*1e3)./1e3
fstmet = joinpath(postOFpath,case_str,"StatMetrics")
Chead = ["μ" "σ" "med()" "rms()" "skew()" "kurt()"]
open(fstmet, "w")
writedlm(fstmet, [Chead;StatMetrics'], '\t')

## Fitted distribution statistics
fid = joinpath(casedir,dstr,"0",FOWTs[whichFOWT],"FpeakExpDist")
λ = pars[1]
Dist_stats = [λ median(fitted_dist) var(fitted_dist) F̅₁ₚ RefVar]
chead_D = [" λ " "Med" " σ² " " F̅₁ₚ " "RefVar"]   # Column header
RunIndex = SingleRun.run_id

## 99th thresholds file
f2id = joinpath(casedir,dstr,"0",FOWTs[whichFOWT],"F99th_comp")
thres99th = [Q₉₉ out_ub F̅₁ₚ RefVar]
chead_99th = [" Q₉₉ " " F̅ₒᵤₜ " " F̅₁ₚ " "RefVar"]   # Column header

make_dirs(2, joinpath(casedir,dstr,"0"), joinpath(casedir,dstr,"0",FOWTs[whichFOWT]))

# For the first run, write the header and the first line of results
if RunIndex == 1
    open(fid, "w") do f
        writedlm(f, chead_D, '\t')
        writedlm(f, round.(Dist_stats, digits=3), '\t')
    end
    open(f2id, "w") do f
        writedlm(f, chead_99th, '\t')
        writedlm(f, round.(thres99th, digits=3), '\t')
    end
# For subsequent runs, append the results to the file
else
    open(fid, "a") do f
        writedlm(f, round.(Dist_stats, digits=3), '\t')
    end
    open(f2id, "a") do f
        writedlm(f, round.(thres99th, digits=3), '\t')
    end
end

## Find and sort extreme maxima in the selected response time history
### Amplitude 99th threshold
# cstd = 5     # Standard deviation coeffcient  (default=5)
# MinPeakVal = cstd*std(RespVar) .+ mean(RespVar)  # Based on std
# MinPeakVal = F₁ₚ  # Based on fitted distribution
MinPeakVal = (Q₉₉+1)*RefVar # Empirical (deployed 10/09/26)

cstd = round((MinPeakVal-StatMetrics[1])/StatMetrics[2], digits=3)     # Standard deviation coeffcient

### Find peaks over threshold
Aᵢ, tᵢ, i⁺, _ = peaks_max_ext(RespVar,t, MinPeakVal, 0, true)
Nce = length(Aᵢ)        # Number of peaks above threshold
println("Number of peaks above F₉₉ₜₕ = ", Nce)
println("Probability of Fₚ > F₉₉ₜₕ = ", round(Nce/length(RespVar_Peaks), digits=3))

iᶠ = Array{Int64}(undef,0)
Aᶠ = Array{Float64}(undef,0)
tᶠ = Array{Float64}(undef,0)

if Nce > 0
    # Identify corresponding wave events
    u, θ, ωᴴ,_, ω̄,_,_,_,Nᵤₚ,_ = instant_freq(Wave1Elev1,t)    # Instantaneous frequency (1st order)
    println("Number of wave events (re-entries of ωᴴ into the coherence band) Nᵤₚ = ", Nᵤₚ)

    ## Starting point of corresponding event
    lbs = zeros(Int64,Nce)

    for i ∈ 1:Nce
        ilb, _ = cwe_bounds(ωᴴ, ω̄, i⁺[i])
        # Remove duplicates
        if !(ilb ∈ lbs)
            push!(iᶠ,i⁺[i])
            push!(Aᶠ, Aᵢ[i])
            push!(tᶠ, tᵢ[i])
        end
        lbs[i] = ilb
    end
    println("Number of CWEs = ", length(tᶠ))
    println("Probability of CWE = ", round(length(tᶠ)/Nᵤₚ, digits=3))
else
    println("No CWEs have been identified.")
end

### Store time instances of maxima
f_tinst = joinpath(postOFpath,case_str*"_tinsts")
if cstd != 5
    f_tinst = f_tinst*"_$(Int(ptile*100))ptile"
end
open(f_tinst, "w")
writedlm(f_tinst, [tᶠ Aᶠ], '\t')

# Statistical metrics for all responses
RespStats = zeros(Float64,NoRows-1,7)   # Matrix summary of response statistics
for i ∈ 2:NoRows
    RVar = cont[:,i]
    RespStats[i-1,1] = mean(RVar)
    RespStats[i-1,2] = std(RVar)
    RespStats[i-1,3] = median(RVar)
    RespStats[i-1,4] = rms(RVar)
    RespStats[i-1,5] = skewness(RVar)
    RespStats[i-1,6] = kurtosis(RVar)-3
    RespStats[i-1,7] = maximum(RVar)
end
RespStats = round.(RespStats.*1e3)./1e3
fstats = joinpath(postOFpath,"RespStats")
Chead = ["μ" "σ" "med()" "rms()" "skew()" "kurt()" "max()"]
Rhead = ["Response"; heads[2:NoRows]]
open(fstats, "w")
writedlm(fstats, [Rhead [Chead;RespStats]], '\t')

# Time histories
if fev
    # Event
    cont_ev = parse_fxw(joinpath(figOF,"outD_EV$evID"), 5)
    # FWG
    cont_FWG = parse_fxw(joinpath(figOF,"outD_EV$(evID)_ReFoGWs"), 5)
    # DAM
    cont_CHG = parse_fxw(joinpath(figOF,"outD_EV$(evID)_CHG"), 5)
    # # DAM
    # cont_DAM = parse_fxw_pf(figOF*"/outD_DAM", 0, 5)
    # # 2AM
    # cont_2AM = parse_fxw_pf(figOF*"/outD_2AM", 0, 5)
    # # ALT_2AM
    # cont_ALT_2AM = parse_fxw_pf(figOF*"/outD_ALT_2AM", 0, 5)
    # # SFWG
    # # cont_SFWG = parse_fxw_pf(figOF*"/outD_SFWG", 0, 5)
    # # DWG
    # cont_DWG = parse_fxw_pf(figOF*"/outD_DWG", 0, 5)
    # # BEAT
    # cont_BEAT = parse_fxw_pf(figOF*"/outD_BEAT", 0, 5)
    # # NewWave
    # cont_NW = parse_fxw_pf(postOFpath*"/outD_NW", 0, 5)
    trange = Int(round(cont_ev[end,1]/2/dt))
    imax = findmax(cont_ev[:,8])[2] # Position of max fairten  
else
    trange = Int(round(2^7/dt))
    imax = trange
end

# Truncated time vector for event plots 
peak = [tᶠ[evID];iᶠ[evID]]    # Time and interval of event peak
lb = Int(peak[2]) - imax
if lb < 1
    lb=1
end
ub = Int(lb+2*trange-1)
if ub > Nₜ
    ub = Nₜ
end
tₑᵥ = t[lb:ub];     Lₑᵥ = length(tₑᵥ)

#############################################################################################
# PLOTS
## Plot all stored variables of the whole simulation
if full
    # Plot OpenFast results
    for i ∈ 2:NoRows
        plti = plot(xlab = "t [s]", title = "$(heads[i])", legend=:topleft, palette=[cb[11]])
        plot!(t, cont[:,i], lw=2, lab = "Full sim")
        push!(AllRunPlots,plti)
        push!(RunPlotNames,"$(heads[i])")
    end

    # Wave Spectra
    nperseg = nextpow(2,5*WAVEGEM.fₛ*WAVEGEM.Tₑ) 
    FR, MAG, _, _, _, Eof = welch_psd(Wave1Elev,t, nperseg)    # OpenFAST - spectrum of surface elevation
    FR_1st, MAG_1st, _ = welch_psd(Wave1Elev1, t, nperseg)      # OpenFAST - spectrum of 1st order elevation
    FR_2nd, MAG_2nd, _ = welch_psd(Wave1Elev .- Wave1Elev1, t, nperseg)   # OpenFAST - spectrum 2nd order
    FR_OW3D, MAG_OW3D, _, _, _, Eow3d = welch_psd(ηOW3D[:,2], ηOW3D[:,1], nperseg)     # Spectrum of OW3D elevation (nln)
    FR = collect(FR);   FR_1st = collect(FR_1st);   FR_2nd = collect(FR_2nd);   FR_OW3D = collect(FR_OW3D);
    fₚ = FR[findmax(MAG)[2]]

    println("Spectral energy ratio OW3D over OpenFAST = ", round(Eow3d/Eof,digits=3))

    # Plot OpenFAST surface elevation spectra
    plt = plot(xlab = L"q=f/f_p", ylab = L"S(f)~[m^2 s]", palette=[cb[11];cb[4];cb[8]]) 
    plot!(FR./fₚ, MAG, yscale=:log10, lw=3, lab = "OpenFAST")
    plot!(FR_1st./fₚ, MAG_1st, yscale=:log10, lw=2.5, opacity=0.8, lab = L"1^{st}~\mathrm{order}")
    plot!(FR_2nd./fₚ, MAG_2nd, yscale=:log10, lw=2.5, opacity=0.6, lab = L"2^{nd}~\mathrm{order}")
    plot!(xlim=(0,fcut/fₚ), ylim=(1e-6,1e3), minorgrid=true)
    push!(AllRunPlots,plt)
    push!(RunPlotNames,"OFWaveSpectra")

    # Comparative plots of surface elevation spectra: OpenFAST vs OW3D 
    plt = plot(xlab = L"q=f/f_p", ylab = L"S(f)~[m^2 s]", legendcolumns=:2, palette=[cb[11];cb[8];cb[4]]) 
    plot!(FR_OW3D./fₚ, MAG_OW3D, lw=3, lab = "OW3D")
    plot!(FR./fₚ, MAG, line =:dot, lw = 2, lab = "OpenFAST")
    plot!([1/T₀ₛ/fₚ; 1/T₀ₛ/fₚ], [1e-3; maximum(MAG)], line=:dash, lw=1, lab = L"f_{0}^{surge}")
    plot!([1/T₀ₕ/fₚ; 1/T₀ₕ/fₚ], [1e-3; maximum(MAG)], line=:dash, lw=1, lab = L"f_{0}^{heave}")
    plot!([1/T₀ₚ/fₚ; 1/T₀ₚ/fₚ], [1e-3; maximum(MAG)], line=:dash, lw=1, lab = L"f_{0}^{heave}")
    plot!(xlim=(0, fcut/fₚ),ylim=(1e-3,1e3),yscale=:log10)
    push!(AllRunPlots,plt)
    push!(RunPlotNames,"CompWaveSpectra")
end

## Comparative multi-plot of key responses to selected extreme event
### Subplot 1 - Surge and CoM displacement
plt_eva = plot(legend=:topleft, palette=[cb[10];cb[10]])
plot!(tₑᵥ, Surge[lb:ub], lw=2, ylab="[m]", lab="Surge")
# plot!(tₑᵥ, aCoM[lb:ub], lw=1, lab=L"a_{CM}", line=:dot)
plot!(tₑᵥ, maximum(Surge)*ones(Float64,Lₑᵥ), lab="max", line=:dash)
# plot!(tₑᵥ, maximum(aCoM)*ones(Float64,Lₑᵥ), lab="max", line=:dot, lw=1)
### Subplot 2 - Pitch angle
plt_evb = plot(legend=:topleft, palette=[cb[4];cb[4]])
plot!(tₑᵥ, Pitch[lb:ub], lw=2, ylab="[deg]", lab="Pitch")
plot!(tₑᵥ, maximum(Pitch)*ones(Float64,Lₑᵥ), lab="max", line=:dash)
### Subplot 3 - Fairlead tension
plt_evc = plot(xlab="t [s]", legend=:topleft, palette=[cb[9];cb[9]])
plot!(tₑᵥ, RespVar[lb:ub], lw=2, ylab="[kN]", lab = "Fairlead")
plot!(tₑᵥ, maximum(RespVar)*ones(Float64,Lₑᵥ), lab="max", line=:dash)
### Subplot 4 - Surface elevation and Heave response
plt_evd = plot(xlab="t [s]", legend=:bottomleft, legendcolumns=:2, palette=[cb[1];cb[8];cb[1];cb[8]])
plot!(tₑᵥ, Wave1Elev[lb:ub], lw=2,  lab=L"\eta")
# plot!(tₑᵥ, Wave1Elev1[lb:ub], lw=2,  lab=L"\eta^1")
plot!(tₑᵥ, Heave[lb:ub], lw=2, ylab="[m]", lab="Heave")
plot!(tₑᵥ, maximum(Wave1Elev)*ones(Float64,Lₑᵥ), lab=L"max(\eta)", line=:dash)
# plot!(tₑᵥ, maximum(Wave1Elev1)*ones(Float64,Lₑᵥ), lab=L"max(\eta^1)", line=:dash)
plot!(tₑᵥ, maximum(Heave)*ones(Float64,Lₑᵥ), lab=L"max(z)", line=:dash)
### Concentrated plot (1+2+3+4)
plt_event = plot(plt_eva, plt_evb, plt_evc, plt_evd, layout = @layout [a b; c d])

# Plot the selected response variable (with suppressed transient)
pltRV = plot(t, RespVar, xlab="t [s]", ylab="RespVar", title=case_str, lab=:false, palette=[cb[11];cb[4];cb[8]])
plot!([t[1],t[end]], [MinPeakVal,MinPeakVal], line=:dot, lw=2, lab=L"\mu+"*"$(cstd)std")
plot!([0;t[end]],[rms(RespVar);rms(RespVar)], ls=:dash, lw=2, lab="rms(RespVar)")

# Display and save plots
AllCasePlots = [plt_RMSpeaks plt_event pltRV FitPlot]
CasePlotNames = ["RMSpeaks" "EE$(evID)_resp" "RespVar" "Frms_ExpFit"]

if fplot
    for i ∈ AllCasePlots
        display(i)
    end
    for i ∈ AllRunPlots
        display(i)
    end
end

if fsave
    for i ∈ 1:length(AllCasePlots)
        savefig(AllCasePlots[i],joinpath(figOF,"$(CasePlotNames[i]).png"))
        savefig(AllCasePlots[i],joinpath(figOF,"$(CasePlotNames[i]).svg"))
    end
    for i ∈ 1:length(AllRunPlots)
        savefig(AllRunPlots[i],joinpath(postOFpath,"$(RunPlotNames[i]).png"))
        savefig(AllRunPlots[i],joinpath(postOFpath,"$(RunPlotNames[i]).svg"))
    end
end

#############################################################################################
if fev
    for i ∈ 2:NoRows
        plti = plot(xlab = "t [s]", title = "$(heads[i])", legend=:topleft, palette=[cb[11];cb[4];cb[8];cb[1]])
        plot!(tₑᵥ, cont[lb:ub,i], lw=3, lab = "Full sim")
        plot!(tₑᵥ, cont_ev[:,i], lw=2, lab = "Event")
        plot!(tₑᵥ, cont_FWG[:,i], line=:dot, lw=2, lab = L"HyperGroup")
        plot!(tₑᵥ, cont_CHG[:,i], line=:dot, lw=2, lab = L"CHG")
        # plot!(tₑᵥ, cont_SFWG[:,i], line=:dot, lw=2, lab = L"\sum g_n (t)")
        # plot!(tₑᵥ, cont_NW[:,i], line=:dot, lw=2, lab = "Focused Wave")
        display(plti)
        savefig(joinpath(figOF,"EV$evID","$(heads[i]).svg"))
        savefig(joinpath(figOF,"EV$evID","$(heads[i]).png"))
    end

    pltFairA = plot(ylab = "F [kN]", title = "Mooring line 2 tension", legend=:topleft, palette=[cb[11];cb[1]])
    plot!(tₑᵥ, RespVar[lb:ub], lw=3, lab = "Full sim")
    plot!(tₑᵥ, cont_ev[:,8], lw=2.5, lab = "Wave Event")
    display(pltFairA)

    pltFairB = plot(xlab="t [s]", ylab = "F [kN]", legend=:topleft, palette=[cb[11];cb[8];cb[4]])
    plot!(tₑᵥ, RespVar[lb:ub], lw=3, lab = "Full sim")
    plot!(tₑᵥ, cont_FWG[:,8], lw=1.5, lab = "HG")
    plot!(tₑᵥ, cont_CHG[:,8], lw=2.5, lab = "CHG")
    display(pltFairB)
    (maximum(cont_CHG[:,8])-maximum(RespVar[lb:ub]))/maximum(RespVar[lb:ub]) * 100
    plt_FairAB = plot(pltFairA, pltFairB, layout = @layout [a ; b ])

    savefig(plt_FairAB, joinpath(figOF,"EV$evID","FairTen_comp.svg"))
    savefig(plt_FairAB, joinpath(figOF,"EV$evID","FairTen_comp.png"))
end
end