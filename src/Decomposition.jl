module Decomposition
# Single-run viewer of the 3rd-order decomposition (case and run_id from SingleRun.jl): plots
# only, no files. The decomposition database Decomp_<case>.db and the OpenFAST input Full.Elev
# are written by BatchDecomposition.jl, with the same function (decompose_run).
using Plots, LaTeXStrings, DelimitedFiles, Dates, LinearAlgebra
using FFTW, DSP, Statistics, StatsBase, BSplineKit, Distributions
import ColorSchemes.darkrainbow

gr(fontfamily = "Computer Modern", titlefont = (11, "New Century Schoolbook Bold"))
cb = darkrainbow

include("WAVEGEM.jl")
import .WAVEGEM
include("SingleRun.jl")     # selected case and run
import .SingleRun

# Include necessary scripts for functions
include("func/signal_processing.jl")
include("func/jonswap.jl")
include("func/peak_detect.jl")
include("func/directories.jl")
include("func/wave_theory.jl")
include("func/event_proc.jl")
include("func/decomposition.jl")

#############################################################################################
# Import Global Variables & Module specific inputs
ρ, g, Ldom, d, _, _, γ, fcut = SingleRun.GlobInp0
pdir, run_id, phi_id, prb_id = SingleRun.GlobInp1
case_id, _, rundir = SingleRun.GlobPaths[2:4]
Decpath, _, DecFigs = SingleRun.GlobPaths[9:11]
tstart = SingleRun.tstart; tend = SingleRun.tend
_, fplot = WAVEGEM.Dflags   # 2: Plot results? (results are recorded by BatchDecomposition.jl)
sigf = WAVEGEM.DecSigs

#############################################################################################
# Make directories
make_dirs(2, Decpath, DecFigs)  # Decomposition Figures

#############################################################################################
# 3rd order decomposition of the run (truncated record, as in BatchDecomposition.jl)
dec = decompose_run(Decpath, sigf, tstart, tend)
tOG, nₜ, dt = dec.tOG, dec.nₜ, dec.dt
A̅00, sig_comps, Val_LNR = dec.A̅00, dec.sig_comps, dec.Val_LNR   # nonlinear, components, 1st order
fₚ = dec.fₚ

# Spectra on the :signal scale (component amplitudes), columns nln, lin, 2nd−, 2nd+, 3rd
FR1, amp, _ = decomp_spectra(dec)
Â₀₀ = amp[:,1];     AMPS = amp[:,2:5]
df = FR1[2] - FR1[1]

## Sea-state statistics
Hₛ = 4*std(A̅00)
nperseg = nextpow(2,10*WAVEGEM.fₛ*WAVEGEM.Tₑ)
fpsd, PSD, _, _, _, Enrg = welch_psd(A̅00,tOG, nperseg)  # with Welch's method
fpsd = collect(fpsd)

# PSDs via Welch's method for visualisation
_, lin_PSD, _ = welch_psd(sig_comps[:,1],tOG, nperseg) 
_, minus2_PSD, _ = welch_psd(sig_comps[:,2],tOG, nperseg) 
_, plus2_PSD, _ = welch_psd(sig_comps[:,3],tOG, nperseg) 
_, third_PSD, _ = welch_psd(sig_comps[:,4],tOG, nperseg) 

T₂₋ = 1/FR1[findmax(AMPS[:,2])[2]] # 2nd- component peak period
T₂₊ = 1/FR1[findmax(AMPS[:,3])[2]] # 2nd+ component peak period

# Instantaneous frequency, Event Identification & Statistics
# (from the 1st order component, as for the CWE boundaries)
u, θ, ωᴴ, evsep, ω̅ᵢₙₛₜ, ΔTᵉ, tΔT, idᵤₚ, Nᵤₚ, evAmax = instant_freq(Val_LNR,tOG)

#############################################################################################
# Find peaks above threshold
MinPeakDist = SingleRun.Tᵢ

## Non-linear surface eleveation
MinPeakVal = 2*std(A̅00) # Amplitude constraint (Hₛ/2)
PeakVal, PeakPos, PeakId = peaks_max_ext(A̅00, tOG, MinPeakVal, MinPeakDist,true)
Nqp = length(PeakVal)
println("Number of qualified peaks = $Nqp") 
Nqe = length(findall(evAmax .> MinPeakVal)) 
println("Number of qualified events = $Nqe")

## Linear surface eleveation
MinPeakVal = 2*std(Val_LNR) # Amplitude constraint (Hₛ/2)
L_PeakVal, L_PeakPos, L_PeakId = peaks_max_ext(Val_LNR, tOG, MinPeakVal, MinPeakDist,true)

#############################################################################################
## PLOTS 
if fplot
    # For JONSWAP spectrum comparisons
    Tₑ₀ = sqrt(2π/g * Ldom/2) # Initial guess for maximum period
    long_wave = wave_qnts(Tₑ₀,d)
    ω⁻ = long_wave.ω
    Tₑ = round(2π/ω⁻) # Maximum period

    ω⁺ = 2π/SingleRun.Tᵢ
    dω = 2π/((nₜ-1)*dt)
    Ncut = Int64(round((ω⁺-ω⁻)/dω))
    Tₚ = 1/fₚ

    fⱼ,Sⱼ = spectrum(Hₛ,Tₚ,γ,SingleRun.Tᵢ,Tₑ,Ncut) # Generate JONSWAP spectrum
    dfⱼ = abs(fⱼ[end]-fⱼ[1])/(length(fⱼ)-1)
    η̂ = sqrt.(2*Sⱼ*dfⱼ)

    # 1: Peaks on top of original signal
    plt_peaks = plot(tOG, A̅00, label = "Non-linear", palette=[cb[8];cb[11]])
    plot!(PeakPos, PeakVal, seriestype=:scatter, ms=2, lab = "Peaks",legend=:bottomleft, legendcolumns=2)
    plot!(title = "Peaks of Non-linear signal", xlab = "t [sec]", ylab = "η [m]")

    # 2: Peaks on top of linear signal
    plt_Lpeaks = plot(tOG, Val_LNR, xlab = "t [sec]", ylab = "η [m]",  label = "Linear", palette=[cb[8];cb[11]])
    plot!(L_PeakPos, L_PeakVal, seriestype=:scatter, ms=2, lab = "Peaks",legend=:bottomleft, legendcolumns=2)
    plot!(title = "Peaks of Linear signal", xlab = "t [sec]", ylab = "η [m]")

    # 3: Spectral decomposition
    flb = 1; fub = Int(round(fcut/df))
    q₁ = FR1[flb:fub]./fₚ

    plt_sp = plot(q₁, Â₀₀[flb:fub], line =:dashdot, lab="Non-linear", palette=[cb[8];cb[11];cb[5];cb[2];cb[9]])
    plot!(q₁, AMPS[flb:fub,1], line =:solid, lw=0.5, label = L"\mathbf{1_{st}}")
    plot!(q₁, AMPS[flb:fub,2], line =:solid, lw=0.5, label = L"\mathbf{2_{nd}^{-}}")
    plot!(q₁, AMPS[flb:fub,3], line =:dash, lw=0.5, label = L"\mathbf{2_{nd}^{+}}")
    plot!(q₁, AMPS[flb:fub,4], line =:dot, lw=0.5, label = L"\mathbf{3_{rd}}")
    plot!(fⱼ./fₚ, η̂, lab="JONSWAP",  color=:red, lw=2)
    plot!(title = "Spectral Decomposition: Magnitude", xlab = L"q=f/f_p", ylab = L"A(f) \quad [m]")
    plot!(yscale=:log10, legendcolumns=1)
    plot!(xlim=(0,fcut/fₚ), ylim=(1e-6,1), minorgrid=true)

    # 3b: Spectral decomposition -PSDs (Welch)
    q₂ = fpsd./fₚ
    plt_psds = plot(q₂, PSD, lw=3, lab="Non-linear", palette=[cb[11];cb[4];cb[8];cb[1]])
    plot!(q₂, lin_PSD, lw=3, label = L"\mathbf{1_{st}}")
    plot!(q₂, minus2_PSD, ls=:dot, lw=2, label = L"\mathbf{2_{nd}^{-}}")
    plot!(q₂, plus2_PSD, ls=:dot, lw=2, label = L"\mathbf{2_{nd}^{+}}")
    plot!(q₂, third_PSD, ls=:dot, lw=2, label = L"\mathbf{3_{rd}}")
    plot!(fⱼ./fₚ, Sⱼ, lab="JONSWAP", ls=:dash, lc=:black, lw=1.5)
    plot!(title = "Spectral Decomposition: PSD", xlab = L"q=f/f_p", ylab = L"S(f) \quad [m^2 s]")
    plot!(yscale=:log10, legendcolumns=1)
    plot!(xlim=(0,fcut/fₚ), ylim=(1e-4,1e3), minorgrid=true)

    # 4: Compare spectra of input signal and OW3D simulation
    elev_fid::String = joinpath(rundir,"0","eta_t")
    open(elev_fid, "r")   
    elev = readdlm(elev_fid, '\t', Float64, skipstart=1, '\n')
    tinp, ηinp = elev[:,1], elev[:,2]
    frinp, maginp, _ = one_side_asp(ηinp,tinp)

    plt_comp = plot(q₁, Â₀₀[flb:fub], line =:dot, lab="Non-linear", palette=[cb[8];cb[11];cb[5]])
    plot!(q₁, AMPS[flb:fub,1], line =:dashdot, lw=1, opacity=0.8, lab = L"\mathbf{1_{st}}")
    plot!(frinp./fₚ, maginp, lab="Linear Sea State")
    plot!(fⱼ./fₚ, η̂, lab="JONSWAP", color=:red, lw=2)
    plot!(yscale=:log10, legendcolumns=1)
    plot!(xlim=(0,fcut/fₚ), ylim=(1e-6,1), minorgrid=true)
    plot!(title = "Comparison of Magnitude Spectra", xlab = L"q=f/f_p", ylab = L"A(f) \quad [m]")

    # 4b: Compare spectra of input signal and OW3D simulation - PSDs
    frinp, inp_PSD, _ = welch_psd(ηinp,tinp, nperseg)

    plt_comp_psds = plot(q₂, PSD, lw=3, lab="Non-linear", palette=[cb[11];cb[8];cb[4];cb[1]])
    plot!(q₂, lin_PSD, lw=3, lab = L"\mathbf{1_{st}}")
    plot!(frinp./fₚ, inp_PSD, lab="Linear Sea State", lw=3)
    plot!(fⱼ./fₚ, Sⱼ, lab="JONSWAP", lc=:black, ls=:dot, lw=1.5)
    plot!(yscale=:log10, legendcolumns=1)
    plot!(xlim=(0,fcut/fₚ), ylim=(1e-4,1e3), minorgrid=true)
    plot!(title = "Comparison of PSDs", xlab = L"q=f/f_p", ylab = L"S(f) \quad [m^2 s]")

    # 5: Illustrate events based on instantaneous frequency
    plt_evid = plot(xlab="t [s]", ylab="η [m]", title="Event identification based on instantaneous frequency", palette=[cb[8];cb[5]])
    plot!(tOG, A̅00, label = "Surface elevation")
    plot!(tOG, evsep, lab=:false)
    plot!(tOG[idᵤₚ], zeros(Float64, Nᵤₚ), seriestype=:scatter, ms=2, mc=:red, lab = "Event limits")

    # 6: Event durations
    plt_evdur = plot(bar(tΔT, ΔTᵉ, leg=:false, bar_width=ΔTᵉ, xlab="t [s]", ylab="ΔT [s]"), yaxis=:right) 
    plot!(twinx(), PeakPos, PeakVal, ylab="A [m]", seriestype=:scatter, ms=2, mc=:red, ylim=(minimum(PeakVal)-2,maximum(PeakVal)+2))
    title!("Event duration")    
    xlims!(0, tOG[end])

    # 7: Peak of each event
    plt_ADT = plot(xlab="ΔT [s]", ylab="A [m]", title="Event peak and duration")
    plot!(ΔTᵉ, evAmax, seriestype=:scatter, ms=2, mc=:red)
    plot!(range(0,maximum(ΔTᵉ),Nᵤₚ), 3*std(evAmax)*tanh.(1/(sqrt(2)/2*mean(ΔTᵉ)) * (range(0,maximum(ΔTᵉ),Nᵤₚ))))
    plot!(range(0,maximum(ΔTᵉ),Nᵤₚ), std(evAmax) .+ 3*std(evAmax)*tanh.(1/(sqrt(2)/2*mean(ΔTᵉ)) * (range(0,maximum(ΔTᵉ),Nᵤₚ))), line=:dot)
    plot!(range(0,maximum(ΔTᵉ),Nᵤₚ), 3*std(evAmax)*tanh.(1/(sqrt(2)/2*mean(ΔTᵉ)) * (range(0,maximum(ΔTᵉ),Nᵤₚ))) .- std(evAmax), line=:dot)

    mean(evAmax)
    # 8: Distribution of event durations (probably Rice)
    WeiΔT = fit(Weibull, ΔTᵉ);  kʷ = WeiΔT.α;    λʷ = WeiΔT.θ
    Wrang = range(0, maximum(ΔTᵉ), 2^9);  Wcurve = kʷ/λʷ * (Wrang/λʷ).^(kʷ-1) .* exp.(-(Wrang/λʷ).^kʷ)
    plot_DTdistr = histogram(ΔTᵉ, normalize=:pdf, lab=:false) 
    plot!(plot_DTdistr, xlab="ΔT [s]", ylab="P(ΔT)", title="Probabability density of event durations")
    plot!(plot_DTdistr, Wrang, Wcurve, lw=2, lab="Weibull Fit: κ=$(round(kʷ*1e3)/1e3), λ=$(round(λʷ*1e3)/1e3)")

    # 9: Nonlinear PSD
    plt_psd = plot(xlab=L"q=f/f_p", ylab=L"PSD \quad [\frac{m^2}{Hz}]", palette=[cb[11];cb[4];cb[8]], xlim=(0,fcut/fₚ))
    plot!(plt_psd,q₂, PSD, lw=2, leg=:false)
    
    # Plots to display
    AllPlots = (plt_peaks,plt_Lpeaks,plt_sp,plt_psds,plt_comp,plt_comp_psds,plt_evid,plt_evdur,plt_ADT,plot_DTdistr,plt_psd)
    for i ∈ AllPlots
        display(i)
    end

    # Figures to save
    iname = ("elev_peaks_nln", "elev_peaks_lin", "decomp_spectra", "spect_comp")
    pname = (plt_peaks, plt_Lpeaks, plt_psds, plt_comp_psds)

    for i ∈ eachindex(iname)
        ipath = joinpath(DecFigs,iname[i])
        savefig(pname[i], ipath*".png")
        savefig(pname[i], ipath*".svg")
    end
end

end