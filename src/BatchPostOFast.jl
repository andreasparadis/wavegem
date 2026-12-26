using Plots, LaTeXStrings, DelimitedFiles, Dates, LinearAlgebra
using FFTW, DSP, BSplineKit
using Statistics, StatsBase, StatsPlots, Distributions 
using HypothesisTests, Optim, ExtremeStats, InformationMeasures
using SQLite, DataFrames

# Include necessary scripts for functions
include("func/openfast.jl")
include("func/signal_processing.jl")
include("func/text_process.jl")
include("func/peak_detect.jl")
include("func/jonswap.jl")
include("func/event_proc.jl")
include("func/stat_process.jl")
include("func/peak_dist.jl")      # RayleighExceedance (peak_fit of pitch and heave)
include("func/directories.jl")
include("func/SQLiteQueries.jl")
include("func/wave_theory.jl")
include("func/decomposition.jl")   # echo_check
include("func/cet.jl")             # CET registry
include("WAVEGEM.jl")              # Settings (docs/plan.md, step R1)
import .WAVEGEM

import ColorSchemes.darkrainbow
cb = darkrainbow

# Plots backend: GR (batch script; quick-look figures saved as .svg only, not displayed.
# Publication figures are made separately with PGFPlotsX from the stored data.)
gr()

# Set global plot defaults
default(
    # size = (500, 400),
    titlefontsize = 16,
    guidefontsize = 14,
    tickfontsize = 14,
    legendfontsize = 12,
    legend_position = :topright,
    fontfamily = "Computer Modern"
)

#############################################################################################
# INPUT
# Settings (FOWT, depth, library paths, fₛ, Tₑ, γ, fcut, CET, …) come from WAVEGEM.jl, and
# what depends on the case from WAVEGEM.case(Hₛ, Tₚ). Only the choices of this script are here.
# The old `fgamma = true` (DNV γ and fcut = 5/Tₚ) is WAVEGEM's fgamma = true with fcoff = false.
# The settings of WAVEGEM.jl (FOWT, fcoff, fgamma) must be those each case was decomposed with:
# checked against the provenance of Decomp_<case>.db (tstart, fcut, γ), so the calibration
# settings stop on a validation case and the validation settings on a calibration case.
# cases = WAVEGEM.cases       # Calibration cases (FOWT 1, d100m; fcoff = true, fgamma = false)
# cases = ([5.0 8.0],)
# Validation cases (fcoff = false, fgamma = true), by the depth of the FOWT:
# cases = ([6.0 12.0], [10.0 14.0], [12.0 16.0])               # d100m: LEF, LGJ, LIL (FOWT 1)
cases = ([6.0 10.0], [6.0 12.0], [10.0 14.0], [12.0 16.0])   # d200m: LCF, LEF, LGJ, LIL (FOWTs 3, 4)
runs = 1:5              # Run ids, e.g. 1:5 (nothing: every run of Decomp_<case>.db)

# OpenFAST channels read from outD_, by their dataHdr names (ofpipe drops a missing channel,
# which would shift the columns after it)
const OF_CHANNELS = ("PtfmSurge", "PtfmHeave", "PtfmPitch", "Wave1Elev", "Wave1Elv1", "FAIRTEN1", "FAIRTEN2")

const whichFOWT = WAVEGEM.whichFOWT
const fₛ, Tₑ, g = WAVEGEM.fₛ, WAVEGEM.Tₑ, WAVEGEM.g
const CET = WAVEGEM.CET     # Critical event type: 1 MaxFair, 2 MaxPitch, 3 MaxHeave (func/cet.jl)
const T₀ₛ = WAVEGEM.FOWT[1] # Surge natural period [s] of the FOWT: transient range

const welch_nseg = WAVEGEM.welch_nseg   # Welch segment length (as BatchDecomposition)

#############################################################################################
Nc = length(cases)

cet = cet_info(CET)
case_str, varname = cet.label, cet.var   # CET label (CET column of the OFastResp tables), plot symbol
init_ref = cet.label == "MaxFair" ? WAVEGEM.Fᵢʳᵉᶠ[whichFOWT] : missing   # init_ref (Fᵢʳᵉᶠ): fairlead tension only
println("CET: $(cet.name); extremes above the $(cet.thr_source) 99th percentile")

for i ∈ 1:Nc
    cs = WAVEGEM.case(cases[i][1], cases[i][2])   # γ, fcut, case names and paths
    global Hₛ, Tₚ, γ, fcut = cs.Hₛ, cs.Tₚ, cs.γ, cs.fcut
    # SeaState first-order band [rad/s]: each run's Wave1Elev1 is checked against the stored
    # linear elevation processed with it
    WvLowCOff, WvHiCOff = seastate_band(Tₑ, fcut)

    case_id, case_label = cs.case_id, cs.case_label   # Case of JONSWAP realisation, db suffix
    figOF = mkpath(joinpath(cs.summ_dir, WAVEGEM.FOWT_mdl))   # <case>/<dstr>/0/<FOWT> (created if missing)
    ofast_db_path = joinpath(figOF, "OFastResp_$(case_label).db")  # OFastResp db path
    dec_db_path = joinpath(cs.summ_dir, "Decomp_$(case_label).db")   # BatchDecomposition.jl output
    isfile(dec_db_path) || error("No decomposition database $(dec_db_path): run BatchDecomposition.jl first")
    dec_db = SQLite.DB(dec_db_path)

    # Runs of the case and the settings they were decomposed with: the record start, cut-off
    # and γ of WAVEGEM.jl must match them (γ stored to 3 decimals)
    prov = read_decomp_provenance(dec_db)
    WAVEGEM.check_decomp_provenance(prov, cs, WAVEGEM.SETTINGS)   # func/case_setup.jl
    run_ids = runs === nothing ? prov.run_id : collect(runs)
    absent = setdiff(run_ids, prov.run_id)
    isempty(absent) || error("$(case_id): run(s) $(absent) not in $(dec_db_path)")
    NoRuns = length(run_ids)
    println("$(case_id) ($(cs.dstr), $(WAVEGEM.FOWT_mdl)): runs $(run_ids)")

    # OFastResp database: created if needed; one with the pre-2026-12-11 schema stops the
    # script here rather than at the end of the case
    init_ofastresp_db(ofast_db_path)
    let db = SQLite.DB(ofast_db_path)
        cols = (DBInterface.execute(db, "PRAGMA table_info(ext_resp_stats)") |> DataFrame).name
        SQLite.close(db)
        "thr_source" ∈ cols || error("$(ofast_db_path) has the old schema (no ext_resp_stats.thr_source): delete it and rerun")
    end

    dt = 0.0
    t = Vector{Float64}
    CaseSurfElev = Vector{Vector{Float64}}()
    CaseRespVar = Vector{Vector{Float64}}()
    CaseWave1Elev = Vector{Vector{Float64}}()
    CaseWave1Elev1 = Vector{Vector{Float64}}()
    CaseEta1 = Vector{Vector{Float64}}()   # η₁ of the decomposition, per run (CWE bounds)
    AllCasePlots = Array{Any}(undef,0)
    CasePlotNames = Array{Any}(undef,0)
    
    for run_id ∈ run_ids
        # Paths
        GlobPaths = WAVEGEM.case(Hₛ, Tₚ; run_id).paths
        postOFpath = GlobPaths[12]   # <run>/0/postOFAST/<FOWT>: outD_, dataHdr (written by ofpipe full)

        #############################################################################################
        # Open and read files
        ## Full simulation
        OFASTout = joinpath(postOFpath,"outD_")   # OpenFAST output file
        isfile(OFASTout) || error("Run $(run_id): no OpenFAST output $(OFASTout)")
        cont = parse_fxw(OFASTout, 5)
        heads = readdlm(joinpath(postOFpath,"dataHdr"))
        # OpenFAST channel names (column 1 is time; dataHdr ends with a tab, read as "")
        # (String: strip gives SubStrings, which add_respstats does not take)
        channels = String.(filter(!isempty, strip.(string.(vec(heads[1, 2:end])))))
        length(channels) == size(cont, 2) - 1 ||
            error("Run $(run_id): $(length(channels)) channel names in dataHdr, $(size(cont, 2) - 1) columns in outD_")

        ## Statistics of every channel over the whole record → resp_stats (func/openfast.jl)
        add_respstats(ofast_db_path, case_id, run_id, (channels, resp_channel_stats(cont)))

        #############################################################################################
        # Assign Variables (columns by channel name; column 1 is time)
        icol = [something(findfirst(==(c), channels), 0) + 1 for c ∈ OF_CHANNELS]
        all(>(1), icol) ||
            error("Run $(run_id): channel(s) $(OF_CHANNELS[icol .== 1]) not in $(joinpath(postOFpath, "dataHdr"))")
        t = cont[:, 1]
        Surge, Heave, Pitch, Wave1Elev, Wave1Elev1, FAIRTEN1, FAIRTEN2 = [cont[:, i] for i ∈ icol]

        Nₜ = length(t)
        dt = t[2]-t[1]

        ## Decomposed surface elevation of the run (Decomp_<case>.db)
        dec = read_decomp_elev(dec_db, run_id; cols = ("time", "nln", "lin"))
        isapprox(dec.time[2] - dec.time[1], dt; atol = 1e-9) ||
            error("Run $(run_id): time step $(dt) s in outD_, $(dec.time[2] - dec.time[1]) s in $(dec_db_path)")
        ## OpenFAST must have read the stored linear elevation (Full.Elev) sample by sample from t = 0
        ## (a difference above the tolerance only warns: the runs before 2026-12-21 had the
        ## template's SeaState cut-offs, see echo_check)
        echo = echo_check(Wave1Elev1, dec.lin, dt; wlo = WvLowCOff, whi = WvHiCOff)
        println("Run $(run_id): Wave1Elev1 against the stored linear elevation, max |Δ| = $(round(echo, sigdigits = 2)) m")
        ## OW3D nonlinear elevation, for the comparative spectra (same samples as outD_)
        push!(CaseSurfElev, dec.nln)
        push!(CaseEta1, dec.lin)

        #############################################################################################
        # Critical Event statistics & selection
        TargetVar = cet_response(CET, whichFOWT; FAIRTEN1, FAIRTEN2, Pitch, Heave) # The response variable to be analysed

        # Clip initial transient
        iₜᵣ = Int(round(nextpow(2,T₀ₛ)/dt))   # Transient range
        sup_rng = clamp.(TargetVar[1:iₜᵣ], mean(TargetVar)-3*std(TargetVar), mean(TargetVar)+3*std(TargetVar)) # Transient clipped ∈ mean±3*std
        RespVar = [sup_rng; TargetVar[iₜᵣ+1:end]]  # Signal with suppressed transient

        push!(CaseRespVar, RespVar)
        push!(CaseWave1Elev, Wave1Elev)
        push!(CaseWave1Elev1, Wave1Elev1)
    end
    SQLite.close(dec_db)

    #############################################################################################
    # Surface elevations
    CaseSurfElev = reduce(vcat, CaseSurfElev)   # OCW3D nonlinear
    CaseWave1Elev = reduce(vcat, CaseWave1Elev) # OpenFAST 1st+2nd-order waves
    CaseWave1Elev1 = reduce(vcat, CaseWave1Elev1)   # 1st-order component
    tₜₒₜ = collect(range(0, step=dt, length=length(CaseWave1Elev)))

    elev_src = ("JONSWAP", "Nonlinear","Wave1Elev","Wave1Elev1")
    surf_elevs = (CaseSurfElev, CaseWave1Elev, CaseWave1Elev1)

    ## Spectral analysis (with Welch's method)
    _, PSD_nln, _, _, _, Eₛₚ_nln = welch_psd(CaseSurfElev,tₜₒₜ, welch_nseg) 
    _, PSD_W1E, _, _, _, Eₛₚ_W1E = welch_psd(CaseWave1Elev,tₜₒₜ, welch_nseg) 
    f_psd, PSD_W1E1, _, _, _, Eₛₚ_W1E1 = welch_psd(CaseWave1Elev1,tₜₒₜ, welch_nseg) 

    f_psd = collect(f_psd)  
    # Drop the f = 0 bin (jonswap_grid is singular there)
    i⁺ = findall(f_psd .> 0)
    f_psd = f_psd[i⁺]
    PSD_nln, PSD_W1E, PSD_W1E1 = PSD_nln[i⁺], PSD_W1E[i⁺], PSD_W1E1[i⁺]
    fₚ = f_psd[findmax(PSD_W1E1)[2]]
    Tₚᴿ = 1/fₚ

    Eₛₚ = [Hₛ^2/16; Eₛₚ_nln; Eₛₚ_W1E; Eₛₚ_W1E1]

    ## Significant wave height (time domain statistical definition)
    Hₛᴿ = [Hₛ; 4*std(CaseSurfElev); 4*std(CaseWave1Elev); 4*std(CaseWave1Elev1)]
    ## Significant wave height (time domain 1/3 average definition)
    H₁₃ = [Hₛ; 0; 0; 0]
    for i ∈ 1:3
        H₁₃[i+1], _ = Hs13(surf_elevs[i]; threshold_factor=0.05)
    end
    ## Significant wave height (spectral definition)
    Hₘ₀ = [Hₛ; 4*sqrt(Eₛₚ_nln); 4*sqrt(Eₛₚ_W1E); 4*sqrt(Eₛₚ_W1E1)]

    ϵₛₛ = Hₛᴿ./ Tₚᴿ^2 .* (2π / g)
    ϵₛₛ[1] =  Hₛ/ Tₚ^2 * (2π / g)
    ϵₛₛ = round.(ϵₛₛ, digits=5)

    γ_fit = fit_jonswap_gamma(f_psd, PSD_W1E1, Hₘ₀[4], Tₚᴿ; f_range = (0.5 * fₚ, 2.0 * fₚ), weighting = :uniform, γ_bounds = (1.0, 10.0))
    Sⱼ = jonswap_grid(f_psd, Hₘ₀[4], Tₚᴿ, γ_fit)

    ## Spectral shape: Goda's peakedness Qp and spectral bandwidth ν
    # Moments over f ≤ fcut (generation cut-off frequency; excludes the high-frequency noise floor)
    iᵇ = findall(f_psd .<= fcut)
    fᵇ = f_psd[iᵇ]
    PSDs = (jonswap_grid(fᵇ, Hₛ, Tₚ, γ), PSD_nln[iᵇ], PSD_W1E[iᵇ], PSD_W1E1[iᵇ])  # nominal JONSWAP first
    Qₚ = [goda_peakedness(fᵇ, S) for S in PSDs]
    ν = [spectral_bandwidth(fᵇ, S) for S in PSDs]

    Hₛᴿ = round.(Hₛᴿ, digits=3);    H₁₃ = round.(H₁₃, digits=3);    Hₘ₀ = round.(Hₘ₀, digits=3)   
    Tₚᴿ = round.(Tₚᴿ, digits=3);    Eₛₚ = round.(Eₛₚ, digits=3);    γ_fit = round(γ_fit, digits=3)
    Qₚ = round.(Qₚ, digits=3);      ν = round.(ν, digits=3)

    add_inp_sea_state(ofast_db_path, elev_src, Hₛᴿ, Hₘ₀, H₁₃, Tₚ, γ, Tₚᴿ, γ_fit, ϵₛₛ, Eₛₚ, Qₚ, ν)

    ## Plot surface elevation PSDs
    qᶠ = f_psd./fₚ
    plt_psds = plot(qᶠ, PSD_nln, lw=2.5, lab="OCW3D NLN", palette=[cb[11];cb[4];cb[8];cb[1]])
    plot!(qᶠ, PSD_W1E1, lw=2, label = "OpenFAST LIN")
    plot!(qᶠ, PSD_W1E, lw=1.5, label = "OpenFAST NLN")
    plot!(qᶠ, Sⱼ, lab="JONSWAP", ls=:dash, lc=:black, lw=1.5)
    plot!(title = "Surface elevation PSDs", xlab = L"q=f/f_p", ylab = L"S(f) \quad [m^2 s]")
    plot!(yscale=:log10, legendcolumns=1)
    plot!(xlim=(0,fcut/fₚ), ylim=(1e-4,1e3), minorgrid=true)
    push!(AllCasePlots, plt_psds)
    push!(CasePlotNames, "surf_elev_spectra_$(case_label)")

    #############################################################################################
    # Response Statistics
    CaseRespVar = reduce(vcat, CaseRespVar)
    # Case mean μ (pitch and heave only; 0 for fairlead tension) and reference RefVar = rms about μ
    μᴿ, RefVar = resp_reference(CaseRespVar, cet.demean)
    resp_mean = cet.demean ? round(μᴿ, digits=3) : missing   # resp_mean column (NULL when not removed)

    ## Find all maxima above μ + rms of the selected response time history
    RespVar_Peaks, tpeaks, ipeaks, _ = peaks_max_ext(CaseRespVar,tₜₒₜ, μᴿ + RefVar, 0, false)
    SampVar = resp_normalise(RespVar_Peaks, μᴿ, RefVar)   # Sample variable: (peak − μ)/RefVar − 1
    Nₚʳᵐˢ = length(RespVar_Peaks)   # Number of peaks above rms: the sample of the threshold

    # Define empirical quantiles (normalised)
    Q2 = quantile(SampVar, 0.5);    Q2 = round(Q2, digits=3)
    Q1 = quantile(SampVar, 0.25);   Q1 = round(Q1, digits=3)
    Q3 = quantile(SampVar, 0.75);   Q3 = round(Q3, digits=3)
    Q₉₉ = quantile(SampVar, 0.99);  Q₉₉ = round(Q₉₉, digits=3)   # Empirical 99th percentile 
    IQR = Q3 - Q1
    out_ub = round(Q3 + 1.5 * IQR, digits=3) # Empirical outlier bound based on IQR (normalised)
    emp_var = round(var(SampVar), digits=3)

    emp_vals = (case_str, "Empirical", Q₉₉, out_ub, Q2, emp_var, round(RefVar, digits=3), resp_mean, init_ref,
                missing, missing, missing, missing, missing)
    add_thres_peaks_dist(ofast_db_path, emp_vals)

    ## Distribution of normalised peaks by the reference value 
    ### Fit distribution: the CET's peak_fit (func/cet.jl): Weibull for tension, the Rayleigh
    ### exceedance for pitch and heave
    PeakFit = Dict("Weibull" => Weibull, "Rayleigh" => RayleighExceedance)[cet.peak_fit]
    FitFuncs, EmpFuncs, fitted_dist, pars, samp_params, metrics, StatPlots, value_range = dist_fit(SampVar, PeakFit, 2^9)
    # FitFuncs, EmpFuncs, fitted_dist, pars, samp_params, metrics, StatPlots, value_range = dist_fit(SampVar, Exponential, 2^9)

    # 99th percentile of the fitted distribution (normalised)
    F̅₁ₚ = quantile(fitted_dist, 0.99);  F̅₁ₚ = round(F̅₁ₚ, digits=3)

    # Threshold that selects the extremes: the 99th percentile of the CET's source
    # (response units). Np_diff: peaks between the Empirical and the fitted 99th percentiles,
    # i.e. how many extremes the choice of source can change
    cet.thr_source ∈ ("Empirical", cet.peak_fit) ||
        error("CET $(cet.label): thr_source $(cet.thr_source) is neither Empirical nor its peak_fit $(cet.peak_fit)")
    X̅₉₉ = cet.thr_source == cet.peak_fit ? F̅₁ₚ : Q₉₉
    X₉₉ = resp_absolute(X̅₉₉, μᴿ, RefVar)    # μ + (X̅₉₉ + 1)·RefVar
    Nₚᵈⁱᶠᶠ = count(x -> min(Q₉₉, F̅₁ₚ) < x ≤ max(Q₉₉, F̅₁ₚ), SampVar)
    println(case_label, ": threshold = ", round(X₉₉, digits=3), " (", cet.thr_source, "); ",
            Nₚᵈⁱᶠᶠ, " of ", Nₚʳᵐˢ, " peaks lie between the Empirical and ", cet.peak_fit, " 99th percentiles")

    # Outliers/Quantiles of fitted distribution
    Q2_fit = quantile(fitted_dist, 0.5);    Q2_fit = round(Q2_fit, digits=3)
    Q1_fit = quantile(fitted_dist, 0.25);   Q1_fit = round(Q1_fit, digits=3)
    Q3_fit = quantile(fitted_dist, 0.75);   Q3_fit = round(Q3_fit, digits=3)
    IQR_fit = Q3_fit - Q1_fit
    out_ub_fit = round(Q3_fit + 1.5 * IQR_fit, digits=3) # outlier bound based on IQR (normalised)
    fit_var = round(var(fitted_dist), digits=3)

    # par1, par2: Weibull shape and scale; Rayleigh exceedance location ℓ and scale σ (normalised)
    fit_vals = (case_str, cet.peak_fit, F̅₁ₚ, out_ub_fit, Q2_fit, fit_var, round(RefVar, digits=3), resp_mean, init_ref,
                round(pars[1], digits=3), round(pars[2], digits=3), missing, metrics["NMSE"], metrics["AIC"]) 
    add_thres_peaks_dist(ofast_db_path, fit_vals)

    # Additions to StatsPlots
    plot!(StatPlots[1], title= latexstring(raw"\text{PDF - }\mathrm{f(",varname,")}"), xlab=latexstring(varname), ylab=latexstring("f(",varname,")"))
    plot!(StatPlots[1],[F̅₁ₚ; F̅₁ₚ], [0; maximum(FitFuncs[2])], ls=:dashdot, lab=latexstring("Q_{99th}=$(round(F̅₁ₚ,digits=3))"))
    plot!(StatPlots[1], xlim=(value_range[1], maximum(SampVar)))

    plot!(StatPlots[2],[F̅₁ₚ; F̅₁ₚ], [0; maximum(FitFuncs[1])], ls=:dashdot, lab=:false, lc=:green)

    plot!(StatPlots[3], title= latexstring(raw"\text{CCDF - }\mathrm{S(",varname,")}"), xlab=latexstring(varname), ylab=latexstring("S(",varname,")"))
    plot!(StatPlots[3],[F̅₁ₚ; F̅₁ₚ], [minimum(FitFuncs[4]);1], yscale=:log10, ls=:dashdot, lab=:false, lc=:green)
    plot!(StatPlots[3], xlim=(value_range[1], maximum(SampVar)))
    
    FitPlot = plot(StatPlots[1], StatPlots[2], StatPlots[3], layout = @layout[a; b c])
    push!(AllCasePlots, FitPlot)
    push!(CasePlotNames, "$(case_str)_$(cet.peak_fit)Fit_$(case_label)")

    for i ∈ eachindex(AllCasePlots)
        savefig(AllCasePlots[i],joinpath(figOF,"$(CasePlotNames[i]).svg"))
    end
    
    #############################################################################################
    # Identify and record the extreme response events' instances and values
    Nₚ⁹⁹ᵗʰ::Int64 = 0   # Number of peaks above 99th threshold
    Nᶜʷᵉ::Int64 = 0     # Number of CWEs
    Nₜ = length(t)
    iₜᵣ = Int(round(nextpow(2,T₀ₛ)/dt))   # Transient range of each run

    db_temp = SQLite.DB(ofast_db_path)
    for (k, run_id) ∈ enumerate(run_ids)   # k: position of the run in the concatenated records
        iᶠ = Array{Int64}(undef,0)
        Aᶠ = Array{Float64}(undef,0)
        tᶠ = Array{Float64}(undef,0)

        ### Find peaks over threshold
        RespVar = CaseRespVar[Int((k-1)*Nₜ+1):Int(k*Nₜ)]
        Aᵢ, tᵢ, i⁺, _ = peaks_max_ext(RespVar, t, X₉₉, 0, true)
        Nₚ⁹⁹ᵗʰ_run = length(Aᵢ)        # Number of peaks above threshold
        Nₚ⁹⁹ᵗʰ += Nₚ⁹⁹ᵗʰ_run
        # The rates assume no extreme in the transient, which Lᵣ leaves out
        Nₚᵗʳ = count(≤(iₜᵣ), i⁺)
        Nₚᵗʳ == 0 || @warn "$(case_id), run $(run_id): $(Nₚᵗʳ) peak(s) above the threshold in the first $(nextpow(2,T₀ₛ)) s (transient), kept as extremes and counted in the rates"

        if Nₚ⁹⁹ᵗʰ_run > 0
            # Identify corresponding wave events
            # (bounds from η₁ of the decomposition, as Events.jl)
            _, _, ωᴴ, _, ω̄ = instant_freq(CaseEta1[k], t)

            ## Starting point of corresponding event
            lbs = zeros(Int64,Nₚ⁹⁹ᵗʰ_run)

            for i ∈ 1:Nₚ⁹⁹ᵗʰ_run
                ilb, _ = cwe_bounds(ωᴴ, ω̄, i⁺[i])
                # Remove duplicates
                if !(ilb ∈ lbs)
                    push!(iᶠ,i⁺[i])
                    push!(Aᶠ, Aᵢ[i])
                    push!(tᶠ, tᵢ[i])
                end
                lbs[i] = ilb
            end

            Nᶜʷᵉ += length(tᶠ)
        else
            println("No CWEs have been identified.")
        end
        # Store the response extremes (time and value) in SQL database
        add_resp_extremes(db_temp, case_str, run_id, tᶠ, Aᶠ)
    end
    SQLite.close(db_temp)

    # Duration of each run [s] (2^13 s truncated for NLN mixing), without its transient, and the
    # peaks above rms in it (docs/methodology.md §1.8)
    Lᵣ = t[end] - nextpow(2,T₀ₛ)
    Nₚᵗʰʳ = count_after_transient(ipeaks, Nₜ, iₜᵣ)

    # Baseline arrival rate of peaks over rms, P(X > X99th | X > rms), declustering ratio (grouping
    # of extreme peaks to CWEs, clustering ratio = 1/Cᶜʷᵉ) and CWE arrival rate (func/cet.jl)
    r₀, P₉₉ₜₕ, Cᶜʷᵉ, rᶜʷᵉ = cwe_rates(NoRuns, Lᵣ, Nₚᵗʰʳ, Nₚ⁹⁹ᵗʰ, Nᶜʷᵉ)

    cwe_stats = (NoRuns, Lᵣ, Nₚᵗʰʳ, Nₚ⁹⁹ᵗʰ, Nᶜʷᵉ, r₀, P₉₉ₜₕ, Cᶜʷᵉ, rᶜʷᵉ)
    add_ext_resp_stats(ofast_db_path, case_str, cet.thr_source, round(X₉₉, digits=3), Nₚᵈⁱᶠᶠ, cwe_stats)
end

