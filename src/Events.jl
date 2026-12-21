module Events
using Plots, LaTeXStrings, DelimitedFiles, Dates, LinearAlgebra
using FFTW, DSP, Statistics, BSplineKit
using SQLite, DBInterface, DataFrames
import ColorSchemes.darkrainbow

gr(fontfamily = "Computer Modern", titlefont = (11, "New Century Schoolbook Bold"))
cb = darkrainbow

# Load modules
include("WAVEGEM.jl")
import .WAVEGEM
include("SingleRun.jl")     # selected case (its run_id is not used: all runs are processed)
import .SingleRun

# Include necessary scripts for functions
include("func/signal_processing.jl")
include("func/jonswap.jl")
include("func/peak_detect.jl")
include("func/directories.jl")
include("func/wave_theory.jl")
include("func/event_proc.jl")
include("func/text_process.jl")
include("func/SQLiteQueries.jl")
include("func/cet.jl")

#############################################################################################
# Import Global Variables & Module specific inputs
ρ, g, Ldom, d, Hₛᴶ, Tₚᴶ, γ, fcut = SingleRun.GlobInp0
pdir, _, phi_id, prb_id = SingleRun.GlobInp1          # run_id is set by the run loop below
case_id, casedir = SingleRun.GlobPaths[2:3]
postOFpath, OFASTpath = SingleRun.GlobPaths[12], SingleRun.GlobPaths[end]
Tₑ, CET, flong = WAVEGEM.Tₑ, WAVEGEM.CET, WAVEGEM.flong
whichFOWT, FOWT_mdl = WAVEGEM.whichFOWT, WAVEGEM.FOWT_mdl
frec, fplot = WAVEGEM.Evflags
Wave = WAVEGEM.Wave

# Run ids, e.g. 1:5; nothing: every run of Decomp_<case>.db that has OpenFAST responses in
# OFastResp_<case>.db (the calibration cases 1–20, the validation pairs 1–5)
runs = nothing

#############################################################################################
# Paths/Make directories
case_label = "Hs$(Int(Hₛᴶ))_Tp$(Int(Tₚᴶ))"  
cet = cet_info(CET)     # Critical event type (func/cet.jl)
case_str = cet.label    # CWEs/<label>/ folder; CET key of resp_extremes
println("CET: $(cet.name)")

# Parent directories for CWEs and FOWT model: the case summary folder of the run group of
# WAVEGEM.jl (<case>/<d>/[<group>/]0, docs/plan.md 4f)
summ_dir = SingleRun.cs.summ_dir
CWE_dir = joinpath(summ_dir, FOWT_mdl, "CWEs")
Max_dir = joinpath(CWE_dir,case_str)
make_dirs(2, CWE_dir, Max_dir)

ofast_db_path = joinpath(summ_dir,FOWT_mdl,"OFastResp_$(case_label).db")  # OFastResp db path (BatchPostOFast.jl)
isfile(ofast_db_path) || error("No response database $(ofast_db_path): run BatchPostOFast.jl first")
# Decomposition of the runs (BatchDecomposition.jl), on the OpenFAST time axis (t = 0 at the
# first sample of Full.Elev, as the times of resp_extremes)
dec_db_path = joinpath(summ_dir, "Decomp_$(case_label).db")
isfile(dec_db_path) || error("No decomposition database $(dec_db_path): run BatchDecomposition.jl first")
dec_db = SQLite.DB(dec_db_path)

# The settings of WAVEGEM.jl (fcoff, fgamma, FOWT) must be those the case was decomposed with:
# fcut normalises the CWEs (JP) and γ is the case's (func/case_setup.jl)
prov = read_decomp_provenance(dec_db)
WAVEGEM.check_decomp_provenance(prov, SingleRun.cs, WAVEGEM.SETTINGS)

# The runs: those of the decomposition (its provenance) with OpenFAST responses (resp_stats).
# Checked before the CWEs database is touched. A decomposed run without responses (e.g. LEF d200m
# runs 6–10) is skipped with a message; asked for explicitly, it stops the script.
dec_runs = prov.run_id
resp_runs = read_resp_runs(ofast_db_path)
run_ids = runs === nothing ? collect(dec_runs) : collect(runs)
not_dec = setdiff(run_ids, dec_runs)
isempty(not_dec) || error("Runs $(not_dec) are not in $(dec_db_path) (decomposed: $(dec_runs))")
no_resp = setdiff(run_ids, resp_runs)
if !isempty(no_resp)
    runs === nothing || error("Runs $(no_resp) have no OpenFAST responses in $(ofast_db_path) (runs: $(resp_runs))")
    println("Decomposed runs without OpenFAST responses, skipped: $(no_resp)")
    run_ids = setdiff(run_ids, no_resp)
end
Nruns = length(run_ids)
isempty(run_ids) && error("No run to process in $(case_id)")
println("$(case_id) ($(SingleRun.cs.dstr), $(FOWT_mdl)$(isempty(SingleRun.cs.group) ? "" : ", group " * SingleRun.cs.group)): runs $(run_ids)")

# Initialise the CWEs database
cwe_db_path = joinpath(CWE_dir, "CWEs_$(case_label).db")
init_cwes_db(cwe_db_path)
# Open database
cwe_db = SQLite.DB(cwe_db_path)

#############################################################################################
# Read critical response event instances and identify the corresponding CWE

# Reference JONSWAP: fitted to the Wave1Elev1 (1st order) spectrum in BatchPostOFast.jl.
# Used to normalise both the nonlinear and the linear CWE elevations, as the run threshold
# and (Tₚᴸ) as the SIWEH smoothing window.
Hₛᴸ, Tₚᴸ, γᴸ = read_sea_state(ofast_db_path, "Wave1Elev1")
JP = (Hₛᴸ, Tₚᴸ, γᴸ, 1/fcut, Tₑ, d, g)
skipped_ev = Tuple{Int,Int}[]   # (run_id, evID) of events skipped for not containing a complete wave

# Prepared INSERT statements (built once, reused for every event)
stmt_th = lin_elev_stmt(cwe_db, "time_histories")   # events with at least one complete wave
stmt_skip = lin_elev_stmt(cwe_db, "skipped")        # events with < 2 zero down-crossings

for (k, run_id) ∈ enumerate(run_ids)
    println("Run $(run_id) ($(k) of $(Nruns))")

    # 3rd order decomposition of the run's surface elevation
    dec = read_decomp_elev(dec_db, run_id; cols = ("time", "nln", "lin", "minus_2nd", "plus_2nd", "third"))
    tOG = dec.time
    tOG[1] == 0 || error("Run $(run_id): the decomposition time starts at $(tOG[1]) s, not 0 ($(dec_db_path))")
    nₜ, dt = length(tOG), tOG[2] - tOG[1]
    A̅00, Val_LNR = dec.nln, dec.lin
    sig_comps = [dec.lin dec.minus_2nd dec.plus_2nd dec.third]   # columns: 1st, 2nd−, 2nd+, 3rd
    # Instantaneous & mean frequency of the 1st order elevation (CWE boundaries)
    _, _, ωᴴ, _, ω̄ = instant_freq(Val_LNR, tOG)
    # Peak frequency of the nonlinear elevation (largest FFT bin, as decomp_3rd; plot axis only)
    f_dec, amp_dec, _ = read_decomp_spectra(dec_db, run_id)
    fₚ = f_dec[argmax(amp_dec[:, 1])]

    # Critical response events of the run
    cont = read_extremes(ofast_db_path, case_str, run_id)
    cwe_id = cont.cwe_id    # Vector of CWE IDs
    tᵢ = cont.t    # Vector of time instances
    Nᵢ = length(cwe_id) 
    println("Number of identified events: ", Nᵢ)

    for evID ∈ cwe_id
        # CWE Isolation & Analysis
        ## Event limits
        ## (coherence band 0 < ωᴴ < 2ω̄ of the 1st order elevation around the response peak)
        lb, ub = cwe_bounds(ωᴴ, ω̄, Int(tᵢ[evID]/dt+1))
        # CWE limits (the frequency band) and duration; the window is padded below
        lbₑₓ, ubₑₓ = lb, ub
        ΔTₑᵥ = tOG[ubₑₓ] - tOG[lbₑₓ]

        # Extend event by one up- and one down-crossing prior to lb and after ub
        while sign(Val_LNR[lb-1])-sign(Val_LNR[lb]) ≠ -2 && lb > 2
            lb = lb - 1
        end
        while sign(Val_LNR[lb-1])-sign(Val_LNR[lb]) ≠ 2 && lb > 2
            lb = lb - 1
        end

        while sign(Val_LNR[ub+1])-sign(Val_LNR[ub]) ≠ 2 && ub < (nₜ-1)
            ub = ub + 1
        end
        while sign(Val_LNR[ub+1])-sign(Val_LNR[ub]) ≠ -2 && ub < (nₜ-1)
            ub = ub + 1
        end

        # Window truncated by the start or end of the record: incomplete CWE
        ftrunc = lb ≤ 2 || ub ≥ nₜ - 1

        tpart = tOG[lb:ub]; Lₚ = length(tpart)
        tₑₑ = tOG[lb:ub] .- tOG[lb]

        # Elevation components
        Aₑₑ = A̅00[lb:ub]
        Aₑₑ¹ = Val_LNR[lb:ub]
        minus_2nd = sig_comps[lb:ub,2]
        plus_2nd = sig_comps[lb:ub,3]
        third = sig_comps[lb:ub,4]

        # Wave heights (fnowave flags events with < 2 zero down-crossings, nonlinear or 1st order)
        H, tᴴ, Hₘₐₓ, _, t⁺ₘₐₓ, _, _, _, _, _, fnowave = max_wave_height(Aₑₑ, tₑₑ)
        fnowave¹ = max_wave_height(Aₑₑ¹, tₑₑ)[11]
        fskip = fnowave || fnowave¹ || ftrunc   # skip: no complete wave, or window truncated by the record
        Hₛₒᵣₜ = sort(H, rev=true)                  # largest first
        n₁₃ = max(1, round(Int, length(H)/3))      # at least one wave
        H₁₃ = mean(Hₛₒᵣₜ[1:n₁₃])                   # average of top 1/3 of heights

        # Output directory for CWEs for the selected FOWT and response type
        evdir = joinpath(Max_dir,"EV_$(run_id)_$(evID)")
        make_dirs(1, evdir)

        Aᵐᵃˣ, idᵐᵃˣ = findmax(Aₑₑ)
        tᵐᵃˣ = tₑₑ[idᵐᵃˣ] .+ tOG[lb]

        # Spectral analysis
        spec = spectral_analysis(Aₑₑ, tₑₑ; window=:none)
        fr_ev = spec.freq
        mag_ev = spec.asp
        phi = spec.phi
        Δf = spec.df
        fub = Int(round(fcut/Δf))
        q₁ = fr_ev[1:fub]./fₚ

        # Store the time histories: skipped events go to their own table
        if fskip
            insert_stmt = stmt_skip
        else
            insert_stmt = stmt_th
        end
        # Stored time is relative to the extreme response: t = 0 at the response peak
        # (absolute time = stored time + resp_extremes.t). The CWE limits (frequency band,
        # lbₑₓ:ubₑₓ) are stored on the same axis; the window lb:ub pads them on each side.
        t_lb, t_ub = tOG[lbₑₓ] - tᵢ[evID], tOG[ubₑₓ] - tᵢ[evID]
        add_lin_elev!(insert_stmt, case_str, run_id, evID, t_lb, t_ub, tOG[lb:ub] .- tᵢ[evID],
                      Aₑₑ, Aₑₑ¹, minus_2nd, plus_2nd, third)

        #############################################################################################
        ## PLOTS 
        if fplot
            # 1: Decomposed signal and its components
            plt1 = plot(tpart, A̅00[lb:ub], lw = 2, lab = "Non-linear", palette=[cb[8];cb[11];cb[5];cb[2];cb[9]])
            plot!(tpart, Val_LNR[lb:ub], lw = 2, label = L"\mathbf{1_{st}}")
            plot!(tpart, sig_comps[lb:ub,2], line =:dot, lw = 2, lab = L"\mathbf{2_{nd}^{-}}")
            plot!(tpart, sig_comps[lb:ub,3], line =:dot, lw = 2, lab = L"\mathbf{2_{nd}^{+}}")
            plot!(tpart, sig_comps[lb:ub,4], line =:dot, lw = 2, lab = L"\mathbf{3_{rd}}")
            plot!(title = "Decomposed signal components", xlab = "t [sec]", ylab = "η [m]")
            # plot!(legendcolumns=3)

            # 2: Spectral analysis of wave event
            plt_mag_itp = plot(q₁, mag_ev[1:fub], lw=2, ylab = L"Amplitude", lab="Event", palette=[cb[11];cb[8]])
            plt_phi_itp = plot(q₁, unwrap(phi[1:fub]), lw=2, xlab = "q [-]", ylab = L"\phi [rad]", lab="Event", palette=[cb[11];cb[8]])
            plt_sp_itp = plot(plt_mag_itp, plt_phi_itp, layout = @layout [a; b])
        
            # 3: Highlight event position in full signal
            w = 5*(ub-lb)*dt
            h = maximum(A̅00[lb:ub])
            plt_maxev = plot(tOG, A̅00, xlab = "t [sec]", ylab = "η [m]",  label =:false, palette=[cb[8];cb[11]])
            plot!(Shape([tOG[lb],tOG[lb],tOG[ub],tOG[ub]],[-h,h,h,-h]), color=:red, opacity=0.3, label = "Event")
            plot!(xlim=(tOG[lb]-w, tOG[ub]+w))

            # 4: Selected event and event limits based on instantaneous frequency
            ## Base plot for the left y-axis (Surface Elevation)
            plt_ominst = plot(tpart, A̅00[lb:ub], lw = 2, lab = L"\eta_{nln}(t)", 
                    palette=[cb[1]], legend=:topleft, right_margin = 30Plots.px,
                    guidefontcolor=cb[1],   # Colors the "η [m]" label
                    tickfontcolor=cb[1])    # Colors the left y-axis numbers

            plot!(title = "Critical Wave Event", xlab = "t [sec]", ylab = L"\eta~[m]")
            ## Twin axis for the right y-axis
            plt_twn = twinx(plt_ominst)
            ## Add instantaneous frequency data onto the twin axis
            plot!(plt_twn, tOG[lb:ub], ωᴴ[lb:ub], lab=L"\omega_{\mathcal{H}}", ylim=(0, 2*mean(ωᴴ[lb:ub])),
                lw=2, ylabel="ω [rad/s]", palette=[cb[11];cb[9];cb[8];cb[4]], legend=:topright,
                guidefontcolor=cb[11],   # Colors the "η [m]" label
                tickfontcolor=cb[11])    # Colors the left y-axis numbers
            # Add limits
            plot!(plt_twn, [tᵢ[evID]; tᵢ[evID]], [0; 2*mean(ωᴴ[lb:ub])], 
                lab="peak", ls=:dot, lw=2)
            plot!(plt_twn, [tOG[lbₑₓ]; tOG[lbₑₓ]], [0; 2*mean(ωᴴ[lb:ub])], 
                lab="lb", ls=:dot, lw=2)
            plot!(plt_twn, [tOG[ubₑₓ]; tOG[ubₑₓ]], [0; 2*mean(ωᴴ[lb:ub])], 
                lab="ub", ls=:dot, lw=2)
            typeof(plt_twn)

            # Figures to save
            iname = ("decomp_elev", "XEvent", "SP_event", "om_inst")
            pname = (plt1, plt_maxev, plt_sp_itp, plt_ominst)

            for i ∈ pname
                display(i)
            end

            if frec
                for i ∈ eachindex(iname)
                    ipath = joinpath(evdir,iname[i])
                    savefig(pname[i], ipath*".svg")
                end
            end
        end

        #############################################################################################
        # Event parameters
        if fskip
            if fnowave
                println("Skipping event $(evID): no complete wave (fewer than two down-crossings)")
            end
            if fnowave¹
                println("Skipping event $(evID): no complete 1st order wave (fewer than two down-crossings)")
            end
            if ftrunc
                println("Skipping event $(evID): window truncated by the start or end of the record")
            end
            push!(skipped_ev, (run_id, evID))
            continue
        end

        # JONSWAP-normalised energy and local steepness, with the normalising quantities
        norm_nln, _, JS_out, _ = spectral_parameters(Aₑₑ, tₑₑ, JP; η¹ = Aₑₑ¹)
        norm_lin, _, _, _ = spectral_parameters(Aₑₑ¹, tₑₑ, JP)

        # SIWEH groupiness factor and mean energy (smoothing window: sea-state peak period)
        GFˢ, Eˢ, Ēˢ = siweh_groupiness(Aₑₑ, tₑₑ, Tₚᴸ)
        # Runs of waves higher than the reference Hₛᴸ
        jₘₐₓ, _, runs = wave_runs(H, Hₛᴸ)
        Nʰⁱ = count(>(Hₛᴸ), H)                      # number of waves with H > Hₛᴸ
        run_stats = (Nʰⁱ, length(runs), jₘₐₓ)
        # Store nonlinear elevation parameters in the "params_nln" table of CWEs_*.db
        # Time lag between the crest of the maximum wave and the response peak (< 0: crest first)
        Δtᶜʳ = tOG[lb] + t⁺ₘₐₓ - tᵢ[evID]
        add_cwe_params!(cwe_db, "params_nln", case_str, run_id, evID, Hₘₐₓ, H₁₃, GFˢ, Ēˢ, ΔTₑᵥ, Δtᶜʳ, norm_nln, JS_out, run_stats)

        # 1st order elevation: wave heights and SIWEH from Aₑₑ¹
        H¹, _, H¹ₘₐₓ, _, t¹⁺ₘₐₓ, _ = max_wave_height(Aₑₑ¹, tₑₑ)
        H¹ₛₒᵣₜ = sort(H¹, rev=true)                 # largest first
        n¹₁₃ = max(1, round(Int, length(H¹)/3))     # at least one wave
        H¹₁₃ = mean(H¹ₛₒᵣₜ[1:n¹₁₃])                 # average of top 1/3 of heights
        GF¹ˢ, E¹ˢ, Ē¹ˢ = siweh_groupiness(Aₑₑ¹, tₑₑ, Tₚᴸ)
        # Runs of waves higher than the reference Hₛᴸ
        j¹ₘₐₓ, _, runs¹ = wave_runs(H¹, Hₛᴸ)
        N¹ʰⁱ = count(>(Hₛᴸ), H¹)                    # number of waves with H¹ > Hₛᴸ
        run_stats¹ = (N¹ʰⁱ, length(runs¹), j¹ₘₐₓ)
        # Store 1st order elevation parameters in the "params_lin" table of CWEs_*.db
        Δt¹ᶜʳ = tOG[lb] + t¹⁺ₘₐₓ - tᵢ[evID]          # crest of the maximum 1st order wave
        add_cwe_params!(cwe_db, "params_lin", case_str, run_id, evID, H¹ₘₐₓ, H¹₁₃, GF¹ˢ, Ē¹ˢ, ΔTₑᵥ, Δt¹ᶜʳ, norm_lin, JS_out, run_stats¹)
    end
end

close(cwe_db)
close(dec_db)
end