# BatchDecomposition.jl
# Third-order decomposition of every run of the selected cases (docs/plan.md, phase 3, item 0).
# For each run, from the four π/2 phase-shifted OceanWave3D elevations in
# library/SE/<case>/<d>/<run>/Decomposition/eta0–eta3 (OW3D output, at the depth level for
# every run group), writes into the run group of WAVEGEM.jl (`group`, docs/plan.md 4f; "" =
# the depth level):
#   - library/SE/<case>/<d>/[<group>/]0/Decomp_Hs<H>_Tp<T>.db: elevation and components,
#     component parameters, spectra and provenance (init_decomp_db);
#   - ~/OpenFAST_Simulations/ExtElev/<case>/<d>/[<group>/]<run>/Full.Elev: the OpenFAST input,
#     time and linear component (OpenFAST reads the samples in row order, from t = 0);
#   - library/SE/<case>/<d>/[<group>/]<run>/Decomposition/Figures/ (fplot).
# Run from the repository root:  julia --project=. src/BatchDecomposition.jl
# Commit before running: the provenance table records the commit, and flags uncommitted
# changes in src/.

using Plots, LaTeXStrings, DelimitedFiles, Dates, LinearAlgebra
using FFTW, DSP, Statistics, StatsBase
using SQLite, DataFrames

include("func/signal_processing.jl")
include("func/jonswap.jl")
include("func/directories.jl")
include("func/calc_globals.jl")
include("func/wave_theory.jl")
include("func/event_proc.jl")
include("func/decomposition.jl")
include("func/SQLiteQueries.jl")
include("WAVEGEM.jl")              # Settings (docs/plan.md, step R1)
import .WAVEGEM

#############################################################################################
# INPUT
# Settings (depth through whichFOWT, Ldom, g, library paths, fₛ, Tₑ, flong, fcoff, fgamma,
# γ₀) come from WAVEGEM.jl, and what depends on the case (γ, fcut, Tᵢ, tstart, tend, case
# names, paths) from WAVEGEM.case(Hₛ, Tₚ). The decomposition does not depend on the FOWT:
# whichFOWT selects only the depth folder. Only the choices of this script are here.
const sigf = ("eta0", "eta1", "eta2", "eta3")   # π/2 phase-shifted elevations

runs = 1:5
# cases = WAVEGEM.cases       # Calibration cases
cases = ([6.0 10.0],)

fforce = true   # Overwrite existing Full.Elev files? (they may already have been run in OpenFAST)
fplot = true    # Save a PSD figure of the components per run (Decomposition/Figures/)

const Tₑ = WAVEGEM.Tₑ
const nperseg = WAVEGEM.welch_nseg   # Welch segment length for Tp, E and γ fit (as BatchPostOFast)

#############################################################################################
commit, dirty = git_state()
println("WAVEGEM commit: $commit")
dirty && @warn "src/ has uncommitted changes: the provenance commit does not fully describe the code."

for case ∈ cases
    Hₛ, Tₚ = case[1], case[2]
    cs = WAVEGEM.case(Hₛ, Tₚ)    # γ, fcut, Tᵢ, tstart, tend, case names and paths
    γ, fcut, Tᵢ, tstart, tend = cs.γ, cs.fcut, cs.Tᵢ, cs.tstart, cs.tend
    case_id, case_label, dstr = cs.case_id, cs.case_label, cs.dstr   # dstr: e.g. d100m
    db_path = joinpath(cs.summ_dir, "Decomp_$(case_label).db")
    elev_path(r) = joinpath(WAVEGEM.extelev_run_dir(cs, r), "Full.Elev")

    grp = isempty(cs.group) ? "" : ", group $(cs.group)"
    println("\n$case_id ($case_label$grp): runs $(runs), t = $tstart … $tend s, fcut = $fcut Hz, γ = $γ")

    # Stop before any work if an OpenFAST input would be overwritten
    existing = filter(r -> isfile(elev_path(r)), collect(runs))
    if !isempty(existing) && !fforce
        error("$case_id: Full.Elev exists for runs $existing. Archive them, or set fforce = true.")
    end

    mkpath(dirname(db_path))
    init_decomp_db(db_path)
    db = SQLite.DB(db_path)
    try
        for r ∈ runs
            run_paths = WAVEGEM.case(Hₛ, Tₚ; run_id = r).paths
            Decpath, DecFigs = run_paths[9], run_paths[11]   # inputs: depth level; figures: group
            dec = decompose_run(Decpath, sigf, tstart, tend)

            comps = [dec.A̅00 dec.sig_comps]                          # nln, lin, 2nd−, 2nd+, 3rd
            # Hmax, om_inst, Nw, Nwe only for nln and lin (NULL for the bound components)
            # Stored rounded: comp_pars to 4 significant digits (round_comp_pars)
            pars = [round_comp_pars(comp_pars(comps[:, k], dec.tOG; nperseg = nperseg, waves = k ≤ 2)) for k ∈ 1:5]
            f, amp, phi = decomp_spectra(dec)
            recon_err = maximum(abs.(sum(dec.sig_comps, dims = 2)[:] .- dec.A̅00))
            # Provenance: the record limits, dt, fcut and Te stored exactly (settings; e.g.
            # tend = 8191.75 s); Ti, γ and γ_fit to 3 decimals, recon_err to 3 significant digits
            prov = (tstart = dec.tstart, tend = dec.tend, n = dec.nₜ, dt = dec.dt,
                    Nfft = dec.Nfft, fcut = fcut, Ti = round(Tᵢ, digits = 3), Te = Float64(Tₑ),
                    gamma = round(γ, digits = 3),
                    gamma_fit = round(lin_gamma_fit(dec.Val_LNR, dec.tOG; nperseg = nperseg), digits = 3),
                    welch_nseg = nperseg, recon_err = round(recon_err, sigdigits = 3), git_commit = commit,
                    git_dirty = dirty, created = string(now()))

            add_decomp_run!(db, r, dec.tOG, comps, pars, f, amp, phi, prov)

            # OpenFAST input: time and linear component, from the same arrays
            mkpath(dirname(elev_path(r)))
            writedlm(elev_path(r), [dec.tOG dec.Val_LNR], '\t')

            if fplot
                figdir = DecFigs
                mkpath(figdir)
                plt = plot(xlab = L"f~[Hz]", ylab = L"S(f)~[m^2 s]", yscale = :log10,
                           xlim = (0, fcut), ylim = (1e-6, 1e2), minorgrid = true,
                           title = "$case_id run $r: decomposition")
                for k ∈ 1:5
                    fw, S, _ = welch_psd(comps[:, k], dec.tOG, nperseg)
                    plot!(plt, collect(fw)[2:end], S[2:end], lab = DECOMP_COMPS[k])
                end
                savefig(plt, joinpath(figdir, "decomp_psds.svg"))
            end

            println("  run $r: n = $(dec.nₜ), Hs(lin) = $(round(pars[2].Hs, digits = 3)) m, " *
                    "Tp(lin) = $(round(pars[2].Tp, digits = 2)) s, γ_fit = $(round(prov.gamma_fit, digits = 2)), " *
                    "recon. error = $(round(recon_err, sigdigits = 2)) m")
        end
    finally
        close(db)
    end
    println("Written: $db_path")
end
