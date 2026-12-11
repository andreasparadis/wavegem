# BatchDecomposition.jl
# Third-order decomposition of every run of the selected cases (docs/plan.md, phase 3, item 0).
# For each run, from the four π/2 phase-shifted OceanWave3D elevations in
# library/SE/<case>/<d>/<run>/Decomposition/eta0–eta3, writes:
#   - library/SE/<case>/<d>/0/Decomp_Hs<H>_Tp<T>.db: elevation and components, component
#     parameters, spectra and provenance (init_decomp_db);
#   - ~/OpenFAST_Simulations/ExtElev/<case>/<d>/<run>/Full.Elev: the OpenFAST input, time and
#     linear component (OpenFAST reads the samples in row order, from t = 0).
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

#############################################################################################
# INPUT
const whichFOWT::Int8 = 1   # Selects only the depth folder (FOWTs 1, 2: d100m; 3, 4: d200m);
                            # the decomposition does not depend on the FOWT
const Ldom = 2000.0         # Domain length [m]
const g = 9.81              # Acceleration of gravity [m/s²] (used by time_lims)
const pdir::String = "SE"   # Parent directory in library folder
const phi_id::Int8 = 0      # Phase shift folder of the run
const prb_id::Int8 = 4      # OW3D probe (x = Ldom/2)
const fₛ, Tₑ = 2^3, 2^5     # Sampling frequency [Hz], longest period [s]
const flong = true          # Long simulations (tₑ = 8192 s)
const fcoff = true          # Fixed cut-off frequency fcut = 1/Tₑ + 1/2 (calibration cases);
                            # false: fcut = 5/Tₚ (validation cases)
const fgamma = false        # true: γ from the DNV formula; false: γ₀
const γ₀ = 3.3              # Nominal JONSWAP γ of the calibration cases
const sigf = ("eta0", "eta1", "eta2", "eta3")   # π/2 phase-shifted elevations

runs = 1:20
cases = ([5.0 8.0], [6.0 8.0], [6.0 10.0], [7.0 10.0], [8.0 10.0], [7.0 12.0], [8.0 12.0])
# cases = ([8.0 12.0],)

fforce = false   # Overwrite existing Full.Elev files? (they may already have been run in OpenFAST)
fplot = false    # Save a PSD figure of the components per run (Decomposition/Figures/)

nperseg = nextpow(2, 10*fₛ*Tₑ)   # Welch segment length for Tp, E and γ fit

#############################################################################################
commit, dirty = git_state()
println("WAVEGEM commit: $commit")
dirty && @warn "src/ has uncommitted changes: the provenance commit does not fully describe the code."

for case ∈ cases
    Hₛ, Tₚ = case[1], case[2]
    global γ = fgamma ? DNV_gamma(Hₛ, Tₚ) : γ₀   # global: read by paths()
    Tᵢ, _, υ⁻, tₑ, fcut = time_lims(flong, fcoff, Tₑ, Tₚ)
    tstart, tend = decomp_lims(Ldom, υ⁻, tₑ, fₛ)

    GP = paths(pdir, runs[1], phi_id, prb_id, flong, whichFOWT, Hₛ, Tₚ, Ldom)
    case_id, casedir, OFASTpath = GP[2], GP[3], GP[end]
    dstr = basename(dirname(GP[4]))                  # depth folder, e.g. d100m
    case_label = "Hs$(Int(Hₛ))_Tp$(Int(Tₚ))"
    db_path = joinpath(casedir, dstr, "0", "Decomp_$(case_label).db")
    elev_path(r) = joinpath(OFASTpath, "ExtElev", case_id, dstr, string(r), "Full.Elev")

    println("\n$case_id ($case_label): runs $(runs), t = $tstart … $tend s, fcut = $fcut Hz, γ = $γ")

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
            Decpath = paths(pdir, r, phi_id, prb_id, flong, whichFOWT, Hₛ, Tₚ, Ldom)[9]
            dec = decompose_run(Decpath, sigf, tstart, tend)

            comps = [dec.A̅00 dec.sig_comps]                          # nln, lin, 2nd−, 2nd+, 3rd
            # Hmax, om_inst, Nw, Nwe only for nln and lin (NULL for the bound components)
            pars = [comp_pars(comps[:, k], dec.tOG; nperseg = nperseg, waves = k ≤ 2) for k ∈ 1:5]
            f, amp, phi = decomp_spectra(dec)
            recon_err = maximum(abs.(sum(dec.sig_comps, dims = 2)[:] .- dec.A̅00))
            prov = (tstart = dec.tstart, tend = dec.tend, n = dec.nₜ, dt = dec.dt,
                    Nfft = dec.Nfft, fcut = fcut, Ti = Tᵢ, Te = Float64(Tₑ), gamma = γ,
                    gamma_fit = lin_gamma_fit(dec.Val_LNR, dec.tOG; nperseg = nperseg),
                    welch_nseg = nperseg, recon_err = recon_err, git_commit = commit,
                    git_dirty = dirty, created = string(now()))

            add_decomp_run!(db, r, dec.tOG, comps, pars, f, amp, phi, prov)

            # OpenFAST input: time and linear component, from the same arrays
            mkpath(dirname(elev_path(r)))
            writedlm(elev_path(r), [dec.tOG dec.Val_LNR], '\t')

            if fplot
                figdir = joinpath(Decpath, "Figures")
                mkpath(figdir)
                plt = plot(xlab = L"f~[Hz]", ylab = L"S(f)~[m^2 s]", yscale = :log10,
                           xlim = (0, fcut), ylim = (1e-6, 1e2), minorgrid = true,
                           title = "$case_id run $r: decomposition")
                for k ∈ 1:5
                    fw, S, _ = welch_psd(comps[:, k], dec.tOG, nperseg)
                    plot!(plt, collect(fw)[2:end], S[2:end], lab = DECOMP_COMPS[k])
                end
                savefig(plt, joinpath(figdir, "decomp_psds.png"))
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
