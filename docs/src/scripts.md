# Pipeline scripts

Every top-level script in `src/`, grouped by stage. Scripts are run with
`include("src/<Script>.jl")` from the repository root (see [Running the code](running.md)).
Paths use the pattern `library/SE/<case>/<d>/<run>/…`, where `<d>` is the depth folder
(`d100m`, `d200m`) and `<FOWT>` the model folder (e.g. `1_OC4Semi`).

!!! note "Two generations of scripts"
    Files ending in `_V02`, and the `Batch*` scripts, read and write SQLite databases. Their
    older counterparts (`ERGEEs.jl`, `ReEvent.jl`, `StatsERGEEs.jl`, `HyperGroup.jl`,
    `PostOpenFast.jl`) pass plain-text files between stages. Some text files
    are still read by the database route (e.g. `MaxFair_tinsts_1ptile`, `event_lin`).

## Typical run order

As far as the code shows it; the data passed from one step to the next is in parentheses.
The main database route is `BatchPostOFast` → `Events` → `BatchERGEEs` → `BatchReEvent` →
`CleanDatasets` → `StatsERGEEs_V02` → `DHGenerator` → `PostOpenFastSimple`.

1. Set the globals in `WAVEGEM.jl`, then run `SeaState.jl` per run and phase shift
   (OW3D input files).
2. OceanWave3D, outside Julia, then `ReadKinematics.m` (Octave/MATLAB, kept in
   `~/OW3D_Out/WAVEGEM/`, not in the repository), which writes `postOW3D/<probe>/` and
   `Decomposition/eta0`–`eta3` (see `library/README.md`).
3. `Decomposition.jl` per run (`eta_nln`, `eta_lin`, `sim_pars`, `Full.Elev`).
4. OpenFAST, outside Julia, driven by `Full.Elev` (`postOFAST/outD_`).
5. `BatchPostOFast.jl` (`OFastResp_<case>.db`: `inp_sea_state`, `fairten_extremes`, …).
   `PostOpenFast.jl` is the older per-run, text-file route (`RespStats`, `MaxFair_tinsts_1ptile`).
6. `Events.jl` (`CWEs_<case>.db`).
7. `BatchERGEEs.jl`, which runs `ERGEEs_V02.jl` for each CWE: the Gaussian regression of the
   event envelope into Gaussian elementary envelopes (GEEs) (per-event `ERGEEs_V02/` folders).
   `ERGEEs_V02.jl` reads the event from `event_lin` text files; which script currently writes
   them is not clear from `src/`, and its database read (line 72) is unfinished (see
   [Known issues](issues.md)).
8. `BatchReEvent.jl`: takes the regression parameters and builds the reconstruction
   hyper-groups (ReFoGWs) of each event, with their reconstruction errors
   (`ReEvent_<case>.db`, `.Elev` files for OpenFAST).
9. `BatchDatabases.jl`: one-off migration that fills the remaining `OFastResp` tables.
10. `CleanDatasets.jl` (`CleanDsets_<case>.db`, `TotStatsV02/P<fgee>/CleanDsets.db`).
11. `StatsERGEEs_V02.jl` (`ERGEEsStats.db`).
12. `DHGenerator.jl` (with `DHGen_IO.jl`, `DHGFunctions.jl`), or `HyperGroup_V02.jl`
    (`HG_<n>.Elev`, `DHG_<case>.db`).
13. OpenFAST of the DHG wave trains, outside Julia.
14. `PostOpenFastSimple.jl` or `PostOpenFastDHGs.jl` (`dhg_*` tables, `*_post.db`).
15. `PostDHGs.jl` or `PostDHGsSimple.jl` (validation figures).

Outside the main chain: the V01 text-file route (`StatsERGEEs.jl`, `HyperGroup.jl`,
`ReEvent*.jl`, `ERGEEs.jl`), the experimental-data scripts, and the OW3D
re-simulation loop (`EventRecreat` → `EventCorrect`, `HGRecreate` → `HGCorrect`), run by hand
with `correct` = 0, 1, 2, …

## Sea-state generation

### `SeaState.jl`
- **Purpose:** Module that builds a JONSWAP sea state (random-phase amplitudes, linear
  elevation η(t), phases) for one run and phase shift, and writes the wavemaker input for OW3D.
- **Inputs:** Globals from `WAVEGEM.jl` (`Hₛ, Tₚ, γ, Tₑ, fₛ, Ldom, d, run_id, phi_id, SSflags,
  SeaStateInp = (fₛ, Nₛ, Cr, Aid)`). Reads no files.
- **Outputs:** `library/<pdir>/<case>/<run>/RUN_INFO` and `<phi>/{eta_t, phi, u, …}`; OW3D
  input files via `write_ow3d_inp`; `eta_t.svg`, `spectral.svg` when plotting.
- **Depends on:** `WAVEGEM.jl`; `func/{wave_theory, signal_processing, jonswap, text_process, directories}.jl`.

## Decomposition and critical wave events

### `Decomposition.jl`
- **Purpose:** Module, one run per call. Reads the four π/2-shifted OW3D elevations
  (`eta0`–`eta3`), truncates them and applies the 3rd-order phase-shift decomposition
  (`decomp_3rd`) into 1st-, 2nd⁻-, 2nd⁺- and 3rd-order parts. Computes spectra, the Hilbert
  instantaneous frequency ωᴴ and events.
- **Inputs:** `WAVEGEM.jl` globals (`run_id`, `phi_id`, `tstart`, `tend`, `Dflags`, `DecSigs`);
  `<run>/Decomposition/eta0..eta3`.
- **Outputs:** In `<run>/Decomposition/`: `eta_nln`, `eta_lin`, `eta_lin_spec`, `sim_pars`,
  `SeaStateMetrics`, `Figures/`. The OpenFAST wave input `ExtElev/<case>/<d>/<run>/Full.Elev`.
- **Depends on:** `WAVEGEM.jl`; `func/{signal_processing, jonswap, peak_detect, directories, wave_theory, event_proc}.jl`.

### `Events.jl`
- **Purpose:** Module that loops `run_id ∈ 1:20` for one case. Decomposes each run, takes the
  times of the response extremes (fairlead tension, pitch, CoM or heave, chosen by `CET`) and
  cuts out the CWE around each with the 1st-order frequency band 0 < ωᴴ < 2ω̄. Computes wave
  heights, SIWEH groupiness, wave runs, JONSWAP-normalised energy and steepness, and `dt_crest`.
- **Inputs:** `WAVEGEM.jl` (`CET`, `Evflags`, `DecSigs`, …); `<run>/Decomposition/eta0..3`;
  `OFastResp_<case>.db` tables `fairten_extremes` (or the pitch/CoM/heave equivalents) and
  `inp_sea_state` (row `Wave1Elev1`).
- **Outputs:** `<…>/<FOWT>/CWEs/CWEs_<case>.db` (`time_histories`, `skipped`, `params_nln`,
  `params_lin`); per-event figures in `CWEs/<MaxFair|…>/EV_<run>_<ev>/`.
- **Depends on:** `WAVEGEM.jl`; `func/{signal_processing, jonswap, peak_detect, directories, wave_theory, event_proc, text_process, SQLiteQueries}.jl`.
- **Notes:** Events with fewer than two zero down-crossings, or whose window is cut by the
  start or end of the record, go to the `skipped` table.

### `ExtremeWaveStats.jl`
- **Purpose:** Module that decomposes one run, finds peaks above Hₛ/2, isolates and averages
  the largest ones (mean pulse, section correlation) and marks event limits from the ωᴴ band.
  A wave-only view of extreme-wave statistics, without OpenFAST.
- **Inputs:** `WAVEGEM.jl` globals; `<run>/Decomposition/eta0..3`.
- **Outputs:** None written; plots when plotting is on.
- **Notes:** Looks exploratory.

## OpenFAST post-processing

### `BatchPostOFast.jl`
- **Purpose:** Loops cases and their 20 runs. Fits the reference JONSWAP (Hm0, γ) to the
  `Wave1Elev` and `Wave1Elev1` spectra and stores sea-state descriptors (Goda Qp, bandwidth ν,
  …). Fits the distribution of fairlead-tension peaks, finds peaks above the 99th-percentile
  threshold and their CWE timing, and stores the extremes and statistics.
- **Inputs:** Globals `whichFOWT`, `d`, `flong`, `fgamma` (DNV γ and fcut = 5/Tₚ), `CET`,
  `NoRuns`, `cases`. Reads `<run>/<FOWT>/postOFAST/{outD_, dataHdr}` and
  `<run>/Decomposition/eta_nln`.
- **Outputs:** `library/SE/<case>/<d>/0/<FOWT>/OFastResp_<case>.db` (`inp_sea_state`,
  `thres_peaks_dist`, `fairten_extremes`, `ext_resp_stats`); case figures.
- **Depends on:** `func/{openfast, signal_processing, text_process, peak_detect, jonswap, event_proc, stat_process, directories, SQLiteQueries, wave_theory}.jl`.
- **Notes:** Database successor of `PostOpenFast.jl`.

### `PostOpenFast.jl`
- **Purpose:** Module for one run. Statistics of every OpenFAST response channel, an
  exponential fit to the peaks of the target response (`CET`), and peaks above the 99th
  percentile with their CWE start times (on the 1st-order elevation).
- **Inputs:** `WAVEGEM.jl` (`POFflags`, `CET`, `evID`, `GlobPaths`);
  `<run>/<FOWT>/postOFAST/{outD_, dataHdr}`, `<run>/Decomposition/eta_nln`.
- **Outputs:** In `postOFAST/`: `RespStats`, `MaxFair/StatMetrics`, `<case_str>_tinsts[_<n>ptile]`;
  appends to `<case>/<d>/0/<FOWT>/FpeakExpDist`; plots.
- **Notes:** Text-file route. Its outputs feed `BatchERGEEs`, `BatchReEvent`, `ReEventAlt`
  (`MaxFair_tinsts_1ptile`) and `BatchDatabases` (`RespStats`, `FpeakExpDist`).

## Event reconstruction (ERGEEs, ReFoGWs, hyper-groups)

### `BatchERGEEs.jl`
- **Purpose:** Loops the runs and events of a case and runs `ERGEEs_V02.jl` for each; reports
  the mean Runge–Kutta iteration count and how many events hit the 10⁴-iteration limit.
- **Inputs:** Globals `cases`, `whichFOWT`, `flong`; `…/postOFAST/<FOWT>/MaxFair_tinsts_1ptile`.
- **Outputs:** Via `ERGEEs_V02.jl`, the `ERGEEs_V02/` folder of each event.
- **Notes:** Sets `Main.evID`, `Main.Parent`, `Main.Decpath`, while `ERGEEs_V02.jl` reads
  `WAVEGEM.evID` and `GlobPaths` (its `Main.*` lines are commented out). Check that the pair
  still works together.

### `BatchReEvent.jl`
- **Purpose:** Batch version of `ReEvent`. Per case, run and event it reads the ERGEEs_V02
  parameters and the linear event, rebuilds the event as ReFoGWs (1-pass and 2-pass), measures
  reconstruction quality (NMSE, CCR, …) and peak intervals, stores them in a database and
  writes OpenFAST `.Elev` wave files.
- **Inputs:** Globals `cases`, `fcut = 17/32`, `CET`, `frec`, `fplots`, `fig_fmt`.
  Reads `Decomposition/{eta_nln, eta_lin}`, `postOFAST/{outD_, MaxFair_tinsts_1ptile}`,
  `EV<n>/{event_lin, ERGEEs_V02/{GEE_norm_pars, G_pars}}`.
- **Outputs:** `<case>/<d>/0/<FOWT>/V02/ReEvent_<case>.db` (`recon_stats*`, `GEE_*norm_pars`,
  `event_pars`, `MaxFair_99th`, `peak_interv*`); `ReEvent_V02/` figures;
  `ExtElev/…/EV<n>/{event, ReFoGWs, ReFoGWs_P1}.Elev`.
- **Notes:** Database replacement of `ReEvent.jl` and `ReEventAlt.jl`.

### `ERGEEs_V02.jl`
- **Purpose:** Current ERGEEs module: regresses the envelope of one CWE onto Gaussian
  elementary envelopes (two passes, Runge–Kutta in fictitious time), using `gausgress.jl` and
  the envelope and ωᴴ from `inst_freq_extra`. Exports the iteration count `Lᵢₜₑᵣ`.
- **Inputs:** `WAVEGEM.jl` (`evID`, `GlobPaths`, `ERGEEflags`, `ERGEEsInp`); `EV<n>/{event_lin, sim_pars}`.
- **Outputs:** `EV<n>/ERGEEs_V02/`: figures, `etaG`, `ReFoGWs`, `GEE_pars`, `GEE_norm_pars`, `G_pars`.
- **Notes:** Prepares a `select_stmt` on a `lin_elev` table with an undefined `db`: an
  unfinished switch to database input. It still reads `event_lin` from file.

### `ERGEEs.jl`
- **Purpose:** First version of ERGEEs (Gaussian elementary envelopes via `fugees.jl`; 1st and
  2nd pass): envelope amplitudes, durations, centre times, carrier frequency and phase, and the
  reconstructed ReFoGWs.
- **Outputs:** `EV<n>/ERGEEs/`: figures, `etaG`, `ReFoGWs`, `EWG_*`, `EWG_norm_pars`, `G_pars`.
- **Notes:** Superseded by `ERGEEs_V02.jl`; `ReEvent.jl`, `ReEventAlt.jl` and `HGRecreate.jl`
  still read its folder.

### `ERCEEs.jl`
- **Purpose:** Variant of `ERGEEs.jl` with cosine elementary envelopes (`cosgress.jl`).
- **Notes:** Experimental; writes into the same `ERGEEs/` folder.

### `ReEvent.jl`
- **Purpose:** Module that reconstructs one CWE from its ERGEEs parameters, with a choice of
  propagation (`Mprop`: 0 ReFoGWs, 1 DAM, 2 2AM, 3 a2AM), compares it with the original event
  and writes the reconstruction, including an OpenFAST version.
- **Inputs:** `WAVEGEM.jl` (`CET`, `evID`, `Mprop`, `ReEvflags`);
  `EV<n>/{event_lin, ev_pars, ERGEEs/{EWG_norm_pars, G_pars}}`.
- **Notes:** Single event, text files. Superseded by `BatchReEvent.jl`.

### `ReEventAlt.jl`
- **Purpose:** Batch (cases, runs, events) variant of `ReEvent.jl` with local settings instead
  of `WAVEGEM` globals; writes ReFoGWs reconstructions and `.Elev` files.
- **Notes:** Legacy text-file batch; `BatchReEvent.jl` is its database version.

### `EventRecreat.jl` and `EventCorrect.jl`
- **Purpose:** Recreate one CWE in OW3D. `EventRecreat.jl` takes the 1st-order event as the
  target at the focus point, propagates it back to the wavemaker and writes four π/2-shifted
  input elevations plus OW3D inputs. `EventCorrect.jl` performs one correction iteration:
  it decomposes the re-simulated elevations at x = 0, 100 and 1000 m, compares them with the
  target and writes corrected input amplitude and phase spectra.
- **Inputs:** Globals `run_id`, `evID`, `correct` (iteration), `Hₛ`, `Tₚ`; `EV<n>/{event, event_lin}`,
  `RCT/C<n>/` signals.
- **Outputs:** `RCT/{a_tgt, phi_tgt}`, `RCT/C<n>/{a_in, phi_in}`, OW3D inputs, figures.

### `HGRecreate.jl` and `HGCorrect.jl`
- **Purpose:** The same recreate/correct loop for a hyper-group or one of its wave groups
  (`fWG`, `WG`, `fHG`), built from the ERGEEs parameters. Amplitude correction at x = 500 m.
- **Notes:** Read the first-version `ERGEEs/` folder.

### `HyperGroup_V02.jl`
- **Purpose:** Generates a hyper-group from the databases: reads the cleaned data sets and
  the fitted distributions (GEV, Student-t, …), builds the joint P(ΔTₑᵥ, N̅) and samples a
  hyper-group conditionally.
- **Inputs:** `WAVEGEM.jl` (`HyperGroupInp`, `FOWT`), `fgee`;
  `library/SE/TotStatsV02/P<fgee>/{CleanDsets.db, ERGEEsStats.db}`.
- **Outputs:** Figures and `logfile.txt`; with `wout`, `ExtElev/<case>/HG_<n>.Elev` and its parameters.

### `HyperGroup.jl`
- **Purpose:** First version, using the text-file statistics of `StatsERGEEs.jl`.
- **Notes:** Superseded by `HyperGroup_V02.jl`.

## Statistics

### `CleanDatasets.jl`
- **Purpose:** For one case, removes outliers (IQR) from the GEE, CWE and Δt data sets of the
  ReEvent database, normalises the fairlead tension by its RMS reference and stores the clean
  sets. With `wtot` it combines the seven cases.
- **Inputs:** Globals `Hₛⱼ`, `Tₚⱼ`, `fgee` (1: first pass, 2: second pass, 12: both), `wtot`;
  `V02/ReEvent_<case>.db`, `OFastResp_<case>.db`.
- **Outputs:** `V02/P<fgee>/CleanDsets_<case>.db` and `TotStatsV02/P<fgee>/CleanDsets.db`
  (`samples`, `GEE_clean`, `CWE_clean`, `Dt_clean`, `Fmoor_clean`); figures.

### `StatsERGEEs_V02.jl`
- **Purpose:** Fits distributions from the clean databases: GEV for the normalised fairlead
  tension (and its 99th-percentile threshold), A̅ and max A̅; Student-t for the centre-time
  variables; other families for the remaining GEE and CWE variables. Also correlations and
  conditional envelope models.
- **Inputs:** Globals `Hₛⱼ`, `Tₚⱼ`, `fgee`, `wtot`, `fplot`; the `CleanDsets` databases.
- **Outputs:** `ERGEEsStats_<case>.db` or `TotStatsV02/P<fgee>/ERGEEsStats.db`
  (`distributions`, `GEV_Distros`, `TDist`, `Fmoor_quants`); figures.
- **Notes:** `DHGen_IO.jl` holds a hard-coded transcription of its fitted parameters.

### `StatsERGEEs.jl`
- **Purpose:** First version, from the text outputs of `PostOpenFast` and `ERGEEs`.
- **Notes:** Superseded by `StatsERGEEs_V02.jl`; its outputs are the inputs of `HyperGroup.jl`.

### `TemporalProcess.jl`
- **Purpose:** Timing of CWEs against the response, with Morlet wavelets: phase of the 1st-
  and 2nd-order components at the event, maximum wave height and tension; histograms and
  scatter plots.
- **Notes:** The run loop is set to `run_id ∈ 5:5` and the event loop to `evID ∈ 1:1`: an
  investigation in progress.

### `SamplingCompare.jl`
- **Purpose:** Compares sampling joint distributions through Gaussian copulas with binned
  conditional sampling. Exploratory; uses the first-version text statistics.

## DHG generation and validation

### `DHGenerator.jl`
- **Purpose:** Generates `Nᴰᴴᴳ` Design Hyper-Groups. Samples the centre times, amplitudes,
  durations, carrier frequencies and phases of the elementary envelopes, synthesises focused
  wave groups and keeps a DHG only if its normalised spectral energy is ≥ E̅₉₉ₜₕ and its
  normalised maximum steepness ≤ 1.
- **Inputs:** `DHGen_IO.jl`. No data files (`fsane` runs sanity checks).
- **Outputs:** With `wout`: `library/DHGs/1_OC4Semi/<case>/ExtElev/HG_<n>.Elev` and
  `DHG_<case>.db` (`time_histories`, `gees`, `stats`); figures with `fplot`.
- **Notes:** The current generator. `mpv` uses most probable values instead of random sampling.

### `DHGen_IO.jl`
- **Purpose:** Inputs of `DHGenerator.jl`: number of DHGs, flags, training-case tables
  (nominal and actual Hₛ, Tₚ, F₉₉ₜₕ, E̅₉₉ₜₕ), fitted distributions, interpolation
  coefficients and paths.
- **Notes:** The fitted parameters are hard-coded for the OC4 semi-sub.

### `DHGFunctions.jl`
- **Purpose:** Functions of the DHG generator: conditional samplers (`tcr_cond_samp`,
  `A_cond_samp`, `Tr_cond_samp`, `Omn_cond_samp`), JONSWAP, NewWave, spectral analysis,
  Gaussian envelopes, joint-pdf heat maps and database helpers. See the
  [function reference](api/DHGFunctions.md).
- **Notes:** Has its own copies of `dispersion` and the JONSWAP functions.

### `PostOpenFastSimple.jl`
- **Purpose:** Module that post-processes OpenFAST responses to a set of wave trains:
  `wt_type` 0 DHGs, 1 ReFoGWs, 2 ReFoGWs_P1; `screen` selects the DHG screening. Response and
  wave statistics, GEV fits, power laws, breaking criteria and the NewWave comparison.
- **Outputs:** `OFastResp_<case>[_NCDHGs|_ReFoGWs|_ReFoGWs_P1].db` (`dhg_nln_resp`,
  `dhg_lin_resp`); `TotStatsV02/P<fgee>/<set>_post.db`; `NewWave.Elev`; figures.

### `PostOpenFastDHGs.jl`
- **Purpose:** Older, DHG-only version of `PostOpenFastSimple.jl`, writing to
  `TotStats/<FOWT>/DHGs_post.db`.

### `PostDHGs.jl` and `PostDHGsSimple.jl`
- **Purpose:** Validation figures for the DHGs (conditioned vs non-conditioned): exceedance,
  efficiency, power-law coefficients, joint-pdf heat maps and CWE statistics, against the
  arrival rates of the long simulations. `PostDHGs.jl` covers the seven OC4 training cases
  (reads `TotStatsV02/P1`); `PostDHGsSimple.jl` generalises to several FOWTs and depths
  (reads `TotStats/<FOWT>`).

### `custom_plots.jl`
- **Purpose:** Plots the energy-based pre-screening efficiency of the DHGs per FOWT from
  hard-coded counts.

## Database utilities

### `BatchDatabases.jl`
- **Purpose:** One-off migration of text results into each case's `OFastResp_<case>.db`
  (`proc_stats`, `resp_stats`, `peak_exp_dist`), from `RespStats`, `FpeakExpDist` and the
  ReEvent database.

### `Organiser.jl`
- **Purpose:** Copies each run's `eta_nln` and `eta_lin` into
  `library/SE/All_SEs/{NLN,LIN}/<i>_Hs<H>m_Tp<T>s/RUN<n>`.

## Experimental data

### `DecompCustom.jl`
- **Purpose:** Decomposition of UCL flume wave-probe records (Ldom = 20 m, d = 1 m), event
  identification by the ωᴴ band, and calibration of the data on first use.
- **Inputs:** `library/UCL/Waves/<cfld>/{A00,A05,A10,A15}.txt`.

### `DecompFOWT.jl` and `ExpFOWTEvents.jl`
- **Purpose:** Decomposition and extreme-surge event extraction for the camera-marker signals
  of the FOWT model experiment (`library/UCL/…/cam/2024-10-10`). Which of the two is current
  is unclear.

### `SpCrtFcsd.jl` and `SpecCorrect.jl`
- **Purpose:** Corrected wavemaker input for the UCL flume: for a focused wave
  (`SpCrtFcsd.jl`, writes `EV1_FCSD_FR_CORR_1.fronts`) and for the random-wave case
  (`SpecCorrect.jl`, plots only).

### `OC5Exp.jl`
- **Purpose:** Compares the OC5 Phase II experimental mooring tension (load case 33) with an
  OpenFAST simulation: peaks normalised by RMS, spectrum against JONSWAP, exceedance.

### `IdentEvent.jl`
- **Purpose:** Finds and extracts the highest event in an external small-scale data set
  (`library/JFM/FULL/1.txt`).
- **Notes:** Uses absolute paths, so it only runs on the original machine.

## Configuration and other

### `WAVEGEM.jl`
- **Purpose:** Shared module of global inputs: sea-state and domain parameters, run
  identifiers, per-script flags and settings, FOWT natural periods and the `Wave` struct.
  Computes the derived time limits and `GlobPaths`. For `d == 200`, γ follows the DNV formula.
  See [Running the code](running.md).

### `Comparisons.jl`
- **Purpose:** Placeholder; contains only `include("SeaState.jl")`.
