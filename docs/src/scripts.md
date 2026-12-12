# Pipeline scripts

Every top-level script in `src/`, grouped by stage. Scripts are run with
`include("src/<Script>.jl")` from the repository root (see [Running the code](running.md)).
Paths use the pattern `library/SE/<case>/<d>/<run>/…`, where `<d>` is the depth folder
(`d100m`, `d200m`) and `<FOWT>` the model folder (e.g. `1_OC4Semi`).

!!! note "One version of each script"
    Since 2026-12-10 each stage has one definitive script; the older text-file (V01) versions
    were retired to `sandbox/retired_src/` (see [Retired scripts](#Retired-scripts)). The
    former `_V02` scripts dropped the suffix (`ERGEEs.jl`, `StatsERGEEs.jl`, `HyperGroup.jl`),
    but their data folders keep their names for now (`ERGEEs_V02/`, `V02/`, `TotStatsV02/`).
    Exception: `BatchERGEEs` now writes to `CWEs/<case_str>/EV_<run>_<id>/ERGEEs/` in the case
    summary folder, one sub-folder per module.
    Some text files are still read by the database route (e.g. `MaxFair_tinsts_1ptile` from
    `PostOpenFast.jl`, `event_lin`).

## Typical run order

As far as the code shows it; the data passed from one step to the next is in parentheses.
The main database route is `BatchDecomposition` → OpenFAST (`ofpipe full`) →
`BatchPostOFast` → `Events` → `BatchERGEEs` → `BatchReEvent` → `CleanDatasets` →
`StatsERGEEs` → `HyperGroup` → `DHGenerator` → `PostOFastCalibration`.
DHG post-processing then follows two chains: the **calibration chain**
(`PostOFastCalibration` → `TotStatsV02/` → `PostDHGsCalibration`) for FOWT 1 on the seven
calibration cases, and the **validation chain** (`PostOFastValidation` → `TotStats/<FOWT>/` →
`PostDHGsValidation`) for other FOWTs, depths and sea states.

1. Set the settings in `WAVEGEM.jl` and the case and run in `SingleRun.jl`, then run
   `SeaState.jl` per run and phase shift
   (OW3D input files).
2. OceanWave3D, outside Julia, then `ReadKinematics.m` (Octave/MATLAB, kept in
   `~/OW3D_Out/WAVEGEM/`, not in the repository), which writes `postOW3D/<probe>/` and
   `Decomposition/eta0`–`eta3` (see `library/README.md`).
3. `BatchDecomposition.jl` for all runs of the selected cases (`Decomp_<case>.db`,
   `Full.Elev`). `Decomposition.jl` shows the plots of one run.
4. OpenFAST, outside Julia, driven by `Full.Elev`: `ofpipe full <case> --wt <n> --runs …`
   (`~/OpenFAST_Simulations/ofpipe`; `--gamma 3.3` for the calibration cases), which writes
   `postOFAST/<FOWT>/outD_`.
5. `BatchPostOFast.jl` (`OFastResp_<case>.db`: `inp_sea_state`, `resp_stats`,
   `resp_extremes`, …). `PostOpenFast.jl` (per run, text files: `RespStats`,
   `MaxFair_tinsts_1ptile`) is still needed, because `BatchReEvent` reads its
   `MaxFair_tinsts_1ptile`.
6. `Events.jl` (`CWEs_<case>.db`).
7. `BatchERGEEs.jl`, which calls `ERGEEs.ergees_event` for each stored CWE of
   `CWEs_<case>.db`: the Gaussian regression of the event envelope into Gaussian elementary
   envelopes (GEEs) (`CWEs/<case_str>/EV_<run>_<id>/ERGEEs/` in the case summary folder).
8. `BatchReEvent.jl`: takes the regression parameters and builds the reconstruction
   hyper-groups (ReFoGWs) of each event, with their reconstruction errors
   (`ReEvent_<case>.db`, `.Elev` files for OpenFAST).
9. `CleanDatasets.jl` (`CleanDsets_<case>.db`, `TotStatsV02/P<fgee>/CleanDsets.db`).
10. `StatsERGEEs.jl` (`ERGEEsStats.db`).
12. `HyperGroup.jl`: joint probability distributions and the surrogate models of the DHG
    parameters. Their coefficients are currently transcribed by hand into `DHGen_IO.jl`.
13. `DHGenerator.jl` (with `DHGen_IO.jl`, `DHGFunctions.jl`) (`HG_<n>.Elev`, `DHG_<case>.db`).
14. OpenFAST of the DHG wave trains, outside Julia.
15. `PostOFastCalibration.jl` (calibration chain) or `PostOFastValidation.jl` (validation
    chain) (`dhg_*` tables, `*_post.db`).
16. `PostDHGsCalibration.jl` or `PostDHGsValidation.jl` (validation figures).

Outside the main chain: the experimental-data scripts, and the OW3D
re-simulation loop (`EventRecreat` → `EventCorrect`, `HGRecreate` → `HGCorrect`), run by hand
with `correct` = 0, 1, 2, …

## Sea-state generation

### `SeaState.jl`
- **Purpose:** Module that builds a JONSWAP sea state (random-phase amplitudes, linear
  elevation η(t), phases) for one run and phase shift, and writes the wavemaker input for OW3D.
- **Inputs:** `SingleRun.jl` (case Hₛ, Tₚ and `run_id`; γ, d, fcut, Tᵢ, tₑ, paths,
  `SeaStateInp = (fₛ, Nₛ, Cr, Aid)`) and `WAVEGEM.jl` (`Tₑ`, `SSflags`, `phi_id`). Reads no files.
- **Outputs:** `library/<pdir>/<case>/<run>/RUN_INFO` and `<phi>/{eta_t, phi, u, …}`; OW3D
  input files via `write_ow3d_inp`; `eta_t.svg`, `spectral.svg` when plotting.
- **Depends on:** `WAVEGEM.jl`, `SingleRun.jl`; `func/{wave_theory, signal_processing, jonswap, text_process, directories}.jl`.

## Decomposition and critical wave events

### `BatchDecomposition.jl`
- **Purpose:** Script that decomposes every run (`runs`, default 1–20) of the listed cases:
  reads the four π/2-shifted OW3D elevations (`eta0`–`eta3`), truncates them to
  `decomp_lims` (from the time the slowest wave reaches the FOWT to the last sample of the
  record, both kept) and applies the 3rd-order phase-shift decomposition (`decompose_run` →
  `decomp_3rd`) into 1st-, 2nd⁻-, 2nd⁺- and 3rd-order parts.
- **Inputs:** `WAVEGEM.jl` (depth through `whichFOWT`, `fₛ`, `Tₑ`, `fcoff`, `fgamma`, `γ₀`,
  `cases`) and `WAVEGEM.case(Hₛ, Tₚ)` per case (γ, fcut, Tᵢ, tstart, tend, case names,
  paths); its own `runs`, `fforce`, `fplot` and an optional `cases` subset;
  `<run>/Decomposition/eta0..eta3`.
- **Outputs:** `<case>/<d>/0/Decomp_<case>.db` (`elev_decomp`, `comp_pars`, `spectra`,
  `provenance`, see Database tables); the OpenFAST wave input
  `~/OpenFAST_Simulations/ExtElev/<case>/<d>/<run>/Full.Elev` (time and `lin` of
  `elev_decomp`). Stops before any work if a `Full.Elev` exists, unless `fforce`.
- **Depends on:** `func/{signal_processing, jonswap, directories, calc_globals, wave_theory, event_proc, decomposition, SQLiteQueries}.jl`, `WAVEGEM.jl`.
- **Notes:** Records the git commit in `provenance` and warns if `src/` has uncommitted
  changes: commit before running. `Decomp_*.db` files are not tracked in git.

### `Decomposition.jl`
- **Purpose:** Module, one run per call: the same decomposition as `BatchDecomposition.jl`
  (`decompose_run`), with plots (peaks, spectra and PSDs of the components, comparison with
  the OW3D input, instantaneous-frequency events). Writes no data files.
- **Inputs:** `SingleRun.jl` (case, `run_id`, `tstart`, `tend`, paths); `WAVEGEM.jl`
  (`phi_id`, `Dflags`, `DecSigs`);
  `<run>/Decomposition/eta0..eta3`; `<run>/0/eta_t` for the input spectrum.
- **Outputs:** Figures in `<run>/Decomposition/Figures/` when plotting.
- **Depends on:** `WAVEGEM.jl`, `SingleRun.jl`; `func/{signal_processing, jonswap, peak_detect, directories, wave_theory, event_proc, decomposition}.jl`.

### `Events.jl`
- **Purpose:** Module that loops `run_id ∈ 1:20` for one case. Reads each run's decomposition,
  takes the times of the response extremes (fairlead tension, pitch or heave, chosen by `CET`) and
  cuts out the CWE around each with the 1st-order frequency band 0 < ωᴴ < 2ω̄. Computes wave
  heights, SIWEH groupiness, wave runs, JONSWAP-normalised energy and steepness, and `dt_crest`.
- **Inputs:** `WAVEGEM.jl` (`CET`, `Evflags`, …); the case from `SingleRun.jl` (its
  `run_id` is not used); `<case>/<d>/0/Decomp_<case>.db` (written by
  `BatchDecomposition.jl`; time from 0, as OpenFAST's); `OFastResp_<case>.db` tables `resp_extremes` (rows of the `CET`'s label) and
  `inp_sea_state` (row `Wave1Elev1`).
- **Outputs:** `<…>/<FOWT>/CWEs/CWEs_<case>.db` (`time_histories`, `skipped`, `params_nln`,
  `params_lin`, all keyed by `(CET, run_id, local_id)`, `CET` the label of `func/cet.jl`);
  per-event figures in `CWEs/<MaxFair|…>/EV_<run>_<ev>/`. The stored `time` is relative to
  the extreme response (t = 0 at the response peak). The stored window is the CWE (the
  frequency band, `t_lb` to `t_ub`, duration `dT_ev`) padded by one up- and one
  down-crossing on each side.
- **Depends on:** `WAVEGEM.jl`, `SingleRun.jl`; `func/{signal_processing, jonswap, peak_detect, directories, wave_theory, event_proc, text_process, SQLiteQueries, cet}.jl`.
- **Notes:** Events with fewer than two zero down-crossings, or whose window is cut by the
  start or end of the record, go to the `skipped` table. ωᴴ and ω̄ come from the stored
  linear elevation; fₚ (plot axis only) from the largest bin of the stored nonlinear spectrum,
  as `decomp_3rd` takes it.

### `ExtremeWaveStats.jl`
- **Purpose:** Module that decomposes one run, finds peaks above Hₛ/2, isolates and averages
  the largest ones (mean pulse, section correlation) and marks event limits from the ωᴴ band.
  A wave-only view of extreme-wave statistics, without OpenFAST.
- **Inputs:** `SingleRun.jl` (case, run, `tstart`, `tend`, paths), `WAVEGEM.jl`;
  `<run>/Decomposition/eta0..3`.
- **Outputs:** None written; plots when plotting is on.
- **Notes:** Looks exploratory.

## OpenFAST post-processing

### `BatchPostOFast.jl`
- **Purpose:** Loops cases and their 20 runs. Fits the reference JONSWAP (Hm0, γ) to the
  `Wave1Elev` and `Wave1Elev1` spectra and stores sea-state descriptors (Goda Qp, bandwidth ν,
  …). Fits the distribution of the response peaks of the chosen `CET` (fairlead tension,
  pitch or heave; `func/cet.jl`), finds peaks above the 99th-percentile threshold of the
  CET's source (Weibull by default) and their CWE timing, and stores the extremes and
  statistics. Peaks are normalised by the rms; for pitch and heave the case mean is removed
  first (rms about the mean, stored as `resp_mean`), for fairlead tension it is kept.
- **Inputs:** `WAVEGEM.jl` (`whichFOWT`, `fₛ`, `Tₑ`, `g`, `CET`, `FOWT`, `Fᵢʳᵉᶠ`, `cases`)
  and `WAVEGEM.case(Hₛ, Tₚ)` per case (γ, fcut, case names, summary folder, run paths); its
  own `NoRuns` and an optional `cases` subset. The SeaState band comes from Tₑ and fcut
  (`seastate_band`). Reads
  `<run>/0/postOFAST/<FOWT>/{outD_, dataHdr}` (written by `ofpipe full`) and the run's `nln`
  and `lin` from `<case>/<d>/0/Decomp_<case>.db`.
- **Outputs:** `library/SE/<case>/<d>/0/<FOWT>/OFastResp_<case>.db` (`inp_sea_state`,
  `resp_stats` (statistics of every OpenFAST channel per run, `resp_channel_stats`),
  `thres_peaks_dist` (Empirical and Weibull), `resp_extremes`, `ext_resp_stats` with the
  threshold source and value used and `Np_diff`, the peaks between the two 99th
  percentiles); case figures (GR, `.svg` only, not displayed).
- **Depends on:** `func/{openfast, signal_processing, text_process, peak_detect, jonswap, event_proc, stat_process, directories, SQLiteQueries, wave_theory, decomposition, cet}.jl`, `WAVEGEM.jl`.
- **Notes:** Database successor of `PostOpenFast.jl`. Stops for a run whose `outD_` is missing
  or whose `Wave1Elev1` does not match the stored linear elevation as SeaState processes it
  (`echo_check`: zero padding to OpenFAST's FFT length, band-pass, mean removed; to 2e-3 m over
  the whole record). On the LAE run 1 pilot the match is 6.7e-5 m. Stops at the start of a
  case if its `OFastResp` database has the schema from before 2026-12-11 (delete it).

### `PostOpenFast.jl`
- **Purpose:** Module for one run. Statistics of every OpenFAST response channel, an
  exponential fit to the peaks of the target response (`CET`), and peaks above the 99th
  percentile with their CWE start times (on the 1st-order elevation).
- **Inputs:** `WAVEGEM.jl` (`POFflags`, `CET`, `FOWT`); `SingleRun.jl` (`run_id`, `evID`,
  `GlobPaths`);
  `<run>/<FOWT>/postOFAST/{outD_, dataHdr}`, `<run>/Decomposition/eta_nln`.
- **Outputs:** In `postOFAST/`: `RespStats`, `MaxFair/StatMetrics`, `<case_str>_tinsts[_<n>ptile]`;
  appends to `<case>/<d>/0/<FOWT>/FpeakExpDist`; plots.
- **Notes:** Text-file route, kept because the main route still reads its outputs:
  `BatchReEvent` and `TemporalProcess` (`MaxFair_tinsts_1ptile`), see
  [Known issues](issues.md). Its `RespStats` come from `resp_channel_stats`
  (`func/openfast.jl`), as `BatchPostOFast`'s `resp_stats`.

## Event reconstruction (ERGEEs, ReFoGWs, hyper-groups)

### `BatchERGEEs.jl`
- **Purpose:** Loads `ERGEEs.jl` once and calls `ERGEEs.ergees_event` for every stored CWE of
  the selected cases and the CET `WAVEGEM.CET` (envelope peaks and fit inside the CWE band),
  then `ERGEEs.ergees_norm` for the normalised parameters; reports the mean Runge–Kutta
  iteration count and how many events hit the iteration limit.
- **Inputs:** Globals `cases` (a subset of `WAVEGEM.cases`), `Nruns`, `fsave`, `fdisp`;
  `WAVEGEM.jl` (FOWT and its natural periods, depth, `CET`, `g`) and, per case,
  `WAVEGEM.case` (paths, `fcut`) and `WAVEGEM.ergees_inp` (ERGEEs settings).
  Reads `<case>/<d>/0/<FOWT>/CWEs/CWEs_<case>.db` (event list per run with `query_table`,
  1st-order elevation `lin` with `read_lin_elev`, CWE limits with `read_cwe_band`; skipped
  events are not in `time_histories`) and, once per case, the reference sea state for the
  normalisation (Hm0 and Tp of the `Wave1Elev1` row of `inp_sea_state` in
  `OFastResp_<case>.db`, `read_sea_state`). The natural periods come from `cet_periods`
  (`func/cet.jl`).
- **Outputs:** `CWEs/<CET label>/ERGEEs_<case>.db` (`init_ergees_db`): `cwe_pars`,
  `gee_pars` (normalised), `gee_pars_dim` (physical units), the view `peak_intervals`, keyed
  by `(run_id, local_id)` and, per GEE, `(pass, n)`. Figures, if `fsave`, in
  `CWEs/<CET label>/EV_<run>_<id>/ERGEEs/`. No text files.
- **Notes:** Both databases are opened once per case, with prepared statements for all
  events. It is the only writer of `ERGEEs_<case>.db`; a rerun replaces each event's rows.
  An event whose band holds no envelope peak stops the run with an `ArgumentError`.

### `BatchReEvent.jl`
- **Purpose:** Per case, run and event it reads the ERGEEs parameters (`ERGEEs_V02/` folders)
  and the linear event, rebuilds the event as ReFoGWs (1-pass and 2-pass), measures
  reconstruction quality (NMSE, CCR, …) and peak intervals, stores them in a database and
  writes OpenFAST `.Elev` wave files.
- **Inputs:** `WAVEGEM.jl` (`g`, FOWT natural periods, `CET`, `fₛ`, FOWT model) and
  `WAVEGEM.case(Hₛ, Tₚ)` per case (fcut, case names, paths); its own `cases`, `frec`,
  `fplots`, `fsvfgs`, `fig_fmt`.
  Reads `Decomposition/{eta_nln, eta_lin}`, `postOFAST/{outD_, MaxFair_tinsts_1ptile}`,
  `EV<n>/{event_lin, ERGEEs_V02/{GEE_norm_pars, G_pars}}`.
- **Outputs:** `<case>/<d>/0/<FOWT>/V02/ReEvent_<case>.db` (`recon_stats*`, `GEE_*norm_pars`,
  `event_pars`, `MaxFair_99th`, `peak_interv*`); `ReEvent_V02/` figures;
  `ExtElev/…/EV<n>/{event, ReFoGWs, ReFoGWs_P1}.Elev`.
- **Notes:** Database replacement of the retired `ReEvent.jl` and `ReEventAlt.jl`. Not yet
  switched to the new ERGEEs outputs (`CWEs/<case_str>/EV_<run>_<id>/ERGEEs/`) and to the CWEs
  database for the event; it still reads the old run-folder `EV<n>/` data (plan, phase 3).

### `ERGEEs.jl`
- **Purpose:** Module `ERGEEs` (formerly `ERGEEs_V02.jl`) with one function,
  `ergees_event(t, η, Hₛ, Tₚ, out_dir; inp, fcut, frec, fsave, fdisp)`: regresses
  the envelope of one CWE onto Gaussian elementary envelopes (two passes, Runge–Kutta in
  fictitious time, `gausgress.jl`), with the envelope and ωᴴ from `inst_freq_extra`, finds
  the phase of each focused wave group and rebuilds the event (ReFoGWs). Returns the
  iteration counts `Lᵢₜₑᵣ`, `L²ᵢₜₑᵣ`, the envelope NMSE and the GEE parameters.
- **Inputs:** Arguments only (no globals, files or databases): the event, Hₛ and Tₚ for the
  normalisation, and the `WAVEGEM.jl` settings passed by the caller. `fcut` also sets
  `Tcut = 1/fcut`, the minimum GEE width kept by `regress_gauss_fun`. The event time must be
  relative to the extreme response, as `Events.jl` stores it (t[1] < 0 < t[end]); time from 0
  (CWEs databases written before 2026-12-10) is refused. `tᶜ`, `etaG` and `ReFoGWs` use this axis.
- **Outputs:** In `out_dir`: figures (with `fsave`), and with `frec` the text files `etaG`,
  `ReFoGWs`, `GEE_pars`, `GEE_norm_pars`, `G_pars`.
- **Notes:** One event from the REPL: include `WAVEGEM.jl`, `ERGEEs.jl` and
  `func/SQLiteQueries.jl`, read the event with `read_lin_elev`, take the settings from
  `cs = WAVEGEM.case(Hₛ, Tₚ)` (`inp = WAVEGEM.ergees_inp(cs)`, `fcut = cs.fcut`), then call
  `ERGEEs.ergees_event` (see `BatchERGEEs.jl` for the arguments).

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
- **Notes:** Read the `ERGEEs/` folders written by the retired first-version `ERGEEs.jl`.

### `HyperGroup.jl`
- **Purpose:** Module `HyperGroup` (formerly `HyperGroup_V02.jl`). Reads the cleaned data sets
  and the fitted distributions (GEV, Student-t, …), builds the joint probability distributions
  (e.g. P(ΔTₑᵥ, N̅)) and the surrogate models of the DHG parameters used by `DHGenerator`, and
  samples a hyper-group conditionally.
- **Inputs:** `SingleRun.jl` (`HyperGroupInp`, the case), `WAVEGEM.jl` (`FOWT`), `fgee`;
  `library/SE/TotStatsV02/P<fgee>/{CleanDsets.db, ERGEEsStats.db}`.
- **Outputs:** Figures and `logfile.txt`; with `wout`, `ExtElev/<case>/HG_<n>.Elev` and its parameters.

## Statistics

### `CleanDatasets.jl`
- **Purpose:** For one case, removes outliers (IQR) from the GEE, CWE and Δt data sets of the
  ReEvent database, normalises the fairlead tension by its RMS reference and stores the clean
  sets. With `wtot` it combines the seven cases.
- **Inputs:** `WAVEGEM.jl` (ρ, g, d, `CET`, which must be MaxFair, `Fᵢʳᵉᶠ` as `RefVar`,
  `cases`, `stats_path`) and `WAVEGEM.case`; its own `Hₛⱼ`, `Tₚⱼ`, `fgee` (1: first pass,
  2: second pass, 12: both), `wtot`. Reads `<case>/<d>/0/<FOWT>/V02/ReEvent_<case>.db` and
  `<case>/<d>/0/<FOWT>/OFastResp_<case>.db`.
- **Outputs:** `V02/P<fgee>/CleanDsets_<case>.db` and `TotStatsV02/P<fgee>/CleanDsets.db`
  (`samples`, `GEE_clean`, `CWE_clean`, `Dt_clean`, `Fmoor_clean`); figures.

### `StatsERGEEs.jl`
- **Purpose:** Fits distributions from the clean databases: GEV for the normalised fairlead
  tension (and its 99th-percentile threshold), A̅ and max A̅; Student-t for the centre-time
  variables; other families for the remaining GEE and CWE variables. Also correlations and
  conditional envelope models.
- **Inputs:** `WAVEGEM.jl` (FOWT natural periods, `CET`, which must be MaxFair, `Fᵢʳᵉᶠ` as
  `RefVar`, `stats_path`) and `WAVEGEM.case`; its own `Hₛⱼ`, `Tₚⱼ`, `Nbins`, `fgee`, `wtot`,
  `fplot`; the `CleanDsets` databases (in `<case>/<d>/0/<FOWT>/V02/P<fgee>/`).
- **Outputs:** `ERGEEsStats_<case>.db` or `TotStatsV02/P<fgee>/ERGEEsStats.db`
  (`distributions`, `GEV_Distros`, `TDist`, `Fmoor_quants`); figures.
- **Notes:** Formerly `StatsERGEEs_V02.jl`. `DHGen_IO.jl` holds a hard-coded transcription of
  its fitted parameters.

### `TemporalProcess.jl`
- **Purpose:** Timing of CWEs against the response, with Morlet wavelets: phase of the 1st-
  and 2nd-order components at the event, maximum wave height and tension; histograms and
  scatter plots.
- **Notes:** The run loop is set to `run_id ∈ 5:5` and the event loop to `evID ∈ 1:1`: an
  investigation in progress.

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
- **Purpose:** Inputs of `DHGenerator.jl`: number of DHGs, flags, calibration-case tables
  (nominal and actual Hₛ, Tₚ, F₉₉ₜₕ, E̅₉₉ₜₕ), fitted distributions, interpolation
  coefficients and paths.
- **Notes:** The fitted parameters are hard-coded for the OC4 semi-sub.

### `DHGFunctions.jl`
- **Purpose:** Functions of the DHG generator: conditional samplers (`tcr_cond_samp`,
  `A_cond_samp`, `Tr_cond_samp`, `Omn_cond_samp`), JONSWAP, NewWave, spectral analysis,
  Gaussian envelopes, joint-pdf heat maps and database helpers. See the
  [function reference](api/DHGFunctions.md).
- **Notes:** Has its own copies of `dispersion` and the JONSWAP functions.

### `PostOFastCalibration.jl`
- **Purpose:** Calibration chain (formerly `PostOpenFastSimple.jl`, `module PostOFastCalibration`).
  Post-processes OpenFAST responses of FOWT 1 on the calibration cases to a set of wave trains:
  `wt_type` 0 DHGs, 1 ReFoGWs, 2 ReFoGWs_P1; `screen` selects the DHG screening. Response and
  wave statistics, GEV fits, power laws, breaking criteria and the NewWave comparison.
- **Inputs:** `WAVEGEM.jl` (ρ, g, `whichFOWT`, d, `Fᵢʳᵉᶠ`, `cases`, `fₛ`, natural periods,
  `stats_path`) and `WAVEGEM.case` of the nominal case (γ, fcut, names, `CasePath`); its own
  `case_no`, case data (20-run median Hₛ/Tₚ, `case_F₉₉ₜₕ`), `wt_type`, `screen`, `fgee`,
  `fsave`.
- **Outputs:** `OFastResp_<case>[_NCDHGs|_ReFoGWs|_ReFoGWs_P1].db` (`dhg_nln_resp`,
  `dhg_lin_resp`); `TotStatsV02/P<fgee>/<set>_post.db`; `NewWave.Elev`; figures.

### `PostOFastValidation.jl`
- **Purpose:** Validation chain (formerly `PostOpenFastDHGs.jl`, `module PostOFastValidation`).
  Post-processes the OpenFAST responses to the DHGs for any FOWT and depth (`whichFOWT`,
  `depth`, 10 cases at d100m and 4 at d200m; fcut = 5/Tₚ, DNV γ), writing to
  `TotStats/<FOWT>/DHGs_post.db`.
- **Inputs:** `WAVEGEM.jl` (ρ, g, `fₛ`, `Tₑ`, `whichFOWT` and its depth, `Fᵢʳᵉᶠ`) and
  `WAVEGEM.case_setup` with the validation settings (`fcoff = false`, `fgamma = true`) for
  fcut, names and paths; its own `case_no`, case tables (20-run medians, `case_F₉₉ₜₕ`),
  `fgee`, `fsave`.

### `PostDHGsCalibration.jl` and `PostDHGsValidation.jl`
- **Purpose:** Validation figures for the DHGs (conditioned vs non-conditioned): exceedance,
  efficiency, power-law coefficients, joint-pdf heat maps and CWE statistics, against the
  arrival rates of the long simulations. `PostDHGsCalibration.jl` (formerly `PostDHGs.jl`)
  covers FOWT 1 on the seven calibration cases and reads `TotStatsV02/P1`;
  `PostDHGsValidation.jl` (formerly `PostDHGsSimple.jl`) covers several FOWTs and depths and
  reads `TotStats/<FOWT>`.
- **Inputs:** `PostDHGsValidation.jl`: `WAVEGEM.jl` (ρ, g, `fₛ`, `Tₑ`, `whichFOWT` and its
  depth, `T₀ₚ`, `Fᵢʳᵉᶠ`) and `WAVEGEM.case_setup` with the validation settings
  (`fcoff = false`, `fgamma = true`) for fcut, names and paths; its own case tables and
  flags. `PostDHGsCalibration.jl`: `WAVEGEM.jl` (FOWT 1 only; ρ, g, d, `Tₑ`, natural
  periods, `Fᵢʳᵉᶠ`, `cases`, `stats_path`) and `WAVEGEM.case` per case (γ, fcut, names,
  paths); its own case data (medians, thresholds, counts) and `conditioned`.

### `custom_plots.jl`
- **Purpose:** Plots the energy-based pre-screening efficiency of the DHGs per FOWT from
  hard-coded counts.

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
- **Purpose:** Shared module of settings that do not depend on the case: physics and
  domain, FOWT table (depth, natural periods, Fᵢʳᵉᶠ), calibration `cases`, flags, per-stage
  settings and the `Wave` struct. `WAVEGEM.case(Hₛ, Tₚ; run_id)` (`func/case_setup.jl`)
  gives the case-dependent quantities (γ: DNV formula with `fgamma` or for d = 200 m; fcut,
  Tᵢ, tₑ, tstart, tend, names, paths); `ergees_inp(cs)` the ERGEEs settings of a case.
  See [Running the code](running.md).

### `SingleRun.jl`
- **Purpose:** Frontend of the single-run scripts: the selected case (Hₛ, Tₚ), `run_id` and
  `evID`, and what depends on them (`cs = WAVEGEM.case(…)`, `GlobInp0`, `GlobInp1`,
  `GlobPaths`, `tstart`, `tend`, `SeaStateInp`, `ERGEEsInp`, `HyperGroupInp`). Batch scripts
  do not use it.

## Retired scripts

Moved to `sandbox/retired_src/` (git-ignored, local only) on 2026-12-10; they remain in the git
history (commit `209edc5` and earlier). Their relative `include` lines no longer resolve there.

- `ERGEEs.jl` (first version, `fugees.jl` elementary wave groups, `ERGEEs/` folders),
  `ERCEEs.jl` (cosine-envelope variant), `StatsERGEEs.jl` and `HyperGroup.jl` (V01 text-file
  statistics and hyper-group): superseded by the current `ERGEEs.jl`, `StatsERGEEs.jl`,
  `HyperGroup.jl`.
- `ReEvent.jl` (single event, with the propagation options `Mprop` = DAM, 2AM, a2AM) and
  `ReEventAlt.jl` (text-file batch): superseded by `BatchReEvent.jl`.
- `SamplingCompare.jl` (Gaussian copulas vs binned sampling, V01 statistics),
  `Organiser.jl` (copied `eta_nln`/`eta_lin` into `All_SEs/`), `Comparisons.jl` (placeholder).
