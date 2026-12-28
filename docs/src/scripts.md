# Pipeline scripts

Every top-level script in `src/`, grouped by stage. Scripts are run with
`include("src/<Script>.jl")` from the repository root (see [Running the code](running.md)).
Paths use the pattern `library/SE/<case>/<d>/<run>/…`, where `<d>` is the depth folder
(`d100m`, `d200m`) and `<FOWT>` the model folder (e.g. `1_OC4Semi`). The validation pairs are in
the run group `<case>/<d>/validation/` (since 2026-12-21; `group = "validation"` in `WAVEGEM.jl`,
the OW3D output read from the depth level; `library/README.md`).

!!! note "One version of each script"
    Since 2026-12-10 each stage has one definitive script; the older text-file (V01) versions
    were retired to `sandbox/retired_src/` (see [Retired scripts](#Retired-scripts)). The
    former `_V02` scripts dropped the suffix (`ERGEEs.jl`, `StatsERGEEs.jl`, `HyperGroup.jl`).
    Since 2026-12-14 the calibration chain writes no version folders: per-case outputs go to
    `<case>/<d>/0/<FOWT>/<stage>/[P<fgee>]/` (e.g. `CleanDatasets/P1/`, `HyperGroupsResponse/`)
    and the statistics of all cases to `library/SE/TotStats/<FOWT>/<script>/[P<fgee>]/`
    (`stage_dir`, `totstats_dir` in `src/func/directories.jl`; since 2026-12-15 with the FOWT
    folder, e.g. `TotStats/1_OC4Semi/`). Figures go to the `figures/` sub-folder of the
    script's output folder (`fig_dir`). The validation chain writes
    `TotStats/<FOWT>/PostOFastValidation/`. `BatchERGEEs` writes to
    `CWEs/<case_str>/EV_<run>_<id>/ERGEEs/` in the case summary folder, one sub-folder per
    module.
    Some text files are still read by the database route (e.g. `MaxFair_tinsts_1ptile` from
    `PostOpenFast.jl`, `event_lin`).

## Typical run order

As far as the code shows it; the data passed from one step to the next is in parentheses.
The main database route is `BatchDecomposition` → OpenFAST (`ofpipe full`) →
`BatchPostOFast` → `Events` → `BatchERGEEs` → `BatchReEvent` → OpenFAST (ReFoGWs_P1) →
`PostOFastCalibration` (set `refogws_p1`, `fresp`) → `BatchCleanDatasets` → `AggregateCleanDBs` →
`BatchStatsERGEEs` → `FitDHGModel` → `CalibrationData` → `DHGenerator` → `PostOFastCalibration`.
DHG post-processing then follows two chains: the **calibration chain**
(`PostOFastCalibration` → `TotStats/<FOWT>/PostOFastCalibration/` → `PostSetsCalibration`) for FOWT 1 on the seven
calibration cases, and the **validation chain** (`PostOFastValidation` → `TotStats/<FOWT>/PostOFastValidation/` →
`PostSetsValidation`) for other FOWTs, depths and sea states.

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
   `MaxFair_tinsts_1ptile`) is no longer read by the route (2026-12-12); whether to retire it
   is decided after the baseline check (plan, phase 3, item 3).
6. `Events.jl` (`CWEs_<case>.db`).
7. `BatchERGEEs.jl`, which calls `ERGEEs.ergees_event` for each stored CWE of
   `CWEs_<case>.db`: the Gaussian regression of the event envelope into Gaussian elementary
   envelopes (GEEs) (`CWEs/<case_str>/EV_<run>_<id>/ERGEEs/` in the case summary folder).
8. `BatchReEvent.jl`, which calls `ReEvent.reevent_event` for each event of
   `ERGEEs_<case>.db`: the reconstruction hyper-groups (ReFoGWs, ReFoGWs_P1) with their
   errors (`CWEs/<CET label>/ReEvent_<case>.db`, `.Elev` files for OpenFAST).
9. OpenFAST on the ReFoGWs_P1 `.Elev` files, outside Julia (`ofpipe refogw --variant
   ReFoGWs_P1`, which writes `outD_EV<run_id>_<local_id>_ReFoGWs_P1` into
   `<FOWT>/HyperGroupsResponse/MaxFair/ReFoGWs_P1/`); `PostOFastCalibration.jl` with
   `sets = ("refogws_p1",)`, `fresp = true` (`refogws_p1_*` tables of
   `HyperGroupsResp_<case>.db`); its statistics (`fstats`) after step 11. The exact CWEs
   (`event.Elev`, the same record) run the same way as the benchmark of the reconstructions
   (`ofpipe cwe` → `cwe_iso/`, set `cwe_iso`;
   `~/OpenFAST_Simulations/cwe_iso_calibration.fish`); they are not needed by step 10.
   `StateSnapshots.jl` (any time after the OpenFAST runs of the sets) stores the state of the
   FOWT at the start and the peak of each run, and at the same instants in the long runs
   (`state_snapshots` of `HyperGroupsResp_<case>.db`).
10. `BatchCleanDatasets.jl` (`CleanDatasets/P<fgee>/CleanDsets_<case>.db`), then
    `AggregateCleanDBs.jl` (`TotStats/<FOWT>/AggregateCleanDBs/P<fgee>/CleanDsets.db`, plots).
11. `BatchStatsERGEEs.jl` (with `StatsERGEEs.jl`): `ERGEEsStats.db` of the pool, and per case
    `ERGEEsStats_<case>.db`, whose GEV of the CWE peaks the sets are compared with.
12. `FitDHGModel.jl` (with `DHGModel.jl`): the DHG parameter model (conditional models of the
    GEE parameters, marginals, most probable values, phase model; dependence statistics and fit
    metrics) in `TotStats/<FOWT>/FitDHGModel/P<fgee>/<variant>/DHGModel.db`, with `model.txt` and figures.
13. `CalibrationData.jl` (after `PostOFastCalibration` with `fstats` of the reconstructions):
    what the generator needs of the calibration cases in
    `TotStats/<FOWT>/CalibrationData/P<fgee>/CalibrationData.db`. Then `DHGenerator.jl` (with
    `DHGen_IO.jl`, `DHGFunctions.jl`; reads `DHGModel.db` and `CalibrationData.db`)
    (`DHG_<n>.Elev`, `DHG_<case>.db`).
14. OpenFAST of the DHG wave trains, outside Julia; the outputs go to
    `<FOWT>/HyperGroupsResponse/MaxFair/DHGs/` (unscreened) or `DHGs_E99/` (screened).
15. `PostOFastCalibration.jl` (calibration chain) or `PostOFastValidation.jl` (validation
    chain) (`dhg_*`, `dhg_e99_*` tables, `<Set>_post.db`).
16. `PostSetsCalibration.jl` (calibration chain: every set, the sets side by side, the
    reconstructions event by event, the generator check) or `PostSetsValidation.jl`
    (validation chain: every DHG set over each FOWT's validation pairs). `PostSetsCalibration` can run as soon as one set has its
    `<Set>_post.db`, e.g. the reconstructions after step 11.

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
  `group`, `cases`) and `WAVEGEM.case(Hₛ, Tₚ)` per case (γ, fcut, Tᵢ, tstart, tend, case names,
  paths); its own `runs`, `fforce`, `fplot` and an optional `cases` subset;
  `<run>/Decomposition/eta0..eta3` (OW3D output, at the depth level for every run group).
- **Outputs**, in the run group `group` (`""`: the depth level; `"validation"`:
  `<case>/<d>/validation/`, `plan.md` 4f): `<case>/<d>/[<group>/]0/Decomp_<case>.db`
  (`elev_decomp`, `comp_pars`, `spectra`, `provenance`, see Database tables); the OpenFAST wave
  input `~/OpenFAST_Simulations/ExtElev/<case>/<d>/[<group>/]<run>/Full.Elev` (time and `lin`
  of `elev_decomp`); `<case>/<d>/[<group>/]<run>/Decomposition/Figures/` (`fplot`). Stops
  before any work if a `Full.Elev` exists, unless `fforce`.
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
- **Purpose:** Module that loops over the runs of one case (`runs`: by default every run of
  `Decomp_<case>.db` with OpenFAST responses, since 2026-12-21). Reads each run's decomposition,
  takes the times of the response extremes (fairlead tension, pitch or heave, chosen by `CET`) and
  cuts out the CWE around each with the 1st-order frequency band 0 < ωᴴ < 2ω̄. Computes wave
  heights, SIWEH groupiness, wave runs, JONSWAP-normalised energy and steepness, and `dt_crest`.
- **Inputs:** `WAVEGEM.jl` (`CET`, `Evflags`, `group`, …); the case from `SingleRun.jl` (its
  `run_id` is not used); its own `runs` (`nothing`, or a subset such as `1:5`);
  `<case>/<d>/[<group>/]0/Decomp_<case>.db` (written by `BatchDecomposition.jl`; time from 0, as
  OpenFAST's; its `provenance` gives the runs); `OFastResp_<case>.db` tables `resp_stats` (the
  runs with responses, `read_resp_runs`), `resp_extremes` (rows of the `CET`'s label) and
  `inp_sea_state` (row `Wave1Elev1`).
- **Outputs:** `<…>/<FOWT>/CWEs/CWEs_<case>.db` (`time_histories`, `skipped`, `params_nln`,
  `params_lin`, all keyed by `(CET, run_id, local_id)`, `CET` the label of `func/cet.jl`);
  per-event figures in `CWEs/<MaxFair|…>/EV_<run>_<ev>/`. The stored `time` is relative to
  the extreme response (t = 0 at the response peak). The stored window is the CWE (the
  frequency band, `t_lb` to `t_ub`, duration `dT_ev`) padded by one up- and one
  down-crossing on each side.
- **Depends on:** `WAVEGEM.jl`, `SingleRun.jl`; `func/{signal_processing, jonswap, peak_detect, directories, wave_theory, event_proc, text_process, SQLiteQueries, cet}.jl`.
- **Notes:** Stops unless the settings of `WAVEGEM.jl` (`fcoff`, `fgamma`, FOWT) reproduce the
  decomposition (`check_decomp_provenance`, as `BatchPostOFast`). The runs are checked before
  `CWEs_<case>.db` is opened: a decomposed run without
  responses (LEF d200m runs 6–10) is skipped with a message, and a `runs` subset naming a run
  that is not decomposed or has no responses stops the script. Events with fewer than two zero
  down-crossings, or whose window is cut by the start or end of the record, go to the `skipped`
  table. ωᴴ and ω̄ come from the stored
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
- **Purpose:** Loops cases and their runs (every run of `Decomp_<case>.db`: 20 for the
  calibration cases, 5 or 10 for the validation cases). Fits the reference JONSWAP (Hm0, γ) to the
  `Wave1Elev` and `Wave1Elev1` spectra and stores sea-state descriptors (Goda Qp, bandwidth ν,
  …). Fits the distribution of the response peaks of the chosen `CET` (fairlead tension,
  pitch or heave; `func/cet.jl`), finds peaks above the 99th-percentile threshold of the
  CET's source (the empirical 99th percentile for every CET; the CET's `peak_fit`, Weibull
  for tension and the Rayleigh exceedance `RayleighExceedance` for pitch and heave, is fitted
  and stored alongside) and their CWE timing, and stores the extremes and
  statistics. Peaks are normalised by the rms; for pitch and heave the case mean is removed
  first (rms about the mean, stored as `resp_mean`), for fairlead tension it is kept.
- **Inputs:** `WAVEGEM.jl` (`whichFOWT`, `fₛ`, `Tₑ`, `g`, `CET`, `FOWT`, `Fᵢʳᵉᶠ`, `cases`)
  and `WAVEGEM.case(Hₛ, Tₚ)` per case (γ, fcut, case names, summary folder, run paths); its
  own `cases` (the calibration cases, or the commented validation lists by depth) and an
  optional `runs` subset. The SeaState band comes from Tₑ and fcut
  (`seastate_band`). Reads
  `<run>/0/postOFAST/<FOWT>/{outD_, dataHdr}` (written by `ofpipe full`) and the run's `nln`
  and `lin` from `<case>/<d>/0/Decomp_<case>.db`.
- **Outputs:** `library/SE/<case>/<d>/0/<FOWT>/OFastResp_<case>.db` (`inp_sea_state`,
  `resp_stats` (statistics of every OpenFAST channel per run, `resp_channel_stats`),
  `thres_peaks_dist` (Empirical and the CET's `peak_fit`), `resp_extremes`, `ext_resp_stats` with the
  threshold source and value used and `Np_diff`, the peaks between the two 99th
  percentiles, and the arrival rates (`cwe_rates`), the start-up transient left out of `Lr` and
  `Np_thr`); case figures (GR, `.svg` only, not displayed).
- **Notes on the CWEs:** peaks above the threshold with the same lower bound of the band on η₁ (`lin`)
  are one CWE, as `Events.jl` computes it. Warns if one lies in the transient.
- **Depends on:** `func/{openfast, signal_processing, text_process, peak_detect, jonswap, event_proc, stat_process, peak_dist, directories, SQLiteQueries, wave_theory, decomposition, cet}.jl`, `WAVEGEM.jl`.
- **Notes:** Database successor of `PostOpenFast.jl`. Stops for a run whose `outD_` is missing
  or whose `Wave1Elev1` does not match the stored linear elevation as SeaState processes it
  (`echo_check`: zero padding to OpenFAST's FFT length, band-pass, mean removed; to 2e-3 m over
  the whole record). On the LAE run 1 pilot the match is 6.7e-5 m. Stops at the start of a
  case if its `OFastResp` database has the schema from before 2026-12-11 (delete it), or if
  the settings of `WAVEGEM.jl` (`whichFOWT`, `fcoff`, `fgamma`) give another tstart, fcut or γ
  than the `provenance` of `Decomp_<case>.db` (so the calibration settings stop on a validation
  case and the validation settings on a calibration case). The channels are read from `outD_`
  by their `dataHdr` names; a missing one stops the run.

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
  by `(run_id, local_id)` and, per GEE, `(pass, n)`. Quick-look figures (GR, `.svg`), if
  `fsave`, in `CWEs/<CET label>/EV_<run>_<id>/ERGEEs/`; with `fsave` and `fdisp` false no
  figure is built. No text files.
- **Notes:** Both databases are opened once per case, with prepared statements for all
  events. It is the only writer of `ERGEEs_<case>.db`; a rerun replaces each event's rows.
  An event whose band holds no envelope peak stops the run with an `ArgumentError`.

### `BatchReEvent.jl`
- **Purpose:** Per case, for the critical event type `WAVEGEM.CET`, rebuilds every CWE that
  has an ERGEEs regression as hyper-groups of focused wave groups: from all GEEs (ReFoGWs)
  and from the 1st-pass GEEs (ReFoGWs_P1), by calling `ReEvent.reevent_event` (`src/ReEvent.jl`)
  per event, and stores them with their reconstruction errors.
- **Inputs:** `WAVEGEM.jl` (`fₛ`, `CET`, FOWT model) and `WAVEGEM.case(Hₛ, Tₚ)` per case
  (`fcut`, case names, paths); its own `cases`, `Nruns`, `fsave`, `fdisp`, `felev`.
  Reads `CWEs/CWEs_<case>.db` (the 1st-order elevation and band of each event) and
  `CWEs/<CET label>/ERGEEs_<case>.db` (`gee_pars_dim`; the event list from `cwe_pars`).
- **Outputs:** `CWEs/<CET label>/ReEvent_<case>.db` (`init_reevent_db`: `time_histories`,
  `recon_stats`); `.fronts` spectra (`resamp_FR`, `ReFoGWs_FR`, `ReFoGWs_P1_FR`) and, if
  `fsave`, figures in `CWEs/<CET label>/EV_<run>_<id>/ReEvent/`; with `felev`,
  `<OpenFAST>/ExtElev/<case>/<d>/<run>/<FOWT>/<CET label>/EV<local_id>/{event, ReFoGWs,
  ReFoGWs_P1}.Elev` (time from 0; the folder pattern ofpipe reads).
- **Notes:** The record lasts the next power of 2 of the stored window, sampled at `fₛ`, with
  the window centred (zeros outside). Errors over the band only. It is the only writer of
  `ReEvent_<case>.db`; a rerun replaces each event's rows. Run after `BatchERGEEs.jl`.

### `ReEvent.jl`
- **Purpose:** Module `ReEvent` with `reevent_event(tᵢ, ηᵢ, band, gees; fₛ, fcut, out_dir,
  fsave, fdisp)`, which builds each GEE's focused wave group as ERGEEs does (`fcsd_wg` on
  the spectrum of the Gaussian-windowed carrier) and sums them, and `recon_stats`
  (time and spectral NMSE, CCR and cosine similarity).
- **Inputs:** Arguments only (no globals, files or databases): the stored window and band of
  the CWE, and its GEEs as `gee_pars_dim` columns (`pass`, `t_c`, `T`, `A`, `omega_n`, `phi_n`).
- **Outputs:** A named tuple (record, ReFoGWs, ReFoGWs_P1, errors, spectra); figures
  (`passes`, `GEEs`, `reconstruction`) with `fsave`.

### `ERGEEs.jl`
- **Purpose:** Module `ERGEEs` (formerly `ERGEEs_V02.jl`) with `ergees_event(t, η, Tₚ,
  out_dir; inp, fcut, band, fsave, fdisp)`: regresses the envelope of one CWE onto Gaussian
  elementary envelopes (two passes, Runge–Kutta in fictitious time, `gausgress.jl`), with the
  envelope and ωᴴ from `inst_freq_extra`, and finds the carrier and phase of each focused wave
  group. Envelope peaks, the fit, NMSEᵤ and the Hilbert-angle fit are inside the `band`; the
  padded window serves the Hilbert transform and the filters. Returns the iteration counts,
  NMSEᵤ (all GEEs and 1st pass), the GEE parameters in physical units with the pass of
  each, and the event's ω̃, ϕ̃. `ergees_norm(res; Hₛ, Tₚ, g, T₀ᵉᵛ, T₀ᵍ, ΔTₑᵥ)` normalises them
  for `ERGEEs_<case>.db`.
- **Inputs:** Arguments only (no globals, files or databases): the event and its band, Tₚ,
  and the `WAVEGEM.jl` settings passed by the caller. `fcut` also sets `Tcut = 1/fcut`, the
  minimum GEE width kept by `regress_gauss_fun`. The event time must be relative to the
  extreme response, as `Events.jl` stores it (t[1] < 0 < t[end]); time from 0 (CWEs
  databases written before 2026-12-10) is refused. `tᶜ` uses this axis.
- **Outputs:** The returned named tuple; figures in `out_dir` with `fsave`. No text files.
- **Notes:** One event from the REPL: include `WAVEGEM.jl`, `ERGEEs.jl` and
  `func/SQLiteQueries.jl`, read the event with `read_lin_elev` and its band with
  `read_cwe_band`, take the settings from `cs = WAVEGEM.case(Hₛ, Tₚ)` (`inp =
  WAVEGEM.ergees_inp(cs)`, `fcut = cs.fcut`), then call `ERGEEs.ergees_event` (see
  `BatchERGEEs.jl` for the arguments).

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

### `DHGModel.jl`, `FitDHGModel.jl`
- **Purpose:** `module DHGModel`, the DHG parameter model (was a script, `HyperGroup.jl` before
  2026-12-15, `HyperGroup_V02.jl` before that), run by `FitDHGModel.jl`. Fits the conditional
  models the generator samples (`fit_models`, `func/cond_model.jl`; `methodology.md` §5.5–5.6):
  A̅ | t̅ᶜ_d Weibull with κ, λ each a constant plus two Gaussians; T̅_d | A̅ InverseGaussian, cubic;
  Ωₙ | T̅_d Gamma, its mean quadratic and its shape linear (§5.8); in equal-count bins of `nmin` GEEs, the parameters held beyond the
  fitted range. Two variants (`variant`, §5.12): `binned`, the curves through the bin fits;
  `direct`, the curves of A̅ | t̅ᶜ_d by maximum likelihood on all GEEs (one second Gaussian for
  κ and λ, its centre in a window, no narrower than a bin; `fit_conditional_gf_ml`) and
  Ωₙ | (T̅_d, t̅ᶜ_d), the mean and shape of Ωₙ | T̅_d times factors of t̅ᶜ_d
  (`ProductCondModel`, `fit_conditional_product`). Also the most probable values (`most_probable`), the lag of the elevation crest
  behind the response peak (`crest_lag`, §5.9), the phase model ϕₙ | u ~ VonMises(c − 2πΩ±u,
  κ(|u|)) of the distance u from the crest (`fit_phase_model`, `func/phase_model.jl`, §5.10),
  the checks of the models against the data (`dependence_table`, `fit_checks`, §5.11) and the
  figures (`model_figures`, `jpd_figures`, `phase_figures`). The location of the dominant group
  (§5.14) was fitted here (`dominant_location`, the `n = 1` GEEs) until 2026-12-16; it is now
  fitted by `StatsERGEEs` and copied by the driver. It generates no hyper-group:
  sampling is `DHGenerator`'s.
- **Inputs:** `WAVEGEM.jl` (`FOWT`); in the driver `fgee`, `nmin`, `variant`, `qΔ` (the
  window of the second Gaussian of the direct A̅ | t̅ᶜ_d from the spacing Δt̅ᶜ_d), `δw` (its
  sensitivity refits), `fplot`, `fjpd`, `fchecks`
  (the checks, a few minutes), `nboot`, `nrep`, `seed`;
  `library/SE/TotStats/<FOWT>/AggregateCleanDBs/P<fgee>/CleanDsets.db` and
  `TotStats/<FOWT>/StatsERGEEs/P<fgee>/ERGEEsStats.db` (marginals of t̅ᶜ_d, Δt̅ᶜ_d, the
  location of the dominant group, `tcd_dom`, and s, the scale of the intervals; the run stops
  without s); per case
  `CWEs/CWEs_<case>.db` (`params_lin` `dt_crest`), `OFastResp_<case>.db` (Tₚ) and the clean
  database of pass `fgee` (`event_flags`, the kept GEEs), for the crest lag and the phase model.
- **Outputs:** `TotStats/<FOWT>/FitDHGModel/P<fgee>/<variant>/DHGModel.db` (deleted and rewritten;
  `cond_models`, `cond_coefs`, `cond_bins`, `marginals`, `mpv`, `phase_model`, `phase_bands`,
  `dependence`, `fit_metrics`; `init_dhgmodel_db`), `model.txt` and GR `.svg` figures in
  `figures/` (`<model>_pars`, `<model>_jpd`, `<model>_bins` (the joint PDF with the bin
  boundaries), `A_tcd_joint`, with the direct variant `Omn_Td_jpd_x3` and `Omn_Td_factors`, the empirical joint PDFs, `t_phin_scat`, `phase_coherence` and `tcd_dom`). Until 2026-12-15 `logfile.txt`, `.pdf` + `.svg` in `DHGModel/`.

## Statistics

### `CleanDatasets.jl`, `BatchCleanDatasets.jl` and `AggregateCleanDBs.jl`
- **Purpose:** `CleanDatasets.jl` is `module CleanDatasets` with `clean_case`: for one case and
  pass, keeps an event if the OpenFAST run of its ReFoGWs_P1 reconstruction reaches the
  threshold of the extremes (`fcond`; with a `margin`), drops the GEEs and intervals of the
  other events, fences the GEEs of the kept events (1.5·IQR of T̅_d, t̅ᶜ_d and Ωₙ per case, a GEE
  outside any of them dropped as a whole; `iqr_fences`) and floors their intervals
  (Δt̅ᶜ ≥ 4·Tcut/Tₚ) (`methodology.md` §5.2; the GEE fences were in `StatsERGEEs` on 2026-12-16
  only). No I/O. `BatchCleanDatasets.jl`
  runs it on each case and pass and writes the results; `AggregateCleanDBs.jl` pools the cases
  and draws the box plots per case and the scatter plots (grey: all rows, red: kept).
- **Inputs:** `WAVEGEM.jl` (`CET`, which must be MaxFair, `Fᵢʳᵉᶠ` as `RefVar`, `cases`,
  `stats_path`) and `WAVEGEM.case`; the batch's own `cases`, `fgees`, `fcond` (default
  `false`; pass 2 never), `margin`, `iqr_k`, `recon_set`. Reads, in `<case>/<d>/0/<FOWT>/`,
  `CWEs/MaxFair/{ERGEEs, ReEvent}_<case>.db` (`read_ergees_datasets`), `OFastResp_<case>.db`
  (`resp_extremes`, `ext_resp_stats`, the reference sea state `Wave1Elev1`) and, with
  `fcond`, `HyperGroupsResponse/HyperGroupsResp_<case>.db` (`refogws_p1_nln_resp`).
- **Outputs:** `BatchCleanDatasets`: `CleanDatasets/P<fgee>/CleanDsets_<case>.db` (deleted and
  rewritten; `samples`, `conditioning`, `event_flags`, `CWE`, `Fmoor`, `recon`, `GEE`, `Dt`,
  all rows with `kept`). `AggregateCleanDBs`: `library/SE/TotStats/<FOWT>/AggregateCleanDBs/P<fgee>/`
  `CleanDsets.db` (rebuilt on every run, `case_id` in the keys) and `figures/box_*.pdf`, `sc_*.pdf`.
- **Notes:** Until 2026-12-14 a single script, which also fenced the event duration and the
  number of GEEs and fitted the dominant-GEE centre and preceding interval; the fits of the
  marginals are now only in `StatsERGEEs`.

### `StatsERGEEs.jl` and `BatchStatsERGEEs.jl`
- **Purpose:** `StatsERGEEs.jl` is `module StatsERGEEs` with `stats_dataset`: the marginal
  fits of one clean dataset (a case or the pool), no I/O. GEV of the normalised fairlead
  tension (its quantiles too), A̅ and max A̅; Student-t of t̅ᶜ_d; one family per GEE and event
  variable; the intervals Δt̅ᶜ, Δt̅ᶜ_d Weibull above their floors (MinPeakDist/Tₚ, /T₀ᵖ), the
  2-component Gaussian mixture of Δt̅ᶜ_d with its two regimes (Uniform, shifted Weibull), and
  Gamma and LogNormal of Δt̅ᶜ_d above its floor for comparison (`methodology.md` §4.2); for the
  pool, the location of the dominant group: t̅ᶜ_d of the GEE of each event closest to the
  response peak (`dominant_tcd`), within the 1.5·IQR fences once (`iqr_fences`), ~ Student-t
  (`tcd_dom`, §5.14; since 2026-12-16). Every variable but F̅ⁱ is fitted within its own 1.5·IQR
  fences (`iqr_k`), applied once to the sample of the dataset, all its fits on the same values
  (table `fences`; §5.2, since 2026-12-16), except those fenced upstream (`prefenced`: T̅_d,
  t̅ᶜ_d, Ωₙ, fenced per case by `CleanDatasets` since 2026-12-17; the batch stops if a clean
  database has no `iqr_k` in its `conditioning`). Pass 1 with `frp1` (since 2026-12-17, §5.15
  idea 1): also the wave metrics of the 1st-pass reconstructions (ReFoGWs_P1) of the kept events,
  unfenced, one family each (`RP1_FITS`: E̅ GEV; Sₘₐₓ, H₁/₃/Hₛ, Gₘₐₓ LogNormal; Hmax/Hₛ, GF_siweh
  Gamma), as the `<metric>_rp1` rows, read by `recon_p1_metrics` (`func/hgresp_io.jl`).
  With `fs` (since 2026-12-17, §5.15): s = Δt̅ᶜ_d/(T̅_d,i + T̅_d,i+1) of the pairs of GEEs adjacent
  in time in the kept events, both kept (`pair_s`, from all the GEE rows of those events and their
  kept flags), 1/√2 + Gamma within (1/√2, q₃ + 1.5·IQR] (row `s`; `S_FLOOR`), the interval of the
  generator.
  `stats_figures` builds the quick-look figures with the active backend.
  `BatchStatsERGEEs.jl` runs it per calibration case and on the pool, for both passes.
- **Inputs:** `WAVEGEM.jl` (`CET`, which must be MaxFair, T₀ᵖ, MinPeakDist through
  `ergees_inp`, `cases`, `stats_path`) and `WAVEGEM.case`; the batch's own `cases`, `fgees`,
  `fcases`, `fpool`, `fplot_case`, `fplot_pool`, `ftex`, `seed`, `iqr_k`, `prefenced`, `frp1`, `fs`; the `CleanDsets` databases
  (`<case>/<d>/0/<FOWT>/CleanDatasets/P<fgee>/` and `TotStats/<FOWT>/AggregateCleanDBs/P<fgee>/`, the
  Δt̅ᶜ floor from their `conditioning`); with `frp1`, per case `refogws_p1_lin_resp` of
  `HyperGroupsResponse/HyperGroupsResp_<case>.db` (`PostOFastCalibration`, `fresp`) and the pass-1
  GEEs of `CWEs/<CET>/ERGEEs_<case>.db` (the run stops if one is missing).
- **Outputs:** `<FOWT>/StatsERGEEs/P<fgee>/ERGEEsStats_<case>.db` and
  `TotStats/<FOWT>/StatsERGEEs/P<fgee>/ERGEEsStats.db` (deleted and rewritten; `distributions` with
  the `shift` of each fit, `GEV_Distros`, `TDist` (with `tcd_dom` in the pooled database), `fences`,
  `mixtures`, `Fmoor_quants`; pass 1 also the `<metric>_rp1` rows of `distributions`, `GEV_Distros` and
  `fences`); with `fs` the rows `s` of `distributions` and `fences`; GR `.svg` figures in `figures/` next to each database (`GEV_*`,
  `TDist_tcd`, `TDist_tcd_dom` for the pool, `GMM_Dtcd`, `fit_<variable>`), for the pool also PGFPlotsX
  `.tex`.
- **Notes:** Formerly `StatsERGEEs_V02.jl`; until 2026-12-15 one script of one case or of the
  pool (`wtot`). `FitDHGModel.jl` copies the marginals of t̅ᶜ_d, Δt̅ᶜ_d, `tcd_dom` and s of the pool into
  `DHGModel.db` (until 2026-12-15 `DHGen_IO.jl` held a hand-made transcription).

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
  wave groups and keeps a DHG only if its energy E̅ = H₁/₃²/Hₛ² > 1, its maximum local envelope
  steepness Sₘₐₓ ≤ `Sₘₐₓˡⁱᵐ` (0.5, a rule of thumb against breaking), its largest zero
  down-crossing wave Hmax ≤ Hrem = Hₛ√(ln N_w/2), the Rayleigh most probable maximum of the N_w
  waves of the long runs (since 2026-12-16), and, with `fscreen`, E̅ ≥ E̅₉₉ₜₕ; E̅ is normalised by
  the equivalent JONSWAP of the case (`spectral_parameters`, as `PostOFastCalibration`; until
  2026-12-15 by a NewWave, with S̅ ≤ 1). `methodology.md` §5.13. The GEEs are placed one at a
  time from the central one (`gee_place`, §5.15): A̅ and T̅_d from their quantiles, the interval
  s·(T̅_d,placed + T̅_d,new) with s from its marginal and the centre by a fixed point (`interval_model
  = :s`, since 2026-12-17; `:dtcd`, the marginal of Δt̅ᶜ_d), each pair resolved (`resolve_pairs =
  :all`; `:central`, the central GEE only); a DHG with a GEE envelope (±2T̅_d) cut by the record is
  rejected. It prints the candidates and those failing each condition.
- **Inputs:** `DHGen_IO.jl`; the case `case_id` of the FOWT `fowt` from the database of
  `data_role` (`data_db()`, schema of `init_calibdata_db`): `CalibrationData.db`,
  `ValidationData.db` or a hand-filled `CustomData.db` (reference sea state, cut-off, FOWT, Nw and
  Hrem, the E̅₉₉ₜₕ of the set `e99_source`; since 2026-12-21, before a hand-typed `CustomCase`
  for anything but a calibration case); `DHGModel.db` of `FitDHGModel.jl`, the variant `model_variant` (`read_dhg_model`: the
  conditional models, the marginals of t̅ᶜ_d, Δt̅ᶜ_d and s, the location of the dominant GEE
  `tcd_dom`, drawn truncated to the realisation (`methodology.md` §5.14), the most probable values, the crest lag
  tₗ, the phase model: ϕₙ sampled about c − 2πΩ±u with von Mises scatter of concentration
  κ(|u|), u = (tᶜ − tₗ)/Tₚ, `methodology.md` §5.10; until 2026-12-15 −π erf(e·wrap(u)),
  §5.9). `fsane` runs
  sanity checks: the generator's chain on 2¹⁶ draws against the model curves, and at the end of
  the run the phases of all the DHGs kept against the phase model's mean and 10–90 % band (with
  the share inside it, 80 % expected; figure `phase_phin`).
- **Outputs:** One folder per set (`DHGen_IO.set_folder`: `DHGs`, or `DHGs_E99` with `fscreen`;
  since 2026-12-16, before both in one). With `wout`:
  `library/DHGs/<fowt>/<set>/<case>/ExtElev/DHG_<n>.Elev` and `<set>/DHG_<case>.db`
  (`time_histories`, `gees`, `stats`), added to the DHGs already there; with `fofpipe` also a copy
  of each `.Elev` file where ofpipe reads it, `<ofpipe_root>/<case code>/d<depth>m/<ofpipe_wt>/<set>/`
  (`~/OpenFAST_Simulations/ExtElev/LEG/d100m/OC4Semi/DHGs/`, `ofpipe dhg LEG --wt 1 --dhg-type DHGs
  --set DHGs`; the run stops if that folder and the local `ExtElev/` hold different numbers of
  DHGs); figures with `fplot` in `<set>/<case>/`. Without `wout` nothing is written (no folder or
  database is created).
- **Notes:** The current generator. `mpv` uses most probable values instead of random sampling.
  With `DHGen_IO.jl` and `DHGFunctions.jl` a self-contained group: it includes nothing from
  `src/func` or `WAVEGEM.jl`, and runs with `DHGModel.db` and the case database alone.

### `DHGen_IO.jl`
- **Purpose:** Inputs of `DHGenerator.jl`: number of DHGs, flags, the case (`data_role`
  `:calibration`, `:validation` or `:custom`, `fowt`, `case_id`; the commands to create an empty
  `CustomData.db`), the screening (`Sₘₐₓˡⁱᵐ`, `e99_source`), the placement (`resolve_pairs`,
  `interval_model`), the set and paths (`set_folder`, `case_paths`, `ofpipe_dir`, `ofpipe_wt`
  from `fowt`), the paths of the case and model databases (`data_db()`, `model_db`).
- **Notes (2026-12-21):** `fcase`, `calib_case`, `calib_db` and the hand-typed `CustomCase`
  were replaced by `data_role`, `fowt`, `case_id` and `data_db()`; the folders were fixed to
  FOWT 1 until then.
- **Notes:** Until 2026-12-15 it also held the model coefficients, fitted ranges, MPVs and
  marginals, copied by hand from the log of `DHGModel.jl` (now in `DHGModel.db`), and the
  calibration-case tables (20-run medians of Hₛ, Tₚ, γ = 3.3, old thresholds, NewWave-scale
  E̅₉₉ₜₕ; now in `CalibrationData.db`), and the location of the dominant GEE, `t̅ᵈᵒᵐᵣ_Fit` =
  Normal(−0.089, 0.162) of the first `CleanDatasets.jl` (now `tcd_dom` of `DHGModel.db`).

### `CalibrationData.jl`
- **Purpose:** Gathers what `DHGenerator.jl` needs of the calibration cases into
  `TotStats/<FOWT>/CalibrationData/P<fgee>/CalibrationData.db` (`init_calibdata_db`): the FOWT,
  per case the reference sea state of the long runs (Hm0, Tp, γ of `Wave1Elev1`), cut-off,
  threshold and long runs, the waves of their linear elevation and Hrem (`read_wave_count`), and
  the power laws and E̅₉₉ₜₕ of the sets in `sets` that have a
  `<Set>_post.db`.
- **Inputs:** `WAVEGEM.jl`; `OFastResp_<case>.db` and `Decomp_<case>.db` of each calibration case;
  `TotStats/<FOWT>/PostOFastCalibration/P<fgee>/<Set>_post.db` (`E1_power_law`).
- **Outputs:** `CalibrationData.db`, deleted and rewritten on every run.

### `ValidationData.jl`
- **Purpose:** The counterpart of `CalibrationData.jl` for the validation pairs of the FOWT of
  `WAVEGEM.jl` (`validation_pairs`: FOWT 1 on LEF, LGJ, LIL; FOWTs 3 and 4 on LCF, LEF, LGJ, LIL):
  `TotStats/<FOWT>/ValidationData/ValidationData.db`, same schema (`init_calibdata_db`), read by
  `DHGenerator.jl` with `data_role = :validation`. The cut-off is that of the `provenance` of
  `Decomp_<case>.db`, not of the flags (which must still be the validation ones: the paths come
  from `WAVEGEM.case` with `group = "validation"`), the waves are counted over the runs of
  `OFastResp_<case>.db` only (`read_wave_count(…; runs)`), then scaled to `Nr_ref` = 20 runs
  before Hrem is computed (as the calibration cases; `methodology.md` §5.13). No energy
  thresholds yet.
- **Inputs:** `WAVEGEM.jl` (`whichFOWT`); `OFastResp_<case>.db` and `Decomp_<case>.db` of each pair.
- **Outputs:** `ValidationData.db`, deleted and rewritten on every run. *(2026-12-21)*

### `DHGFunctions.jl`
- **Purpose:** Every function of the DHG generator. Its own: the placement of the GEEs one at a
  time, the interval through s by a fixed point, with the resolution test of each pair
  (`gee_place`, `gee_pair_resolved`), a joint-pdf heat map without the dependence statistics and the writers
  of `DHG_<case>.db`. Copies of `src/func`: the conditional and phase models and their readers
  (`cond_samp`, `phase_samp`, `read_dhg_model`, `read_calibration_data`), the JONSWAP spectrum
  and normalisation (`spectrum`, `spectral_parameters`), spectral analysis, Gaussian envelopes
  and focused wave groups. See the [function reference](api/DHGFunctions.md).
- **Notes:** The copies keep the generator self-contained; `test/test_dhgen.jl` checks that each
  is the same code as its source (fix in `src/func`, then copy). Until 2026-12-15 several had
  drifted (`one_side_asp`, `spectral_analysis`, `max_wave_height`), and the generator included
  `func/cond_model.jl`, `func/phase_model.jl` and the SQLite files.

### `HyperGroupsResponse.jl`
- **Purpose:** `module HyperGroupsResponse`, the computation shared by the two chains
  (2026-12-14): the response and wave parameters of each OpenFAST run of an input wave train
  (`train_response`, `set_responses`; replaces `extreme_event_process`), normalised by the
  equivalent JONSWAP of the case (`spectral_parameters`), the NewWave of the case (`newwave`),
  the statistics of a set (`set_stats`: power law on the 1st-order energy, false positives and
  negatives, breaking counts, GEV fits of all trains and post-hoc screened at F̅ⁱ₉₉ₜₕ), the
  long-run GEV as stored by `StatsERGEEs` (`long_gev`) and the quick-look figures
  (`set_figures`, `train_figure`). `SET_INFO` lists the sets (`dhg`, `dhg_e99`, `refogws`,
  `refogws_p1`, and `cwe_iso`: the exact CWEs from rest, folder `cwe_iso/`, since 2026-12-19),
  their folders and file names. Reads no globals, files or databases; the
  file and database steps of the batch scripts are in `func/hgresp_io.jl`.

### `PostOFastCalibration.jl`
- **Purpose:** Calibration chain (formerly `PostOpenFastSimple.jl`; a module until 2026-12-14,
  now a batch script on `HyperGroupsResponse.jl`). Loops over the calibration cases (FOWT 1)
  and the sets of input wave trains: the reconstructions `refogws_p1`, `refogws`, their
  benchmark `cwe_iso` (the exact CWEs run from rest on the same record, `event.Elev`; since
  2026-12-19, `methodology.md` §5.4, §5.16), the DHGs
  `dhg` (unscreened) and `dhg_e99` (a-priori energy screening); the post-hoc screening at
  F̅ⁱ₉₉ₜₕ is a second GEV fit of every set. Two steps: `fresp` (OpenFAST outputs → responses
  database; for `refogws_p1` before `BatchCleanDatasets`) and `fstats` (statistics from the
  stored responses, compared with the per-case GEV of the CWE peaks of `StatsERGEEs`). With
  `fcorr` (and `fstats`), the correlations of the wave metrics of each train (E̅, Sₘₐₓ,
  Hmax/Hₛ, H₁/₃, GF_siweh, and Gₘₐₓ, s_min from its GEEs) with F̅ᵢ, and of all CWEs of the case
  as the reference (`resp_correlations`, since 2026-12-16).
- **Inputs:** `WAVEGEM.jl` (FOWT, Fᵢʳᵉᶠ, fₛ, Tₑ, CET, `stats_path`), `WAVEGEM.case` (fcut,
  paths); per case `OFastResp_<case>.db` (Hm0, Tp, γ of `Wave1Elev1`; threshold, `Nr`, `Lr` of
  `ext_resp_stats`), `<FOWT>/HyperGroupsResponse/MaxFair/` (`outD_NewWave`; `DHGs/`,
  `DHGs_E99/`: `outD_DHG<n>`; `ReFoGWs/`, `ReFoGWs_P1/`: `outD_EV<run_id>_<local_id>_<suffix>`;
  all written there by ofpipe),
  `StatsERGEEs/P<fgee>/ERGEEsStats_<case>.db` and `CleanDatasets/P<fgee>/CleanDsets_<case>.db`
  (`fstats`); `CWEs/CWEs_<case>.db` (`params_lin`), `CWEs/<CET>/ERGEEs_<case>.db` (`gee_pars`)
  and `library/DHGs/<FOWT>/<set>/DHG_<case>.db` (`gees`; `dhg_dir`) (`fcorr`). Its own `cases`,
  `sets`, `fresp`, `fstats`, `fnewwave`, `fgee`, `fcorr`, `fsave`, `dhg_dir`.
- **Outputs:** `<FOWT>/HyperGroupsResponse/HyperGroupsResp_<case>.db` (table pair per set,
  `newwave`), `MaxFair/NewWave.Elev`, `MaxFair/<set folder>/figures/` (`.svg`);
  `TotStats/<FOWT>/PostOFastCalibration/P<fgee>/<Set>_post.db` (`DHGs`, `DHGs_E99`, `ReFoGWs`,
  `ReFoGWs_P1`).

### `StateSnapshots.jl`
- **Purpose:** The state of the FOWT (surge, heave, pitch and their rates, raw; rates by central
  differences, `func/snapshots.jl`) at the start of each OpenFAST run of an input wave train and
  at its response peak, and at the same instants in the long runs (2026-12-19; `methodology.md`
  §5.16, last addition). Source `long`: per CWE, the state at its peak (`resp_extremes.t`) and at
  the instant at which the runs of its window (cwe_iso, ReFoGWs, ReFoGWs_P1) start from rest,
  t_peak + the first time of `record_grid` of the window (the grid `ReEvent.reevent_event` writes
  them on, so the alignment is exact). Sets (`cwe_iso`, `refogws_p1`, `refogws`, `dhg`,
  `dhg_e99`): t = 0 (rest, a check) and their own peak, the largest fairlead tension of the run
  (as `t_Fmax`). Needs no other step: the peaks come from the outputs; a set without outputs is
  skipped with a warning. LEH takes ≈ 3 min, mostly reading the long runs.
- **Inputs:** `WAVEGEM.jl` (FOWT, fₛ, CET = MaxFair, cases), `WAVEGEM.case` (paths); per case
  `OFastResp_<case>.db` (`resp_extremes`), `CWEs/CWEs_<case>.db` (`time_histories`: the windows),
  the long runs `<run>/0/postOFAST/<FOWT>/outD_`, `dataHdr`, and the set folders of
  `HyperGroupsResponse/MaxFair/` (`outD_*`, `dataHdr`). Its own `cases`, `sources`.
- **Outputs:** table `state_snapshots` of `HyperGroupsResponse/HyperGroupsResp_<case>.db`, the
  rows of each source replaced.
- **Depends on:** `WAVEGEM.jl`, `HyperGroupsResponse.jl` (`SET_INFO`, `set_files`);
  `func/{SQLiteQueries, cet, signal_processing, snapshots}.jl`.

### `PostOFastValidation.jl`
- **Purpose:** Validation chain (formerly `PostOpenFastDHGs.jl`; a module until 2026-12-14,
  now a batch script on `HyperGroupsResponse.jl`). The same steps for the DHG sets only (`dhg`;
  `dhg_e99` once a pair has a screened set). It runs for each FOWT of `fowts` (own Fᵢʳᵉᶠ, depth,
  response channel) and its validation pairs (`WAVEGEM.validation_pairs`; run group
  `validation`, fcut = 5/Tₚ, DNV γ, set by the script). The long-run GPD over F̅ⁱ₉₉ₜₕ is fitted
  here, to the CWE peaks of `resp_extremes` without the events `Events` skipped
  (`long_cwe_peaks`; `methodology.md` §5.3). `fcorr` writes the correlations: the DHG set's with
  the GEEs of its `DHG_<case>.db`, and the CWE reference without Gₘₐₓ and s_min (no ERGEEs).
- **Inputs:** per pair in `<case>/<depth>/validation/0/<FOWT>/`: `OFastResp_<case>.db` of the
  validation runs (`BatchPostOFast` with the empirical threshold), `CWEs/CWEs_<case>.db`
  (`Events`), and the OpenFAST outputs in `HyperGroupsResponse/MaxFair/DHGs/` (`DHGs_E99/`).
  Also `library/DHGs/<FOWT>/<set>/DHG_<case>.db` (`fcorr`).
- **Outputs:** `HyperGroupsResp_<case>.db` (`dhg_*`, `dhg_e99_*`, `newwave`); `TotStats/<FOWT>/
  PostOFastValidation/DHGs_post.db`, `DHGs_E99_post.db` (with `GPD_long_Fi_norm`,
  `resp_correlations`; `case_no` = the index among the FOWT's pairs); figures, including
  `cmpr_gpd_*`.

### `SetsSummary.jl` and `PostSetsCalibration.jl`
- **Purpose:** Summary of the responses to the sets of input wave trains over the calibration
  cases (replaces `PostDHGsCalibration.jl`, formerly `PostDHGs.jl`, on 2026-12-15).
  `SetsSummary.jl` is `module SetsSummary`, with no I/O. It holds:
  - for every set: the per-case table (`set_table`: GEV of the set against the long runs,
    Δμ, ΔQ₂, ΔF_NW, efficiency EL₀ and ELₜ, power law), `power_law_fits` (a against
    W·F̅ⁱ₉₉ₜₕ, b against ϵₛₛ) and their figures;
  - `cwe_table` and `cwe_figure`: the critical-event rates of the long runs;
  - `compare_figure`: the sets side by side; `fowts_figure`: one set over several FOWTs
    against Tₚ/T₀ₕ (`PostSetsValidation`);
  - for the reconstructions: `paired_recon`, `paired_summary` and `paired_figures` (F_P1
    against F_all and F_cwe, event by event, with the time of each peak); `recon_correlations` (the reconstruction
    metrics NMSE, CCR, CS and NMSEᵤ against the peak tension, `methodology.md` §5.4);
  - for the DHGs: `generator_check` (joint PDFs of the generated GEE parameters against the
    clean GEEs, Δt̅ᶜ_d; ϕₙ against the distance from the crest u with the phase model's mean and
    10–90 % band, and the share inside it; until 2026-12-16 −π erf(e·t̅)).

  `PostSetsCalibration.jl` loops over `sets` and skips a set without its `<Set>_post.db`.
- **Inputs:** `WAVEGEM.jl` (FOWT, T₀ᵖ, CET, `cases`, `stats_path`) and `WAVEGEM.case`; its own
  `sets`, `fgee`, `fpaired`, `freccorr`, `fgen`, `model_variant`, `fsave`, `fdisp`, `watch` (events to print in the paired
  comparison). It reads `TotStats/<FOWT>/PostOFastCalibration/P<fgee>/<Set>_post.db`, per case
  `ext_resp_stats` of `OFastResp_<case>.db`, `<set>_lin_resp` and `newwave` of
  `HyperGroupsResp_<case>.db`, `event_flags` of `CleanDatasets/P1/CleanDsets_<case>.db`
  (`fpaired`, `freccorr`), for `freccorr` also `recon_stats` of `ReEvent_<case>.db` and `cwe_pars`
  of `ERGEEs_<case>.db`, and for `fgen` `DHG_<case>.db` of each DHG set (`library/DHGs/<FOWT>/<Set>/`),
  the pooled `CleanDsets.db` and the phase model and crest lag of `DHGModel.db`.
- **Outputs:** `TotStats/<FOWT>/PostSetsCalibration/P<fgee>/`: `figures/<Set>/` (`box_set1`,
  `box_set2`, `Dmed_ess`, `efficiency`, `pl_coeffs`, `power_law`), `figures/` (`CWE_stats`,
  `compare_sets`, `paired_F`, `paired_ratios`, `paired_dt`), `figures/generator/<Set>/`; the
  tables `<Set>_summary.csv`, `paired_recon.csv`, `paired_summary.csv`,
  `recon_correlations.csv`. GR `.svg`.

### `PostSetsValidation.jl`
- **Purpose:** Summary of the responses to the DHG sets over the validation pairs of each FOWT
  (`WAVEGEM.validation_pairs`), on `SetsSummary` (2026-12-21; replaces `PostDHGsValidation.jl`).
  For each FOWT: the critical-event rates of the long runs, then for every set the per-pair
  table (`set_table`), box plots with the NewWave, and the set figures with the per-pair a, b of
  F̅ᵢ = aE̅₁ᵇ, then the sets side by side. It does not fit a and b over the pairs (`power_law_fits`, the
  `power_law` figure; the author's decision, 2026-12-21). It has no reconstructions and no generator
  check. The median of the long runs is that of the CWE peaks of the long-run GPD
  (`long_cwe_peaks`, `func/hgresp_io.jl`), because the validation chain has no `CleanDatasets`.
  It skips a set without its `<Set>_post.db` and warns about pairs that are not in it yet.
  With two FOWTs or more, it then draws each set over the FOWTs (`SetsSummary.fowts_figure`):
  Q₂ (set and long runs), ΔQ₂, ΔF_NW, Δσ, Δξ, EL₀, b and r(F̅ᵢ, E̅) (set and CWEs, from
  `resp_correlations`) against Tₚ/T₀ₕ, the distance from heave resonance (`methodology.md` §5.17).
- **Inputs:** `WAVEGEM.jl` (`FOWTs`, `FOWT_periods`, `FOWT_depths`, `domain_lengths`, `Fᵢʳᵉᶠ`,
  `validation_pairs`, CET, `stats_path`) and `WAVEGEM.case_setup` with the validation settings
  (`fcoff = false`, `fgamma = true`, `group = "validation"`, set by the script); its own `fowts`,
  `sets`, `fsave`, `fdisp`. It reads `TotStats/<FOWT>/PostOFastValidation/<Set>_post.db`, and
  per pair `ext_resp_stats` and `resp_extremes` of `OFastResp_<case>.db`, `skipped` of
  `CWEs_<case>.db`, and `<set>_lin_resp` and `newwave` of `HyperGroupsResp_<case>.db`.
- **Outputs:** `TotStats/<FOWT>/PostSetsValidation/`: `figures/<Set>/` (`box_set1`, `box_set2`,
  `Dmed_ess`, `efficiency`, `pl_coeffs`), `figures/` (`CWE_stats`, `compare_sets`),
  `<Set>_summary.csv` (with `Tp_T0h`, `r_set`, `r_cwe`); `TotStats/AllFOWTs/PostSetsValidation/`:
  `figures/FOWTs_<Set>.svg`, `FOWTs_<Set>_summary.csv`. GR `.svg`.

### `custom_plots.jl`
- **Purpose:** Plots the energy-based pre-screening efficiency of the DHGs per FOWT from
  hard-coded counts.

## Paper figures

### `PaperFigsPartI.jl`
- **Purpose:** The figures of the Part I paper (DHGs), as specified in the paper repo's
  `Part_I/claude_context/figures.md`. One function per figure, selected with `RUN` at the top. Data:
  FOWT 1, d100m, the calibration cases (paper cases 1–7), CET MaxFair; Fig. 17 also the validation
  sea states and FOWTs 3 and 4.
- **Usage:** `include("src/PaperFigsPartI.jl")` from the repo root. As in Part II, settings are
  constants at the top and `WAVEGEM.jl` is not used. The environment variable
  `WAVEGEM_PAPER_STAGE` sets another staging folder, to compare a rebuild with the staged figures
  (both scripts).
- **Inputs:** read only; listed per figure in its `source.txt`.
- **Outputs:** only `library/paper_figures/Part_I/<fig>/` (git-ignored): `<fig>.tex`, `<fig>.pdf`,
  `source.txt`, as Part II.
- **Depends on:** `HyperGroupsResponse.jl`, `StatsERGEEs.jl`, `DHGModel.jl`;
  `func/{paper_figs, SQLiteQueries}.jl`.
- **Notes:** Each figure stops if what it recomputes differs from the stored values.

### `PaperFigsPartII.jl`
- **Purpose:** The figures of the Part II paper (WaveGEn), as specified in the paper repo's
  `Part_II/claude_context/figures.md`. One function per figure (`fig02_DTev`, `fig07_GEEs_FWGs`,
  `fig08_recon_demo`, `fig04_tail_model`, …), selected with `RUN` at the top. Data: FOWT 1, d100m, the calibration cases (paper cases 1–7 = LAE …
  LEH), CET MaxFair; example event of Figs 2, 7, 8 `EVENT` (case 6, `EV_15_2`).
- **Usage:** `include("src/PaperFigsPartII.jl")` from the repo root. Settings are constants at
  the top (paths, `CASES`, `EVENT`, the column width, the colours `COLOURS`); it does not use
  `WAVEGEM.jl`, so the `group` setting there does not affect it.
- **Inputs:** read only: the per-case databases (`CWEs_<case>.db`, `OFastResp_<case>.db`,
  `Decomp_<case>.db`, …, listed per figure in its `source.txt`) and the paper's
  `figures/pgf_setup.tex` (copied once into the staging folder). Uses `instant_freq` and
  `cwe_bounds` of `func/event_proc.jl`, as `Events.jl`.
- **Outputs:** only the staging folder `library/paper_figures/Part_II/<fig>/` (git-ignored):
  `<fig>.tex` (colour definitions and the tikzpicture, PGFPlotsX), `<fig>.pdf` (compiled with
  `lualatex` in a standalone wrapper with the paper's preamble: 11pt, T1, pgfplots
  `compat=newest`, `pgf_setup.tex`) and `source.txt` (inputs, case/event, WAVEGEM commit, for
  the paper's `changelog.txt`). Never writes pipeline outputs or into the paper repo.
- **Notes:** Full-width figures are 360 pt wide (`\columnwidth` of elsarticle preprint 11pt).
  Each figure recomputes what it shows with the pipeline's own functions and stops if the result
  differs from the stored one (Fig. 2: the band of the event; Figs 7, 8: the stored
  reconstructions and NMSE_u; Fig. 4: the peak statistics of `thres_peaks_dist` and the GPD of
  `GPD_Distros`). Fig. 4a reads the 20 `outD_` records once (about 1 min) and caches the peaks
  over rms as `peaks_over_rms_<case>.csv` in its folder (`REREAD_RECORDS` reads them again, as does
  a cache without the number of peaks after the transient in its header).
  Shares `func/paper_figs.jl` with `PaperFigsPartI.jl`.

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
  `group` is the run group of the paths (`""`: the depth level, the calibration chain;
  `"validation"`: `<case>/<d>/validation/`, only with `fcoff = false`, `fgamma = true`), set by
  hand like the flags. See [Running the code](running.md).

### `SingleRun.jl`
- **Purpose:** Frontend of the single-run scripts: the selected case (Hₛ, Tₚ), `run_id` and
  `evID`, and what depends on them (`cs = WAVEGEM.case(…)`, `GlobInp0`, `GlobInp1`,
  `GlobPaths`, `tstart`, `tend`, `SeaStateInp`, `ERGEEsInp`; `DHGModelInp` until 2026-12-15). Batch scripts
  do not use it.

### `MoveRunGroups.jl`
- **Purpose:** One-off migration (`plan.md` 4f): moves the validation-only sea states into the
  run group `validation/`. In `library/SE/<case>/<d>/`: `0/` → `validation/0/`, and per run
  `<phi>/postOFAST/`, the `Decomposition/` items other than `eta0`–`eta3` and any other item but
  the phase folders and `RUN_INFO` → `validation/<run>/…`; everything under
  `~/OpenFAST_Simulations/ExtElev/<case>/<d>/` and, for the FOWTs of the depth only (`out/` has
  no depth level), under `out/<FOWT>/<case>/` → `…/validation/`. Run folders in `exclude_runs`
  stay (LIL d200m run 100).
- **Usage:** `julia --project=. src/MoveRunGroups.jl` (dry run, lists every move), `… run`
  (asks for "yes"), `… reverse <manifest>`. Checks before anything moves that no destination
  exists, every source does, nothing is listed twice and all is on one file system (renames,
  nothing copied).
- **Outputs:** the moved paths; a manifest `library/run_groups/manifest_<date-time>.tsv`
  (`source<TAB>destination`, appended after each move).
- **Notes:** Run on 2026-12-21: 189 moves (manifest `manifest_20261221_145038.tsv`). Same pattern
  as `ArchiveOutputs.jl`.

## Retired scripts

Moved to `sandbox/retired_src/` (git-ignored, local only) on 2026-12-10; they remain in the git
history (commit `209edc5` and earlier). Their relative `include` lines no longer resolve there.

- `ERGEEs.jl` (first version, `fugees.jl` elementary wave groups, `ERGEEs/` folders),
  `ERCEEs.jl` (cosine-envelope variant), `StatsERGEEs.jl` and `HyperGroup.jl` (V01 text-file
  statistics and hyper-group): superseded by the current `ERGEEs.jl`, `StatsERGEEs.jl` (with
  `BatchStatsERGEEs.jl`), `HyperGroup.jl` (renamed `DHGModel.jl` on 2026-12-15).
- `ReEvent.jl` (single event, with the propagation options `Mprop` = DAM, 2AM, a2AM) and
  `ReEventAlt.jl` (text-file batch): superseded by `BatchReEvent.jl`.
- `SamplingCompare.jl` (Gaussian copulas vs binned sampling, V01 statistics),
  `Organiser.jl` (copied `eta_nln`/`eta_lin` into `All_SEs/`), `Comparisons.jl` (placeholder).
- `PostDHGsCalibration.jl` (2026-12-15; in git up to the commit before it was retired):
  superseded by `PostSetsCalibration.jl` with `SetsSummary.jl`.
- `PostDHGsValidation.jl` (2026-12-21; in git up to the commit before it was retired):
  superseded by `PostSetsValidation.jl` with `SetsSummary.jl`. It had hard-coded case data of
  the old runs and read `DHG_<case>.db` from the pre-2026-12-16 folder.
