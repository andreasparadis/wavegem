# Plan: tidy-up, restructuring and main-route fixes

Drafted 2026-12-10 from a survey of the code and `library/`. Work through the phases in order;
each phase ends in a state that runs and is committed on its own. Move settled choices to
`docs/decisions.md`.

This file holds **open work only**. When an item is done, tick it, then move it (with its
results and checks) to the end of `docs/plan-archive.md` under a dated heading, leaving at most
a one-line pointer here if later items refer to it. Completed work up to 2026-12-19 (phases 1
and 2, phase 3 steps A–G, R1, R2, most of R3, items 1, 4, 5, 7, and the analyses recorded
under H) is in `plan-archive.md`; read it only when asked.

## Facts the plan rests on

*(As surveyed on 2026-12-10; some are changed by the work since, see `plan-archive.md`.)*

- Versioned paths are hard-coded as strings in about 15 scripts (`"V02"`, `"V01"`,
  `"TotStats"`, `"TotStatsV02"`, `"ERGEEs_V02"`, `"ReEvent_V02"`), plus `src/func/directories.jl`.
- On disk (`library/SE`, 77 GB): `V01/` (7) and `V02/` (18) folders under `<case>/d100m/0/<FOWT>/`;
  per-event `ERGEEs/` (1081) next to `ERGEEs_V02/` (1003), and `ReEvent/` (141) next to
  `ReEvent_V02/` (140), inside the run folders. Git tracks 129 databases; 14 files under
  `TotStats*` and 42 under `V01/`/`V02/`.
- `TotStats/` is **not** simply V01: it holds per-FOWT folders (`1_OC4Semi`, `3_…`, `4_…`)
  used by the multi-FOWT post-processing (`PostOpenFastDHGs` → `PostDHGsSimple`, now the
  validation chain; corrected 2026-12-10).
  `TotStatsV02/` holds the calibration statistics (`P1`, `P2`, `P12`, `P1_Dirty`, `HyperGroup`).
- Calibration vs validation is a property of a **(case, FOWT)** pair, not of a case folder:
  `LAE/d100m` is one OW3D sea state used by FOWT 1 (calibration) and FOWT 2 (validation). Cases on
  disk: FOWT 1 at d100m: LAE LAF LCF LCG LCH LEF LEG LEH LGJ LIL; FOWT 2 at d100m: the 7 calibration
  cases; FOWTs 3 and 4 at d200m: LCF LEF LGJ LIL.
- Case lists are hard-coded in about 12 scripts (`cases = [5.0 8.0; …]`); `DHGen_IO.jl` has
  `fcase` ("validation of training case?").

## Phase 3: fix the issues on the main route

Main route: `Decomposition` → `ofpipe full` (OpenFAST, `~/OpenFAST_Simulations/ofpipe`) →
`BatchPostOFast` → `Events` → `BatchERGEEs` (+ `ERGEEs`) → `BatchReEvent` → `CleanDatasets` →
`StatsERGEEs` → `DHGModel` (was `HyperGroup`) → `DHGenerator` → `PostOFastCalibration`.

**0. Redo the decomposition and the OpenFAST runs** *(decided 2026-12-10)*. Done for the 7
calibration cases, FOWT 1, d100m (steps A–G, archived). Open: FOWT 2 (same d100m `Full.Elev`
files) and FOWTs 3, 4 at d200m used decompositions made with the same `decomp_3rd` bugs.

- Text readers of the old decomposition files still to switch to `Decomp_<case>.db` (off the
  route): `TemporalProcess`, `SpecCorrect`, `SpCrtFcsd`, `DecompCustom`, `PostOpenFast`. Their
  old files are archived.
- **F. Peak fits** (`methodology.md` §1.1, §1.2; LAE pilot comparison in `plan-archive.md`):
  - [ ] Compare the families on the 7 cases (descriptive now; for the tail modelling).
    Script: `sandbox/peak_fits.jl` (git-ignored, local only; LAE paths).
- [ ] **R. Settings frontend and stage functions** *(added 2026-12-11)*. R1, R2 done (archived).
  - [ ] **R3. One pattern per stage, as `ERGEEs`:** `<Stage>.jl` is a module with a function
    taking data and settings as arguments (no globals, nothing runs on include);
    `Batch<Stage>.jl` reads the settings, loops over cases, runs and events, does the
    database and file I/O and calls the function. One run or event: call the function from
    the REPL with `case_setup(...)`.

    | Stage | Function | Unit |
    |---|---|---|
    | Decomposition | `decompose_run` (exists) | run |
    | PostOFast | `run_response` (read, echo check, transient clip); `case_thresholds` (statistics, fit, threshold) | run / case |
    | Events | `cwe_event` (bounds, window, parameters); the run loop moves to a new `BatchEvents.jl` | event |
    | ERGEEs | `ergees_event` (exists) | event |
    | ReEvent | `reevent_event` (exists, 2026-12-12) | event |
    | CleanDatasets, StatsERGEEs | `clean_case` (done 2026-12-14), `stats_dataset` (done 2026-12-15) | case / pool |
    | DHGModel (was HyperGroup), DHGenerator | `fit_models` + `FitDHGModel` (done 2026-12-15); `DHGenerator` reads `DHGModel.db`, still a script | model |

    Still to convert: PostOFast, Events. (`DHGenerator` stays a script, author's decision
    2026-12-16.)
    - [ ] **The validation chain** *(order agreed 2026-12-20; the validation scripts stay
      dedicated, the flags of `WAVEGEM.jl` set by hand, run groups later: 4f)*. Validation pairs:
      FOWT 1 on LEF, LGJ, LIL (d100m); FOWTs 3, 4 on LCF, LEF, LGJ, LIL (d200m); decompositions done
      2026-12-18 (LCF d200m `Full.Elev` rewritten 2026-12-20); `ofpipe full` runs 1–5 of every
      pair done (2026-12-21; LEF d200m has 10 decomposed runs, 1–5 run).
      FOWT 1 on the 7 calibration cases stays out of the validation runs (overlap, `issues.md`).
      1. [x] `BatchPostOFast` ready for the validation cases (2026-12-20, `decisions.md`): runs from
         `Decomp_<case>.db`, settings checked against its provenance, channels by name. 2026-12-21:
         the echo check warns on these runs (template SeaState cut-offs, not 5/Tₚ; runs kept, the
         check now a warning, `ofpipe --fcut` from now on: `decisions.md`). Run (2026-12-21,
         runs 1–5, MaxFair, empirical threshold) on FOWTs 3 and 4 (d200m) and FOWT 1 (d100m);
         `OFastResp_<case>.db`:

         | FOWT | case | threshold [kN] | Np_thr | Np_99th | Ncwe | r_cwe [1/s] |
         |---|---|---|---|---|---|---|
         | 3 | LCF | 1419.0 | 5469 | 56 | 39 | 0.001018 |
         | 3 | LEF | 1437.4 | 5241 | 54 | 45 | 0.001164 |
         | 3 | LGJ | 2157.0 | 3666 | 38 | 27 | 0.000694 |
         | 3 | LIL | 2599.8 | 3118 | 32 | 31 | 0.000793 |
         | 4 | LCF | 2722.0 | 6368 | 67 | 30 | 0.000796 |
         | 4 | LEF | 2665.8 | 6838 | 76 | 43 | 0.001131 † |
         | 4 | LGJ | 2885.1 | 6022 | 63 | 37 | 0.000967 |
         | 4 | LIL | 3041.2 | 5672 | 60 | 46 | 0.001197 |
         | 1 | LEF | 991.7 | 4786 | 49 | 42 | 0.001077 |
         | 1 | LGJ | 1777.9 | 3403 | 35 | 30 | 0.000766 |
         | 1 | LIL | 2311.4 | 2944 | 30 | 30 | 0.000763 |

         Np_thr and r_cwe of the rerun of 2026-12-28, the start-up transient left out (first 128 s of
         each run, 256 s for FOWT 4; `methodology.md` §1.8); the other columns are as on 2026-12-21.
         † One of the 43 CWEs, `EV_2_10`, peaks in the transient and still counts in Np_99th, Ncwe
         and r_cwe (`issues.md`, not fixed).

      2. [ ] DHG sets of the validation pairs. `DHGenerator`'s custom case (`fcase = false`,
         `DHGen_IO.CustomCase`) is typed by hand (Hₛ, Tₚ, γ, T₀ₛ, T₀ₚ, d, `Nw`; the current values
         an old LIL d100m entry with the 20-run median Hₛ), and `fowt_dir`/`ofpipe_wt` are fixed
         to FOWT 1 (`library/DHGs/1_OC4Semi`, `OC4Semi`). A counterpart of `CalibrationData`
         reading the reference sea state, cut-off and `Nw` of each validation pair from its
         `OFastResp_<case>.db` and the FOWT from `WAVEGEM.jl`; `DHGenerator` reads the case from
         it, with FOWT-aware folders. Then `ofpipe dhg --set …` into
         `<FOWT>/HyperGroupsResponse/MaxFair/DHGs/`, `DHGs_E99/` (the old `outD_HG<n>`, `HG_<n>.Elev`
         are regenerated, the old ones deleted: below).
         - [x] Code (2026-12-21, `decisions.md`): `ValidationData.jl` writes
           `TotStats/<FOWT>/ValidationData/ValidationData.db` (schema of `CalibrationData.db`);
           `DHGen_IO.data_role` (`:calibration`, `:validation`, `:custom` from a hand-filled
           `CustomData.db`), `fowt`, `case_id`; folders and `ofpipe_wt` from `fowt`.
           `ValidationData.db` written for FOWTs 1, 3, 4; dry runs on FOWT 3 LEF and LEG.
         - [ ] The DHG sets (author): per pair, `data_role = :validation`, `fowt`, `case_id`,
           `group = "validation"` in `WAVEGEM.jl`, then `ofpipe dhg <case> --wt <n> --set DHGs
           --group validation` (4f, moved 2026-12-21).
         - [x] The old `HG_<n>` files and DHG databases deleted (2026-12-21, the author): in
           `library/DHGs/` the FOWT 3 and 4 sets and the Python `DHGenerator/` (copies on the
           archive disk), and `library/HyperGroups/` (no copy); the validation `ExtElev` `HG_<n>`
           files are only in `archive_validation/`. `library/DHGs/1_OC4Semi/` is kept.
      3. [ ] `PostOFastValidation`: ~~a guard that skips FOWT 1 on the calibration cases~~ (done
         by the run group, 2026-12-21: it reads `validation/`, where FOWT 1 has no runs on them);
         the DHG metrics (`fcorr`, `DHG_<case>.db`) as the
         calibration script. Long-run reference (decided 2026-12-21, `methodology.md` §5.3 last
         addition): `Events` run first on the 11 validation pairs (the CWE metrics are wanted
         too; since 2026-12-21 it takes the runs from `Decomp_<case>.db`, those with responses,
         `decisions.md`: ready, with `group = "validation"` and the pair's FOWT and case in
         `WAVEGEM.jl`/`SingleRun.jl`); `PostOFastValidation` fits the GPD over F̅ⁱ₉₉ₜₕ to `resp_extremes`/Fᵢʳᵉᶠ − 1 of
         `OFastResp_<case>.db`, without the events of `skipped` of `CWEs_<case>.db` (the
         calibration sample). Not run since 2026-12-11.
         - [x] `Events` on the 11 pairs (the author, 2026-12-21).
         - [x] Code (2026-12-21, `decisions.md`): `long_cwe_peaks` + `gpd_summary` (`GPD_long_Fi_norm`,
           `cmpr_gpd` figures); `fcorr` with the DHGs' GEEs and the CWE reference without ERGEEs
           (Gₘₐₓ, s_min left out, the author's choice); the cases from `WAVEGEM.validation_pairs`
           (`case_no` the index among the FOWT's pairs); `sets = ("dhg",)`. Dry run on a scratch
           copy of FOWT 1 LEF.
         - [ ] Run on the pairs as their DHG sets finish (the author); the NewWave runs of the
           pairs (no `outD_NewWave` yet). `NewWave.Elev` is in
           `ExtElev/<case>/<d>/validation/<ext_name>/` since 2026-12-21 (`decisions.md`). It has
           been written for FOWT 1; for FOWTs 3 and 4 it is written by `PostOFastValidation` with
           `fnewwave` only.
      4. [ ] `PostSetsValidation.jl` on `SetsSummary` (as `PostSetsCalibration` without the
         reconstructions and the generator check); `PostDHGsValidation` and its hard-coded case
         data retired (`issues.md`).
         - [x] Code (2026-12-21, `docs/src/scripts.md`): one FOWT at a time over its pairs, the long-run
           median from `long_cwe_peaks` (no `CleanDatasets`), the set figures with the per-pair a, b
           and no fits of them over the pairs (the author, 2026-12-21: `power_law_fits` left
           out). Dry run (`fsave = false`) on FOWT 1. FOWTs 3 and 4 wait for their
           `DHGs_post.db`. The NewWave responses of all 11 pairs are stored (2026-12-21).
         - [x] `PostDHGsValidation.jl` retired to `sandbox/retired_src/` (2026-12-21; the
           `issues.md` entry about its hard-coded case data removed).
         - [x] The FOWTs side by side (2026-12-21, the author's request): `SetsSummary.fowts_figure`, every
           quantity and r(F̅ᵢ, E̅) against Tₚ/T₀ₕ (§5.17, heave resonance), into
           `TotStats/AllFOWTs/PostSetsValidation/`; drawn with two FOWTs or more (tested on a
           synthetic second FOWT).
         - [ ] Run it with `fsave` once FOWTs 3 and 4 have their `DHGs_post.db` (the author).
      5. [x] `test/test_ergees.jl` builds its case from fixed calibration settings (`case_setup`
         with `SETTINGS` merged with FOWT 1, d100m, `fcoff = true`, γ₀), no longer from the flags of
         `WAVEGEM.jl` (2026-12-21; the `issues.md` entry removed).
    - Pre-existing in `PostOFastCalibration`: `cases[whichFOWT]` and `actual[whichFOWT]` index
      the depth groups (d100m, d200m) and `case_F₉₉ₜₕ[whichFOWT]` the tuple (OC4, OC4_OG, IEA),
      so only FOWT 1 picks the right entries.
  - [ ] **R4. Old single-pass scripts** (`Decomposition.jl` plot viewer, `PostOpenFast.jl`):
    thin viewers calling the stage functions, or retired. To decide per script.
  - Checks: a converted stage must reproduce its outputs (databases table by table, text
    files byte by byte, on one case against the item-2 baseline); `test/runtests.jl` after
    each stage.
  - Docs: `context.md` ("How the code is run", the hidden-globals pitfall), a `decisions.md`
    entry, `scripts.md`; overlaps phase 4b/4c and phase 5 items 1 and 4.
- [x] **H.** `BatchERGEEs`, `BatchReEvent` and the steps after them done on the 7 cases
  (2026-12-15; `context.md`, "Current plan"). Per-case results and the analyses of the
  envelope fits, band timing, peak intervals, random-window control, `MinPeakDist`
  sensitivity and resonance test 1 are in `plan-archive.md` and `methodology.md` §3.1, §3.6,
  §4.1, §4.2. FOWT 2 and d200m (FOWTs 3, 4) are rerun later.
  - Open follow-ups from those analyses:
    - Two mixture components or one skewed distribution of Δtᶜ/T₀ᵖ: on LEH single skewed
      2-parameter fits (LogNormal, shifted Gamma) beat the 2-component mixture. Repeat on the
      pooled clean data; if it holds, a shifted Gamma could replace the mixture in
      `StatsERGEEs` (and its shift step).
    - Why the ≈ 15 s peak spacing is the same in seconds at Tₚ = 10 and 12 s (other fixed
      scales of the method: envelope low-pass fcut/2, GEE width bounds).
    - Band timing, untested reading: Tₚ = 8 s extremes more resonance-driven, Tₚ = 12 s more
      wave-frequency; test per event with `dt_crest` and `Hmax/Hs` (`params_lin`). Scaling
      with T₀ˢ itself needs FOWT 2.
    - Three events reach RK_Nτ = 10000 with good fits (LCF EV_4_2, LCG EV_7_7, LCH EV_15_2);
      worst NMSEᵤ₁ₚ events not checked for peak error.
    - Possible profiling: some events take ≈ 11 s (LEH EV_2_6); `regress_gauss_fun` calls
      `GC.gc()` on every call.
- [ ] **I. The isolated-CWE benchmark of the reconstructions** *(added 2026-12-19; the author's
  decision, current paper; `methodology.md` §5.16, last addition, and §5.4)*. The exact CWEs
  (`event.Elev` of `BatchReEvent`, the 1st-order elevation on the record of their reconstructions)
  run from rest, so that WaveGEn is judged against the same CWE run in the same way, and the
  isolation penalty (long run against from rest) is reported apart.
  - [x] Inputs: the 950 `event.Elev` files exist; checked by the author, used as they are (no taper).
  - [x] Set `cwe_iso` (folder `cwe_iso/`, `outD_EV<run>_<n>_cwe_iso`) in `SET_INFO`, `HGRESP_SETS`,
    `SetsSummary.SETS`; `ofpipe cwe` repointed to `cwe_iso/`; `~/OpenFAST_Simulations/cwe_iso_calibration.fish`
    (10 slots by default) *(2026-12-19)*.
  - [x] OpenFAST campaign (950 runs, the author, 2026-12-19).
  - [x] `PostOFastCalibration` with `sets = ("cwe_iso",)`, `fresp` and `fstats` (calibration
    settings); `PostSetsCalibration` (`CWEs_iso_summary.csv`) *(the author, 2026-12-19)*.
  - [x] Event by event: F_P1/F_iso, F_iso/F_long and the correlations, computed inline
    (`methodology.md` §5.16, "Results"): isolation ≈ 2.3 % of the median, the reconstruction ≈ 4.7 %.
  - [ ] The event-by-event comparison as a script: extend `paired_recon` of `PostSetsCalibration`
    with cwe_iso and the long run.
  - [ ] Analyse `state_snapshots`: the long-run state at the start of the isolated runs against
    F_iso/F_long; the states at the peaks of the sets against the long runs'. First readings
    (2026-12-19, `methodology.md` §5.16, last two additions): the surge velocity at the peak barely
    differs between the sources; surge displacement compares raw (physical offset) or as (x − μ)/σ
    of the long runs; F_iso/F_long follows the surge difference at the peak (ρ 0.95–0.98 on the same
    wave) but not the raw state at the start (R² 0.02). Next: the low-passed slow-surge state at the
    start, propagated to the peak (long-run time series, slow-surge period and damping).
  - [ ] Idea (the author, 2026-12-19, not decided): chain the DHGs into one record with a filler
    between them, to restore the slow-surge state at each DHG (`methodology.md` §5.16, last addition).
  - [x] `StateSnapshots.jl` *(2026-12-19)*: surge, heave, pitch and their rates (raw) at the start
    and the peak of each run of a set, and of each CWE in its long run, its start aligned exactly
    on the start of the runs of its window (`state_snapshots` of `HyperGroupsResp_<case>.db`).
    Checked on LEH (scratch database); run on the 7 cases by the author (2026-12-19), every source
    (four long-run starts before their runs, NULL: LAE EV_9_3, LAF EV_14_5, LCF EV_1_1, LCG EV_8_1).
  - Open: the variant with a lead-in of 1–2 T₀ˢ before the band (new inputs from `Full.Elev`).
- Future consideration *(pinned 2026-12-13; not now, the papers focus on mooring tension)*:
  **Min CETs for pitch and heave** (MinPitch, MinHeave: peaks of −(x − μ), own fit and
  threshold, signed values in `resp_extremes`). Both signs can be critical (pitch:
  fore-aft tower-base bending, nacelle accelerations; heave: air gap downward, fairlead
  geometry and line slack upward). On the LAE pilot the tails are asymmetric: y₉₉ upper
  2.67 / lower 2.04 (pitch), 2.99 / 1.96 (heave); record extremes +5.4 / −4.0 ref (pitch),
  +5.9 / −4.4 ref (heave); the lower tail is close to the Rayleigh of the process (heave
  ℓ ≈ 0, σ ≈ 0.92 ref), the non-Gaussian part is in the upper tail. Pooling |x − μ| gives
  a mixture (y₉₉ 2.42 pitch, 2.61 heave) whose extremes would be ≈ 88–96 % positive, so
  separate CETs were preferred to `abs`. The author's hypothesis, to be shown: extreme
  maxima and minima belong to the same CWE in the vast majority of cases (the CWE
  de-duplication keeps one event per wave group), so the Max CETs alone may be enough.
  Check: per CWE of MaxPitch/MaxHeave, whether the minimum exceedances fall inside its band.
- Future consideration *(pinned 2026-12-14; not now: it changes too much, possibly a separate
  paper)*: **event identification from a reduced-order surge oscillator.** The forcing history
  that matters is set by the surge oscillator's memory (ζ ≈ 2 %, 1/(ζω₀) ≈ 800 s), not by the
  phase coherence of the carrier: identify events with a causal window of the forcing
  (drift force ∝ u²) before the response peak, of a length fixed in physical terms (k·T₀ˢ),
  and drop the elevation after the end of the dominant wave group (not at the peak: the
  dominant group straddles t = 0). Motivation (`methodology.md` §3.6): at Tₚ = 8 s the slow
  surge carries ≈ 60 % of the extreme tension, built before the event. (The DHGs already hold
  about seven GEEs, half before the dominant group, and OpenFAST's 2nd-order waves give a
  low-frequency sea from the start, so they do not meet the FOWT at rest; earlier results
  showed them only slightly less effective at Tₚ = 8 s.) A driver group about T₀ˢ/4 before
  the dominant one (meeting the platform at maximum positive velocity, where the drift force
  does most work) is one hypothesis to test, not a requirement. First
  step: a superposed-epoch analysis around the CWE peaks (u², slow surge X and Ẋ, slow
  tension, against controls) to set k and the timing of a driver group.
- Future consideration *(pinned 2026-12-15; for the next version of `DHGenerator`, not the
  current paper)*: **the state of the FOWT at the start of a reconstruction or DHG** (cause 1
  of the reconstruction shortfall, `methodology.md` §5.4). The reconstructions start from
  rest and fall short of the CWE peak by 6–8 % in the median; reconstruction error and
  selection explain only part of it, and about 4–6 % remains for near-exact reconstructions of
  the lower CWE peaks. Tests: a reconstruction preceded by the linear record of the 1–2 surge
  periods before the band, or the surge displacement and velocity of the long run at the
  start of the band against F_rec/F_cwe (done 2026-12-19, `methodology.md` §5.16 check (a)).
  If confirmed, the generator would need a way to set that initial state (a lead-in sequence
  or initial conditions), which links to the driver group of the previous item. The
  isolated-CWE test is now item I (2026-12-19); setting the generator's initial state stays
  here.
- Loose ends *(2026-12-11)*:
  - Which other batch scripts switch to GR with `.svg` only, like `BatchPostOFast`
    (`decisions.md`, Repository and workflow): `ERGEEs.jl` done (2026-12-14), the others
    not decided yet (`ReEvent.jl` still saves `.pdf` when `fsave`).
  - `~/OpenFAST_Simulations/full_calibration.fish`: its header comment still says 10 slots
    (it runs 5).
  - `ofpipe` could copy each run's edited `SeaState.dat` into its output folder, as a record
    of the band and cut-offs used.
  - Methodology caveat for the write-up: the CWE is identified on the first-order sea the
    model saw (`Wave1Elev1`, the band-passed `lin`) but described with the OW3D nonlinear
    sea, which the FOWT did not experience (OpenFAST adds its own 2nd order).

Then, in order (items 1, 4, 5, 7 done, archived):

- **1. ERGEEs: event input and batch use.** Done except the paper edit: drop the ΔT_HG
  normalisation.
- **2. Record the pipeline baseline** (once item 1 runs). Pick one calibration case (e.g. `LAE`,
  d100m, FOWT 1; one or two runs). First copy its current outputs outside `library/` (case
  databases, its rows in the combined `TotStatsV02` databases, a few `ERGEEs_V02/` and
  `ReEvent_V02/` event folders), then rerun the main route on it and keep the new outputs.
  Write a small script that compares two sets of databases table by table (row counts, then
  values within a tolerance). Every later fix and phase 4 is checked against this baseline.
- **3. Remove the dependency on `PostOpenFast.jl` text outputs** (`docs/issues.md`, "Main route
  depended on `src/PostOpenFast.jl` text outputs"). Code done (`BatchReEvent` reads
  `CWEs_<case>.db`; `resp_stats` from `BatchPostOFast`). Still open:
  - Check against the baseline: the event list and all later outputs should be unchanged. If
    the two sources pick different events, find out why before switching.
  - Afterwards `PostOpenFast.jl` is no longer needed by the route: update `decisions.md`
    (its entry "`PostOpenFast.jl` is kept for now" is out of date) and `docs/src/scripts.md`,
    and decide whether to retire it.
- **6. Hidden global**: `extreme_event_process` writes `enrg_2nd` (`PostOFastCalibration`); pass it
  in.
- **8. Smaller**: `derivatives` end points (used via `DHGenerator` and `PostOFastCalibration`,
  for maximum vertical acceleration; low impact); `value_range_logspace` bounds (comment says
  symmetric, code is −4σ/+3σ: decide which is meant); `gmm_cluster` comment. (The
  `DHGFunctions.jl` copies were synced 2026-12-15.)

Rerun `test/runtests.jl` after each fix, and from item 2 on compare with the baseline;
differences should be explainable by the fix.

## Phase 4: versionless, role-based data layout

Phases 4a–4c change paths without moving data, so the code change and the data move can be
checked separately.

**4a. Design the target layout once** (to decide; a proposal). *Partly decided 2026-12-14
for the calibration chain: no version folders; per-case stage folders `<FOWT>/<stage>/[P<fgee>]`
and `TotStats/<script>/[P<fgee>]` for the statistics of all cases (`decisions.md`). The
proposal below is kept for the other folders.*

```text
library/SE/<case>/d<depth>m/<run>/...                  per-run data: unchanged
library/SE/<case>/d<depth>m/0/<FOWT>/CWEs/<case_str>/EV_<run>_<id>/{ERGEEs, ReEvent, …}/
                                                        per-event outputs, one sub-folder per
                                                        module (ERGEEs since 2026-12-10;
                                                        was <run>/Decomposition/<case_str>/
                                                        EV<n>/*_V02)
library/SE/<case>/d<depth>m/0/<FOWT>/                  OFastResp_*.db, HyperGroupsResp_*.db, CWEs/,
                                                        stats/P1, P2, P12   (was V02/)
library/SE/Stats/calibration/P<fgee>/                      CleanDsets.db, ERGEEsStats.db, HyperGroup/
                                                        (was TotStatsV02/)
library/SE/Stats/validation/<FOWT>/                     post-processing over the validation
                                                        pairs (was TotStats/<FOWT>)
library/archive/                                        untracked: V01/, old ERGEEs/, ReEvent/,
                                                        TotStats (V01 parts), P1_Dirty
```

**4b. Centralise paths, layout unchanged.** Add functions to `src/func/directories.jl`
(e.g. `case_fowt_dir`, `stats_dir(:calibration, fgee)`, `stats_dir(:validation, fowt)`,
`event_dir(...; stage = :ergees)`) that return **today's** paths, and replace every hard-coded
`"V02"`, `"TotStats*"`, `"ERGEEs_V02"`, `"ReEvent_V02"` with them. Check that each script builds
exactly the same paths as before (print and compare), then commit.

**4c. Case registry.** One place (e.g. `src/func/cases.jl`) defines the calibration pairs (the 7
cases × FOWT 1) and the validation pairs (all others on disk), with depth. Replace the ~12
hard-coded `cases` lists with a role (`:calibration`, `:validation`) or an explicit subset;
`DHGen_IO.fcase` uses the registry. Statistics and DHG generation read calibration pairs only;
validation scripts loop over validation pairs. (The case lists themselves moved to `WAVEGEM.jl`
in step R1; the roles are still to do.)

**4d. Move the data.** A migration script with a dry run that prints every `mv`, a manifest
of old → new paths, and a reverse mode; `mv` within the same disk (no copying 77 GB). First
move V01 data and old `ERGEEs/`, `ReEvent/` folders to `library/archive/`, then rename
`ERGEEs_V02/` → `ERGEEs/` etc. Switch the functions from 4b to the new layout in the same
commit. Update `.gitignore` (tracked databases move: git shows them as renames), the
`library/README.md` tree and `docs/`. (Part of it was brought forward by step B,
`ArchiveOutputs.jl`, 2026-12-11.)

**4e. Verify** with `test/runtests.jl` and by rerunning one case end to end against the
baseline.

**4f. Run groups below the depth folder** *(proposed 2026-12-20 by the author; the layout and
its two questions decided 2026-12-21, `decisions.md`; code and `ofpipe --group` done 2026-12-21
(`decisions.md`); the validation-only sea states moved into `validation/` the same day
(`MoveRunGroups.jl`, 189 moves, manifest `library/run_groups/manifest_20261221_145038.tsv`;
the 11 validation pairs checked to resolve with `group = "validation"`); open: the ofpipe GUI,
and FOWT 2 / FOWT 1 validation on the calibration sea states when wanted (`BatchDecomposition`
with `group = "validation"` first))*. A group is a folder at
`<case>/<depth>/<group>/` with its own run folders and `0/` summary folder; the calibration
folders stay where they are (no path breaks).

- One rule for the paths: the OW3D output is the sea state and stays at the depth level for
  every group: `<run>/<phi_id>/postOW3D/`, the other OW3D files of `<run>/<phi_id>/` (`eta_t`,
  `phi`, `u`, `Potential`) and the decomposition's inputs `<run>/Decomposition/eta0`–`eta3`
  (written there by `ReadKinematics.m`). A group holds what depends on its settings, from the
  decomposition's outputs on, under the run ids of the OW3D runs it reads: in the library
  `<group>/<run>/Decomposition/Figures/`, `<group>/<run>/<phi_id>/postOFAST/<WT>/`,
  `<group>/0/Decomp_<case>.db`, `<group>/0/<FOWT>/`; on the ofpipe side
  `ExtElev/<case>/<depth>/<group>/<run>/Full.Elev` (`Full.Elev` is not in the library) and the
  group's other ExtElev inputs.
- `validation/`: the validation runs and summary (`validation/<run>/`, `validation/0/<FOWT>/`),
  every validation pair with the validation settings (`tstart` from 5/Tₚ, DNV γ). It removes the
  overlap of FOWT 1 on the calibration cases (`issues.md`). Until then: care with
  the flags of `WAVEGEM.jl` and which scripts run; the validation chain keeps its own scripts.
- What learns the group (survey of 2026-12-21; nearly every script takes its paths from `paths`
  and `cs.summ_dir`, so the work is in those two and in `ofpipe`):
  - `paths` (`func/directories.jl`) takes `group`: from the depth level `postOW3Dpath`, the OW3D
    folders and the input folder of the decomposition (`eta0`–`eta3`); from the group
    `postOFpath`, the decomposition's `Figures` and the run-0 folder (`rundir` of run 0).
    `case_setup` takes `group` from the settings, passes it to `paths` and builds
    `summ_dir = <case>/<dstr>/<group>/0`; the validation scripts merge `group = "validation"`
    with their `fcoff`, `fgamma`.
  - `BatchDecomposition`: `decompose_run` reads `eta0`–`eta3` from the depth level and writes
    `Figures` to the group; the ExtElev `Full.Elev` path it builds itself gains the group;
    `Decomp_<case>.db` follows `summ_dir`.
  - `Events`: its summary folder comes from a direct `paths(…, 0, …)[4]` call, which gets the
    group.
  - `BatchReEvent`: its `.Elev` path `ExtElev/<case>/<dstr>/<run>/<WT>/…` gains the group only if
    reconstructions are ever run for validation.
  - No change (through `summ_dir`/`postOFpath`): `BatchPostOFast` (its provenance check then
    reads `validation/0/Decomp_<case>.db`), `BatchERGEEs`, `ValidationData`,
    `PostOFastValidation`, `StateSnapshots`; `TotStats/<FOWT>/…` unchanged.
  - `DHGen_IO`/`DHGenerator` (`library/DHGs/<FOWT>/<set>/`, `ExtElev/<case>/d<d>m/<wt>/<set>/`):
    keyed by FOWT and case, which no validation pair shares with a calibration pair; the group
    (`[<group>/]`) only if FOWT 1 is validated on the calibration sea states.
  - `PostOFastValidation`: the guard of validation step 3 (skip FOWT 1 on the calibration cases)
    becomes a check that `group == "validation"`, since nothing can be overwritten.
  - `ofpipe` (`jobs.py`; full, dhg, cwe, ReFoGW, other): a `--group` option for its three
    hand-built roots, the ExtElev inputs, the library outputs (`<run>/0/postOFAST/<WT>/`,
    `hgresp_dir`) and the raw OpenFAST outputs `out/<WTdir>/<case>/<run>/` (which have no depth
    level and collide only for a FOWT run on one case in both roles: FOWT 1 on the calibration
    cases).
- Order (done 2026-12-21): code and `ofpipe` first; then move the validation-only sea states (LEF, LGJ, LIL at
  d100m, all d200m) into `validation/` after their running OpenFAST jobs end (`ofpipe full`
  writes to `<case>/<depth>/<run>/0/postOFAST/<WT>/`), with a dry-run `mv` list; tracked
  databases show as renames. Moved (`MoveRunGroups.jl`: 7 summary folders, 40 `postOFAST/`, 40
  `Decomposition/Figures/`, the old per-run `CWEs/` of LEF d200m runs 1–5, 42 ExtElev folders, 55
  `out/` run folders; LIL d200m run 100 left at the depth level): `<run>/0/postOFAST/`, `<run>/Decomposition/Figures/`, `0/`
  (`Decomp_<case>.db`, the FOWT folders), and on the ofpipe side the `Full.Elev` and DHG
  inputs and the raw outputs `out/<WTdir>/<case>/<run>/` (→ `out/<WTdir>/<case>/validation/<run>/`).
  Stay: `<run>/0/postOW3D/` and the other OW3D files of `<run>/0/`,
  `<run>/Decomposition/eta0`–`eta3`. Then set `group = "validation"` in `WAVEGEM.jl` for the
  validation pairs.
- Decided (the author, 2026-12-21; the two questions of 2026-12-20; the paths corrected the same
  day):
  1. Shared sea states (the 7 calibration cases at d100m): `validation/` has its own
     decomposition with the validation settings (`ExtElev/<case>/<depth>/validation/<run>/
     Full.Elev`, `validation/<run>/Decomposition/Figures/`, `validation/0/Decomp_<case>.db`),
     made from the OW3D output at the depth level (`Decomposition/eta0`–`eta3`), rather than
     reading the calibration `Full.Elev` (340 s, fcut 17/32 Hz, γ₀).
  2. FOWT 2 is a validation FOWT: on the calibration sea states it uses the validation
     decomposition of 1, in `validation/0/2_Mikes/`, as FOWTs 1, 3 and 4. (Were it ever made a
     second calibration FOWT, it would move to the calibration settings at the depth level.)
- Follows from 1: FOWT 1 on the calibration sea states, if run for validation, goes to
  `validation/0/1_OC4Semi/` with the validation settings and overwrites nothing of the
  calibration chain. It uses the OW3D runs the model was fitted on, so it checks the settings,
  not out-of-sample; a true hold-out needs new runs (`heldout/`, below).
- Later, same pattern: the extra run folders of some calibration cases (e.g. `100`, `101`, …) in a
  group of their own (e.g. `other/`) *(pinned by the author, not to be done now)*; hold-out runs
  (e.g. `heldout/`).

## Phase 5: functions, database-driven DHG model, grouped `src/`

Later refactors, after phase 4. To be detailed when started. (Item 1 moved to phase 3, step R;
item 2 done 2026-12-15: `DHGModel.db`. Both archived.)

- **3. Group `src/` scripts in sub-directories by work branch** (e.g. main route, validation,
  OW3D re-simulation, experimental data, exploratory). Update the relative `include` lines,
  `docs/src/scripts.md` and `docs/context.md`.
- **4. Helper files as modules, then a package.**
  - Wrap each `src/func/*.jl` collection in a module (e.g. `module SignalProcessing`) with
    its own `using` lines and an `export` list. Same-name functions (`gauss_fun`, `recon`,
    `fcsd_wg`, … in `fugees.jl`, `gausgress.jl`, `cosgress.jl`, `DHGFunctions.jl`) then no
    longer overwrite each other, and helpers that read a caller's globals fail with
    `UndefVarError` instead of using whatever the script defined. Fix those by passing
    arguments, as done for `Tcut` in `regress_gauss_fun`.
  - Then make the repository a package (`Project.toml` exists): `src/WAVEGEM.jl` becomes the
    package entry with the helper modules and stage functions (e.g. `ERGEEs`) as
    submodules, so scripts `using WAVEGEM` and everything loads and compiles once (and is
    precompiled between sessions), instead of each script and module `include`-ing its own
    copy. Needs first: moving the global settings now in `WAVEGEM.jl` to a separate
    settings file or to arguments (phase 3, item 0, steps R1–R2, done).

## Paper figures, Part II (`src/PaperFigsPartII.jl`)

Specification: the paper repo's `Part_II/claude_context/figures.md` (decisions final unless the
author changes them) and `changes.md` section K. Choices settled 2026-12-24 in
`decisions.md` (Repository and workflow). Each figure is shown to the author before the next.

- [x] Checks against the code (2026-12-24, reported to the author): ERGEEs/ReEvent use η₁;
  the `recon` metrics of `CleanDatasets/P1` are the first-pass reconstruction's (`ReFoGWs_P1`,
  `NMSE_u_1p`); ΔT̅ₑᵥ = ΔTₑᵥ/(ϵ_ss T₀ˢ) and N̅ = N/(ΔTₑᵥ/T₀ˢ) as Eq. 39, T₀ˢ = 102.388 s, ϵ_ss from
  Hm0 and Tₚ of `Wave1Elev1` (0.03067 for LEG; the `eps_ss` column of `inp_sea_state` uses Hs,
  0.03061), N the 1st-pass count; ω̄ stored as `om_inst` of `lin` in `comp_pars`
  (`Decomp_<case>.db`); ϕ̃ wrapped to [−π, π) (12 of 950 with |ϕ̃| > 2.6); `EV_15_2`: t_lb set by
  2ω̄, t_ub by 0, peak tensions in situ 1187.7, isolated 1172.5, two-pass 1138.0, first-pass
  1123.6 kN.
- [x] Fig. 2 `fig02_DTev`, Fig. 7 `fig07_GEEs_FWGs`, Fig. 8 `fig08_recon_demo` (event
  `EV_15_2`, case 6) and Fig. 4 `fig04_tail_model` (case 6) staged 2026-12-24; shown to the
  author (no changes asked yet).
- [x] Figs 5 and 6 and the boxplots, staged and accepted by the author one by one (2026-12-24):
  `fig05_tension_drivers`, `fig06_arrival_rate`, `fig09_box_widths`, `figA11_box_AOmn`,
  `figA12_box_CWE_pars`, `figAx_box_carrier` (new: Ω | ϕ̃), `figA13_box_perf_metrics`. Each
  checked against the databases, nothing differed; values and checks in the `source.txt` of each.
  Fig. 6 shows the stored r_cwe (the author, 2026-12-24).
- [x] These seven rebuilt on the commit that holds their code, `522ec2e` (2026-12-24; content
  unchanged).
- [ ] The remarks for the paper (captions, text, corrections to `figures.md`/`changes.md`) are in
  `library/paper_figures/Part_II/handback_notes.md` (git-ignored, local only): to be carried into
  the paper repo from a session there, with the figures.
- [x] Duplicate CWEs, L_R/r₀ and `instant_freq` settled (the author, 2026-12-26; `methodology.md` §1.8,
  §3.2): code and tests done, checked on scratch copies of the 7 cases (the same extremes and threshold).
- [x] After the commit of 2026-12-26 (done 2026-12-28): `BatchPostOFast` rerun on the 7 calibration
  cases (only `Np_thr`, `r0`, `P99th` and `rcwe` changed, to the values of `methodology.md` §1.8) and
  `PostSetsCalibration` for its rate table and `CWE_stats` (its `.csv` unchanged); Figs 4 (unchanged)
  and 6 (new r₀, r_cwe) rebuilt on `3b07a9b`.
- [x] `BatchPostOFast` rerun on the 11 validation pairs (2026-12-28; table in R3): only `Np_thr`, `r0`,
  `P99th` and `rcwe` changed. r₀ falls by 1.3–1.8 % on FOWTs 1 and 3 and by 4.4–5.4 % on FOWT 4
  (256 s transient); P₉₉ is 1.02–1.04 % and 1.05–1.11 %. `PostSetsValidation` rerun: only the rate
  tables and `CWE_stats` changed.
- Fig. 2 settled (the author, 2026-12-24): full `\columnwidth`; `EV_15_2` stays, the caption
  explains that ω_𝓗/ω̄ peaks at 1.9986 near t = −42 s, just inside the limit 2. Rebuilt on
  `9d67eb1`, unchanged.
- Fig. 4 settled (the author, 2026-12-24): ξ of case 6 is 0.187, as stored (0.190 was the check
  script's fit; the table of `methodology.md` §5.3 corrected); the one-line summaries moved from
  the figure to the caption (`handback_notes.md`).
- Fig. 7 settled (the author, 2026-12-24): colours stay in time order.
- Fig. 8 settled (the author, 2026-12-24): u′ stays drawn over the whole window (the text explains
  that the metrics are within the band); q axis to 3; phase unwrapped continuously and aligned
  at the spectral peak (`decisions.md`); legends of the left panels made smaller.
- [x] Figs 4, 7, 8 rebuilt on `f01870b` (2026-12-24; content unchanged).
- The new figures, specified with the author 2026-12-24. All are pairs at full width in the style
  of the boxplots (cases 1–7, Tₚ groups shaded), each shown to the author before the next:
  - [x] N1, isolated-CWE benchmark (II-53; `figN1_isolation`, accepted by the author 2026-12-24): left F_iso/F_long (cost of the start at rest); right
    F_r/F_iso and F_P1/F_iso side by side (cost of the reconstruction, colours of A.13); the same
    y axis, line at 1. 950 events.
  - [x] N2, slow-surge share (II-30; `figN2_surge_share`, accepted by the author 2026-12-24): left, stacked bars of the shares of slow surge, pitch and
    wave frequency in the summed excess tension at the CWE peaks; right, boxplot of the slow-surge
    share of each CWE. From the raw records: the split of `sandbox/lf_share_cases.jl` moves into
    the script, cached as Fig. 4a, checked against the table of `methodology.md` §3.6.
  - [x] N3, GEV vs GPD (II-11; `figN3_GEV_GPD`, accepted by the author 2026-12-24, with the CWE peaks
    of the long runs added to both panels), case 6, first-pass reconstructions only: left, all peaks with
    their GEV; right, those over u with their GPD against the long-run GPD (exceedance
    probability). The other cases in a table (stored fits).
  - [x] N4, CWE durations (II-27; `figN4_CWE_durations`, accepted by the author 2026-12-24): left, CWE bands against the band at a random instant (all bands
    weighted by duration), secondary axis ΔTₑᵥ/T₀ˢ; right, lead/duration of the peak, line at 0.5.
- [x] N1–N4 rebuilt on `66aee07` (2026-12-24; content unchanged): all 15 figures of Part II are on
  clean commits. In N4 the values beyond the 1.5 IQR whiskers are not drawn (`decisions.md`).
- [x] Common colours of all 15 figures (the author, 2026-12-24; `decisions.md`); all rebuilt on the commit
  that holds them, `526065a` (2026-12-24; plotted data unchanged).
- [x] Changes after the first look (the author, 2026-12-28; the paper repo's `figures.md`). Fig. 6 stays as
  it is.
  - [x] Style only, plotted data unchanged; accepted by the author and rebuilt on `2e59d42` (2026-12-28). Fig. 8:
    curves of 2, 1.5 and 1 pt (CWE, two-pass, first-pass), the first-pass one dashed, last, in the
    standard gold. N1: legend inside the right panel, y label F/F_iso. N3: the models named in the
    legends (GEV left, GPD right).
  - [x] Effect of α on the CWE durations (II-118; `methodology.md` §3.1): `tabN5_alpha`, a table (form and near-miss definition
    agreed with the author, 2026-12-28), accepted and built on `34a972f`. The bounds of the
    950 CWEs for α = 0.5–1.5, peaks kept; α = 1 reproduces the stored bounds. Pooled median 84, 93 and
    102 s for α = 0.9, 1 and 1.1; 16 % of the durations change by more than 10 % either way. Near misses:
    19 CWEs (2.0 %) within 0.01ω̄ of a limit, 87 (9.2 %) within 0.05ω̄.

## Paper figures, Part I (`src/PaperFigsPartI.jl`)

Specification: the paper repo's `Part_I/claude_context/figures.md` and `changes.md`. Choices in
`decisions.md` (Repository and workflow).

- [x] All 14 figures built, checked against the databases and accepted by the author one by one
  (2026-12-24/25): `fig04_marg_dists`, `fig05_jpds_all`, `fig06_jpd_models`, `fig07_phin`,
  `fig08_DHG_exam` (DHG 91, case 6), `fig09_multi_stat` (case 6), `fig10_exceedance`,
  `fig14_jpmds_DHGs`, `fig16_DHG_eff`, `fig17_DHG_validation`, `fig20_dependence_metrics`, and the
  new `Fbox`, `inputsA`, `inputsB`.
- [x] Helpers shared with Part II moved to `src/func/paper_figs.jl`; the 15 figures of Part II
  unchanged. Full tests before the commit: 1152 pass, 5 known broken.
- [x] Both parts rebuilt on `c93fa59` (2026-12-25; content unchanged).
- [ ] Hand-back: captions, points for the text and corrections to `figures.md`/`changes.md` are in
  `library/paper_figures/Part_I/handback_notes.md` (git-ignored, local only): to be carried into
  the paper repo from a session there, with the figures. Figs 5, 6, 14 as .pdf, not `\input`.

## Open decisions (yours)

- Keep or delete the V01 data in `library/archive/` (it is local only).
- Whether `P1_Dirty` is still needed.
- Whether validation of FOWT 1 on the calibration cases (e.g. NCDHGs, ReFoGWs runs) counts as
  calibration or validation output. (With 4f, decided 2026-12-21, such runs would go to
  `validation/` with the validation settings; whether to run them at all, being in-sample, is
  open.)
- Target layout details in 4a.
