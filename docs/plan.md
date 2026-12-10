# Plan: tidy-up, restructuring and main-route fixes

Drafted 2026-12-10 from a survey of the code and `library/`. Work through the phases in order;
each phase ends in a state that runs and is committed on its own. Tick items off here, and move
settled choices to `docs/decisions.md`.

## Facts the plan rests on

- `test/` holds 54 tracked files, all exploratory scripts; nothing in `src/` includes them.
- Versioned scripts: `ERGEEs.jl` + `ERGEEs_V02.jl`, `HyperGroup.jl` + `HyperGroup_V02.jl`,
  `StatsERGEEs.jl` + `StatsERGEEs_V02.jl`; variants `ReEventAlt`, `PostOpenFastSimple` /
  `PostOpenFastDHGs`, `PostDHGsSimple` / `PostDHGs`. `ERGEEs_V02.jl` is a `module ERGEEs_V02`,
  and `BatchERGEEs.jl` refers to it by that name (`import .ERGEEs_V02`, `ERGEEs_V02.Lᵢₜₑᵣ`).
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

## Phase 1: tidy `test/` and add a safety net

The refactors below have no tests to catch mistakes, so the first real tests come first.

1. [x] Moved the 54 exploratory scripts to `sandbox/` (git-ignored); git sees them as deleted
   from `test/` and they stay in history. *(2026-12-10)*
2. [x] Write `test/runtests.jl` *(2026-12-10: 109 tests, 8 known bugs as `@test_broken`)* with small, data-free tests, run with `julia --project=. test/runtests.jl`:
   - database layer: every `init_*_db` on a temporary file, a write/read round trip per table
     group (the checks done by hand on 2026-12-10), schema snapshot comparison;
   - `js_case`, `time_lims`, `jonswap` (m₀ = Hₛ²/16), `NewWave` (crest = Hₘₐₓ/2), `dispersion`;
   - the Gaussian regression on a synthetic envelope (`gausgress.jl` + `RK4_nln_sys`).
The pipeline baseline moved to phase 3 (item 2): the main route does not run end to end
until ERGEEs is fixed. *(2026-12-10)*

## Phase 2: one definitive version of each script

1. [x] Moved the old `ERGEEs.jl`, `StatsERGEEs.jl`, `HyperGroup.jl` (V01) to
   `sandbox/retired_src/`, then renamed `ERGEEs_V02.jl` → `ERGEEs.jl` (`module ERGEEs`,
   `BatchERGEEs.jl` updated), `StatsERGEEs_V02.jl` → `StatsERGEEs.jl`, `HyperGroup_V02.jl` →
   `HyperGroup.jl` (`module HyperGroup`). `HyperGroup` is on the main route: it builds the
   joint distributions and surrogate models that `DHGenerator` uses. *(2026-12-10)*
2. [x] Variants: both post-processing chains kept under role names. Calibration chain:
   `PostOpenFastSimple` → `PostOFastCalibration.jl`, `PostDHGs` → `PostDHGsCalibration.jl`.
   Validation chain: `PostOpenFastDHGs` → `PostOFastValidation.jl`, `PostDHGsSimple` →
   `PostDHGsValidation.jl`. Retired to `sandbox/retired_src/`: `ReEvent`, `ReEventAlt`,
   `ERCEEs`, `SamplingCompare`, `Organiser`, `Comparisons`. Kept: `PostOpenFast` and
   `BatchDatabases` (the main route reads their outputs), the exploratory, OW3D re-simulation
   and experimental-data scripts (to be grouped in phase 5). *(2026-12-10)*
3. [x] Checked: all 241 literal `include` lines in `src/` and `test/` resolve; `test/runtests.jl`
   gives 109 pass, 8 broken (as before); the docs build without warnings. *(2026-12-10)*

This phase renames scripts only, so check it with `test/runtests.jl` and by confirming that
every `include` resolves; the pipeline baseline comes later (phase 3, item 2). Folder names
such as `ERGEEs_V02/` are left for phase 4, so the scripts keep finding their data.

## Phase 3: fix the issues on the main route

Main route: `BatchPostOFast` → `Events` → `BatchERGEEs` (+ `ERGEEs`) → `BatchReEvent` →
`CleanDatasets` → `StatsERGEEs` → `HyperGroup` → `DHGenerator` → `PostOFastCalibration`. Order:

1. **ERGEEs: event input and batch use** (`docs/issues.md`, first and `read_lin_elev` entries).
   - [x] `ERGEEs.jl` is now a function, `ERGEEs.ergees_event(t, η, Hₛ, Tₚ, out_dir; …)`, with no
     globals (brought forward from phase 5, item 1). `BatchERGEEs.jl` loads it once, opens
     `CWEs_<case>.db` once per case, takes each run's event list from `time_histories` with
     `query_table` (skipped events excluded; `MaxFair_tinsts_1ptile` no longer read) and the
     1st-order elevation with `read_lin_elev` (`SELECT time, lin AS elev …`). Outputs go to
     `<case>/<d>/0/<FOWT>/CWEs/<case_str>/EV_<run>_<id>/ERGEEs/`. `regress_gauss_fun` takes
     `Tcut` as a keyword (it read a hidden global). Checked: on LEH run 1, events 1 and 2, the
     five result files are byte-identical to the old code's (with only the event read
     changed) and `Lᵢₜₑᵣ` is the same; `test/test_ergees.jl` added. *(2026-12-10)*
   - [ ] `BatchReEvent`: read the event from `CWEs_<case>.db` (not `event_lin`), loop over the
     events of `time_histories` (not `MaxFair_tinsts_1ptile`), read the ERGEEs results from
     `CWEs/<case_str>/EV_<run>_<id>/ERGEEs/`, and write its own per-event output to
     `EV_<run>_<id>/ReEvent/`. Until then, BatchReEvent reads the old run-folder `EV<n>/` data,
     so run the new `BatchERGEEs` and `BatchReEvent` together, after this step.
     Pin: drop BatchReEvent's after-the-fact time alignment (`BatchReEvent.jl:157-174`: `tₘ⁺`,
     `tᴴ`, `t₀`, `tᶜₛ`, `tᵢ .- t₀`, which snapped to the zero-crossing wave nearest the response
     peak): the stored event time is now zero at the response peak (next bullet).
   - [x] Event time zero at the extreme response, not at the highest crest: `Events.jl` stores
     `time` relative to the response peak and ERGEEs uses it as stored (and refuses time from 0).
     Checked: with the old time shifted to the old origin, ERGEEs reproduces the previous results
     exactly. *(2026-12-10)*
   - [ ] **Rerun `Events.jl` for every case** (the `CWEs_*.db` files, 7 of them tracked in git,
     still store time from 0; `BatchERGEEs` refuses them until then).
   - [ ] Pin: compute the GEE peak intervals (`peak_intervals`, `peak_interv_1p`,
     `peak_interv_2p`) in `BatchERGEEs`, not `BatchReEvent`. ERGEEs should return the pass of
     each GEE; `BatchReEvent.jl:218-259` now guesses it by re-detecting peaks on another
     filtered envelope and matching within 0.125·Tₚ, then assumes the 1st-pass GEEs come
     first. The intervals themselves do not depend on the time shifts. Open: where to store
     them, keyed by (run_id, local_id): tables in `CWEs_<case>.db` with the other ERGEEs
     outputs (GEE parameters with a `pass` column, `G_pars`; one writer per database), or
     `ReEvent_<case>.db` with its schema moved off `glb_evID`. *(2026-12-10)*
2. **Record the pipeline baseline** (once item 1 runs). Pick one calibration case (e.g. `LAE`,
   d100m, FOWT 1; one or two runs). First copy its current outputs outside `library/` (case
   databases, its rows in the combined `TotStatsV02` databases, a few `ERGEEs_V02/` and
   `ReEvent_V02/` event folders), then rerun the main route on it and keep the new outputs.
   Write a small script that compares two sets of databases table by table (row counts, then
   values within a tolerance). Every later fix and phase 4 is checked against this baseline.
3. **Remove the dependency on `PostOpenFast.jl` text outputs** (`docs/issues.md`, "Main route
   depends on `src/PostOpenFast.jl` text outputs").
   - `BatchReEvent`: take the events from `CWEs_<case>.db` (`time_histories`), as
     `BatchERGEEs` now does, instead of `postOFAST/MaxFair_tinsts_1ptile` (covered by item 1).
   - `resp_stats` (read by `CleanDatasets` through `read_fairten2_rms`) and `peak_exp_dist`:
     have `BatchPostOFast` compute and store them, instead of `BatchDatabases` copying them from
     `RespStats` and `V01/FpeakExpDist`.
   - Check against the baseline: the event list and all later outputs should be unchanged. If
     the two sources pick different events, find out why before switching.
   - Afterwards `PostOpenFast.jl` and `BatchDatabases.jl` are no longer needed by the route:
     update `decisions.md` and `docs/src/scripts.md`, and decide whether to retire them.
4. **Reruns duplicate data**: `combine_clean_dbs` (`CleanDatasets`), `add_gev_quantiles`
   (`StatsERGEEs`): clear the tables, or delete and recreate the combined databases, at the
   start of a run.
5. **Connections left open**: `init_ofastresp_db` (`BatchPostOFast`, `PostOFastCalibration`),
   `read_tcr_dom` (`CleanDatasets`).
6. **Hidden global**: `extreme_event_process` writes `enrg_2nd` (`PostOFastCalibration`); pass it
   in.
7. **Regression scaling** (methodology, decide before changing): `gausgress.jl` weights the
   descent rate with `dτ`, `fugees.jl` with `dt`; `dGdT` returns −∂g/∂T. Check that the
   regression in `ERGEEs` is what you intend and record it in `decisions.md`.
8. **Smaller**: `derivatives` end points (used via `DHGenerator` and `PostOFastCalibration`,
   for maximum vertical acceleration; low impact); `value_range_logspace` bounds (comment says
   symmetric, code is −4σ/+3σ: decide which is meant); `gmm_cluster` comment;
   `DHGFunctions.jl` copies that drifted from `src/func` (decide which version is definitive).

Rerun `test/runtests.jl` after each fix, and from item 2 on compare with the baseline;
differences should be explainable by the fix.

## Phase 4: versionless, role-based data layout

Phases 4a–4c change paths without moving data, so the code change and the data move can be
checked separately.

**4a. Design the target layout once** (to decide; a proposal):

```text
library/SE/<case>/d<depth>m/<run>/...                  per-run data: unchanged
library/SE/<case>/d<depth>m/0/<FOWT>/CWEs/<case_str>/EV_<run>_<id>/{ERGEEs, ReEvent, …}/
                                                        per-event outputs, one sub-folder per
                                                        module (ERGEEs since 2026-12-10;
                                                        was <run>/Decomposition/<case_str>/
                                                        EV<n>/*_V02)
library/SE/<case>/d<depth>m/0/<FOWT>/                  OFastResp_*.db, CWEs/, ReEvent_*.db,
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
validation scripts loop over validation pairs.

**4d. Move the data.** A migration script with a dry run that prints every `mv`, a manifest
of old → new paths, and a reverse mode; `mv` within the same disk (no copying 77 GB). First
move V01 data and old `ERGEEs/`, `ReEvent/` folders to `library/archive/`, then rename
`ERGEEs_V02/` → `ERGEEs/` etc. Switch the functions from 4b to the new layout in the same
commit. Update `.gitignore` (tracked databases move: git shows them as renames), the
`library/README.md` tree and `docs/`.

**4e. Verify** with `test/runtests.jl` and by rerunning one case end to end against the
baseline.

## Phase 5: functions, database-driven DHG model, grouped `src/`

Later refactors, after phase 4. To be detailed when started.

1. **Reconcile single-pass and batch scripts.** (Started: `ERGEEs` became a function called
   by `BatchERGEEs` in phase 3, item 1.) Several stages have a single-run or
   single-event script and a batch script that loops over cases, runs and events, usually the
   more up to date of the two (e.g. `PostOpenFast` / `BatchPostOFast`, `ERGEEs` /
   `BatchERGEEs`, `Decomposition` / `Events`). Turn the single-pass scripts into functions
   with explicit arguments (no `WAVEGEM` or `Main` globals), so that a run or event can be
   processed selectively and the batch scripts call these functions instead of repeating the
   code. Reconcile gradually, taking the batch version as the reference where they differ.
2. **Surrogate model coefficients from a database.** `HyperGroup` writes the joint
   distributions and surrogate model coefficients to a database; `DHGenerator` reads them
   from there instead of the hard-coded copy in `DHGen_IO.jl` (keep an export or fallback if
   portability without the database is still needed).
3. **Group `src/` scripts in sub-directories by work branch** (e.g. main route, validation,
   OW3D re-simulation, experimental data, exploratory). Update the relative `include` lines,
   `docs/src/scripts.md` and `docs/context.md`.
4. **Helper files as modules, then a package.**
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
     settings file or to arguments.

## Open decisions (yours)

- Keep or delete the V01 data in `library/archive/` (it is local only).
- Whether `P1_Dirty` is still needed.
- Whether validation of FOWT 1 on the calibration cases (e.g. NCDHGs, ReFoGWs runs) counts as
  calibration or validation output.
- Target layout details in 4a.
