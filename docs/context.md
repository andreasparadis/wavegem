# WAVEGEM

Julia research code for the WAVEGEM project: generating Design Hyper-Groups (DHGs) to 
predict extreme loads on floating offshore wind turbine (FOWT) support structures. 
Pipeline: JONSWAP sea states → OceanWave3D (OW3D) simulations →
OpenFAST (OFAST) responses → decomposition / critical-event identification → statistics →
probabilistic DHG generation.

## How the code is run
- This is a **collection of scripts**, not a package with a public API. Scripts are run from
  the Julia REPL **with the repo root as working directory**: `julia --project=.` then
  `include("src/<Script>.jl")`. Paths are built from `pwd()`, so running from elsewhere breaks.
- Inputs (sea-state parameters, flags, run/phase/probe IDs) are **globals edited at the top of
  each script**, or in an input module (e.g. `src/DHGen_IO.jl` for `src/DHGenerator.jl`).
  `src/WAVEGEM.jl` is the "frontend" of shared settings that do not depend on the case; it is
  not a proper module entry point. Case-dependent values (γ, fcut, Tᵢ, tₑ, tstart, tend,
  names, paths) come from `WAVEGEM.case(Hₛ, Tₚ; run_id)` (`func/case_setup.jl`), called per
  case by batch scripts; single-run scripts get the selected case and run from
  `src/SingleRun.jl` (included after `WAVEGEM.jl`).
- Shared helpers live in `src/func/` and are pulled in with `include(...)`:
  `directories.jl` (`paths`, `make_dirs`, case naming), `wave_theory.jl`, `jonswap.jl`,
  `signal_processing.jl`, `stat_process.jl`, `event_proc.jl`, `openfast.jl`, `snapshots.jl`, `SQLite*.jl`.
- `Revise` is a dependency; prefer `includet` when iterating on helper files.

## Main pipeline (database route)
`BatchPostOFast` → `Events` → `BatchERGEEs` (calls the function `ERGEEs.ergees_event` per
stored CWE of `CWEs_<case>.db`: Gaussian regression of the event envelope into GEEs; writes
`ERGEEs_<case>.db`) → `BatchReEvent` (calls `ReEvent.reevent_event` per event: builds the
reconstruction hyper-groups, ReFoGWs and ReFoGWs_P1; writes `ReEvent_<case>.db` and the
`.Elev` files) → OpenFAST on the ReFoGWs_P1 inputs → `PostOFastCalibration` (set
`refogws_p1`, step `fresp`: their responses) → `BatchCleanDatasets` (calls `CleanDatasets.clean_case` per case and pass:
events kept if their reconstruction reaches the threshold, then the GEE fences on T̅_d, t̅ᶜ_d, Ωₙ;
writes `CleanDsets_<case>.db`) → `AggregateCleanDBs` (pools the cases, plots) → `BatchStatsERGEEs`
(calls `StatsERGEEs.stats_dataset` per case and on the pool: marginal fits, the other variables
fenced one at a time; writes
`ERGEEsStats_<case>.db`, `ERGEEsStats.db`) → `FitDHGModel` (calls `DHGModel.fit_models`:
the conditional models of the GEE parameters, `func/cond_model.jl`, in the variant `direct`
(maximum likelihood on all GEEs, Ωₙ | (T̅_d, t̅ᶜ_d)) or `binned`, and the phase model,
`func/phase_model.jl`; writes `FitDHGModel/P<fgee>/<variant>/DHGModel.db` with the marginals
(and `tcd_dom`, the location of the dominant group),
most probable values and the checks of the models; no sampling, which is `DHGenerator`'s) →
`CalibrationData` (writes `CalibrationData/P<fgee>/CalibrationData.db`: the reference sea state,
cut-off and thresholds of the calibration cases, the FOWT; `ValidationData` the same for the
validation pairs of a FOWT, `ValidationData/ValidationData.db`) → `DHGenerator` (reads `DHGModel.db`
and the case database of `DHGen_IO.data_role`; with `DHGen_IO` and `DHGFunctions` a self-contained group that
includes nothing from `src/func` or `WAVEGEM.jl`) → `PostOFastCalibration` → `PostSetsCalibration` (`SetsSummary.jl`: every set
over the cases, the sets side by side, the reconstructions event by event, the generator check
for the DHG sets). OW3D and OpenFAST run outside Julia before and between these. `PostOFastCalibration` and `PostOFastValidation` are batch scripts on one core,
`HyperGroupsResponse.jl` (responses normalised by the equivalent JONSWAP of the case). DHG post-processing has a **calibration chain** (`PostOFastCalibration` →
`PostSetsCalibration`, FOWT 1 on the calibration cases) and a **validation chain**
(`PostOFastValidation` → `PostSetsValidation`, other FOWTs, depths and sea states).
`PostOpenFast` (V01, per run) is no longer read by the route (2026-12-12); retiring it waits for
the baseline check. Stages are being turned into functions that the batch scripts call (plan,
phase 5; `ERGEEs`, `ReEvent`, `CleanDatasets`, `HyperGroupsResponse`, `StatsERGEEs` and `SetsSummary` are done): pass data and settings as
arguments, not globals. Each stage has one script; the old V01 versions are in
`sandbox/retired_src/`. The calibration chain no longer uses version folders (2026-12-14, see
Data layout); the validation chain reads its OpenFAST outputs from the same
`HyperGroupsResponse/MaxFair/` folders and writes `TotStats/<FOWT>/PostOFastValidation/`.
Check `docs/src/scripts.md` before editing a script outside the chain.

## Pitfalls
- **Same function names, different files.** `fcsd_wg`, `recon`, `gauss_fun`, `dTdτ`, … are
  defined in several of `fugees.jl`, `gausgress.jl`, `cosgress.jl` and `DHGFunctions.jl`, with
  different return values; the file included last wins. Check which file a script includes
  before editing a helper.
- **Copies in `DHGFunctions.jl`.** The generator group is self-contained, so `DHGFunctions.jl`
  holds copies of the `src/func` functions it uses (`cond_model.jl`, `phase_model.jl`,
  `SQLiteQuery.jl`, `wave_theory.jl`, …). Fix a function in `src/func`, then copy it there:
  `test/test_dhgen.jl` fails while a copy differs from its source.
- **Hidden globals.** Many helpers read globals of the calling script (`g`, `d`, `Ldom`, `Hₛᴿ`,
  `JP`, `cb`, `enrg_2nd`, …), so a helper's behaviour can depend on script state. Moving code
  into a function exposes them as `UndefVarError`s: turn them into arguments (as done for
  `Tcut` in `regress_gauss_fun`).
- **Database layer.** `src/func/SQLiteQueries.jl` only includes `SQLiteSchemas.jl`
  (`init_*_db`), `SQLitePopulate.jl` (writers) and `SQLiteQuery.jl` (readers); add new functions
  to those. Tables keyed by an auto-increment `id` (`Fmoor_quants`) append duplicates on
  every rerun.
- **Old folder layout.** Some scripts and helpers still build `<case>/0/…` paths without the
  depth and FOWT folders (see `docs/issues.md`).

## Tests
- `test/` is the test suite: `julia --project=. test/runtests.jl` from the repo root (about
  30 s, no simulation data needed; there is no `Pkg.test` setup and no CI). One file per area
  (`test_database.jl`, `test_wave_theory.jl`, `test_regression.jl`,
  `test_signal_processing.jl`, `test_decomposition.jl`, `test_ergees.jl`, `test_reevent.jl`, `test_peak_dist.jl`, `test_clean.jl`, `test_stats.jl`, `test_jpd.jl`, `test_hgresp.jl`, `test_snapshots.jl`, `test_sets_summary.jl`, `test_dhgen.jl`), each loading its helpers into its own module.
- Known bugs from `docs/issues.md` are `@test_broken`; when a fix makes one pass, the suite
  reports "Unexpected Pass": turn it into `@test`. Add a test for each fixed issue.
- `test/data/schemas.txt` is a snapshot of all database schemas; after an intended schema
  change regenerate it with `WAVEGEM_UPDATE_SNAPSHOTS=1` and review the diff.
- The old exploratory scripts are in `sandbox/` (git-ignored, local only).

## Data layout (`library/`)
- Folder hierarchy: `library/SE/<case>/d<depth>m/<run>/<phi_id>/{postOW3D,postOFAST/<FOWT>}`
  and `<run>/Decomposition/`. Run `0` is the case summary folder:
  `<case>/d100m/0/<FOWT>/` holds `OFastResp_*.db`, `CWEs/` (`CWEs_*.db`; `<CET label>/ERGEEs_*.db`,
  `ReEvent_*.db`) and one folder per stage (`stage_dir`, `src/func/directories.jl`):
  `CleanDatasets/P<fgee>/CleanDsets_*.db`, `StatsERGEEs/P<fgee>/`, `HyperGroupsResponse/`
  (`HyperGroupsResp_*.db`, one per case, and the OpenFAST outputs `MaxFair/<set folder>/`:
  `DHGs/`, `DHGs_E99/`, `ReFoGWs/`, `ReFoGWs_P1/`).
  Old `V02/` folders (`P1`, `P2`, `P12`, old `ReEvent_*.db`, `postOFAST/`) are no longer
  written by the calibration chain. Per-event outputs:
  `CWEs/<case_str>/EV_<run_id>_<local_id>/<module>/` (`ERGEEs/`, `ReEvent/`), keyed like the CWEs database; the old run-folder `EV<n>/` numbering differs. Statistics and models of all
  cases of a FOWT: `library/SE/TotStats/<FOWT>/<script>/[P<fgee>]/` (`totstats_dir`; e.g.
  `1_OC4Semi/AggregateCleanDBs/P1/CleanDsets.db`, `1_OC4Semi/StatsERGEEs/P1/ERGEEsStats.db`,
  `3_OC4Semi_OG/PostOFastValidation/`). The chain scripts from `AggregateCleanDBs` on save their figures in a `figures/`
  sub-folder of their output folder (`fig_dir`), per case and in `TotStats`.
  The pipeline uses runs 1–20. See `library/README.md` (layout, case names, OW3D files,
  acronyms).
- Run groups (`plan.md` 4f, since 2026-12-21): the validation pairs (LEF, LGJ, LIL d100m with
  FOWT 1; LCF, LEF, LGJ, LIL d200m with FOWTs 3, 4) are in `<case>/<depth>/validation/` (own
  `<run>/` and `0/` folders; `ExtElev/…/validation/`, `out/<FOWT>/<case>/validation/`), while
  their OW3D output (`postOW3D/`, `Decomposition/eta0`–`eta3`) stays at the depth level. Scripts
  find them with `group = "validation"` in `WAVEGEM.jl` (with `fcoff = false`, `fgamma = true`;
  `PostOFastValidation` sets it itself), `ofpipe` with `--group validation`, `DHGenerator` with
  `data_role = :validation`. With `group = ""` the d200m cases have no `0/` folder any more.
- Case codes come from `js_case` (`src/func/directories.jl`): `L` (long run), a letter for Tₚ
  (A = 8 s … I = 16 s) and one for Hₛ (A = 1 m … L = 12 m), e.g. `LEG` = Tₚ 12 s, Hₛ 7 m.
  γ is not in the name. Calibration cases: LAE, LAF, LCF, LCG, LCH, LEG, LEH.
- `phi_id` 0–3 = phase shifts (0 = original/random, then successive π/2 shifts);
  `prb_id` selects the OW3D probe position.
- SQLite databases: schema/docs in `library/databases/` (`CreateTables.sql`,
  `var_naming` maps math symbols ↔ ASCII column names). Helpers in `src/func/SQLite*.jl`.
- **Git tracks only `library/SE/**` code/input files and `*.db`**; everything else in
  `library/` is ignored (large simulation output). Never commit simulation output or figures there.

## Conventions
- Physics notation uses **Unicode identifiers** (`Hₛ`, `Tₚ`, `γ`, `ρ`, `fᶜᵘᵗ`, `Nᴰᴴᴳ`, …).
  Keep using them in code; use the ASCII names from `var_naming` only for database columns.
- SI units throughout; comments note units in `[brackets]`.
- Plotting: `Plots.jl` with the GR backend, Computer Modern fonts, `ColorSchemes.darkrainbow`;
  `PGFPlotsX` for publication figures.
- "Calibration", not "training", for the cases and chain the DHG model is fitted on (it is
  not machine learning).

## Known issues
- Bugs and loose ends are logged in `docs/issues.md` (file:line, function, what is wrong,
  effect, date found). When you notice one while working on something else, add it there
  instead of fixing it unasked. Read it on demand, not at session start.
- When fixing an entry, remove it in the same change; if the fix changes methodology, add a
  `docs/methodology.md` entry.

## Checking a change without the full data
- Test in proportion to the change:
  - settings (`WAVEGEM.jl`) or a single script: only the test files that load the changed
    code (`grep` `test/` for the file), plus a direct check of the change itself;
  - shared helpers in `src/func/`, database code or the decomposition: the full suite
    (`test/runtests.jl`);
  - before a commit that touches code: the full suite once;
  - docs only: no tests.
- For code the tests do not cover, load the helper file with the
  packages it uses and the globals it reads (see the test files), and call it on synthetic input. For database code, create temporary `.db` files (outside `library/`) with
  the `init_*_db` functions and round-trip rows through the writers and readers; compare
  schemas with `sqlite_master` when a schema may have changed.
- Some source files use CRLF line endings (e.g. `signal_processing.jl`, `jonswap.jl`,
  `DHGFunctions.jl`); keep them when editing.

## Documentation
- Documenter.jl site: `julia --project=docs docs/make.jl` from the repo root, output in
  `docs/build/` (git-ignored). Hand-written pages are in `docs/src/`; the function reference and
  database tables are generated from the source by `docs/generate.jl`, which parses the code
  without loading it. Describe a function with a docstring or a comment directly above it.
  In docstrings avoid "] (" (Markdown reads it as a link) and use [`name`](@ref) only for
  functions in the same file.
  When adding, renaming or retiring a script, update `docs/src/scripts.md`.

## Decision log
- Architectural, coding, data, database and workflow decisions (and why) are recorded in
  `docs/decisions.md`; methodological decisions (physics and statistics) in
  `docs/methodology.md`, written in detail: the decision, the problem, the evidence, the
  reasoning, the consequences and what is open; a wholly replaced entry moves to
  `docs/methodology-archive.md`, leaving a one-line pointer. Before changing a pipeline
  stage, read the sections of both that cover it (find them from the headings); add an entry
  when a new decision is made.
- Archives: `docs/plan-archive.md`, `docs/issues-archive.md`, `docs/methodology-archive.md`
  hold completed plan items, fixed issues and superseded methodology entries. Read them only
  when asked.

## Current plan
- `docs/plan.md`: the agreed order of work (tidy `test/`, definitive script versions, main-route
  fixes, versionless role-based data layout). Read it when starting work. It holds open work
  only: when an item is done, move it with its results to `docs/plan-archive.md`.
  Where work stands: phase 3, item 0 (FOWT 1 calibration rerun). The OpenFAST campaign
  (step E), `BatchPostOFast` on the 7 cases with the empirical threshold (step F) and the
  CWEs rebuild (step G) are done (2026-12-13, MaxFair); H: `BatchERGEEs`, `BatchReEvent`, the
  ReFoGWs/ReFoGWs_P1 OpenFAST runs, `BatchCleanDatasets` (event condition, `margin = 0`: 473 of
  950 events kept), `BatchStatsERGEEs` and `PostSetsCalibration` done on the 7 cases
  (2026-12-15), with the long-run reference GEV on all CWEs (`methodology.md` §5.3);
  `DHGModel` refactored and run on the new data (2026-12-15: module + `FitDHGModel`,
  `DHGModel.db` read by `DHGenerator`; `methodology.md` §5.5–5.12: the phase ϕₙ von Mises about
  one carrier through the elevation crest, the dependence statistics and fit metrics stored,
  and two variants, `direct` (the default: Ωₙ | (T̅_d, t̅ᶜ_d), A̅ | t̅ᶜ_d by maximum likelihood with
  one shared second Gaussian) and `binned` (kept to revert to; `DHGen_IO.model_variant`));
  `DHGenerator` refactor started (2026-12-15): self-contained with checked copies,
  `CalibrationData.db`, screening on the JONSWAP scale (`methodology.md` §5.13, Sₘₐₓ ≤ 0.5); it
  stays a script (no stage function, author's decision 2026-12-16); the first unscreened set
  (`DHGs`, LEH) is analysed (`methodology.md` §5.15); now the coding fixes and changes of its
  ideas, the new DHG sets after them (author, 2026-12-16): done, idea 8 (`resp_correlations`
  of `<Set>_post.db`, `GF_siweh` in the response tables; the responses of the 7 cases regenerated by the author,
  checked 2026-12-17) and
  idea 3 (E̅ > 1 in every DHG, `methodology.md` §5.13; `E_JS` in `CalibrationData.db`; the old
  LEH `DHGs` set to be isolated by the author before the next one; isolated in `bench/`, 2026-12-16), and the
  bound Hmax ≤ Hrem of the DHG waves (`Nw`, `Hrem` in `CalibrationData.db`; `methodology.md` §5.13; the
  NewWave's Tz fixed; its OpenFAST runs and `newwave` rows redone by the author, checked
  2026-12-17), and the coding fixes (2026-12-16: the
  DHG sets in their own folders `library/DHGs/<FOWT>/<set>/` and ofpipe `<wt>/<set>/`; sanity check
  4 and `generator_check` against the phase model's band). Idea 7b and the number of GEEs per
  DHG done 2026-12-17 (below). Done 2026-12-16: the GEE fences moved from
  `CleanDatasets` to each marginal fit of `StatsERGEEs` (table `fences`), `FitDHGModel` on all the
  GEEs of the kept events, N̅ the median of its marginal (`methodology.md` §5.2, addition; the
  chain rerun). Since 2026-12-17 the fences of T̅_d, t̅ᶜ_d, Ωₙ are back in `CleanDatasets` (the
  Ωₙ model fitted worse without them; `StatsERGEEs` does not fence the three again, `prefenced`;
  §5.2, addition of 2026-12-17; chain rerun, 2982 GEEs). The number of GEEs per DHG
  (2026-12-17, §5.15): N = ⌊N̅·ΔT̅ₑᵥ·ϵₛₛ⌋, any count, the extra GEE before the central one; record
  max(nextpow2(T₀ₛ·N/N̅), 256 s) (5–9 GEEs, 256 s on the 7 cases; was 7 or 15, 256 or 512 s).
  Idea 7b done (2026-12-17, §5.15): the GEEs placed one at a time from the central one, each
  redrawn whole until the pair with its neighbour has two envelope maxima (`gee_place`). Two LEH
  sets run on it (2026-12-17, §5.15): every pair tested (`resolve_pairs = :all`, in `bench/`) and
  only the central GEE against its neighbours (`:central`, the current `DHGs` set): efficiency
  about the same, `:central` a heavier upper tail, closer to the long-run GEV. The same two on LAF
  (Tₚ = 8 s, 9 GEEs, 2026-12-17, §5.15): `:central` again more efficient with a heavier tail, but
  there mostly from unresolved pairs (137 of 200 DHGs) and waves above the CWE range; in both sets
  about half the DHGs respond below the smallest CWE peak, the steepness limit binds and the
  response peak comes late (slow surge). Decided 2026-12-17 (the author, §5.15): `:all`; a crest
  window, a left-heavier placement and the energy screening not pursued for efficiency. Next: the
  interval drawn through s = Δt̅ᶜ_d/(T̅ᵢ + T̅ᵢ₊₁), which in a scratch check of the chain reproduces the
  data's spacing, widths and Gₘₐₓ, the test of `:all` then rarely acting. Decided (the author,
  2026-12-17, §5.15): s − 1/√2 ~ Gamma on the intervals of kept GEE pairs within 1/√2 and the upper
  IQR fence; A̅, T̅_d and s of a new GEE by quantiles held fixed, the position by a fixed point; a DHG
  with a GEE envelope cut by the record rejected and counted. Implemented 2026-12-17 (decisions.md:
  `StatsERGEEs.pair_s` and row `s`, `BatchStatsERGEEs` `fs`, `FitDHGModel`, `gee_place(…; s_Fit)`,
  `DHGen_IO.interval_model = :s`, `resolve_pairs = :all`); checked on scratch copies and dry runs
  on LEH and LAF; the library `ERGEEsStats*.db` and `DHGModel.db` (both variants) rewritten
  2026-12-17. LAF result (200 DHGs, 2026-12-17, §5.15): the spacing and Gₘₐₓ of the DHGs lie on
  the data, every pair resolved; the response matches the ReFoGWs_P1 (the benchmark: the generator
  is calibrated on them) and exceeds them from the 25th percentile up, 37 % below the smallest CWE
  against 44 % of the reconstructions; the efficiency of `:central` without its overlap. The LEH
  set with s and `:all` is running into `DHGs/`. The earlier sets are kept suffixed
  (`HyperGroupsResp_<label>--all/--central.db`, `bench/DHGs_post_<case>--all/--central.db`, DHGs
  in `bench/`); `bench/DHGs_post_LAF--all.db` also holds the LEH `:central` rows; there is no LEH
  `:all` post database. The current `DHGs_post.db` holds the LAF s set.
  Open: the upper tail of the response (DHG 95th percentile above the largest CWE; needs more
  CWEs, hence longer simulations), the Gₘₐₓ reference, the widths near the peak. Not pursued
  (the author, 2026-12-17): s | location; the thin upper tail of s is not an issue. The data pairs
  of GEEs are the intervals (`Dt`: time-adjacent before fencing), not the kept GEEs taken in order
  (the error of the first s analysis, corrected in §5.15).
  `sandbox/compare_dhg_sets.jl [case_id]` (git-ignored, read-only; default LAF) prints the §5.15
  comparison tables of the Weibull `:all` and `:central` sets and the current s set of a case.
  Done 2026-12-17 (`methodology.md` §5.15 idea 1): `BatchStatsERGEEs` (`frp1`, pass 1) fits the
  wave metrics of the ReFoGWs_P1 of the kept events, per case and pooled, unfenced, one family per
  metric, as `<metric>_rp1` rows of `distributions` / `GEV_Distros` (no schema change); s_min not
  fitted. Checked into scratch folders; the library `ERGEEsStats*.db` rewritten 2026-12-17.
  2026-12-18 (author's decision, `methodology.md` §5.3, decisions.md): the long-run reference of
  F̅ⁱ is a GPD over F̅ⁱ₉₉ₜₕ instead of a GEV. A GEV on all the CWEs fitted badly, with NMSE up to
  0.73 (LEG) and 0.64 (LAF); the GPD's NMSE is 0.008–0.036. There are new tables `GPD_Distros`
  (per-case `ERGEEsStats_<case>.db`) and `GPD_long_Fi_norm`, `GPD_DHGs_F99_Fi_norm`
  (`<Set>_post.db`), and the GEV tables stay. The set summary compares Δσ and Δξ instead of Δμ.
  ΔQ₂ and ΔF_NW use empirical medians. `PostOFastCalibration` draws the comparison figures for
  each family against itself: `<case>_cmpr_*` (GEV) and `<case>_cmpr_gpd_*` (GPD).
  Code and tests are done; `BatchStatsERGEEs` (per case) and `PostOFastCalibration` (fstats) were
  rerun on the library databases (2026-12-18), which hold the GPD tables.
  2026-12-19 (the author's decision, `plan.md` item I, `methodology.md` §5.16 last addition): the
  exact CWEs (`event.Elev`) run from rest are the benchmark of the reconstructions. They form the
  set `cwe_iso` (`ofpipe cwe`, `cwe_iso_calibration.fish`), and the code is ready; the
  campaign and `PostOFastCalibration`/`PostSetsCalibration` on it are done (2026-12-19). Result
  (§5.16, "Results"): of the reconstructions' median shortfall (F_P1/F_long 0.920) the start at rest
  is ≈ 2.3 % (3–5 % at Tₚ = 8 s, < 1 % at 12 s) and the reconstruction ≈ 4.7 % (most at 10 s); the
  DHGs carry the same isolation penalty against the long runs. `StateSnapshots.jl` (2026-12-19)
  stores the state of the FOWT at the start and the peak of each run of a set and of each CWE in
  its long run (`state_snapshots` of `HyperGroupsResp_<case>.db`), run on the 7 cases. First
  readings (§5.16, last additions): the isolation penalty is a surge deficit at the peak, not
  predicted by the raw state at the start; the idea of chaining the DHGs is logged, not decided.
  Next (plan item I): `paired_recon` with cwe_iso, the low-passed slow-surge state.
  2026-12-20: the validation chain (`plan.md` R3, "The validation chain", steps 1–5) while
  `ofpipe full` runs on the validation pairs; step 1 done (`BatchPostOFast` takes the runs from
  `Decomp_<case>.db` and stops when the flags of `WAVEGEM.jl` do not match its provenance). The
  validation scripts stay dedicated; run groups `<case>/<depth>/validation/` (`plan.md` 4f)
  decided 2026-12-21, code done and the validation-only sea states moved the same day
  (`WAVEGEM.group`, `paths(…; group)`, `extelev_run_dir`, `ofpipe --group validation`,
  `MoveRunGroups.jl`; set `group = "validation"` for the validation pairs): the OW3D output (with the decomposition's inputs
  `Decomposition/eta0`–`eta3`) stays at the depth level, a group holds everything from the
  decomposition's outputs on (`Full.Elev` in `ExtElev/<case>/<depth>/<group>/<run>/`), `validation/` has its own decomposition with the
  validation settings also on the shared calibration sea states, FOWT 2 is a validation FOWT
  (`decisions.md`). 2026-12-21: the OpenFAST runs (1–5) of every validation pair done, with the
  template's SeaState cut-offs instead of 5/Tₚ (negligible, kept; `echo_check` now warns;
  `ofpipe` sets `WvLowCOff`/`WvHiCOff` from now on, fcut = 5/Tₚ or `--fcut`; `decisions.md`);
  `BatchPostOFast` run on FOWTs 3 and 4 (d200m) and FOWT 1 (d100m); step 5
  (`test_ergees.jl` on fixed settings) done. Step 2, code done (2026-12-21): `ValidationData.jl`
  (`ValidationData.db`, FOWTs 1, 3, 4 written) and `DHGen_IO.data_role`/`fowt`/`case_id` (a custom
  case is now a row of a hand-filled `CustomData.db`); next the DHG sets of the pairs. Decided (the author,
  2026-12-21, `methodology.md` §5.3): `Events` runs on the validation pairs, and
  `PostOFastValidation` fits the long-run GPD on their CWE peaks. 2026-12-21: the DHG sets of the
  pairs generated and running in OpenFAST (FOWT 1 LEF done), `Events` run on the 11 pairs, old
  `HG_<n>` files and DHG databases deleted; `PostOFastValidation` tidied (`long_cwe_peaks`, the
  correlations with a CWE reference without ERGEEs, `WAVEGEM.validation_pairs`), dry run on
  FOWT 1 LEF; next its runs on the pairs (`plan.md` R3 step 3).
  The margin (0) and the ERGEEs low-pass
  stay as they are (`methodology.md` §5.2, §5.4). Step R (settings frontend and stage
  functions): R1 and R2 are done (2026-12-11); R3: `ERGEEs`, `ReEvent`, `CleanDatasets`,
  `PostOFastCalibration`/`PostOFastValidation` (`HyperGroupsResponse`) done (2026-12-14),
  `StatsERGEEs` (`BatchStatsERGEEs`) and `SetsSummary` (`PostSetsCalibration`) done (2026-12-15).
- Paper figures, Part II (since 2026-12-24): `src/PaperFigsPartII.jl`, staged in
  `library/paper_figures/Part_II/`; Figs 2, 4–9, the appendix boxplots (A.11, A.12, A.x,
  A.13) and the new figures N1–N4 (isolated-CWE benchmark, slow-surge share, GEV vs GPD, CWE
  durations) done (2026-12-24), all on clean commits; all points settled; left: the hand-back to the paper repo
  (`handback_notes.md` in the staging folder)
  (`plan.md`, "Paper figures, Part II"; `decisions.md`, Repository and workflow).
- Paper figures, Part I (since 2026-12-24): `src/PaperFigsPartI.jl`, staged in
  `library/paper_figures/Part_I/`; all 14 figures done and accepted (2026-12-25). Both parts share
  `src/func/paper_figs.jl` and are on the clean commit `c93fa59`; left: the hand-back to the paper
  repo (`handback_notes.md` in the staging folder; `plan.md`, "Paper figures, Part I").
