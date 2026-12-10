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
  used by the multi-FOWT post-processing (`PostOpenFastSimple`, `PostDHGsSimple`).
  `TotStatsV02/` holds the training statistics (`P1`, `P2`, `P12`, `P1_Dirty`, `HyperGroup`).
- Training vs validation is a property of a **(case, FOWT)** pair, not of a case folder:
  `LAE/d100m` is one OW3D sea state used by FOWT 1 (training) and FOWT 2 (validation). Cases on
  disk: FOWT 1 at d100m: LAE LAF LCF LCG LCH LEF LEG LEH LGJ LIL; FOWT 2 at d100m: the 7 training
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

1. Rename `ERGEEs_V02.jl` → `ERGEEs.jl`, `StatsERGEEs_V02.jl` → `StatsERGEEs.jl`,
   `HyperGroup_V02.jl` → `HyperGroup.jl` after moving the old files of those names to the
   exploratory/backup folder. Rename the module (`module ERGEEs`) and update `BatchERGEEs.jl`.
2. Decide the variants: keep `PostOpenFastSimple` and `PostDHGsSimple` (multi-FOWT) under
   final names, or keep both pairs; retire `ReEventAlt`, `PostOpenFastDHGs`, `PostOpenFast`,
   `ReEvent`, `StatsERGEEs` (V01) and other scripts outside the main route
   (`docs/src/scripts.md` lists them) to the backup folder.
3. Check `include` lines and `docs/src/scripts.md`; run `test/runtests.jl`.

This phase renames scripts only, so check it with `test/runtests.jl` and by confirming that
every `include` resolves; the pipeline baseline comes later (phase 3, item 2). Folder names
such as `ERGEEs_V02/` are left for phase 4, so the scripts keep finding their data.

## Phase 3: fix the issues on the main route

Main route: `BatchPostOFast` → `Events` → `BatchERGEEs` (+ `ERGEEs`) → `BatchReEvent` →
`CleanDatasets` → `StatsERGEEs` → `DHGenerator` → `PostOpenFastSimple`. Order:

1. **ERGEEs: event input and batch use** (`docs/issues.md`, first and `read_lin_elev` entries).
   - Read the linear event from `CWEs_<case>.db` (`time_histories.lin`) instead of `event_lin`
     text files; fix the query (`SELECT time, lin AS elev FROM time_histories …`) or change
     `read_lin_elev` to take the column; open the database inside the module.
   - Take `evID` and the paths from the batch caller, not from `WAVEGEM` (otherwise every
     batch iteration processes the same event).
   - Same change in `BatchReEvent` if it also reads `event_lin`.
2. **Record the pipeline baseline** (once item 1 runs). Pick one training case (e.g. `LAE`,
   d100m, FOWT 1; one or two runs). First copy its current outputs outside `library/` (case
   databases, its rows in the combined `TotStatsV02` databases, a few `ERGEEs_V02/` and
   `ReEvent_V02/` event folders), then rerun the main route on it and keep the new outputs.
   Write a small script that compares two sets of databases table by table (row counts, then
   values within a tolerance). Every later fix and phase 4 is checked against this baseline.
3. **Reruns duplicate data**: `combine_clean_dbs` (`CleanDatasets`), `add_gev_quantiles`
   (`StatsERGEEs`): clear the tables, or delete and recreate the combined databases, at the
   start of a run.
4. **Connections left open**: `init_ofastresp_db` (`BatchPostOFast`, `PostOpenFastSimple`),
   `read_tcr_dom` (`CleanDatasets`).
5. **Hidden global**: `extreme_event_process` writes `enrg_2nd` (`PostOpenFastSimple`); pass it
   in.
6. **Regression scaling** (methodology, decide before changing): `gausgress.jl` weights the
   descent rate with `dτ`, `fugees.jl` with `dt`; `dGdT` returns −∂g/∂T. Check that the
   regression in `ERGEEs` is what you intend and record it in `decisions.md`.
7. **Smaller**: `derivatives` end points (used via `DHGenerator` and `PostOpenFastSimple`,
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
library/SE/<case>/d<depth>m/<run>/Decomposition/events/EV<n>/{ERGEEs, ReEvent}/   (was *_V02)
library/SE/<case>/d<depth>m/0/<FOWT>/                  OFastResp_*.db, CWEs/, ReEvent_*.db,
                                                        stats/P1, P2, P12   (was V02/)
library/SE/Stats/training/P<fgee>/                      CleanDsets.db, ERGEEsStats.db, HyperGroup/
                                                        (was TotStatsV02/)
library/SE/Stats/validation/<FOWT>/                     post-processing over the validation
                                                        pairs (was TotStats/<FOWT>)
library/archive/                                        untracked: V01/, old ERGEEs/, ReEvent/,
                                                        TotStats (V01 parts), P1_Dirty
```

**4b. Centralise paths, layout unchanged.** Add functions to `src/func/directories.jl`
(e.g. `case_fowt_dir`, `stats_dir(:training, fgee)`, `stats_dir(:validation, fowt)`,
`event_dir(...; stage = :ergees)`) that return **today's** paths, and replace every hard-coded
`"V02"`, `"TotStats*"`, `"ERGEEs_V02"`, `"ReEvent_V02"` with them. Check that each script builds
exactly the same paths as before (print and compare), then commit.

**4c. Case registry.** One place (e.g. `src/func/cases.jl`) defines the training pairs (the 7
cases × FOWT 1) and the validation pairs (all others on disk), with depth. Replace the ~12
hard-coded `cases` lists with a role (`:training`, `:validation`) or an explicit subset;
`DHGen_IO.fcase` uses the registry. Statistics and DHG generation read training pairs only;
validation scripts loop over validation pairs.

**4d. Move the data.** A migration script with a dry run that prints every `mv`, a manifest
of old → new paths, and a reverse mode; `mv` within the same disk (no copying 77 GB). First
move V01 data and old `ERGEEs/`, `ReEvent/` folders to `library/archive/`, then rename
`ERGEEs_V02/` → `ERGEEs/` etc. Switch the functions from 4b to the new layout in the same
commit. Update `.gitignore` (tracked databases move: git shows them as renames), the
`library/README.md` tree and `docs/`.

**4e. Verify** with `test/runtests.jl` and by rerunning one case end to end against the
baseline.

## Open decisions (yours)

- Name of the exploratory folder; whether retired `src/` scripts go there too.
- Keep or delete the V01 data in `library/archive/` (it is local only).
- Which of each variant pair becomes definitive (`PostOpenFastSimple` vs `PostOpenFastDHGs`,
  `PostDHGsSimple` vs `PostDHGs`).
- Whether `P1_Dirty` is still needed.
- Whether validation of FOWT 1 on the training cases (e.g. NCDHGs, ReFoGWs runs) counts as
  training or validation output.
- Target layout details in 4a.
