# WAVEGEM decision log

Architectural, coding, data-layout, database and workflow decisions, with the reason for each.
Methodological decisions (physics and statistics) are in `methodology.md` (since 2026-12-13).
Newest entries go at the top of their section. Format: **Decision** — why. *(when / where)*

Seeded on 2026-12-10 from the Claude Code sessions of 2026-12-07 and 2026-12-09 and from the
code. Review and correct as needed.

## Methodology

Moved to `methodology.md` on 2026-12-13 (with the methodological entries of the sections
below: OpenFAST input, CWE time origin, skipped events, ERGEEs methodology).

## Data handling and edge cases

- **`PostOFastValidation` fits the long-run GPD itself and writes the correlations; the
  validation pairs are `WAVEGEM.validation_pairs`.** The long-run sample comes from the new
  `long_cwe_peaks(ofastresp_db, cwes_db; CET, Fref)` (`func/hgresp_io.jl`): the peaks of
  `resp_extremes` without the events in `skipped` of `CWEs_<case>.db`. It is fitted with
  `gpd_summary(Fi, F̅ⁱ₉₉ₜₕ)` and written as `GPD_long_Fi_norm`, so the `cmpr_gpd` figures are
  drawn as in calibration. With `fcorr`, the DHG set's metrics use the GEEs of
  `library/DHGs/<FOWT>/<set>/DHG_<case>.db`. The CWE reference uses
  `cwe_metrics(cwes_db, nothing, …)`: with no ERGEEs database it has no `Gmax` and `s_min`
  columns. The case list is the FOWT's validation pairs. They moved from `ValidationData.jl` to
  `WAVEGEM.jl` (`validation_pairs`), next to the calibration `cases`, and both scripts read them
  there. The d100m list loses the 7 calibration cases, so `case_no` of the `<Set>_post.db` rows
  is the index among the FOWT's pairs (LEF = 1 for FOWT 1, LCF = 1 for FOWTs 3 and 4). `sets =
  ("dhg",)` by default, since the pairs have no `DHGs_E99`. `Ldom` follows the FOWT's depth in
  the settings of each FOWT. — The validation pairs have no `CleanDatasets` or `StatsERGEEs`
  (`methodology.md` §5.3, addition of 2026-12-21). They have no ERGEEs either; the author chose
  (2026-12-21) a CWE reference without the GEE metrics over running `BatchERGEEs` on the pairs,
  which can still be added later without changing the code. Checked: `long_cwe_peaks` gives
  `Fmoor` of `CleanDsets_<case>.db` on LCF (166 peaks, mean 0.6901) and LEH (136, 1.283), sorted
  values equal. `test_hgresp.jl` covers `long_cwe_peaks` (none skipped, one skipped, another
  CET's skip ignored, a missing database stops) and `cwe_metrics` without ERGEEs. A dry run on a
  scratch copy of FOWT 1 LEF: 200 DHG responses; long-run GPD of 42 peaks over 0.622, ξ −0.189,
  σ 0.124; DHGs over F̅ⁱ₉₉ₜₕ 133 of 200, ξ −0.064, σ 0.200; `resp_correlations` with 7 set and 5
  CWE metrics; `cmpr_gpd_*` figures. *(2026-12-21; `PostOFastValidation.jl`, `hgresp_io.jl`,
  `WAVEGEM.jl`, `ValidationData.jl`, `test_hgresp.jl`)*

- **`Events` takes the runs of a case from the decomposition: every run of the `provenance` of
  `Decomp_<case>.db` that has OpenFAST responses (`resp_stats` of `OFastResp_<case>.db`, new
  reader `read_resp_runs`), or a `runs` subset; no longer `Nruns = 20`.** A decomposed run without
  responses is skipped with a message; a subset naming a run that is not decomposed or has no
  responses stops the script. The check comes before `CWEs_<case>.db` is opened, so a wrong
  `runs` leaves it untouched. — The validation pairs have 5 runs (LEF d200m 10 decomposed, 1–5
  run in OpenFAST), so `1:20` failed on them (`Events` runs on the validation pairs first,
  `plan.md` validation step 3). The runs with responses come from `resp_stats`, not
  `resp_extremes`, because a run can have no extremes: it is then processed with no events, as
  before. Same pattern as `BatchPostOFast` (entry below), which also reads the provenance.
  Checked: the selection lines of the script on the library databases (LAE: 1–20; LEF d200m FOWT 3:
  1–5, runs 6–10 named as skipped; LIL d100m FOWT 1: 1–5; `runs = 2:4` kept; `4:7` and `9:12`
  stop, naming the runs); `test_database.jl` (the reader: runs with and without extremes,
  sorted, once each; an empty database). `Events` itself not run. Addition (the same day, the
  author's request): `Events` also stops when the settings of `WAVEGEM.jl` (`fcoff`, `fgamma`,
  FOWT) do not reproduce the decomposition, as `BatchPostOFast`: its `fcut` normalises the CWEs
  (`JP`). The check is now one function, `check_decomp_provenance(prov, cs, S)`
  (`func/case_setup.jl`; tstart equal, fcut to 1e-9, γ to 1e-3, the error naming the run, both
  values and the flags), called by both scripts; `BatchPostOFast` lost its inline copy, same
  behaviour. Checked: tests in `test_wave_theory.jl` (both settings pass on their own provenance
  and stop on the other's, one run off stops, an empty provenance stops, the message names the
  run and flags); on the 14 `Decomp_*.db` of the library each passes with its own settings, the
  calibration cases stop with the validation flags, and the validation pairs are not found with
  the calibration ones (`group = ""`). *(2026-12-21; `Events.jl`, `BatchPostOFast.jl`,
  `case_setup.jl`, `SQLiteQuery.jl`, `test_database.jl`, `test_wave_theory.jl`)*

- **`ofpipe` sets the first-order SeaState cut-offs per case: `WvLowCOff` = 2π/Tₑ, `WvHiCOff` =
  2π·fcut, with fcut = 5/Tₚ by default (as γ is DNV by default) or fixed with `--fcut`; the
  calibration scripts pass `--fcut 0.53125` (1/Tₑ + 1/2). `echo_check` warns instead of
  stopping when Wave1Elev1 differs from the processed linear elevation.** Until now `ofpipe` left
  `WvLowCOff`/`WvHiCOff` at the template's values: FOWT 1 2π/Tₑ and 2π·0.53125 rad/s (the
  calibration band, so the calibration runs matched), FOWTs 3 and 4 0.1963 and π rad/s. The
  validation runs of 2026-12-20/21 (fcut = 5/Tₚ) therefore passed the band from 5/Tₚ up to the
  template's limit, and `BatchPostOFast` stopped on LEF d200m (FOWT 3, run 1: 0.211 m at
  t = 7857.25 s). Checked: against the template's band the same run agrees to 8.9e-5 m (FOWTs 3
  and 4), so OpenFAST read `Full.Elev` sample by sample; the extra band (0.417–0.5 Hz) holds
  4σ ≈ 0.023 m against 5.77 m up to fcut (≈ 0 % of the energy). The author keeps those runs
  (LCF d200m, fcut = π rad/s, matches anyway); reading the limits back from the SeaState file
  was judged risky, so the check warns and is read by hand. `ofpipe` (not under git) was backed
  up before the change; its plan shows the first-order band and fcut; `fcut` ≤ 1/Tₑ is refused;
  the cut-offs are written to 8 decimals. Checked: dry runs (default and `--fcut 0.53125`), the
  values written into a copy of the FOWT 3 template, `test_decomposition.jl`. The LIL FOWT 1
  validation run in progress started before the change and keeps the template's band, like the
  rest of that campaign. Checked on every run used (runs 1–5 of FOWT 3 on LCF, LEF, LGJ, LIL
  d200m and FOWT 1 on LEF, LGJ, LIL d100m): against the template's band the largest difference
  is 0.9–2.1e-4 m, against 5/Tₚ 0.21–0.97 m (LCF 9e-5 m); the band above 5/Tₚ holds 4σ =
  0.015–0.075 m against 5.8–11.9 m up to 5/Tₚ, < 0.01 % of the energy in every case.
  *(2026-12-21; `ofpipe` `config.py`, `registry.py`, `runner.py`,
  `cli.py`, `gui.py`, `README.md`; `*_calibration.fish`; `decomposition.jl`, `BatchPostOFast.jl`)*

- **`BatchPostOFast` takes the runs of a case from the `provenance` of `Decomp_<case>.db`, stops
  when the settings of `WAVEGEM.jl` do not reproduce that decomposition, and reads the OpenFAST
  channels by name.** The runs are every `run_id` of `provenance` (new reader
  `read_decomp_provenance`; optional `runs` subset), instead of `NoRuns = 20`: the validation
  cases have 5 runs (LEF d200m 10). For each run, `tstart`, `fcut` and γ (stored to 3 decimals)
  must equal those of `WAVEGEM.case` with the current `whichFOWT`, `fcoff`, `fgamma`, or the
  script stops and names both. The columns of `outD_` are found from the `dataHdr` names
  (`OF_CHANNELS`) rather than taken as columns 2–8. — The validation chain needs `BatchPostOFast`
  on cases with fewer runs; the author keeps the validation scripts and switches the flags of
  `WAVEGEM.jl` by hand (`plan.md` 4f), so the check against the decomposition makes a wrong flag
  stop the script instead of writing an `OFastResp_<case>.db` with another cut-off and γ than its
  `Full.Elev`. `ofpipe` drops a missing channel from `outD_`, which would shift the columns after
  it. The validation case lists stay commented in the script. Checked: the 14 `Decomp_*.db` on
  disk (7 calibration cases with FOWT 1; LEF, LGJ, LIL d100m with FOWT 1; LCF, LEF, LGJ, LIL d200m
  with FOWT 3): each passes with its own settings and stops with the other ones; the channel
  lookup on the LAE run 1 `dataHdr` gives columns 2–8 and names a dropped channel;
  `test_database.jl` (the reader). Not yet run on OpenFAST outputs of the validation cases
  (running). *(2026-12-20; `BatchPostOFast.jl`, `SQLiteQuery.jl`)*

- **The OW3D domain length follows the depth: `WAVEGEM.Ldom = domain_lengths[d]`, 2000 m at
  d100m and 2500 m at d200m** (the `RUN_INFO` of the runs). — `Ldom` was 2000 m for every FOWT,
  while the d200m sea states (FOWTs 3, 4) were simulated in a 2500 m domain, so the decomposition
  record of a d200m case would have started at Ldom/2/υ⁻ = 229 s instead of 286 s (LGJ). Keyed
  by depth rather than by FOWT, since the domain belongs to the OW3D sea state, which FOWTs at
  one depth share. Checked: with the validation settings (`fcoff = false`, `fgamma = true`) the
  record limits reproduce the length of the old `eta_lin` of LGJ, LCF, LIL at d200m and LGJ, LEF
  at d100m exactly, with their γ and fcut; the calibration cases are unchanged (tstart 340 s).
  *(2026-12-18; for the validation decompositions; `WAVEGEM.jl`)*

- **The generator draws the interval of two GEEs through s, from a row `s` that `StatsERGEEs`
  fits and `FitDHGModel` copies; `gee_place` finds the centre by a fixed point; a DHG with a GEE
  envelope cut by the record is rejected and counted; `resolve_pairs = :all`.**
  `StatsERGEEs.pair_s` forms s = Δt̅ᶜ_d/(T̅_d,i + T̅_d,i+1) of the pairs of GEEs adjacent in time in
  an event, both kept, from all its GEEs (the fenced ones break a pair); `stats_dataset(…;
  s_pairs)` fits 1/√2 + Gamma to the values in (1/√2, q₃ + `iqr_k`·IQR] (`S_FLOOR`; row `s` of
  `distributions`, its `fences` row with `x_lb` 1/√2). `BatchStatsERGEEs` (`fs`) reads the GEE rows
  of the kept events with their kept flags (`s_pairs`), per case and pooled; `FitDHGModel` copies
  the pooled row into `marginals` and stops without it. `gee_place(…; s_Fit)` takes `draw(c, u)`, a
  GEE from the quantiles `u = (u_A, u_T)`; with `s_Fit` it draws u and s once, starts from a
  provisional interval of the Δt̅ᶜ_d marginal and iterates c = c_placed ± s·(T̅_d,placed + T̅_d(c))
  until the centre moves less than `tol` (1e-4 T₀ₚ), the GEE returned the last draw so that its
  interval is s·(T̅_d,placed + T̅_d,new) exactly; not converged in `maxiter`, an attempt fails; then
  the resolution test, as before. Without `s_Fit` the interval comes from Δt̅ᶜ_d (`DHGen_IO.
  interval_model = :dtcd`, the old behaviour in distribution, not draw for draw: the GEEs now
  come from quantiles). `DHGenerator` rejects a placed DHG with |t̅ᶜ| + 2T̅_d > t̅ₑ/2 for a GEE
  (`nrej_C`, printed). No schema change (`marginals` and `distributions` hold a family, a shift and
  its parameters). — `methodology.md` §5.15, the interval through s (the author's decisions:
  Gamma above 1/√2 on the intervals of kept pairs, the fixed point with the quantiles held,
  reject and count at the record, `:all`). The pairs from all the GEE rows rather than the kept
  ones in order, which made false pairs across a fenced GEE (the correction of §5.15). The
  stored parameters are rounded to 3 digits as every `distributions` row (Gamma(5.01, 0.079),
  fitted 5.0104, 0.07883). Checked: the suite (`test_stats.jl`: a pair broken by a fenced GEE, the
  fit the MLE of the fenced values, the other rows unchanged, no upper fence without `iqr_k`;
  `test_dhgen.jl`: the width of each GEE that of its own centre, s above 1/√2, s exact with a
  Dirac s at a loose tolerance, the mean and std of s recovered, a width oscillating with the
  centre failing every attempt, the Δt̅ᶜ_d path); `BatchStatsERGEEs` from a copy into scratch
  folders (`frp1` off: the LAF `HyperGroupsResp_Hs6_Tp8.db` is now `--all`/`--central`): every
  other row identical in the 16 databases, the pooled P1 s 2286 of 2391 pairs, fence 1.620;
  `FitDHGModel` (direct) from a copy: every table identical but the new `s` row (checks off);
  generator dry runs (nothing written) on LEH and LAF, 200 DHGs: Δt̅ᶜ_d 0.366/0.574/0.924 and
  0.339/0.552/0.913 (5/50/95 %), Gₘₐₓ median 0.90 and 0.89, every pair resolved, 0.06 and 0.07
  failed attempts per GEE, no DHG cut by the record, as the chain check of §5.15. The library
  databases rewritten the same day by the author (`BatchStatsERGEEs`, `FitDHGModel` both
  variants; pooled P1 s 1/√2 + Gamma(5.01, 0.079)). *(2026-12-17; author's decisions; `StatsERGEEs.jl`,
  `BatchStatsERGEEs.jl`, `FitDHGModel.jl`, `DHGFunctions.jl`, `DHGenerator.jl`, `DHGen_IO.jl`)*

- **The decomposition and the OpenFAST full-sea-state runs are redone** (FOWT 1, the 7
  calibration cases, runs 1–20; FOWT 2 and d200m later), because of the `decomp_3rd` bugs
  (Numerics). The old outputs are archived, not deleted (`src/ArchiveOutputs.jl`, manifest in
  `library/archive/`, on the `game_library` drive since 2026-12-11). *(2026-12-11)*
- **Decomposition record: `tstart = round(Ldom/2/υ⁻)`, `tend` = the last sample of the OW3D
  record (`decomp_lims`), both samples kept (`truncate_record`).** — `tstart` is the time the
  slowest wave (from fcut) needs to reach the FOWT: the same for all calibration cases (340 s),
  from fₚ for validation cases. The OW3D record has 65535 samples, t = 0 … 8191.75 s (all 140
  calibration runs checked); the old `tend = tₑ − 1/fₛ` lay one step past it, and the old
  `Full.Elev` files ended one sample early (62814 samples, now 62815). The truncation now stops
  with an error if a limit is outside the record. *(2026-12-11)*
- **Known edge effect of the decomposition**: in the first and last ~5–20 s of the record the
  linear and 3rd-order components are distorted (LEH run 1: lin = 0.15 m where η = −1.52 m at
  t = 0; 3rd order down to −1.75 m; rms of the 3rd order 0.46 m in the first 5 s against 0.04 m
  mid-record). Their sum stays exact. The old `Full.Elev` files had the same; it lies inside the
  transient that `BatchPostOFast` clips (first `nextpow(2, T₀)` = 128 s for FOWT 1).
  *(2026-12-11)*
- **Per-event outputs live in the case summary folder, one sub-folder per module:**
  `<case>/d<depth>m/0/<FOWT>/CWEs/<case_str>/EV_<run_id>_<local_id>/<module>/` (first `ERGEEs/`).
  — The old per-run folders `<run>/Decomposition/<case_str>/EV<n>/` were numbered by
  `MaxFair_tinsts_1ptile`, which differs from the `local_id` of the CWEs database for some
  events; the new name carries the database key, sits next to `CWEs_<case>.db` and the
  `Events.jl` figures, and shows which module wrote what. Old folders are left untouched.
  *(2026-12-10)*
- **Batch scripts take the list of events from `time_histories` of `CWEs_<case>.db`**, not from
  `MaxFair_tinsts_1ptile`. — Skipped events are not in that table, so they are excluded
  automatically. *(2026-12-10; `BatchERGEEs.jl`)*
- **Values written to the CWEs database are rounded to 3 digits.** *(2026-12-09)*
- **Events.jl loops over `run_id ∈ 1:20` itself**, rather than taking `run_id` from WAVEGEM.jl.
  *(2026-12-09)*
- **`decompose_run(...; tshift = false)`**: `tshift` is a keyword (true for experimental data),
  not a global. *(2026-12-09)*
- **`gather_outD` renumbers per-run `outD_EV*_<suffix>` files into one global event numbering**
  and writes an `EVmap.txt` (global id, run, local id) for traceability. *(2026-12-07;
  `src/func/directories.jl`; currently runs a fish script, a pure-Julia version was proposed;
  superseded 2026-12-15: ofpipe writes the reconstructions to their set folder with the event
  key in the file name, `gather_outD` and `read_evmap` are removed, see Repository/workflow)*

## Database

- **`DHGenerator` reads every case from a database of the schema of `CalibrationData.db`, chosen
  by `DHGen_IO.data_role`: `:calibration` (`CalibrationData.db`), `:validation` (the new
  `ValidationData.db`, `ValidationData.jl`) or `:custom` (`CustomData.db`, filled by hand, e.g. with
  DB Browser for SQLite), under `TotStats/<FOWT>/<role data>/`. `DHGen_IO.fowt` names the FOWT;
  the DHG folders (`library/DHGs/<fowt>/`) and ofpipe's FOWT (`ofpipe_wt`, the folder name without
  its number) follow from it. `fcase`, `calib_case`, `calib_db` and the hand-typed `CustomCase`
  are gone (`case_id` and `data_db()` instead).** In `init_calibdata_db` only what the generator
  uses stays `NOT NULL` (`fowt`, `depth`, `T0s`, `T0p`; `case_id`, `case_label`, `Hs`, `Tp`,
  `gamma`, `fcut`, `Nw`), and `read_calibration_data` (and its copy in `DHGFunctions.jl`) returns
  `nothing` for a NULL column; the generator computes Hrem from `Nw` when it is NULL.
  `read_wave_count` takes `runs`. — The validation pairs need their DHG sets (`plan.md` R3, the
  validation chain, step 2), and the custom case was typed by hand, its folders fixed to FOWT 1.
  One schema gives the generator one input path and keeps it self-contained; a custom case is a
  row of a tracked database instead of code (author's idea), and the long-run columns mean
  nothing for it. `ValidationData.jl` takes the cut-off from the `provenance` of `Decomp_<case>.db`,
  not from the flags of `WAVEGEM.jl`, and counts the waves of the runs in `OFastResp_<case>.db`
  only (LEF d200m: 5 of 10 decomposed runs). The DHG model stays FOWT 1's. No energy thresholds for
  the validation pairs yet (no reconstructions; their DHG sets are not post-processed). Checked:
  `test_dhgen.jl` (a custom row with only the required columns, `read_wave_count` with `runs`),
  the schema snapshot; `ValidationData.db` written for FOWTs 1, 3, 4 (thresholds as in
  `OFastResp`); dry runs (`wout = false`) on FOWT 3 LEF (validation: folders
  `library/DHGs/3_OC4Semi_OG/DHGs/`, ofpipe `ExtElev/LEF/d200m/OC4Semi_OG/DHGs/`) and the
  default LEG (calibration, unchanged); `:custom` with no file stops and names it. The wave count
  is scaled to `Nr_ref` = 20 runs before Hrem is computed (`methodology.md` §5.13, addition of
  2026-12-21); `ValidationData.db` was rewritten with it. *(2026-12-21; `DHGen_IO.jl`, `DHGenerator.jl`, `DHGFunctions.jl`, `ValidationData.jl`,
  `SQLiteSchemas.jl`, `SQLiteQuery.jl`, `test_dhgen.jl`)*

- **The per-case writers of `<Set>_post.db` replace a case by `case_id`, not by the key
  `(case_no, case_id)`.** `add_GEV_pars`, `add_GPD_pars`, `add_E1_power_law`, `add_breaking` and
  `add_long_stats` go through the new `replace_case_row` (`SQLitePopulate.jl`), which deletes
  every row of the case, whatever its `case_no`, and inserts the new one in one transaction. —
  `case_no` is the position of the case in the caller's list (`PostOFastCalibration`,
  `PostOFastValidation`), so a run on a subset of the cases numbered a case differently, and
  `INSERT OR REPLACE` on the key left the row of the earlier number. `DHGs_post.db` held LAF,
  LCF and LEH twice (as case 1 and as 2, 3, 7; the values equal), and not in every table alike,
  so `PostSetsCalibration` stopped in `set_table` (one row per case). The stale rows were
  deleted by hand. Deleting by `case_id` (as `add_resp_correlations` already did) rather than
  fixing `case_no` to the case: the smaller change, and a `case_id` names one case in every post
  database (the validation ones are per FOWT). After a partial run a case keeps the number of
  the run that last wrote it, so the order of `case_no` can drift until a full run; no case is
  counted twice. No schema change. Checked: the suite (`test_database.jl`: a case written as 1
  then 2 in all eight tables leaves one row, numbered 2, the other case untouched).
  *(2026-12-18; author's request; `SQLitePopulate.jl`)*

- **`ERGEEsStats*.db` of pass 1 gain the `<metric>_rp1` rows: the wave metrics of the ReFoGWs_P1
  of the kept events, with no schema change.** `StatsERGEEs.stats_dataset(…; rp1)` fits each metric
  of `RP1_FITS` unfenced on its finite values: `E_nrm_rp1` a GEV in `GEV_Distros`; `Smax_rp1`,
  `H13_nrm_rp1`, `Gmax_rp1` LogNormal and `Hmax_nrm_rp1`, `GF_siweh_rp1` Gamma in `distributions`
  (shift 0); each with a `fences` row without fences (`n` the finite values, `n_all` those given).
  `BatchStatsERGEEs` (`frp1`, pass 1 only) reads them per case with the new `recon_p1_metrics`
  (`func/hgresp_io.jl`: the rows of `refogws_p1_lin_resp` of `HyperGroupsResp_<case>.db` whose
  event is `kept` in `event_flags` of the pass-1 `CleanDsets_<case>.db`, Gₘₐₓ from the pass-1 GEEs of
  `ERGEEs_<case>.db` through `set_gees` and `wave_metrics`, as `resp_correlations`) and pools the
  cases of the pooled `CleanDsets.db`; it stops if a file is missing or a kept event has no
  response, and so now loads `HyperGroupsResponse` and `hgresp_io.jl`. — `methodology.md` §5.15,
  idea 1 (the author's decisions: `BatchStatsERGEEs`, since the fits are to inform the model before
  the generator and the stage reads the case databases; ReFoGWs_P1 only, so the suffix carries the
  source and the tables keep their key `variable`; the kept events, so `BatchCleanDatasets` first;
  no fences; s_min not fitted). A suffix rather than a `source` column: a column would change the
  key of three tables. Checked: the suite (`test_stats.jl`: the families, the GEV of E̅ with ξ ≈ 0
  on a Gumbel sample, no fences, a NaN dropped, the other rows unchanged, a missing metric refused;
  `test_hgresp.jl`: `recon_p1_metrics` on synthetic databases, a dropped event left out, a kept
  event without a response refused); the batch run from a copy into scratch folders on the 7
  cases: the rows of before identical in every pooled table and per case, the `_rp1` rows those of
  the comparison (473 kept events; E̅ GEV ξ 0.0076, 99 % 2.984). The library databases rewritten
  the same day by the author (the pooled `_rp1` rows as in the scratch run). *(2026-12-17; `StatsERGEEs.jl`, `BatchStatsERGEEs.jl`, `func/hgresp_io.jl`)*

- **`conditioning` of the `CleanDsets` databases gets `iqr_k` back; `fences` of `ERGEEsStats*.db`
  holds NULL fences for T̅_d, t̅ᶜ_d, Ωₙ.** `CleanDatasets.clean_case` fences the GEEs of the kept
  events again (`iqr_fences`, `iqr_k`, `gee_cols`; it returns the `fences`), and
  `BatchCleanDatasets` stores the factor in `conditioning` (`add_conditioning`). `StatsERGEEs.
  stats_dataset` takes `prefenced`, the variables not to fence again (`BatchStatsERGEEs`: `Td`,
  `tcd`, `Om_n`); their `fences` rows keep `n = n_all` and NULL `k`, `x_lb`, `x_ub`, as `TDist`
  of `tcd`. `BatchStatsERGEEs` stops if a clean database has no `iqr_k` while `prefenced` is set,
  so the three cannot go unfenced by a stale database. — `methodology.md` §5.2, addition of
  2026-12-17 (the author's decision: the conditional models on fenced GEEs, each variable fenced
  once). A keyword rather than removing the three from the fences of `StatsERGEEs`, so a dataset
  that was not fenced upstream is still fenced there. Schema snapshot regenerated; the databases
  rewritten by the chain (`BatchCleanDatasets` to `FitDHGModel`, both variants). Checked: the
  suite (`test_clean.jl`: the fences, a GEE dropped as a whole by one fence, fences from the kept
  events only; `test_stats.jl`: the prefenced variables fitted on all values, the others fenced,
  an unknown name refused; `test_database.jl`: `iqr_k` round trip); the rerun reproduces the
  2982 GEEs and the checks of `methodology.md` §5.11–5.12. *(2026-12-17; author's decision;
  `CleanDatasets.jl`, `BatchCleanDatasets.jl`, `StatsERGEEs.jl`, `BatchStatsERGEEs.jl`,
  `SQLiteSchemas.jl`, `SQLitePopulate.jl`)*

- **`ERGEEsStats*.db` gain `fences`; `conditioning` of the `CleanDsets` databases loses `iqr_k`.**
  *(The GEE part superseded 2026-12-17, entry above: T̅_d, t̅ᶜ_d, Ωₙ are fenced in `CleanDatasets`
  again and `iqr_k` is back.)*
  `fences` (`init_ergees_stats_db`): per variable, the factor `k` and the 1.5·IQR fences applied
  once to its sample before its fits, the values kept and given (`n`, `n_all`; NULL fences: none
  applied), written by `BatchStatsERGEEs` from `stats_dataset(…; iqr_k)`. Long format, one row per
  variable, so the `distributions`, `GEV_Distros` and `mixtures` rows need no new columns; `TDist`
  keeps its `n, n_all, x_lb, x_ub` (now filled for `tcd` too). Writer `add_fences`, reader
  `read_fences`. `CleanDatasets.clean_case` no longer fences GEEs (`iqr_k`, `gee_cols`, `fences`
  and its `iqr_fences` removed), hence no `iqr_k` in `conditioning`. — The author's decision to
  clean each variable before its marginal fit and to give `FitDHGModel` all the GEEs of the kept
  events (`methodology.md` §5.2, addition); the fences are stored so the samples of the fits can
  be rebuilt. `FitDHGModel` takes N̅ as the median of its marginal (`most_probable(…; N̅)`). Schema
  snapshot regenerated; the databases rewritten by the chain (`BatchCleanDatasets` to
  `FitDHGModel`, 2026-12-16). Checked: the suite (`test_clean.jl`, `test_stats.jl`: the fences of
  each variable, a far value dropped, no fences with `iqr_k = nothing`; `test_database.jl`: round
  trip; `test_jpd.jl`: the MPVs of N̅ and ΔT̅ₑᵥ on two groups of events). *(2026-12-16; author's
  decision; `CleanDatasets.jl`, `BatchCleanDatasets.jl`, `StatsERGEEs.jl`, `BatchStatsERGEEs.jl`,
  `DHGModel.jl`, `FitDHGModel.jl`, `SQLiteSchemas.jl`, `SQLitePopulate.jl`, `SQLiteQuery.jl`)*

- **`cases` of `CalibrationData.db` gains `Nw` and `Hrem`: the zero down-crossing waves of the
  linear elevation of the long runs and their Rayleigh most probable maximum, Hrem = Hs·√(ln Nw/2)
  [m]**, the bound of the wave height of a DHG (`methodology.md` §5.13, addition of 2026-12-16).
  `CalibrationData.jl` reads `Nw` from `comp_pars` of each `Decomp_<case>.db` with the new reader
  `read_wave_count` (`SQLiteQuery.jl`: the sum of `Nw` of a component over the runs, the largest
  `Hmax`, the number of runs; it stops if the runs differ from `Nr`), and stores Hrem rounded to
  3 decimals; `read_calibration_data` (and its copy in `DHGFunctions.jl`) returns both.
  `DHGenerator` reads Hrem (a custom case computes it from `CustomCase.Nw`) and tests the largest
  wave with `max_wave_height`, copied back into `DHGFunctions.jl` (removed as unused on
  2026-12-15). Hrem is stored rather than computed by the generator so the bound travels with the
  calibration data. Schema snapshot regenerated; `CalibrationData.db` rewritten (the author's copy
  of the earlier one is in `bench/`). Checked: the suite (`test_dhgen.jl`: round trip,
  `read_wave_count` on a synthetic `Decomp` database, `max_wave_height` of the copy); a dry run of
  the generator (LEH, 100 DHGs, nothing written). *(2026-12-16; author's decision;
  `SQLiteSchemas.jl`, `SQLitePopulate.jl`, `SQLiteQuery.jl`, `DHGFunctions.jl`,
  `CalibrationData.jl`, `DHGenerator.jl`, `DHGen_IO.jl`)*

- **`cases` of `CalibrationData.db` gains `E_JS`, the spectral energy of the equivalent JONSWAP
  of the case, m₀ = Hs²/16 [m²]** (Hs the reference Hm0; `spectrum` is normalised to it, the
  `Eᴶ` of `spectral_parameters` and the `E_JS` of the response tables). Written by
  `CalibrationData.jl` (unrounded), returned by `read_calibration_data` (and its copy in
  `DHGFunctions.jl`). `DHGenerator` does not read it: its condition E̅ > 1 (`methodology.md`
  §5.13, addition of 2026-12-16) is on E̅, already normalised by Eᴶ; the column documents the
  reference with the calibration data. Schema snapshot regenerated; `CalibrationData.db`
  rewritten (E_JS = Hm0²/16 for the 7 cases). Checked: the suite (`test_dhgen.jl` round trip);
  a dry run of the generator (LEH, 100 DHGs, nothing written). *(2026-12-16; author's request;
  `SQLiteSchemas.jl`, `SQLitePopulate.jl`, `SQLiteQuery.jl`, `DHGFunctions.jl`,
  `CalibrationData.jl`, `DHGenerator.jl`, `DHGen_IO.jl`)*

- **`<Set>_post.db` gains `resp_correlations`; the response tables of `HyperGroupsResp_<case>.db`
  gain `GF_siweh`.** `resp_correlations` (`init_dhgs_post_db`): per case, `source` (`set`: the
  trains of the set; `cwe`: all CWEs of the case, the reference) and `metric`, the number `n` of
  rows with both values and the Pearson and Spearman correlation of the metric with F̅ᵢ, rounded
  to 3 decimals. Long format, like `fit_metrics`, so a metric is added without a schema change.
  The metrics (`HyperGroupsResponse.WAVE_METRICS`), all of the 1st-order elevation: `E_nrm`,
  `Smax` (absolute), `Hmax_nrm`, `H13_nrm`, `GF_siweh`, and from the GEEs of each train `Gmax`
  and `s_min` (`gee_metrics`, `methodology.md` §5.15). The GEEs come from `gees` of
  `DHG_<case>.db` for the DHG sets (`dhg_dir` of `PostOFastCalibration`; not used if the
  database holds other DHGs than the set: `issues.md`, output folders), from `gee_pars` of
  `ERGEEs_<case>.db` for the reconstructions (pass 1 for `refogws_p1`, both for `refogws`) and the
  CWEs (pass 1); the CWEs' other metrics from `params_lin` of `CWEs_<case>.db`, joined to their
  peaks in `resp_extremes` (all CWEs, as the long-run GEV, `methodology.md` §5.3). `GF_siweh`
  (`elev_params`, Bartlett window of length Tₚᴿ over the whole record, as `Events.jl`) is a new
  value column, so the response tables must be regenerated: delete `HyperGroupsResp_<case>.db`
  and rerun `PostOFastCalibration` with `fresp` (and `fnewwave`) on every set; until then the
  metric is left out of the set rows (done by the author, the 7 cases, `refogws_p1`, `refogws`
  and the LEH `dhg` set; checked 2026-12-17: no NULL `GF_siweh`). `PostOFastCalibration` writes the table with `fcorr`
  (with `fstats`); the validation chain does not (no CWEs). Writer `add_resp_correlations`
  (deletes the rows of the case and source first), reader `read_resp_correlations`; I/O in
  `func/hgresp_io.jl` (`ergees_gees`, `dhg_gees`, `set_gees`, `cwe_metrics`,
  `write_correlations`). — Idea 8 of `methodology.md` §5.15 (the author's choice of the next
  item; GF_siweh in it and the reference from all CWEs, the author's answers). Checked: the
  suite (`test_hgresp.jl`: `gee_metrics` on known pairs, the metrics, the readers of the GEEs and
  the CWE join on synthetic databases; `test_database.jl`: round trip; schema snapshot
  regenerated); a read-only run on LEH reproduces the Gₘₐₓ quantiles of the DHGs and the
  CWE correlations of §5.15. *(2026-12-16; `SQLiteSchemas.jl`, `SQLitePopulate.jl`,
  `SQLiteQuery.jl`, `HyperGroupsResponse.jl`, `func/hgresp_io.jl`, `PostOFastCalibration.jl`)*

- **The location of the dominant group is fitted by `StatsERGEEs` and stored in `TDist` of the
  pooled `ERGEEsStats.db` (`tcd_dom`); `TDist` gains `n`, `n_all`, `x_lb`, `x_ub`.**
  `BatchStatsERGEEs` reads the kept GEEs of the pooled `CleanDsets.db`, takes the one of each
  event closest to the response peak (`StatsERGEEs.dominant_tcd`) and passes them to
  `stats_dataset(…; tcd_dom)`, which applies the 1.5·IQR fences once (`iqr_fences`) and fits the
  Student-t (`methodology.md` §5.14); the pool only, since the generator reads the pool and a fit
  per case would rest on 55–79 events. The new columns hold the values fitted and given and the
  fences (NULL for `tcd`); `add_TDist` takes them as keywords, `read_TDist` is unchanged.
  `FitDHGModel` copies the row into `DHGModel.db` as the marginal `tcd_dom`, as it does `tcd` and
  `Dtcd`, and stops if it is missing; `DHGModel.dominant_location` and `dominant_figure` are
  removed (figure `TDist_tcd_dom` of `StatsERGEEs` instead). — The author's rule that the
  marginal fits are made only in `StatsERGEEs` (`methodology.md` §5.2); this was the one fitted
  elsewhere. `DHGenerator` is unchanged. Schema snapshot regenerated; no migration (the databases
  are rewritten on every run). Checked: `test_stats.jl` (definition, fences, recovery of a
  Student-t core with far values), `test_database.jl` (round trip), `test_jpd.jl` (marginal
  round trip); the batch on the 7 cases reproduces the exploratory fit (μ −0.0963, σ 0.1151,
  ν 13.9, 423 of 471 events). *(2026-12-16; author's decision; `StatsERGEEs.jl`,
  `BatchStatsERGEEs.jl`, `FitDHGModel.jl`, `DHGModel.jl`, `SQLiteSchemas.jl`, `SQLitePopulate.jl`)*

- **`CalibrationData.db`: what the generator needs of the calibration cases, in one database
  written by `CalibrationData.jl`** (`TotStats/<FOWT>/CalibrationData/P<fgee>/`,
  `init_calibdata_db`, deleted and rewritten on every run): `fowt` (depth, natural periods,
  `Fi_ref`, CET), `cases` (per case the code and folder label, the nominal Hₛ, Tₚ, the reference
  sea state of the long runs, Hm0, Tp and γ of `Wave1Elev1` (`read_long_ref`), `fcut`, `Te`, the
  threshold `Fthr` and `Fi_norm_99th`, `Nr`, `Lr`) and `energy_thresholds` (the power law
  F̅ᵢ = aE̅₁ᵇ and E̅₉₉ₜₕ per set and case, from `E1_power_law` of each `<Set>_post.db`, so that
  the reconstructions' and later the DHGs' can be chosen, `DHGen_IO.e99_source`). Writers
  `add_calib_fowt`, `add_calib_case`, `add_energy_thresholds`; reader `read_calibration_data`
  (copied into `DHGFunctions.jl`). `DHGen_IO.jl` loses the case tables: the 20-run medians of Hₛ
  and Tₚ with γ = 3.3, the thresholds of an old exponential fit and the NewWave-scale
  `case_E̅₉₉ₜₕ`; a calibration case is chosen by its code (`calib_case`), a custom case is typed
  in (`CustomCase`). — The author wants the hard-coded data in a database for portability, as
  the model coefficients went to `DHGModel.db`; one database gathered from the calibration chain
  rather than the generator reading `OFastResp_<case>.db` and the post databases, so that it
  travels with the generator. The generator now dimensionalises A̅ and Ωₙ with the same Hm0 and
  Tp that normalise the GEEs (`methodology.md` §2.3). Checked: round trip in
  `test/test_dhgen.jl`; the database built from the 7 cases (thresholds of `refogws_p1` and
  `refogws`; `Fi_norm_99th` equal to `long_stats`). *(2026-12-15; author's decision;
  `SQLiteSchemas.jl`, `SQLitePopulate.jl`, `SQLiteQuery.jl`, `CalibrationData.jl`,
  `DHGen_IO.jl`, `DHGenerator.jl`)*

- **`cond_models` of `DHGModel.db` gains `x3` and `fit`; `kind` may be `product`.** `x3`: the
  second conditioning variable of a model (NULL if none; `tcd` for Ωₙ | (T̅_d, t̅ᶜ_d) of the
  direct variant); `fit`: `binned` (the curves through the bin fits) or `direct` (by maximum
  likelihood on all GEEs); `product`: `ProductCondModel`, polynomials of x₁ times the factors
  g, h of x₃, stored in `cond_coefs` as the `c` terms of a `poly` model plus `g_a, g_t0, g_w`
  (param 1) and `h_b, h_mu, h_w` (param 2), `k = 0`. The model keeps the key `Omn_Td` in both
  variants, so `DHGenerator` reads it under one name and passes t̅ᶜ_d to every Ωₙ model (the
  others ignore it). Not migrated: a `DHGModel.db` written before is regenerated by
  `FitDHGModel`. *(2026-12-15; with the direct variant, `methodology.md` §5.12;
  `SQLiteSchemas.jl`, `SQLitePopulate.jl`, `SQLiteQuery.jl`, `cond_model.jl`)*

- **`DHGModel.db` gains `phase_model`, `phase_bands`, `dependence` and `fit_metrics`.** The phase
  model (`methodology.md` §5.10) as `(param, value)` rows (`phase_rows`/`phase_from_rows` of the
  new `func/phase_model.jl`; `read_dhg_model` returns it as `.phase`, which `DHGenerator`
  samples); its fit by bands of |u| (`phase_bands`); the dependence statistics of the data and
  of the generator's chain, and per model the fit metrics (§5.11; `dependence_table`,
  `fit_checks` of `DHGModel`, written with `fchecks = true` in `FitDHGModel`). Long format, as
  `cond_coefs`, so a new statistic or metric needs no schema change; `se` and `p` are NULL where
  they do not apply. Writers `add_phase_model`, `add_phase_bands`, `add_dependence`,
  `add_fit_metrics`; reader `read_model_checks`. The phase model has its own table rather than
  rows of `mpv` (as first proposed for c): it is a fitted distribution, not a most probable value;
  `tlag` stays in `mpv`. — The author wants the dependence and accuracy measures stored with the
  model, all of them, to pick for the paper the most conclusive. `compare_jpmds` takes
  `verbose` (default `true`; `false` in the repeated draws). Checked: `test/test_jpd.jl`
  (recovery of a known phase model, the KSG mutual information of a Gaussian pair, the energy
  test, the checks on data from known models, the round trip); the run on the pooled P1 data.
  *(2026-12-15; author's decision; `SQLiteSchemas.jl`, `SQLitePopulate.jl`, `SQLiteQuery.jl`,
  `DHGModel.jl`, `FitDHGModel.jl`, `DHGenerator.jl`, `stat_process.jl`)*

- **`DHGModel.db`: `DHGenerator` reads the DHG parameter model from a database written by
  `BatchDHGModel`, not from coefficients copied into `DHGen_IO.jl`.** `TotStats/<FOWT>/DHGModel/
  P<fgee>/DHGModel.db` (`init_dhgmodel_db`, deleted and rewritten on every run): `cond_models`
  (one row per conditional model: variables, family, kind `poly` or `curves`, the
  `parametrisation` of the curves (`natural` or `mean_shape`, `methodology.md` §5.8), binning, `nmin`,
  fitted range, n, pass), `cond_coefs` (`name, param, term, k, value`: polynomial coefficients
  as `term = c`, `k` the power; the Gaussian curves as their named scalars and the Fourier terms
  `a, omega, phi` by `k`), `cond_bins` (the bin fits, so the figures and checks can be redrawn
  from the database), `marginals` (t̅ᶜ_d Student-t; Δt̅ᶜ_d shift + Weibull, copied from
  `ERGEEsStats.db`) and `mpv` (the most probable values, and `tlag`, the crest-to-response lag
  of the phase model in units of T₀ₚ, `methodology.md` §5.9). A long format rather than one column per coefficient, so that a
  change of degree or of the curve form needs no schema change. Writers `add_cond_model` (from
  `model_record`), `add_dhgmodel_marginal`, `add_mpv`; reader `read_dhg_model` (rebuilds the
  models with `model_from_rows` of `func/cond_model.jl`). The SQLite functions take plain rows,
  not the model types, because those live in the module of the caller (`DHGModel`, or `Main` in
  `DHGenerator`). `DHGen_IO.jl` keeps the generator's settings and the path `model_db` (and kept
  `t̅ᵈᵒᵐᵣ_Fit` until it became the marginal `tcd_dom`, `methodology.md` §5.14); without the database the generator stops
  (no fallback: the database is small and travels with the generator). Checked: round trip in
  `test/test_jpd.jl`; `BatchDHGModel` on the pooled P1 data; a dry run of `DHGenerator` (2 DHGs,
  sanity checks, nothing written). — With it the generator changes in three ways: the
  conditional models are those of `methodology.md` §5.5–5.6 with the parameters held beyond the
  fitted range; the Δt̅ᶜ_d shift is the stored MinPeakDist/T₀ₚ (0.287) instead of
  4Tᶜᵘᵗ/T₀ₚ of the generated case, which did not match the shift the Weibull was fitted above;
  and the MPVs are those of the current data (N̅ 4.83 instead of 6.253, so fewer GEEs per DHG;
  `issues.md`). *(2026-12-15; author's decision "database now"; `SQLiteSchemas.jl`,
  `SQLitePopulate.jl`, `SQLiteQuery.jl`, `cond_model.jl`, `DHGenerator.jl`, `DHGen_IO.jl`)*

- **`read_cwe_peaks(db_path)`: every `Fmoor` row of a clean-data database, kept or not.** The
  long-run reference GEV of F̅ⁱ is fitted to all CWEs (`methodology.md` §5.3): `BatchStatsERGEEs`
  passes it to `stats_dataset` as `Fi`, `PostOFastCalibration` to `long_gev`. A separate reader
  rather than a keyword of `read_clean_dbs`, whose four outputs stay the aligned kept rows (the
  `Fmoor` vector there is per kept event, as `HyperGroup` reads it). *(2026-12-15;
  `SQLiteQuery.jl`)*

- **New tables for the GPD of F̅ⁱ over F̅ⁱ₉₉ₜₕ; the GEV tables stay as they are.** The long-run
  reference moves from a GEV to a GPD (`methodology.md` §5.3, 2026-12-18).
  - **Per-case `ERGEEsStats_<case>.db`:** gets `GPD_Distros` (variable, u, xi, sigma, p99th,
    NMSE, AIC, BIC, KS_stat, n). `BatchStatsERGEEs` writes it, with `stats_dataset(…; Fthr)` and
    `add_gpd_distr`; `read_gpd_distr` reads it and returns `nothing` when the table or row is
    missing. `Fmoor_quants` holds the GPD's quantiles. Pooled database: no GPD, and its
    `Fmoor_quants` stays the GEV's.
  - **`<Set>_post.db`:** gets `GPD_long_Fi_norm` and `GPD_DHGs_F99_Fi_norm` (one row per case:
    u, xi, sigma, Q2, Q1st, Q99th, the metrics and n), written with `add_GPD_pars`.
    `GEV_long_Fi_norm` and `GEV_DHGs_F99_Fi_norm` are still written.
  - **`SetsSummary.set_table`:** `dmu` and `mu_long` are replaced by `sigma_long`, `xi_long`,
    `n_long`, `sigma_f99`, `xi_f99`, `n_f99`, `dsigma` and `dxi`. `PostSetsCalibration` reads an
    older post DB without the GPD tables and leaves these columns missing.
  - **Empirical medians:** `Q2` and `Q2_long` are now empirical, from `set_table(…; Q2_set,
    Q2_cwe)`, which `PostSetsCalibration` fills from `<set>_lin_resp` and `read_cwe_peaks`. No
    table stores them. The fitted medians stay as `Q2_gev` and `Q2_gpd_long`.
  - **Figures:** `HyperGroupsResponse.set_figures(…; long, long_gev)` draws the comparison
    figures per family with the new `cmpr_figures`: `<case>_cmpr_*` for the GEVs and
    `<case>_cmpr_gpd_*` for the GPDs.

  New tables rather than new columns keep the old databases readable (author's suggestion).
  *(2026-12-18; `stat_process.jl`, `StatsERGEEs.jl`, `SQLiteSchemas.jl`, `SQLitePopulate.jl`,
  `SQLiteQuery.jl`, `BatchStatsERGEEs.jl`, `HyperGroupsResponse.jl`, `hgresp_io.jl`,
  `PostOFastCalibration.jl`, `SetsSummary.jl`, `PostSetsCalibration.jl`)*

- **`ERGEEsStats` databases: `distributions` gains `shift`, and a new `mixtures` table.**
  `shift` is what was subtracted from the sample before the fit (the variable is `shift` + the
  distribution; 0 where none), stored unrounded (`add_distributions(…; shift)`,
  `read_distributions` returns it). `mixtures` holds the 2-component Gaussian mixture of
  Δt̅ᶜ_d (weights, means, stds, boundary `x_crit`, log-likelihood, AIC, BIC, `n`;
  `add_mixture`), which was only printed. — `HyperGroup` rebuilt the Δt̅ᶜ_d shift itself
  (4Tᶜᵘᵗ/T₀ₚ) while `StatsERGEEs` had fitted with floor(min, 3); it now reads the stored one.
  The mixture is stored so that it can be compared with the single-distribution fits on every
  dataset (`methodology.md` §4.2). Schema snapshot regenerated; no migration (the databases are
  rewritten on every run). *(2026-12-15)*
- **`HyperGroupsResp_<case>.db`: sets `dhg` (unscreened DHGs), `dhg_e99` (a-priori energy
  screening), `refogws`, `refogws_p1`; JONSWAP references; a `newwave` table.** Value columns
  (`HGRESP_VALUE_COLS`): `t_Fmax`, `F_max` (now in every set), `Fi_nrm`, the normalised wave
  parameters, `P_nrm`, `wdot`, `E2m`, `E2p` (so the statistics can be recomputed from the
  stored rows without the OpenFAST outputs), `Fi_ref`, `Hs_ref`, `Tp_ref` and `E_JS`, `Smax_JS`,
  `Cs_JS` (were `E_NW`, `Smax_NW`, `Cs_NW`). One writer, `add_hgresp(db, tab, rows; clear)`,
  replaces `add_dhg_resp` and `add_refogws_resp`; readers `read_hgresp`, `read_newwave`. The
  NewWave row (one per case) moves here from the `NewWave` table of the post databases.
  `<Set>_post.db` (`init_dhgs_post_db`): `DHGs_post.db` (unscreened, was `NCDHGs_post.db`),
  `DHGs_E99_post.db` (screened, was `DHGs_post.db`), `ReFoGWs_post.db`, `ReFoGWs_P1_post.db`; new
  table `GEV_DHGs_F99_Fi_norm` (post-hoc screening, was the file `NCDHGs_F99_post.db`);
  `GEV_long_Fi_norm` is copied from the per-case `ERGEEsStats_<case>.db`, not refitted. Fixed:
  `Q99th` of `GEV_DHGs_Fi_norm` held the 1st percentile. — The old names (`dhg` for the
  screened set reached only with `screen = 2`, `ncdhg` for the unscreened) did not say what
  the sets are; the screened set is a separate generation and OpenFAST campaign, while the
  post-hoc screening is only a second fit. New readers: `read_long_ref` (Hm0, Tp, γ of
  `Wave1Elev1`, threshold, `Nr`, `Lr` of `OFastResp`), `read_gev_distr`. *(2026-12-14)*
- **`CleanDsets` databases keep every event, GEE and interval with its key and a `kept` flag.**
  Per case, `CleanDatasets/P<fgee>/CleanDsets_<case>.db` (`init_clean_db`): tables `CWE`,
  `Fmoor`, `recon` keyed by `(run_id, local_id)`, `GEE` and `Dt` by `(run_id, local_id, n)` (`n`
  as in `ERGEEs_<case>.db`), each with `kept`; `event_flags` (peak tension of the CWE and of its
  reconstruction, their ratio, `kept`, `reason`); `conditioning` (the settings of the run);
  `samples` (statistics before conditioning). The pooled `CleanDsets.db` (`init_allclean_db`)
  has the same tables with `case_id` leading every key, and is rebuilt from the per-case files
  on every run (`pool_clean_db`, `INSERT OR REPLACE`). `read_clean_dbs` and
  `read_combined_clean_db` return the kept rows in key order, as before (same columns). —
  The old tables held only the kept rows, numbered by their row in the dataset, so a dropped
  event or GEE could not be traced back, and the pooled tables were numbered by an
  auto-increment id, so pooling a case twice doubled its rows. Keeping all rows lets the
  plots show all against kept and the dropped events be inspected. `read_ergees_datasets`
  now also returns the keys of the GEEs and intervals (`GEE_keys`, `Dt_keys`), and it and
  `read_tcr_dom` throw an `ArgumentError` for a missing file (SQLite would create an empty
  one). *(2026-12-14; `SQLiteSchemas.jl`, `SQLitePopulate.jl`, `SQLiteQuery.jl`)*
- **One `HyperGroupsResp_<case>.db` per case, in `<FOWT>/HyperGroupsResponse/`, with a table
  pair per input set** (`dhg_*`, `ncdhg_*`, `refogws_*`, `refogws_p1_*`, each `_nln_resp` and
  `_lin_resp`; `init_hypergroupsresp_db`, path `hgresp_db_file`). The generated sets are keyed
  by `(case_id, dhg_id)`; the reconstructions by the event they rebuild, `(run_id, local_id)`
  (from the `EVmap.txt` of `gather_outD`, `read_evmap`; since 2026-12-15 from the file names
  `outD_EV<run_id>_<local_id>_<variant>`), with `t_Fmax`, the time of the peak
  tension in the run. Writers `add_dhg_resp` (generated sets) and `add_refogws_resp`. —
  Resolves the open decision of 2026-12-13: one file per case, as for the other per-case
  databases, and the reconstruction responses keyed so that `BatchCleanDatasets` can join
  them to the events. Supersedes the `[_<set>]` file names of the entry below. The input set
  stays in the table name rather than a key column, since the two kinds of set have different
  keys. *(2026-12-14)*
- **`CWEs_<case>.db` holds the events of every CET, with `CET` (the label of `func/cet.jl`)
  leading the key of all four tables, `(CET, run_id, local_id)`.** — Each CET has its own
  extremes and `local_id` is their `cwe_id`, so without it a second CET overwrote the first
  one's rows. A key column, as in `resp_extremes`, rather than one table per CET: the
  database has four kinds of table (twelve per-CET tables), and adding a CET needs no schema
  change. *(2026-12-12; `Events.jl`, `SQLiteSchemas.jl`)*
- **There is one CWE duration, the frequency band ΔTₑᵥ (`dT_ev`); the band limits are stored
  as `t_lb`, `t_ub` in `time_histories`/`skipped`,** on the stored time axis, unrounded
  (samples of `time`). The stored window adds one up- and one down-crossing on each side:
  padding only, so the envelope is not distorted at the edges and the ReFoGWs have room at
  both ends. ERGEEs needs the limits to search for envelope peaks inside the band.
  *(2026-12-12; `Events.jl`)*
- **ERGEEs results: one database per CET, `CWEs/<CET label>/ERGEEs_<case>.db`, written only
  by `BatchERGEEs.jl`** (agreed and implemented 2026-12-12; `ERGEEs.ergees_norm`,
  `init_ergees_db`). ϵₛₛ = 2πHₛ/(gTₚ²) is computed from the same Hm0 and Tp that normalise
  the GEEs (the `eps_ss` column of `inp_sea_state` uses Hₛ = 4σ; see issues.md).
  Tables: `cwe_pars` (per event: Ω, ϕ̃, ΔT̅ₑᵥ, N̅ per pass, max A̅ of the 1st pass, NMSE of
  the envelope fit with both passes and with the 1st pass only, Runge–Kutta iterations);
  `gee_pars` (per GEE, keyed by pass and number within the pass: A̅, T̅, T̅_d, t̅ᶜ, t̅ᶜ_d, Ωₙ,
  ϕₙ, normalised only; the schema comments say by what); `gee_pars_dim` (the same GEEs in
  physical units: the deterministic record, for reproduction in a wave tank and for
  `BatchReEvent`); `peak_intervals` as a view over `gee_pars` per pass. The normalising
  quantities are not stored: Hₛ, Tₚ, ϵₛₛ are in `OFastResp`, ΔTₑᵥ in `CWEs`, the natural
  periods in `WAVEGEM.jl`; each CET names its event-level and group-level periods in
  `func/cet.jl` (MaxFair: T₀ˢ and T₀ᵖ, as in the paper; MaxPitch: T₀ᵖ, T₀ᵖ; MaxHeave: T₀ʰ,
  T₀ʰ). The ERGEEs text files are no longer written (figures stay). — Considered and
  rejected: tables in `CWEs_<case>.db` (two writers; a schema change would mean rerunning
  `Events.jl`) and `ReEvent_<case>.db` (two writers, misleading name). The event and GEE
  parameters describe the CWE and its regression, not the reconstruction, so they move
  from `ReEvent` to ERGEEs.
- **Reconstructions: one database per CET, `CWEs/<CET label>/ReEvent_<case>.db`, written only
  by `BatchReEvent.jl`** (2026-12-12; `ReEvent.reevent_event`, `init_reevent_db`). It holds
  what the reconstruction produces and nothing ERGEEs already stores: `time_histories` (the
  hyper-group record: resampled CWE, ReFoGWs from all GEEs, ReFoGWs_P1 from the 1st pass; the
  same arrays as the `ExtElev/…/EV<local_id>/*.Elev` files for OpenFAST, which keep their
  folder pattern for ofpipe) and `recon_stats` (one row per event and reconstruction). The
  GEEs come from `gee_pars_dim` with their pass; the old pass guess, time alignment and the
  `GEE_*`, `event_pars`, `peak_interv*`, `MaxFair_99th` tables are gone. The errors are
  computed over the band (the old code sliced the resampled record with indices of the
  original record), the time NMSE of ReFoGWs_P1 is normalised by var(η) like that of ReFoGWs
  (was var(η₁ₚ)), the spectral MSE divides by the number of bins, and the P1 `.fronts` file
  holds the P1 spectrum (was the full one). `u_NMSE` is not repeated: `CleanDatasets` takes
  `NMSE_u_1p` or `NMSE_u` from `cwe_pars`.
- **`CleanDatasets` reads `ERGEEs_<case>.db` and `ReEvent_<case>.db` of the CET, for one pass**
  (`fgee` = 1 or 2; `read_ergees_datasets`): pass 1 pairs the 1st-pass GEEs and intervals with
  `N_1p`, `NMSE_u_1p` and ReFoGWs_P1; pass 2 with `N_2p`, `NMSE_u` and ReFoGWs. The response
  peak of each event comes from `resp_extremes` (OFastResp, keyed by run and `cwe_id` =
  `local_id`), Hₛ and Tₚ for the energy from the reference sea state (`Wave1Elev1`, as in
  `BatchERGEEs`); the per-run Hₛ, Tₚ and steepness box plots are dropped (no per-run values
  are stored any more). The CleanDsets tables lose `Te`, `tce`, `Dtce`; `tcr` is renamed
  `tcd` (GEE columns A, T, Td, tc, tcd, Om_n, phi_n; interval columns Dtc, Dtcd), and
  `StatsERGEEs`, `HyperGroup`, `PostDHGsCalibration` are re-indexed to match (2026-12-12).
- **`Decomp_<case>.db` holds each run's decomposition** (`library/SE/<case>/<d>/0/`, written
  by `BatchDecomposition.jl`, which also writes `Full.Elev` from the same arrays): tables
  `elev_decomp` (time and the five elevations, `Float64` BLOBs), `comp_pars` (keyed by run and
  component: Hs = 4σ, Tp from the Welch peak, Hmax, ω̄ᵢₙₛₜ, Nw waves, Nwe wave events, E, mean,
  std, rms, skew, excess kurtosis; wave counts, ω̄ᵢₙₛₜ and E about the mean, so the set-down is
  treated like the others; Hmax, ω̄ᵢₙₛₜ, Nw and Nwe NULL for the bound components 2nd−,
  2nd+, 3rd, where they are not meaningful, e.g. 2nd−: 1584 events against 692 waves on LEH
  run 1), `spectra` (amplitudes on the `:signal` scale, phases in [−π, π]) and
  `provenance` (record limits, n, dt, Nfft, fcut, Tᵢ, Tₑ, nominal and fitted γ, the
  reconstruction error, the git commit and whether `src/` had uncommitted changes, the date).
  — Replaces the text files `eta_nln`, `eta_lin`, `eta_lin_spec`, `sim_pars`,
  `SeaStateMetrics` (ηmax, Nqp, Nqe dropped; `SeaStateMetrics` kurtosis was off by 3, since
  StatsBase's `kurtosis` is already excess). The provenance ties each OpenFAST input to the
  code that made it. Not tracked in git (≈ 6 MB per run, rebuilt from `eta0`–`eta3`).
  Checked on LEH run 1: components sum to η within 2·10⁻⁵ m (over all runs of the 7 cases
  within 1.3·10⁻⁴ m: LEH run 19, LCH run 14 1.0·10⁻⁴ m; checked 2026-12-13), the stored spectrum rebuilds lin
  within 3·10⁻¹² m, BLOBs read back exactly. *(2026-12-11)*
  Stored values rounded *(2026-12-13)*: `comp_pars` to 4 significant digits (the components
  span orders of magnitude; `round_comp_pars`), provenance Tᵢ, γ, γ_fit to 3 decimals and
  `recon_err` to 3 significant digits; the record limits, dt, fcut and Tₑ exact, the
  elevations and spectra (BLOBs) and `Full.Elev` not rounded. The Welch segment length is
  one setting, `WAVEGEM.welch_nseg` (4096), shared with `BatchPostOFast`.
- **The responses to the input wave trains move from `OFastResp_<case>.db` to a dedicated
  `HyperGroupsResp_<case>[_<set>].db`** (`dhg_nln_resp`, `dhg_lin_resp`, columns unchanged;
  `init_hypergroupsresp_db`). — `OFastResp` now holds only the long full-sea-state runs and
  has one writer, `BatchPostOFast`; before, `PostOFastCalibration` wrote into the same file
  for the DHG set, and the input-set variants (`_NCDHGs`, `_ReFoGWs`, `_ReFoGWs_P1`) carried
  the whole OFastResp schema for two tables. The file name follows the other per-case
  databases (`case_label`, `Hs<H>_Tp<T>`). Their new schema is an open decision (`plan.md`).
  Existing validation-case `OFastResp_*.db` files still hold the old tables until
  regenerated. *(2026-12-13)*
- **`OFastResp_<case>.db` loses `proc_stats` and `peak_exp_dist`; `init_ofastresp_db` closes
  its connection.** — Neither table was written since `BatchDatabases.jl` was retired
  (2026-12-11) and nothing read them; their writers `add_proc_stats` and `add_peak_exp_dist`
  are gone too. `init_ofastresp_db` is called once per case (`BatchPostOFast`,
  `PostOFastCalibration`, `PostOFastValidation`), outside the run loops, so closing costs
  nothing measurable. Existing files keep the two empty tables until they are regenerated
  (no migration). *(2026-12-13)*
- **Response extremes in one table, `resp_extremes`, keyed by `(CET, run_id, cwe_id)`**
  (`OFastResp_<case>.db`), with `CET` the label from the registry `func/cet.jl` (1 = MaxFair,
  2 = MaxPitch, 3 = MaxHeave; no CoM or wave CET). Replaces `fairten_extremes` and the
  per-CET tables `Events.jl` expected. No threshold-source key: the Empirical and Weibull
  99th percentiles are expected to pick the same CWEs in nearly every run, so the extremes
  are stored once, from the CET's source (`thr_source` in `CETS`: the empirical 99th percentile for every
  CET since 2026-12-13, `methodology.md` §1.1; Weibull before).
  `ext_resp_stats` (one row per CET) records `thr_source`, the threshold value and `Np_diff`,
  the peaks between the two 99th percentiles, which checks that expectation; both 99th
  percentiles stay in `thres_peaks_dist`. `Events.jl` processes one CET. — Adding a CET needs
  no schema change, and the extremes say which threshold chose them. A generalized Pareto
  threshold was considered and postponed to the tail-distribution study: a GPD needs a high
  threshold, where wave- and low-frequency peaks mix, and at u = rms it is just another
  2-parameter fit. *(2026-12-11)*
- **`query_table` also takes an open `SQLite.DB`** (left open), besides a path (opened and
  closed per call). — Loops over runs and events open the database once. Measured on a CWEs
  database: 0.23 ms per query with a path against 0.05 ms with an open connection and a prepared
  statement. Prepared statements (`read_lin_elev`) stay where a query repeats per event.
  *(2026-12-10)*
- **SQLite, one DB per purpose and case** (`CWEs_*.db`, `OFastResp_<case>.db`, ...). Column
  names are ASCII (see `library/databases/var_naming`); code uses Unicode names.
- **Table names in SQL are interpolated only from an allowlist**, since prepared statements
  cannot bind table names. One prepared INSERT per table, created outside the loops.
  *(2026-12-09; `SQLitePopulate.jl`)*
- **Schema changes are not migrated: delete the database and regenerate it.**
- **The database code is split into `SQLiteSchemas.jl` (`init_*_db`), `SQLitePopulate.jl`
  (writers) and `SQLiteQuery.jl` (readers); `SQLiteQueries.jl` only includes the three.** — The
  scripts keep their `include("func/SQLiteQueries.jl")` line. Before the switch the split files
  were synced (7 missing functions added, 2 updated for the Qp/ν columns) and checked: all 58
  functions byte-identical, and every `init_*_db` creates the same schema as before. Add new
  database functions to the split files, not to `SQLiteQueries.jl`. The pre-split file is in
  commit `d947eb1`. *(2026-12-10)*

## Numerics

- **`fit_conditional_gf_ml` restarts with the amplitudes K₂ of the second Gaussians at 0 when no
  start has a finite likelihood.** — It starts from the binned fit, which can place a narrow
  negative second Gaussian between two bin centres (`issues.md`, `fit_gauss_fourier`); on the
  unfenced P1 GEEs this happened in cross-validation fold 1 of `fit_checks` (λ with K₂ −0.97, T₂
  0.068, negative at one grid point), every start inherited it and `FitDHGModel` stopped. The
  fallback acts only then, so fits that ran before are unchanged. Checked: the five folds on the
  data fit; `test_jpd.jl`. *(2026-12-16; `cond_model.jl`)*

- **Conditional models take a second conditioning variable as the keyword `x₃`.**
  `cond_params`, `cond_dist`, `cond_logpdf`, `cond_samp` (and the new vector `cond_logpdfs`) of
  `func/cond_model.jl` accept `x₃`; a model that does not use it ignores it (`uses_x3`), a
  `ProductCondModel` requires it. So the callers (`DHGenerator`, `chain_draw`, `fit_checks`)
  pass t̅ᶜ_d to the Ωₙ model whichever variant is loaded, and the specs of `MODELS` name the
  variable (`x3`, `c3`). The direct fits (`fit_conditional_gf_ml`, `fit_conditional_product`)
  use only Nelder–Mead and `Distributions` log-densities, restarted until the gain is below
  10⁻⁶, with the parameters required positive on a grid of the fitted range (`nm_min`,
  `POSITIVE_FAMILIES`); `model_nparams` counts the free parameters (a shared second Gaussian
  once). `μ₂_window` may be a function of the binned fit (`DHGModel.spacing_window`), so each
  cross-validation refit takes its own window. — The model is meant to be refitted by others
  (designers, other FOWTs or seas): no specialised packages, and one call path for both
  variants. *(2026-12-15; `cond_model.jl`, `DHGModel.jl`, `DHGenerator.jl`, `test_jpd.jl`)*

- **The model checks draw the conditioning variable only within the range its model was fitted
  on, and their histograms span fixed limits.** The smoothed ("Theoretical") joint PDFs that
  check a conditional model (`poly_interp_jpd`, the P(t̅ᶜ_d, A̅) check of `DHGModel`, the sanity
  checks 1–3 of `DHGenerator`) drew the conditioning variable from its whole marginal fit, so
  many draws fell beyond the outer bins the parameter functions were fitted on, where the
  polynomials are extrapolated. On the pooled P1 data (2026-12-15), A̅ | T̅_d: 18,925 of 2¹⁶ T̅_d
  draws outside 0.144–0.336, a Weibull shape down to 7·10⁻⁵ (the rejection only refuses
  negative parameters), an infinite A̅, and then a Freedman–Diaconis bin count of Inf: the
  `OutOfMemoryError` of the first `DHGModel` run. Now the conditioning variable is drawn from
  the marginal truncated to the outer bin centres, and `joint_pdf_hmap` takes `lims` (edges
  over the given limits, pairs outside dropped): the fitted range and the data range of the
  conditional variable in `DHGModel`, the fitted range and the plotted window in `DHGenerator`.
  `poly_interp_jpd` returns the fitted range as a 6th value, `DHGModel` logs the three ranges
  `DHGenerator` needs, and `DHGen_IO.FitRanges` holds them (values of the 2026-12-15 data, the
  coefficients there are older: to be refreshed together). Check 3 of `DHGenerator` keeps the
  T̅_d of check 2 within the fitted range of Ωₙ | T̅_d. Checked: the A̅ | T̅_d fit runs (11 s,
  0.15 GiB); `test/test_jpd.jl`. The generation itself still extrapolates (`issues.md`).
  *(2026-12-15; `stat_process.jl`, `DHGModel.jl`, `DHGenerator.jl`, `DHGen_IO.jl`)* — Partly
  superseded the same day: the models now hold their parameters beyond the fitted range
  (`methodology.md` §5.5), in the generation too; the fitted ranges are stored in `DHGModel.db`
  (`DHGen_IO.FitRanges` removed); the checks of `DHGenerator` run the generator's chain
  (t̅ᶜ_d within the range of A̅ | t̅ᶜ_d, then A̅, T̅_d, Ωₙ from the models). `DHGFunctions.jl` has its
  own `joint_pdf_hmap`, which did not take `lims` until then: the checks would have failed with
  `fsane = true`.

- **`student_fit` minimises over (μ, log σ, logit of ν in its bounds) with Nelder-Mead,
  instead of Fminbox(NelderMead()) within box bounds.** — When the optimum lies towards large
  ν (near-Normal data), Fminbox stopped after one outer iteration with μ and σ still at their
  initial values: on a Normal sample from the fixed start (0.183, 2.918, 10) it returned
  μ = 0.183, σ = 2.918 (NLL 2985.5, against 2978.0 at the optimum μ = 0.155, σ = 2.866, ν at
  its bound 100). So the stored t̅ᶜ_d fit could be the start values. The new fit reaches the
  same optimum from either start on that sample and on Student-t samples (ν = 3.7 and 7.8
  recovered); ν stays in [2, 100], the bounds of μ and σ are no longer used. `StatsERGEEs`
  starts from the sample median and std (ν = 10). Only `StatsERGEEs` calls it.
  *(2026-12-15; `stat_process.jl`)*
- **`dispersion` solves ω² = gk·tanh(kd) by Newton's method from Eckart's approximation.** —
  The old fixed-point iteration failed to converge for long periods and gave NaN for T = Inf.
  T = Inf now returns λ = Inf. *(2026-12-09; `wave_theory.jl`; the copy in
  `DHGFunctions.jl` uses the same Newton scheme)*
- **Welch PSD variance-spectrum scaling accounts for zero padding** (`L/Nfft` factor).
  *(2026-12-09; `spectral_analysis` in `signal_processing.jl`)*
- **The fictitious-time descent (`RK4_nln_sys`, `RK4_1V`) is projected RK4 that stops on the
  relative rate |fⱼ(y)/yⱼ| ≤ ϵ.** Stage and new states are clamped to [lb, ub]; a component
  at a bound with an outward rate counts as converged. Bounds are converted to Float64 (the
  phase bound `π` otherwise never tests as reached). — Before, a component crossing a bound
  was put back to its previous value while its relative change, computed before that, stayed
  above ϵ: the regression ran to `Nτ` (run 1 ev 8 of LEH: 10,000 iterations, now 194). The
  stopping test was the change per step, which scales with dτ, so a smaller step stopped
  further from the optimum. `regress_gauss_fun` now weights the gradient by the time step of
  `t`, not by `dτ` (it was 0.8× the gradient of E = ½∫(G − u)² dt). `RK_ϵ` stays 1e-4, now
  ≈ 12× stricter than before; `RK_Tlb` must be positive (`0.1·Tᵢ`; a held width is below
  `Tcut` and dropped). Checked on 19 LEH events: same number of GEEs and NMSE; widths change
  by 0.2–5.6 % (the old solver stopped short; with ϵ = 1e-3 the change is 0.04–1.1 %), phases
  by < 0.025 rad (0.07 rad where a 2nd-pass peak moved); time +12 %.
  *(2026-12-10; `runge_kutta.jl`, `gausgress.jl`, `WAVEGEM.jl`)*
- **The FWG carrier frequency ω̃ₙ is the interpolated spectral peak (`peak_freq`)**, in both
  `ERGEEs.jl` and `dCSdϕ`: a parabola through log M at the peak bin and its neighbours, exact
  for a Gaussian-windowed harmonic. — The FFT bin alone quantised ω̃ₙ (and the stored Ω) to
  fs/Nfft, ≈ 4 % at 0.1 Hz. *(2026-12-10; `signal_processing.jl`)*
- **`one_side_asp` returns true component amplitudes (2|H|/L) by default; `norm = :padded`
  gives 2|H|/Nfft for synthesis.** Frequencies are those of the FFT bins, k·fs/Nfft, with
  `df` = fs/Nfft; all positive bins are doubled (odd Nfft has no Nyquist bin). `one_side_psd`
  is now a periodogram PSD, 2|H|²/(fs·L). — The amplitudes were divided by the padded length,
  so they and Σ M²/2 were low by L/Nfft (0.5–1, varying with L), and the frequencies were high
  by Nfft/(Nfft − 3). Both scalings are legitimate for different uses: true amplitudes for
  spectra, energies and written outputs; the padded-record coefficients to rebuild a signal as
  Σ a cos(2πft + ϕ). The synthesis callers pass `norm = :padded` (`decomp_3rd`,
  `EventRecreat.jl`, `HGRecreate.jl`, `fourier_interp_jpd`), so their results are unchanged
  apart from the axis; checked: `decomp_3rd` on LEH run 1 changes by ≤ 1.5·10⁻⁵ m (the last
  bin, now doubled), phases identical, so decompositions need not be rerun. Outputs that now
  carry true amplitudes (up to 2× larger): `BatchReEvent.jl` `*_FR.fronts`, `DecompCustom.jl`
  `SP_event*`, `HyperGroup.jl` `Eᴳ` ((Nfft/L)²), and the spectrum plots. Scale-free uses
  (ERGEEs, `fcsd_wg`, peak picking) are unaffected.
  *(2026-12-10; `signal_processing.jl`)*
- **`decomp_3rd`: two bugs fixed; the existing decompositions and OpenFAST inputs were made
  with both.** (1) The components were rebuilt by an inverse FFT of length Nfft − 2 instead of
  Nfft, which compressed their time axis: on LEH run 1 the result is the right waves, with
  unchanged amplitudes (std ratio 1.0000), running ahead by ≈ 0.03 s per 1000 s (0.20 s at
  6500 s); aligned, the residual is ≤ 0.06 m, unaligned up to 0.9 m on steep waves. The four
  components summed to η only to 1.03 m (rms 0.17 m); now to 2·10⁻⁵ m. (2) `amp05`/`amp10`
  were swapped (each realisation got the other's magnitude): no time shift, a shape change of
  the linear component of 0.03 m rms (1.5 %), max 0.24 m; the nonlinear components change much
  more (std 2nd+ 0.164 → 0.178 m, 3rd 0.086 → 0.043 m). — The OpenFAST input `Full.Elev`
  (written by `Decomposition.jl`) is reproduced to 10⁻⁵ m by the old code on a record one
  sample shorter than today's `tend` gives, so the OpenFAST runs were driven by the old linear
  component: a statistically correct linear sea state of the case, slightly ahead of the OW3D
  field and 1.5 % off in shape; their responses and CWEs are consistent with that input. A
  test now checks that `decomp_3rd` recovers known components (the old code fails it with
  errors up to 0.06 m). Consequence (2026-12-11): the decomposition and the OpenFAST runs are
  redone (Data handling). *(2026-12-10; `signal_processing.jl`)*
- **`G_pars` no longer has `T̅z`** (mean interval between envelope up-crossings of the
  threshold `std_fac·σ`). — Unused downstream (readers take columns 1–4); with `std_fac = 0`
  it carried little meaning, and its crossing pairing could fail with a `BoundsError`.
  *(2026-12-10; `ERGEEs.jl`)*

## Repository and workflow

- **Paper figures (Part II) come from one dedicated script, `src/PaperFigsPartII.jl`, that only
  reads the library and writes only to the staging folder `library/paper_figures/Part_II/<fig>/`
  (git-ignored): `<fig>.tex` (PGFPlotsX, `\input`-able), `<fig>.pdf` and `source.txt` (inputs,
  case/event, WAVEGEM commit, for the paper's `changelog.txt`).** — The pipeline scripts
  (`Events`, `ReEvent`, `AggregateCleanDBs`) plot quick-look GR figures into their own output
  folders; changing them for the paper would touch pipeline outputs and mix two styles. The
  figure specification is the paper repo's `Part_II/claude_context/figures.md`; the paper repo is
  never written from here. Settled with the author 2026-12-24:
  - The `.pdf` is compiled with lualatex in a standalone wrapper with the paper's preamble
    (11pt, T1, pgfplots `compat=newest`, the paper's `figures/pgf_setup.tex`, copied once into the
    staging folder); full-width figures are 360 pt (`\columnwidth` of elsarticle preprint 11pt).
    Each `\definecolor` line in the `.tex` ends with `%`: a bare newline adds a space before the
    tikzpicture and widens the figure (found 2026-12-24: 6–16 pt).
  - The figures recompute what the pipeline did with its own functions (`instant_freq`,
    `cwe_bounds`, `ReEvent`'s FWG builders and filters, `parse_fxw`, `peaks_max_ext`,
    `resp_reference`) and **stop if the result differs from what the databases store** (the band
    of the event, the stored reconstructions, NMSE_u of `cwe_pars`, the peak statistics of
    `thres_peaks_dist`, the GPD of `GPD_Distros`), so a figure cannot drift from the data.
  - Fig. 4a's peaks over rms (from the 20 `outD_` records, about 1 min) are cached as
    `peaks_over_rms_<case>.csv` in the figure's folder and checked against `OFastResp` on every
    build; `REREAD_RECORDS = true` reads the records again.
  - Fig. 8's phase spectra are unwrapped continuously over all bins and aligned (a multiple of 2π)
    at the spectral peak, not masked and unwrapped piece by piece: masking left short fragments
    whose offsets of 2πk meant nothing. The cost, accepted by the author: where the magnitude nearly
    vanishes the count of 2π is undetermined, so above q ≈ 1.7 the CWE lies 2π below the
    reconstructions, and below q ≈ 0.55 the curves drift apart; explained in the paper.
  - The new figures (GEV vs GPD of the Hyper-Group distributions; II-53, II-30, II-27) were
    specified after the others were settled (`plan.md`, "Paper figures, Part II"). N2 reads the 140
    `outD_` records in threads and caches the split (`tension_split.csv`), as Fig. 4a. N4 draws the band
    at a random instant with quartiles weighted by duration; its whiskers are at 1.5 IQR, as in the
    other boxplots, but the values beyond them are not drawn (author's choice; `whiskers` of
    `figN4_CWE_durations`): the dots squeezed the boxes, and one dot per band does not fit a weighted
    box. *(2026-12-24)*
  - Colours (the author, 2026-12-24): `ColorSchemes.darkrainbow` by number, named blue (2), teal (3),
    green (4), moss (5), olive (6), yellow (7), gold (8), orange (9), red (10), and blacks (`COLOURS`).
    A colour keeps its role: two-pass red, first-pass gold (its thin lines and dots darkened by 25 %,
    gold being pale on white), the CWE and the long runs blue, single boxes green with a 45 % fill, the
    Tₚ groups tinted red, gold, blue. Exceptions: thresholds are red on the green boxes (Figs 5, 9),
    green in Figs 4 and N3; Fig. 4 is gold (data) and red (fit).

- **The Part I figures follow the same rules, from `src/PaperFigsPartI.jl` into
  `library/paper_figures/Part_I/`; what both parts use is in `src/func/paper_figs.jl`** (cases,
  paths, build, `source.txt`, boxplots, the CWE GPDs). — One copy, so the two papers cannot
  drift apart in style or data. Settled with the author 2026-12-24/25:
  - The input metrics (`inputsA`, `inputsB`) are on the 1st-order elevation for both the CWEs and the
    DHGs, not on the nonlinear one as first specified.
  - Fig. 8: the spectra are unwindowed and the JONSWAP is on the record length of the train, unlike
    the quick-look `train_figure` (`issues.md`).
  - Fig. 9 (left): the DHGs above u are drawn on top at 30 % opacity; darker where the two overlap.
  - Colours: DHGs and the model red; in-situ CWEs and long runs blue; first pass and GEE data gold
    (lines darkened); isolated CWEs blue, open markers, dashed; thresholds and limits black dashed;
    2nd-order part teal. Fig. 10: hue by Tₚ (8 s red, 10 s gold, 12 s blue), shades within. Fig. 17:
    FOWT 1 red circle, 3 teal square, 4 black triangle. Heatmaps white to dark blue (diverging:
    blue–white–red), model lines on them red. *(2026-12-25)*

- **Plot colours, for any new figure: `ColorSchemes.darkrainbow` plus blacks, taken in the author's
  usual order by the number of curves.** Two: red, gold; three: red, gold, green; four: red, gold,
  green, blue; more: orange as well. Names and RGB: blue (2) 65, 88, 142; teal (3) 67, 108, 98;
  green (4) 74, 122, 69; moss (5) 106, 142, 62; olive (6) 159, 172, 67; yellow (7) 207, 195, 77;
  gold (8) 224, 186, 83; orange (9) 207, 132, 77; red (10) 186, 61, 59 (1 is almost 2, 11 equals 10).
  Shades of black complement them: a reference or marker, guide lines, shading, pooled values. The
  order is a start, adapted to how the curves overlap; within a paper a quantity keeps its colour
  where possible (the roles in Parts I and II: the entries above). — Checked 2026-12-24 (colour distance ΔE,
  the worse of deuteranopia and protanopia; contrast on white):
  - red–green (14) and green–orange (8) are hard to separate for colour-blind readers, and red and
    green have the same lightness in greyscale; orange–red (12) and gold–orange (9) are weak too. Tell such
    pairs apart also by line style, marker or position. Blue–gold (60) and red–blue (29) are safe.
  - gold is pale on white (contrast 1.9; about 3 is the usual minimum for lines): good for fills and for
    lines on top of a darker one; darken it by 25 % for thin lines and dots.
  - teal is too close to blue for lines; as a fill it works.
  - overlapping curves: the reference solid and thicker behind, the comparison thinner, dotted or
    dashed, on top (Fig. 8 of Part II). *(2026-12-24)*

- **Run groups (`plan.md` 4f): the OW3D output stays at the depth level for every group; a group
  holds everything from the decomposition's outputs on. `validation/` has its own decomposition
  with the validation settings, also on the sea states shared with the calibration chain, and
  FOWT 2 is a validation FOWT.** Layout: at the depth level, unchanged and read by every group
  under the same run ids, the OW3D output: `<case>/<depth>/<run>/<phi_id>/postOW3D/`, the other
  OW3D files of `<run>/<phi_id>/` (`eta_t`, `phi`, `u`, `Potential`) and the decomposition's
  inputs `<run>/Decomposition/eta0`–`eta3` (written by `ReadKinematics.m`). In the group:
  `<case>/<depth>/validation/<run>/Decomposition/Figures/`,
  `validation/<run>/<phi_id>/postOFAST/<WT>/`, `validation/0/Decomp_<case>.db` and
  `validation/0/<FOWT>/`; on the ofpipe side `ExtElev/<case>/<depth>/validation/<run>/Full.Elev`
  (`Full.Elev` is not in the library) and the group's other ExtElev inputs. The calibration
  folders stay where they are. The validation-only sea states (LEF, LGJ, LIL at d100m, all
  d200m) move into `validation/` except their OW3D output. FOWT 2 on the 7 calibration sea
  states uses the validation decomposition, in `validation/0/2_Mikes/`. The code: `paths` and
  `case_setup` (`summ_dir`) take a `group`, through which nearly every script gets its paths;
  `BatchDecomposition` and `Events` build some paths themselves; `ofpipe` gets `--group` (the
  survey in `plan.md` 4f). — The decomposition (`Full.Elev`, `Decomp_<case>.db`) depends on
  `tstart`, fcut and γ, which belong to the role, not to the FOWT: calibration 340 s, 17/32 Hz,
  γ₀; validation `tstart` from 5/Tₚ, fcut 5/Tₚ, DNV γ. Reading the calibration `Full.Elev` for
  validation on the shared sea states would give those pairs other settings than the rest, need
  other flags in the provenance check of `BatchPostOFast`, and make the pairs not comparable;
  the cost of the own decomposition is one `Full.Elev` per run, and a new FOWT needs its OpenFAST
  runs either way. The OW3D output is the sea state itself, shared by every role, so one rule
  ("the sea state from the depth level, the rest from the group") replaces a lookup in two
  places. FOWT 2 because the DHG model is fitted on FOWT 1 only; the calibration decomposition
  would only save its rewrite, and would make FOWT 2 the one validation FOWT with other settings
  (were FOWT 2 ever made a second calibration FOWT, it would go to the calibration settings at
  the depth level). Consequence: FOWT 1 on the calibration sea states, if run for validation,
  goes to `validation/0/1_OC4Semi/` and no longer overwrites the calibration chain's outputs
  (`issues.md`); being the OW3D runs the model was fitted on, it checks the settings, not
  out-of-sample. Code done and the data moved the same day (`plan.md` 4f; `MoveRunGroups.jl`, 189
  moves, everything a rename on one file system, manifest `library/run_groups/
  manifest_20261221_145038.tsv`; LIL d200m run 100 left at the depth level, pinned for a group of
  its own; the old per-run `CWEs/` of LEF d200m runs 1–5 moved with the runs; all 11 validation
  pairs checked to find their `Decomp`/`OFastResp` databases, `outD_`, `Full.Elev` and OW3D
  inputs with `group = "validation"`). This also removes the overlap of FOWT 1 on the calibration
  cases (`issues.md`, entry removed): `PostOFastValidation` writes `HyperGroupsResp_<case>.db` and
  `NewWave.Elev` under `validation/0/`. The code: `WAVEGEM.group`
  (`""` by default, set by hand like `fcoff`, `fgamma`) goes into `SETTINGS`; `case_setup` reads
  it (`""` when absent), stops on an unknown group (`RUN_GROUPS`) and on `"validation"` without
  `fcoff = false`, `fgamma = true`, builds `summ_dir` in the group and returns `group`; `paths(…;
  group)` keeps the 14 fields in their order, with `runstr`, `casedir`, `phipath`, the OW3D
  folders, `Decpath` (the inputs) and `postOW3Dpath` at the depth level and `rundir`, `DecFigs`,
  `DecEvs`, `postOFpath` in the group (new `group_runstr`); `extelev_run_dir(cs, run_id)` is the
  ExtElev run folder. `BatchDecomposition` writes `Full.Elev` there and its figures to `DecFigs`;
  `Events` takes `SingleRun.cs.summ_dir` instead of its own `paths` call; `BatchReEvent` writes
  its `.Elev` files through `extelev_run_dir`; `PostOFastValidation` merges `group = "validation"`
  (FOWT 1 on a calibration sea state then finds no `OFastResp` and is skipped, which replaces the
  planned guard of validation step 3); `DHGen_IO.ofpipe_dir` adds the group of `data_role`
  (`ofpipe_group`: `:validation` → `validation`). `ofpipe` (not under git, backed up to
  `~/OpenFAST_Simulations/ofpipe_backup_2026-12-21_groups`): `--group validation` for every
  command but decay/whitenoise (`RUN_GROUPS` of `config.py`, a `group` keyword in every builder of
  `jobs.py`, shown in the plan and the title; README). Not changed: `library/DHGs/<FOWT>/<set>/`
  (no validation pair shares FOWT and case with a calibration pair) and the ofpipe GUI, which
  browses `ExtElev/` with its own paths and does not know the groups. Checked: with `group = ""`
  the 14 paths and `summ_dir` equal those of the committed code on 32 combinations (FOWTs 1 and 3,
  two cases, runs 0 and 3, both settings), and the ofpipe job paths equal those of the backup on
  real inputs (7 builders, 222 jobs); with `"validation"` the fields and the ExtElev, out and
  library paths fall on the side decided above, and `DHGen_IO.ofpipe_dir` matches ofpipe's DHG
  input folder for each role; new tests in `test_wave_theory.jl` ("run groups"); full suite 1133
  pass, 5 broken (known). *(2026-12-21; author's decision on the two questions of 2026-12-20; the
  paths of the decomposition corrected the same day: its inputs `eta0`–`eta3` are OW3D output in
  `Decomposition/`, and `Full.Elev` lives in `ExtElev/`, not in the library; `directories.jl`,
  `case_setup.jl`, `WAVEGEM.jl`, `BatchDecomposition.jl`, `Events.jl`, `BatchReEvent.jl`,
  `PostOFastValidation.jl`, `DHGen_IO.jl`, `test_wave_theory.jl`; `ofpipe` `config.py`, `jobs.py`,
  `cli.py`, README)*

- **`StateSnapshots.jl` stores the state of the FOWT at the start and the peak of each run in a
  new table `state_snapshots` of `HyperGroupsResp_<case>.db`, in a script of its own.** Columns:
  `source` (`long` or a set of `HGRESP_SETS`; not `set`, an SQL keyword), `run_id`, `local_id`,
  `dhg_id` (0 where it does not apply), `instant` (`start`, `peak`), `t`, `t_to_peak` and
  `STATE_SNAPSHOT_VALUE_COLS`; a rerun replaces the rows of its source (`add_state_snapshots`,
  `read_state_snapshots`). The functions are in `func/snapshots.jl`: channels by name from
  `dataHdr`, linear interpolation between samples (the long-run start can fall half a sample
  off the grid), the last point by a backward difference because `derivatives` leaves it at 0.
  The record grid of the CWE windows moved to `record_grid` (`func/signal_processing.jl`), which
  `ReEvent.reevent_event` now calls, so the alignment of the long runs cannot drift from the
  `.Elev` files (`test_reevent.jl` checks it). — A separate script rather than a step of
  `PostOFastCalibration`: the long-run part reads the long-run outputs, which no post-processing
  script of the sets reads, and needs only `CWEs_<case>.db` and `resp_extremes`. The set peaks are
  taken from the outputs (the largest fairlead tension), so the script does not depend on `fresp`.
  It does not depend on the calibration settings either, so the validation chain can use it.
  The table goes in `HyperGroupsResp_<case>.db` with the per-train responses, not in the
  `<Set>_post.db`, which hold statistics over the cases (author's choice). Checked: tests
  (`test_snapshots.jl`), the schema snapshot (one new table), and LEH run from a scratch copy into
  a scratch database. The sets start from rest, the set peaks equal `t_Fmax`, and one long-run
  start matches a Python recomputation to six decimals. *(2026-12-19; author's request)*

- **The exact CWEs run from rest are a set of input wave trains, `cwe_iso`, run and read like the
  reconstructions.** `ofpipe cwe` reads `EV<n>/event.Elev` and now writes `outD_EV<run>_<n>_cwe_iso`
  into `<FOWT>/HyperGroupsResponse/MaxFair/cwe_iso/` (`CWE_SET_NAME` of `ofpipe/config.py`,
  `event_jobs` of `jobs.py`), beside the reconstructions, instead of
  `<run>/0/postOFAST/<WTdir>/<crit>/outD_EV<n>`; `ofpipe other --like cwe` keeps the old layout. In WAVEGEM the set is `cwe_iso`: `SET_INFO` (folder
  `cwe_iso`, keyed by event, `CWEs_iso_post.db`), `HGRESP_SETS` (tables `cwe_iso_nln_resp`,
  `cwe_iso_lin_resp`), `SetsSummary.SETS` (`:recon`); `set_gees` gives it the 1st-pass GEEs, as
  `cwe_metrics` does for the CWEs of the long runs. `read_hgresp` now takes the key order from
  `HGRESP_SETS` instead of the `refogws` prefix. The campaign script is
  `~/OpenFAST_Simulations/cwe_iso_calibration.fish`, a copy of `refogws_calibration.fish` for the
  CWEs (10 slots by default). — Nothing read the old layout (no Julia reader, no outputs of
  `ofpipe cwe` in it), and `PostOFastCalibration` reads the set folders with the event key in the
  name, so the existing post-processing applies unchanged. A reconstruction variant `event` was
  added first and removed the same day (the author: repoint the command, which already runs the
  CWEs). The folder and the suffix are the set's name, `cwe_iso` (the author; briefly `event`, after
  the input file, the same day); not `cwe`, since "cwe" already means the CWE of the long run (`F_cwe`, `source = "cwe"` of
  `resp_correlations`). Why the set exists:
  `methodology.md` §5.16, last addition. Checked: the ofpipe dry run of the campaign finds the 950
  events; tests for `set_files`, `set_gees` and the tables; the schema snapshot regenerated (two
  new tables only). ofpipe is not under git. *(2026-12-19; author's request; `ofpipe/config.py`,
  `jobs.py`, README)*

- **ofpipe reads the DHG inputs from the set's folder by default: `ofpipe dhg <case> --wt N --set
  DHGs` reads `ExtElev/<case>/d<depth>m/<WT>/DHGs/`** (`dhg_input_dir` of `ofpipe/jobs.py`, also
  used by the GUI). `--dhg-type` still names another sub-directory of `<WT>/`, and `--dhg-type .`
  reads `<WT>/` itself (the flat layout of the older validation inputs). — With `--set` alone
  ofpipe read `<WT>/` directly, so the folders of 2026-12-16 (entry below, which assumed
  `--dhg-type DHGs --set DHGs`) needed the input folder named twice. ofpipe is not under git; the
  previous `jobs.py`, `cli.py`, `gui.py`, `README.md` were backed up outside it. Checked: dry runs
  on LEH (`--set DHGs`: the 200 DHGs of `OC4Semi/DHGs/`; `--dhg-type bench`; `--dhg-type .`: no
  files, as expected). *(2026-12-17; author's request; `ofpipe/jobs.py`, `cli.py`, `gui.py`,
  README)*

- **Each DHG set has its own folders: `library/DHGs/<FOWT>/<set>/` (`DHG_<case>.db`,
  `<case>/ExtElev/`, figures) and ofpipe's `<ofpipe_root>/<case code>/d<depth>m/<ofpipe_wt>/<set>/`,
  with `<set>` = `DHGs` or `DHGs_E99` (`DHGen_IO.set_folder`, from `fscreen`).** The ofpipe
  sub-folder is the one its `--dhg-type` already reads (`ofpipe dhg <case> --wt 1 --dhg-type DHGs
  --set DHGs`), so ofpipe is unchanged. `PostOFastCalibration` reads the GEEs of a DHG set from
  `<set>/DHG_<case>.db`; `PostSetsCalibration` (`fgen`) runs `generator_check` per DHG set, into
  `figures/generator/<Set>/`. A run still adds to the DHGs of its set (the numbering continues).
  Without `wout` the generator creates no folder or database (a dry run used to leave an empty
  `DHG_<case>.db` and `ExtElev/`). — Both sets shared one database and `ExtElev/`, so a screened
  and an unscreened run of a case mixed (`issues.md`, entry removed); the set's name is the folder
  name of the OpenFAST outputs and the `<Set>_post.db`, so one name runs through the chain. The
  sets generated before stay where they are (`DHG_Hs8_Tp12_bench.db`, `Hs8_Tp12_bench/`, the
  author's isolation of the first LEH set). `PostDHGsValidation` still reads the old folder
  (`issues.md`). *(2026-12-16; author's request; `DHGen_IO.jl`, `DHGenerator.jl`,
  `PostOFastCalibration.jl`, `PostSetsCalibration.jl`, `func/hgresp_io.jl`)*

- **The phase checks draw the phases of all DHGs against the phase model's mean and 10–90 %
  band.** Sanity check 4 of `DHGenerator` moves after the generation loop: the (u, ϕₙ) of every
  DHG kept (was: the last DHG only, over |t̅| ≤ 3, against the mean), in two panels, the phases
  over |t̅| ≤ 3 with the mean and band, and over the whole realisation the residual about the mean
  against the band, with the share inside printed (80 % expected). `SetsSummary.generator_check`
  takes u = (t̅ᶜ_d − tₗ)·T₀ₚ/Tₚ from the caller and the `PhaseModel` (`phase`), and draws the same,
  replacing −π erf(e·t̅) against t̅ᶜ_d·T₀ₚ/Tₚ; it returns the share as `phase_band`. New
  `phase_halfwidth` in `func/phase_model.jl` (bisection on the von Mises cdf, since
  `Distributions` has no von Mises quantile; copied into `DHGFunctions.jl`); `SetsSummary` includes
  `func/phase_model.jl`. Checked: `test_sets_summary.jl` (phases drawn from a model: share 0.8 ±
  0.03; the half-width near and far from the crest); a dry run of 20 LEH DHGs with `fsane`: 80.0 %
  of 140 phases in the band. *(2026-12-16; `DHGenerator.jl`, `SetsSummary.jl`,
  `PostSetsCalibration.jl`, `func/phase_model.jl`, `DHGFunctions.jl`)*

- **`DHGenerator` can also write the `.Elev` files where ofpipe reads them (`fofpipe`, on by
  default)**: `<ofpipe_root>/<case code>/d<depth>m/<ofpipe_wt>/DHG_<n>.Elev`
  (`DHGen_IO.ofpipe_dir`; `ofpipe_root` = `~/OpenFAST_Simulations/ExtElev`, `ofpipe_wt` = ofpipe's
  name of the FOWT, `CustomCase.code` the case code of a custom case), a copy of each local file,
  `DHG_mean.Elev` included. The run stops if the two folders hold different numbers of DHGs,
  since both are numbered from the local count. — The copy by hand is dropped; a flag and two
  settings rather than a fixed path, so the generator still runs on a machine without ofpipe.
  Both sets (`DHGs`, `DHGs_E99`) go to the same folder, as locally (`issues.md`, output
  folders). Checked: dry run on LEG into scratch folders, the copies identical, the guard
  stops a run with a mismatched folder. *(2026-12-15; author's request; `DHGen_IO.jl`,
  `DHGenerator.jl`)*

- **The generator group stays self-contained: `DHGFunctions.jl` holds copies of every
  `src/func` function the generator uses, checked against their sources by
  `test/test_dhgen.jl`.** `DHGenerator` no longer includes `func/cond_model.jl`,
  `func/phase_model.jl` and `func/SQLiteQueries.jl`; their parts it needs (the model types,
  `cond_samp`, `model_from_rows`, the phase model and `phase_samp`, `query_table`,
  `read_dhg_model`, `read_calibration_data`) are copied into `DHGFunctions.jl`, with
  `spectral_parameters`, `spectrum`, `spectral_analysis`, `one_side_asp`, `fcsd_wg` and the other
  helpers, taken over unchanged from `src/func` (docstrings kept, their `@ref` links made plain).
  The drifted copies are replaced by the current sources: `spectral_analysis` gains the L/Nfft
  correction of the variance spectrum, `one_side_asp` the odd Nfft and true amplitudes (the
  generator's FWGs are now built on the same frequency grid as the ReFoGWs, `ReEvent`;
  `fcsd_wg` normalises the amplitudes, so only the grid changes); unused copies removed
  (`wave_qnts`, `Wave`, `DNV_gamma`, `jonswap`, `NewWave`, `max_wave_height`,
  `spec_pars_NW_norm`). Generator-only: `tcr_cond_samp`, its own `joint_pdf_hmap` (the
  one of `stat_process.jl` also computes the distance correlation, n² steps on the 2¹⁶ samples
  of the sanity checks) and the writers of `DHG_<case>.db`. The test compares the parsed code
  of each definition (comments and docstrings ignored) with the definitions of the same name in
  the source files, and that no file of the group includes `src/func` or `WAVEGEM.jl`; on the
  old file it reports exactly the drifted copies. — Confirms the decision of 2026-12-11
  (`plan.md`): the generator is handed to designers with `DHGModel.db` and `CalibrationData.db`
  alone; the copies are the price, and the test keeps them in step (fix in `src/func`, then
  copy). Checked: the suite; a dry run of the generator from a copy of the three files (LEG, 3
  DHGs with the sanity checks and `write_stats`). *(2026-12-15; author's decision;
  `DHGFunctions.jl`, `DHGenerator.jl`, `test/test_dhgen.jl`)*

- **`FitDHGModel` writes each variant of the DHG model in its own folder,
  `TotStats/<FOWT>/FitDHGModel/P<fgee>/<variant>/` (`binned`, `direct`).** The setting
  `variant` of the driver chooses it (`direct`; `methodology.md` §5.12), and `model_variant` of
  `DHGen_IO.jl` the one the generator reads. The binned outputs of the earlier run were moved
  into `binned/` and both variants rerun. — The author wants the direct variant as an
  alternative that can be reverted to the current one without refitting by hand.
  *(2026-12-15; author's decision; `FitDHGModel.jl`, `DHGen_IO.jl`)*

- **`BatchDHGModel.jl` is renamed `FitDHGModel.jl`, and its output folder
  `TotStats/<FOWT>/DHGModel/` becomes `TotStats/<FOWT>/FitDHGModel/`.** — `Batch*` names a script that
  loops over cases, runs or events; this one fits the pool once per pass, a wrapper of
  `DHGModel.fit_models`, so it is named after what it does, like `AggregateCleanDBs`. The
  folder follows the script, as the other `TotStats` folders do. The existing outputs were
  moved (`mv`, not rerun); `DHGen_IO.model_db` points to the new folder. The dated entries
  below keep the old name. *(2026-12-15; author's decision; `FitDHGModel.jl`, `DHGen_IO.jl`,
  docs)*

- **`DHGModel.jl` is a module of functions, run by `BatchDHGModel.jl`.** `module DHGModel`:
  `fit_models` (the three conditional models of `MODELS`, `func/cond_model.jl`),
  `most_probable`, `model_figures` (per model: bin parameters and curves; the empirical joint PDF
  with the model's and the bins' quantiles; the joint PDF of `joint_pdf_hmap` with the bin
  boundaries, as the script drew them (`<model>_bins`, were `tc_bins`, `A_Bins`, `TdOmn_Bins`);
  for A̅ | t̅ᶜ_d the model's joint PDF beside the data),
  `jpd_figures` (the empirical joint PDFs of the script), `model_summary`; it reads no globals,
  files or databases. `BatchDHGModel.jl` reads `CleanDsets.db` and `ERGEEsStats.db` of the pool
  and writes `DHGModel.db`, `model.txt` and GR `.svg` figures in `TotStats/<FOWT>/DHGModel/
  P<fgee>/` (was `DHGModel/` with `logfile.txt` and `.pdf` + `.svg`). Removed: the fits nothing
  used (A̅ | T̅_d, Ωₙ | A̅), the B-spline and heuristic Gaussian + Fourier fit of A̅ | t̅ᶜ_d, the
  commented copula study (in `sandbox/`), the dependence on `SingleRun.jl` (its `DHGModelInp`
  and `WAVEGEM.specific`, which only set the output folder: the input was always the pool), and
  the case's Hₛ, Tₚ, which only set axis limits (now the central 99 % of each variable).
  `A_cond_samp`, `Tr_cond_samp`, `Omn_cond_samp` of `DHGFunctions.jl` are replaced by
  `cond_samp`, shared with the model figures. The MPVs are the centre of the fullest cell (were
  its lower edge). *(2026-12-15; follows phase 3 step R; `DHGModel.jl`, `BatchDHGModel.jl`,
  `DHGenerator.jl`, `DHGFunctions.jl`, `SingleRun.jl`, `WAVEGEM.jl`)*

- **`HyperGroup.jl` is renamed `DHGModel.jl` (`module DHGModel`), and it no longer samples a
  hyper-group.** It builds the DHG parameter model: joint PDFs of the GEE parameters,
  conditional distributions by binning, and the functions fitted to their parameters across
  the bins (the coefficients `DHGen_IO.jl` holds). Removed: the conditional sampling of one
  hyper-group (Δt̅ᶜ, A̅, T̅_d, Ωₙ, ϕₙ), its reconstruction, spectrum and figures, the
  sampled values drawn on the binned PDFs, and the `wout` writing of `ExtElev/<case>/HG_<n>.Elev`
  with its parameter file; with them `HGwout` and `gen_method` (`WAVEGEM.jl`, used nowhere
  else), the time vector and `NoGEEs`. Kept: the model figures (the binned PDFs now without the
  sampled points: `TrA_hist`, `tc_bins`, `A_Bins`) and the smoothed P(t̅ᶜ_d, A̅) drawn from the
  fitted model, which checks the model rather than generating a train. The log now also
  records the Δt̅ᶜ_d fit (distribution, parameters, stored shift), which `DHGen_IO.jl` hard-codes
  with the old 4Tᶜᵘᵗ/T₀ₚ shift. Output folder `TotStats/<FOWT>/DHGModel/` (was `HyperGroup/`,
  never written in the new layout); `SingleRun.DHGModelInp = (model_dir,)` replaces
  `HyperGroupInp`. — "Surrogate model" was considered and rejected: in engineering it means a
  cheap emulator of an input→output model (of the response), which this is not; "DHG model"
  matches the "DHG parameter model" of `methodology.md` §5.1 and reads with the chain
  `DHGModel` → `DHGenerator`. The sampling duplicated `DHGenerator`, which already samples,
  builds and writes the DHGs (`DHG_<n>.Elev`) and draws the same figures, so it was removed
  rather than moved: one place generates. *(2026-12-15; author's decision)* — Its model part
  was rewritten the same day (module + `BatchDHGModel.jl`, `DHGModel.db`; entries above).

- **`PostSetsCalibration.jl` with `module SetsSummary` replaces `PostDHGsCalibration.jl`: one
  script for every set of input wave trains, with the set-specific parts as blocks.** The
  module (no I/O) holds the summary of one set over the cases (GEV against the long runs,
  efficiency, power law and its fits), the critical-event rates of the long runs, the sets side
  by side, the paired per-event comparison of the two reconstructions with the CWE (only when
  both exist) and the generator check (DHG sets only, the old method). The batch loops over
  `sets` and skips a set without its `<Set>_post.db`. — The summary of a set reads the same
  `<Set>_post.db` tables and response tables for every set, so one code path serves the
  reconstructions and the DHGs. The parts that make sense for one kind of set only are
  blocks: the reconstructions are keyed by event and can be compared with each other and with
  their CWE, which the DHGs cannot; the generator check compares generated parameters with the
  calibration data, which for a reconstruction would compare the data with itself. The module
  is written so that `PostDHGsValidation` can use it as well. The hard-coded data of the old
  campaign (`actual`, `F₉₉ₜₕ`, the peak and CWE counts, Nᵣ, Lᵣ = 7851.625 s) are replaced by
  `long_stats` and `ext_resp_stats`, and the `whichFOWT == 1` guard is gone. Dropped: the
  JONSWAP slope sum Gₛ, `eₛₛᴺᵂ`, N and M (computed, never used). The label of the fit of a
  said quadratic; the fit was and is linear. Tables are written as `.csv` (comma-separated,
  `DelimitedFiles`), figures as GR `.svg` (were `.svg` and `.png` in
  `library/DHGs/<FOWT>/Processing/`). Checked: `test_sets_summary.jl` (40 tests), and the run
  on the ReFoGWs and ReFoGWs_P1 outputs of the 7 cases. *(2026-12-15)*

- **`TotStats` has one folder per FOWT, and figures go to a `figures/` sub-folder.** The
  statistics and models over all cases are in `library/SE/TotStats/<FOWT>/<script>/[P<fgee>]/`
  (`totstats_dir(stats_root, fowt, stage; fgee)`, `fowt` = `WAVEGEM.FOWT_mdl`; e.g.
  `TotStats/1_OC4Semi/AggregateCleanDBs/P1/`), for both chains: the validation chain writes
  `TotStats/<FOWT>/PostOFastValidation/` (was `TotStats/<FOWT>/`). Every script saves its
  figures in `figures/` next to its databases (`fig_dir`): `AggregateCleanDBs`,
  `BatchStatsERGEEs` (per case and pool), `HyperGroup` (its `logfile.txt` and
  `HG_*_parameters` stay in `TotStats/<FOWT>/HyperGroup/`; `SingleRun.HyperGroupInp[1]` is now
  that folder), as `PostOFastCalibration` already did. — Author's request: the pooled
  calibration outputs belong to FOWT 1 like the per-case ones, and the databases should not be
  mixed with dozens of figures. The existing outputs were moved (`mv`, not rerun): the
  calibration ones into `TotStats/1_OC4Semi/`, the old validation `*_post.db` of FOWTs 3 and 4
  into `PostOFastValidation/`, and the figures of `TotStats` and of the per-case
  `StatsERGEEs/P<fgee>/` into `figures/`. *(2026-12-15; `directories.jl`, `WAVEGEM.jl`,
  `SingleRun.jl` and the scripts)*

- **`StatsERGEEs` follows the R3 pattern: `module StatsERGEEs` (`stats_dataset`,
  `stats_figures`) and `BatchStatsERGEEs.jl`.** The function fits one clean dataset, a case or
  the pool, with no I/O; the batch loops over the passes, the calibration cases and the pool,
  and deletes and rewrites each `ERGEEsStats*.db`. Dropped: the case selection and `wtot` (one
  case or the pool per run, so 8 edited runs per pass), and the parts nothing read (Pearson ρ of
  T̅_d and A̅, three joint-PDF heatmaps, the B-spline envelope Aₒᵢ: never saved or stored;
  `HyperGroup` builds its own joint PDFs). Figures: GR `.svg` quick-looks, built only when
  asked (`fplot_case`, default off; `fplot_pool`, on), and for the pool also PGFPlotsX `.tex`
  (`ftex`; not compiled, so no lualatex cost). The fit helpers `dist_fit`, `GEV_fit`,
  `student_fit`, `mixture_dist_fit` take `fplot` (default `true`, other callers unchanged);
  the module draws its figures from the sample and the fitted distribution, so they can be
  built under either backend. The batch calls `pgfplotsx(); gr()` at top level: the first
  `pgfplotsx()` inside a function defines methods that function cannot see (world age), and
  its plots had no PGFPlotsX object. The k-means start of the Gaussian mixture is random:
  `Random.seed!(seed)` before each dataset. Distribution names are stored with
  `nameof` (inside a module `string(Weibull)` is `Distributions.Weibull`, which
  `string_to_distribution` refuses). Checked: `test/test_stats.jl` (29 tests on samples of
  known distributions), and the batch on a scratch library of 2 synthetic cases, both passes:
  per-case and pooled databases read back by `read_distributions`, `read_TDist`,
  `read_GEV_distros`, `read_gev_distr` and `string_to_distribution` as `HyperGroup` and
  `PostOFastCalibration` use them; 43 s, 1.1 GB. The method changes are in `methodology.md`
  §4.2. *(2026-12-15)*
- **`PostOFastCalibration` and `PostOFastValidation` share one core, `HyperGroupsResponse.jl`
  (R3 pattern).** The module computes, with no I/O or globals: the response of each run
  (`train_response`, replacing `extreme_event_process` and its hidden globals `Hₛᴿ`, `JP`,
  `enrg_2nd`), the NewWave (`newwave`), the set statistics (`set_stats`) and the figures;
  `func/hgresp_io.jl` holds the file and database steps both scripts use. The two scripts are
  batch loops over cases and sets (the validation script also over FOWTs, `fowts`), with two
  steps: `fresp` (OpenFAST outputs → `HyperGroupsResp`) and `fstats` (statistics from the
  stored rows), so `refogws_p1` can be processed before `BatchCleanDatasets` and its
  statistics after `StatsERGEEs`. The hard-coded case data (`case_no`, 20-run medians,
  `case_F₉₉ₜₕ`) are gone: the reference sea state, threshold and run count come from
  `OFastResp_<case>.db`. The OpenFAST outputs of both chains are read from
  `<FOWT>/HyperGroupsResponse/MaxFair/<set folder>/` (`DHGs/`, `DHGs_E99/`, `ReFoGWs/`,
  `ReFoGWs_P1/`; `dataHdr` is no longer read); the validation chain still writes its
  statistics to `TotStats/<FOWT>/`. Quick-look figures are GR `.svg`, built only with `fsave`.
  Checked on the archived LEH outputs (200 + 200 DHGs, 191 ReFoGWs, in a scratch library):
  F̅ᵢ, Hmax, H₁/₃, Tₚ identical per train; the set GEVs, the long GEV and the breaking counts
  equal the archived `*_post.db` rows; the power-law exponent b of the DHG sets unchanged (a
  rescaled by the new reference). Differences: methodology §5.3. *(2026-12-14)*
- **`CleanDatasets` follows the R3 pattern and is split in three.** `CleanDatasets.jl` is a
  module with `clean_case` (the conditioning of one case and pass, no I/O); `BatchCleanDatasets.jl`
  loops over the cases and passes, reads the databases, calls it and writes the per-case
  `CleanDsets` databases (deleted and rewritten); `AggregateCleanDBs.jl` pools them and draws
  the box plots per case and the scatter plots (all rows grey, kept red). The marginal fits
  are only in `StatsERGEEs` (the exploratory t̅ᶜ_d,dom and preceding-interval fits of the old
  script were dropped). The conditioning method is in `methodology.md` §5.2. *(2026-12-14)*
- **The OpenFAST runs of the ReFoGWs_P1 reconstructions come before `CleanDatasets`.**
  Pipeline: … → `BatchReEvent` (`.Elev` files) → OpenFAST (`ofpipe refogw`) →
  `PostOFastCalibration` (`refogws_p1`) → `BatchCleanDatasets` → `AggregateCleanDBs` → `StatsERGEEs` → … — the event
  condition needs their response. `BatchCleanDatasets` has `fcond = false` (no event
  condition) until the runs exist. *(2026-12-14)*
- **Layout of the calibration chain without version folders.** Per-case outputs of a stage go
  to `<case>/<d>/0/<FOWT>/<stage>/` (`stage_dir`; `P<fgee>` below it where the passes are
  apart): `CleanDatasets/P<fgee>/`, `StatsERGEEs/P<fgee>/`, `HyperGroupsResponse/` (the
  responses database and the gathered OpenFAST outputs, `MaxFair/<set>/`). Statistics and
  models of all cases go to `library/SE/TotStats/<script>/` (`totstats_dir`;
  `WAVEGEM.stats_path` = `TotStats`; superseded 2026-12-15: `TotStats/<FOWT>/<script>/`, see
  above): `AggregateCleanDBs/P<fgee>/`, `StatsERGEEs/P<fgee>/`,
  `PostOFastCalibration/P<fgee>/`, `HyperGroup/`. The validation chain keeps
  `TotStats/<FOWT>/` and its `V02/postOFAST/` inputs for now. `clear_case_databases` (paths
  of an older layout, its only call commented out) is removed; `gather_outD` writes to
  `<FOWT>/HyperGroupsResponse/<sub>/<suffix>/` (keyword `outdir`, was `version = "V02"`;
  superseded 2026-12-15, ofpipe writes there directly).
  — The author dropped the V0* naming: one folder per script makes clear what wrote what,
  and the per-case folders mirror it. Existing data under `V02/` and `TotStatsV02/` is not
  moved; the calibration chain is regenerated into the new folders. *(2026-12-14;
  `directories.jl`, `WAVEGEM.jl`; replaces the 4a proposal of `plan.md` for these folders)*
- **F_max of a hyper-group run is the maximum response over the whole record**, wherever it
  comes; `iskip` (samples skipped before the peak search: 0 in calibration, 511 = 64 s in
  validation) is removed from `train_response`, `set_responses`, `case_set_responses` and
  both PostOFast scripts. — The reconstructions and DHGs build up slowly from rest, so there is
  no OpenFAST start-up transient to skip; a larger peak induced by another part of a
  reconstruction is the response to that input and counts. With 128 s records the old 64 s
  skip could cut off the event itself. Applies to both chains and to F_rec of the event
  condition (`methodology.md` §5.2). *(2026-12-15; author's decision; `HyperGroupsResponse.jl`,
  `func/hgresp_io.jl`)*
- **ofpipe writes the hyper-group outputs straight into the set folders that
  `PostOFastCalibration` and `PostOFastValidation` read**, `<case>/<d>/0/<FOWT>/
  HyperGroupsResponse/<crit>/<set>/`: `ofpipe dhg --set DHGs|DHGs_E99` → `outD_DHG<n>` (input `DHG_<n>.Elev`, as `DHGenerator`
  now names them; was `HG_<n>.Elev`, `outD_HG<n>`)
  (`--version` removed; `--dhg-type` now only picks an input sub-folder of `ExtElev`),
  `ofpipe refogw --variant <v>` → `<v>/outD_EV<run_id>_<local_id>_<v>`, and `ofpipe other
  --like dhg --name NewWave` → `outD_NewWave` in `HyperGroupsResponse/<crit>/`. CWE and
  full-run outputs keep the per-run `postOFAST/` folders. `set_files` / `set_keys`
  (`HyperGroupsResponse.jl`) read the event key from the file name; `gather_outD`,
  `read_evmap` and `EVmap.txt` are removed. — The copy step duplicated every output, its
  global numbering changed if one run was redone or added, and the DHG outputs still went to
  the dropped `<version>/postOFAST/` layout. With the key in the file name a run can be
  redone alone, and ofpipe's skip check ("outD exists") looks where the post-processing reads.
  *(2026-12-15; `ofpipe/jobs.py`, `config.py`, `cli.py`, README; `HyperGroupsResponse.jl`,
  `func/hgresp_io.jl`, `func/directories.jl`)*
- **`NewWave.Elev` is an OpenFAST input like the others: it is written to
  `~/OpenFAST_Simulations/ExtElev/<case>/<d>/[<group>/]<ext_name>/NewWave.Elev`
  (`extelev_fowt_dir(cs, fowt)`, `func/directories.jl`), next to the FOWT's DHG input folders.**
  Its output `outD_NewWave` stays in `HyperGroupsResponse/<crit>/`. `case_newwave` takes
  `elev_dir` and still compares the mtime of `outD_NewWave` with that of the `.Elev` file. The
  file is per FOWT, because FOWTs 3 and 4 share the d200m case folders and each NewWave is
  built from its FOWT's long-run reference (`OFastResp_<case>.db`). — The `.Elev` file was
  written next to its output in the library, while every other OpenFAST input is in `ExtElev`.
  Old copies of 2026-08-12 in `ExtElev/<case>/d100m/NewWave.Elev` (seven calibration cases, a
  previous profile) were still there and could be run by mistake. They were deleted, and the 10
  current files (the seven calibration cases and the three FOWT 1 validation pairs) were moved
  with their mtimes. A read-only check confirmed that the code reproduces all 10 profiles and that
  the calibration `outD_NewWave` are newer than their inputs, so nothing has to be run again.
  *(2026-12-21; the author's request; `func/hgresp_io.jl`, `PostOFastCalibration.jl`,
  `PostOFastValidation.jl`, `test_wave_theory.jl`, ofpipe README)*
- **The validation chain ends in `PostSetsValidation.jl` on `SetsSummary`, and
  `PostDHGsValidation.jl` is retired** (to `sandbox/retired_src/`). The new script is
  `PostSetsCalibration` without the reconstructions or the generator check. It takes one FOWT at a
  time with its own settings, and takes the long-run median from the GPD's CWE sample
  (`long_cwe_peaks`) because the chain has no `CleanDatasets`. Outputs that span FOWTs go to
  `TotStats/AllFOWTs/<script>/`, a folder next to the per-FOWT ones (`totstats_dir` with
  `"AllFOWTs"`); the first is `fowts_figure`, the sets over FOWTs 1, 3, 4 against Tₚ/T₀ₕ. The
  validation chain does not fit the power-law coefficients over the pairs (a against
  W·F̅ⁱ₉₉ₜₕ, b against ϵₛₛ: `power_law_fits` and the `power_law` figure; `set_figures(S)` without
  fits). Three or four pairs of nearly the same steepness (ϵₛₛ 0.026–0.031 for FOWT 1) do not
  determine them: the quadratic of b went exactly through FOWT 1's three points with meaningless
  coefficients. The per-pair a, b stay (the author). —
  `PostDHGsValidation` carried hard-coded case data of the old runs (`issues.md`) and read the
  DHG databases from the pre-2026-12-16 folder. The calibration chain had moved onto
  `SetsSummary` on 2026-12-15. *(2026-12-21; the author's request; `PostSetsValidation.jl`,
  `SetsSummary.jl`, `test_sets_summary.jl`)*
- **Settings, case and single run are separated: `WAVEGEM.jl` holds settings that do not
  depend on the case; `WAVEGEM.case(Hₛ, Tₚ; run_id)` (`func/case_setup.jl`) computes what
  does; `SingleRun.jl` holds the case, run and event of the single-run scripts.** Batch
  scripts call `WAVEGEM.case` once per case; single-run scripts (`SeaState`, the viewers)
  include `SingleRun.jl` after `WAVEGEM.jl` and read the same names as before (`GlobInp0`,
  `GlobPaths`, …). — `WAVEGEM.jl` described one case and run (Hₛ, Tₚ, `run_id` scalars; fcut,
  tstart, tend, paths computed when it loads), so batch scripts that loop over cases could
  not use it and defined their own copies, which drifted (e.g. T₀ₛ). A separate single-run
  file, rather than a selection block in `WAVEGEM.jl`, keeps the shared settings free of any
  case. The water depth now follows `whichFOWT` (FOWT table); γ is the DNV value when
  `fgamma` or d = 200 m. *(2026-12-11; plan phase 3, item 0, step R)*
- **Pipeline stages become functions called by the batch scripts**, starting with
  `ERGEEs.ergees_event` (`ERGEEs.jl`) and `BatchERGEEs.jl`. The function takes the data and
  settings as arguments and reads no globals, files or databases; the settings stay in
  `WAVEGEM.jl` and are passed in by the caller. — `include`-ing a module once per event re-ran
  all its includes and setup, and the module read `evID` from `WAVEGEM`, so a batch processed
  one event repeatedly. Hidden globals of helpers are turned into arguments on the way
  (`regress_gauss_fun` now takes `Tcut`). *(2026-12-10; plan phase 3 item 1 and phase 5 item 1)*
- **One definitive script per stage; the `_V02` suffix is dropped from script names.**
  `ERGEEs_V02.jl` → `ERGEEs.jl` (`module ERGEEs`), `StatsERGEEs_V02.jl` → `StatsERGEEs.jl`,
  `HyperGroup_V02.jl` → `HyperGroup.jl`. The V01 versions and other unused scripts (`ReEvent`,
  `ReEventAlt`, `ERCEEs`, `SamplingCompare`, `Organiser`, `Comparisons`) were moved to
  `sandbox/retired_src/` (git-ignored; they stay in history up to `209edc5`). Data folders keep
  their versioned names (`ERGEEs_V02/`, `V02/`, `TotStatsV02/`) until the layout change (plan,
  phase 4). — Two versions of a stage made it unclear which one the route uses.
  *(2026-12-10; plan phase 2)*
- **"Calibration", not "training", for the cases and chain the DHG model is fitted on.** DHG
  post-processing has a calibration chain (`PostOFastCalibration` → `TotStatsV02/` →
  `PostDHGsCalibration`; FOWT 1 on LAE, LAF, LCF, LCG, LCH, LEG, LEH) and a validation chain
  (`PostOFastValidation` → `TotStats/<FOWT>/` → `PostDHGsValidation`; other FOWTs, depths and
  sea states). Formerly `PostOpenFastSimple`/`PostDHGs` and `PostOpenFastDHGs`/`PostDHGsSimple`.
  — The model is calibrated statistically, not machine-learned. *(2026-12-10)*
- **`HyperGroup.jl` is on the main route** (between `StatsERGEEs` and `DHGenerator`): it builds
  the joint probability distributions and surrogate models of the DHG parameters. Their
  coefficients are hard-coded in `DHGen_IO.jl` so that the generator runs without the
  databases; reading them from a database is planned (phase 5). *(2026-12-10)* — Superseded
  2026-12-15: `DHGenerator` reads `DHGModel.db` (Database).
- **`PostOpenFast.jl` is kept for now**: `BatchReEvent` reads its `MaxFair_tinsts_1ptile`
  (see `docs/issues.md`). *(2026-12-10)*
- **`BatchDatabases.jl` is retired** (to `sandbox/retired_src/`): it moved text outputs into
  databases. Of what it stored only `resp_stats` is kept, computed by `BatchPostOFast.jl`
  from `outD_`; `proc_stats` and `peak_exp_dist` are no longer filled. *(2026-12-11)*
- **Git tracks `src/`, the Julia environment (`Project.toml`, `Manifest.toml`) and, under
  `library/`, only `library/SE/**` code/input files and `*.db`.** — The rest of `library/` is too
  large. A `pre-commit` hook (in `.git/hooks`, not versioned) blocks databases that are open for
  writing and files over 95 MB. `git_sync.sh` was removed. *(2026-12-09; `.gitignore`)*
- **Documentation is built with Documenter.jl from parsed source, not loaded code.**
  `docs/make.jl` stages pages in a temp folder; `docs/generate.jl` builds the function reference
  (docstring, comments above/at the start of each function, signature, last `return`) and the
  database tables (`CREATE TABLE` statements). — The code is scripts with globals and heavy
  dependencies; loading it would run them, and most functions have no docstrings. Nothing
  generated is written into the repository. *(2026-12-10; `docs/`)*
- **Code style:** Unicode identifiers for physical quantities. Ternaries `cond ? a : b` are
  allowed (relaxed on 2026-12-10; plain `if ... end` blocks were preferred before).
- **Batch scripts plot with GR and save quick-look figures as `.svg` only, without
  `display()`; publication figures are made separately with PGFPlotsX from the stored data.**
  Measured (2026-12-11): a GR `.svg` save takes 0.02–0.1 s; a PGFPlotsX `.svg`/`.png` save runs
  lualatex, about 3 s per figure and format, and fails for long records (62815 points zoomed
  with `xlim`). A PGFPlotsX `.tex` save costs no more than a GR `.svg` but cannot be viewed
  without compiling. Applied to `BatchPostOFast.jl` first. *(2026-12-11)*
  `ERGEEs.jl` too *(2026-12-14)*: GR, the 7 figures per event as `.svg`, and **no figure is
  built unless it is saved or displayed** (`fsave || fdisp`; `regress_gauss_fun` takes
  `fplot`) — a batch run without figures should cost only the computation; a single event
  run with `fsave`/`fdisp` gives all the figures. Checked on 3 LEH events: identical results
  with and without figures; the GR figures add 0.15–0.3 s per event.
