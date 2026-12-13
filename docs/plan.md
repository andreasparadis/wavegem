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

Main route: `Decomposition` → `ofpipe full` (OpenFAST, `~/OpenFAST_Simulations/ofpipe`) →
`BatchPostOFast` → `Events` → `BatchERGEEs` (+ `ERGEEs`) → `BatchReEvent` → `CleanDatasets` →
`StatsERGEEs` → `HyperGroup` → `DHGenerator` → `PostOFastCalibration`.

**0. Redo the decomposition and the OpenFAST runs** *(decided 2026-12-10)*. The two
`decomp_3rd` bugs (`decisions.md`, Numerics) were in the linear elevation given to OpenFAST
(`Full.Elev`), so the OpenFAST full-sea-state runs, the thresholds and extremes of
`BatchPostOFast` and everything after them are redone. Scope: the 7 calibration cases, FOWT 1,
d100m, 20 runs each (about 2 h per run, 8 h per case on 5 slots because of RAM, about 56 h in
all). Open: FOWT 2 (same d100m
`Full.Elev` files) and FOWTs 3, 4 at d200m used decompositions made with the same bugs.

- [x] **A. Freeze what shapes the OpenFAST input** (`decisions.md`, Data handling):
  linear input only; `ofpipe full … --gamma 3.3`; record from `tstart = round(Ldom/2/υ⁻)` to
  the last OW3D sample (`decomp_lims` in `calc_globals.jl`, used by `WAVEGEM.jl` and
  `BatchDecomposition.jl`; `truncate_record` keeps both ends and stops outside the record).
  `issues.md` swept for the decomposition path: only `ReadKinematics.m` (outside the
  repository). *(2026-12-11)*
- [x] **B. Archive the old outputs** (ran 2026-12-11: 1721 moves, 113 tracked files shown as
  deleted, committed; the archives were then copied to `/run/media/game_library/WAVEGEM_archive`,
  verified by checksum and replaced by symlinks) to `library/archive/`, mirroring the `library/SE` tree
  (git-ignored by `/library/*`), so the current paths hold only new results and no reader can
  pick up an old file. Brings forward part of phase 4d. Script `src/ArchiveOutputs.jl`
  (2026-12-11): dry run by default, `run` asks for confirmation and appends each move to a
  manifest (`library/archive/manifest_<date-time>.tsv`), `reverse <manifest>` moves back; it
  only renames and stops if a destination exists or is on another file system. Scope (FOWT 1,
  the 7 calibration cases, d100m, runs 1–20; 1721 moves in the dry run): `0/1_OC4Semi/`,
  `<run>/0/postOFAST/1_OC4Semi/`, everything in `<run>/Decomposition/` except `eta0`–`eta3`,
  `TotStatsV02/`, `TotStats/1_OC4Semi/`; under `~/OpenFAST_Simulations` (to its `archive/`):
  `out/1_OC4Semi/<case>/{0, runs}`, `ExtElev/<case>/d100m/OC4Semi/`,
  `ExtElev/<case>/d100m/<run>/{Full.Elev, OC4Semi/}`. Untouched: runs above 20 (and LEH
  101–104), `Mikes/`, `NewWave.Elev`, `out/1_OC4Semi/SE/`. Git restores only the 82 tracked
  databases in scope (113 in the end); the manifest and reverse mode cover the rest.
- [x] **C. Decomposition writes a database.** Code done 2026-12-11 (`decisions.md`, Database):
  `func/decomposition.jl` (`truncate_record`, `decompose_run` moved from `event_proc.jl`,
  `decomp_spectra`, `comp_pars`, `lin_gamma_fit`, `git_state`); `init_decomp_db`,
  `add_decomp_run!`, `read_decomp_elev`, `read_decomp_spectra`; `BatchDecomposition.jl`
  writes `Decomp_<case>.db` and `Full.Elev` (stops if a `Full.Elev` exists, unless `fforce`);
  `Decomposition.jl` is now a single-run plot viewer (no files, no `stacktrace` check).
  Tests: `test/test_decomposition.jl` and a Decomp testset in `test_database.jl` (suite 206
  pass, 7 broken). Checked on LEH run 1 into a scratch database (≈ 11 s and 6 MB per run).
  - [x] Committed (05a90b6), then ran `BatchDecomposition.jl` for the 7 cases *(2026-12-11)*:
    20 runs each, n = 62815 (t = 340–8191.75 s), reconstruction error ≤ 1.3e-4 m, γ fit
    3.14–3.75, `Full.Elev` identical to the stored `lin` for all 140 runs. The Hₛ of `lin` is
    below the nominal value (e.g. LAF 5.29 m for 6 m); this was already the case in the OW3D
    records and matches the archived `Wave1Elev1` values.
  - Text readers still to switch (with steps F and later): `BatchPostOFast` (`eta_nln`),
    `BatchReEvent` (`eta_nln`, `eta_lin`); off the route `TemporalProcess`, `SpecCorrect`,
    `SpCrtFcsd`, `DecompCustom`, `PostOpenFast`. Their old files are archived.
- [x] **D. Pilot**: one run of one case. New decomposition → `Full.Elev` →
  `ofpipe full <case> --wt 1 --runs <r> --gamma 3.3` → compare with the archived run:
  `Wave1Elev1` against `Full.Elev`, the fairlead tension, the peaks above the old threshold.
  Ran on LAE run 1 *(2026-12-11)*:
  - **Run time.** 2.0 h: SeaState initialization (2nd-order wave kinematics) 79 min, time
    stepping 41 min. Peak memory 1.84 GB per run, hence 5 slots. The cost is set mostly by
    `WvHiCOffD` = 2ωp; we kept the current cut-offs, the same as the old runs
    (`~/OpenFAST_Simulations/ofpipe/second_order_wave_hydrodynamics.md`, corrected the same day).
  - **`Wave1Elev1` is not `Full.Elev` sample by sample.** SeaState pads the record with zeros
    to 62832 samples, treats it as periodic and zeroes the FFT bins outside
    `WvLowCOff`–`WvHiCOff` (0.196–3.34 rad/s) and the mean. Reproducing that outside
    OpenFAST matches `Wave1Elev1` to 3e-4 m (single precision). Against `Full.Elev`: rms 0.007 m
    in the interior, isolated differences up to 0.17 m near steep crests, 0.0 % of the variance
    removed, no lag; wrap-around ringing above 0.2 m only in the last second (0.82 m at the
    final sample). The archived run shows the same.
  - **Response.** FAIRTEN2 after 128 s: std 87.43 against 87.48 kN, max 1341.6 against 1349.7 kN.
    7 peaks above the old threshold (1020.8 kN) in both runs, at the same times within 0.25 s;
    the 4 archived CWEs were all recovered, with peaks shifted by up to ≈ 10 kN.
  - **Start-up transient, kept.** The platform starts at rest with the waves at full amplitude
    (no ramp), so surge swings about ±4.5 m in the first ~70 s (std 1.15 m later) and decays
    over ~300 s, partly past the 128 s clip. No threshold peak fell there in this run.
- [x] **E. Full rerun**: `ofpipe full` for the 7 cases, with
  `~/OpenFAST_Simulations/full_calibration.fish` (started 2026-12-11 under
  `systemd-inhibit --what=sleep:idle … fish full_calibration.fish run`; 5 slots, about 2 h per
  run, about 56 h in all; LAE runs 1–10 were done by the evening of 2026-12-11). Each run
  writes `library/SE/<case>/d100m/<run>/0/postOFAST/1_OC4Semi/{outD_, dataHdr}`. While it
  runs, the 5 OpenFAST processes use 9–11 GB of the 16 GB: keep Julia sessions light.
  Done by 2026-12-13: `outD_` present for runs 1–20 of all 7 cases (140 runs). Wall time of
  the campaign: 2 days 2 h 9 min on 5 workers (≈ 50 h; ≈ 1.8 h of wall time per run and
  worker), against the ≈ 56 h estimate. For the cost comparison with the DHGs.
- [x] **F. `BatchPostOFast`**: thresholds and extremes from the new runs; nonlinear η from
  `Decomp_<case>.db`; check per run that `Wave1Elev1` matches the stored linear elevation
  (OpenFAST reads the samples in row order from t = 0) and stop if not. This is a tolerance
  check, not an equality: compare with the stored `lin` passed through OpenFAST's processing
  (zero-pad to its FFT length, band-pass `WvLowCOff`–`WvHiCOff`, no mean).
  - [x] Code *(2026-12-11)*: `seastate_elev`, `openfast_psf`, `echo_check` in
    `func/decomposition.jl` reproduce SeaState's processing (`UserWaves.f90`: FFT length
    `2·PSF(⌈WaveTMax/dt⌉/2, 9)`, bin frequencies `k·2π/WaveTMax` from the input `WaveTMax`;
    `Waves.f90`: cut-offs). On the LAE run 1 pilot `Wave1Elev1` matches to 6.7e-5 m over the
    whole record, ends included; a one-sample shift gives 0.49 m. `BatchPostOFast` reads `nln`
    and `lin` from `Decomp_<case>.db`, runs `echo_check` per run (tolerance 2e-3 m) and stops if
    `outD_` is missing; the old block that moved `postOFAST/*` into `postOFAST/<FOWT>/` is gone.
    Tests in `test_decomposition.jl` (49 pass).
  - [x] Thresholds and CETs, before the first real run *(decided and coded 2026-12-11; tests
    in `test_database.jl`, 80 pass, schema snapshot regenerated)*:
    - One CET registry, `func/cet.jl` (`CETS`, `cet_info`, `cet_response`):
      1 = MaxFair (fairlead tension), 2 = MaxPitch, 3 = MaxHeave. No CoM or wave CET.
      Used by `BatchPostOFast`, `Events`, `BatchERGEEs`, `BatchReEvent`; `PostOpenFast`
      (legacy) is left, see `issues.md` (`BatchDatabases` retired 2026-12-11).
    - Threshold sources: Empirical and Weibull in `thres_peaks_dist`, as now. Weibull is the
      default for every CET, changeable per CET in the registry. GPD postponed to the
      tail-distribution study (next to the GEVs): a GPD is only useful above a high threshold,
      where wave- and low-frequency peaks mix.
    - One extremes table `resp_extremes` keyed by `(CET, run_id, cwe_id)`, replacing
      `fairten_extremes` and the per-CET tables; no threshold key, since Empirical and Weibull
      are expected to pick the same CWEs in nearly every run. `ext_resp_stats` stays keyed by
      `CET` and records `thr_source` and the threshold used. `BatchPostOFast` also reports the
      peaks between the two 99th percentiles, to check that expectation. `Events.jl` reads one
      chosen CET (confirmed).
  - [x] Remove the mean of pitch and heave before the threshold statistics *(agreed and coded
    2026-12-11: `demean` in `CETS`, `resp_reference`/`resp_normalise`/`resp_absolute` in
    `func/cet.jl`, μ stored in the new `resp_mean` column of `thres_peaks_dist`; tests in
    `test_database.jl`, schema snapshot regenerated)*. Every CET stays on the rms threshold (no comparison between CETs
    is needed), but for the motions the rms is taken about the case mean, so a static offset
    (initial pitch of another FOWT, set-down from the mooring weight) or a wave-induced mean
    does not enter it. On LAE runs 1–3 the heave mean is +0.136 m against std 0.13 m (rms
    0.19 m); the pitch mean is 0.02–0.08° against std 0.55°; both start at ~0. Fairlead tension
    is unchanged (its mean is the load level; `init_ref` = Fᵢʳᵉᶠ is stored for it only).
    Suggested: a field in `CETS` (e.g. `demean = false` for MaxFair, `true` for the others);
    in `BatchPostOFast` μ = mean of the case's response (after the transient clip), `RefVar =
    rms(resp .- μ)`, peaks above μ + `RefVar`, `SampVar = (peaks .- μ) ./ RefVar .- 1`,
    threshold in response units `X₉₉ = μ + (X̅₉₉ + 1)·RefVar`; the stored extremes stay in
    absolute units. Decide where μ is stored (e.g. a new column of `thres_peaks_dist`, not
    `init_ref`, whose meaning is the tension reference), update the schema snapshot, tests
    and `scripts.md`.
  - [x] Run end to end once RAM is free (not while the OpenFAST campaign runs), first on the
    LAE pilot in a scratch mirror of `library/`: symlink each run's `postOFAST/<FOWT>/` and
    copy `Decomp_Hs5_Tp8.db`, so no partial `OFastResp_*.db` is left in `library/`. Use
    `cases = ([5.0 8.0],)` and `NoRuns` = the runs done; check the echo per run (≈ 7e-5 m on
    run 1), the figures, and the rows of `thres_peaks_dist`, `resp_extremes`,
    `ext_resp_stats` (`Np_diff`). Then all 7 cases after step E.
    LAE pilot done *(2026-12-13)*, all three CETs, 20 runs, ≈ 1.5 min and 1.3 GB per CET.
    Fixed on the way: `channels` as `String` (`strip` gave `SubString`s, which `add_respstats`
    refused), `Qout_thr` rounded. Echo 6.4–7.4e-5 m on every run. MaxFair: threshold
    1020.6 kN (Weibull X̅₉₉ 0.476, rms 691.5 kN), 108 CWEs, `Np_diff` 15 of 228 peaks above
    the threshold; MaxPitch: μ 0.043°, rms 0.58°, threshold 2.255°, 47 CWEs (none in 2 runs),
    `Np_diff` 20; MaxHeave: μ 0.136 m, rms 0.132 m, threshold 0.680 m, 67 CWEs, `Np_diff` 25.
    The stored thresholds equal μ + (X̅₉₉ + 1)·rms.
    All 7 cases into `library/` *(2026-12-13, MaxFair; after `BatchDecomposition` was rerun
    with the rounded values)*: 20 runs each, every echo check passed. `BatchPostOFast` now
    creates `<case>/<d>/0/<FOWT>/` (moved away by the archive step). Against the archived
    campaign (git `f72c1bf~1`): Weibull thresholds within 0.3 % (LCH +0.7 %: 1169.7 →
    1177.8 kN), CWEs per case within ±4 (LAE 108, LAF 106, LCF 206, LCG 198, LCH 194,
    LEG 159, LEH 166). The Weibull 99th percentile lies below the empirical one for LCF–LEH
    (e.g. LCH 0.705 against 0.787; shape k < 1 for LEG, LEH), `Np_diff` 35–80 of 210–292
    peaks above it: the LAE conclusion that the Weibull fits the tension best does not
    carry over; compare the families on the 7 cases (peak-fit item below).
  - Peak-fit comparison on the LAE pilot *(2026-12-13; open, not a decision yet)*. Models
    fitted to the normalised peaks over rms y = (x − μ)/ref − 1 (the samples
    `BatchPostOFast` builds; counts and the MaxFair Weibull AIC reproduced): Weibull (as
    stored), truncated Normal and Rayleigh exceedance (location and scale fitted), and with
    no fitted parameter the Normal, Rayleigh and Rice (ε from the counts of maxima and zero
    up-crossings) of the process mean m and std s. y₉₉, with AIC relative to the Weibull:

    | CET | Empirical | Weibull | Trunc. Normal | Rayleigh | Normal (m, s) | Rice (m, s, ε) |
    |---|---|---|---|---|---|---|
    | MaxFair | 0.467 | 0.476 | 0.454 (+105) | 0.452 (+90) | 0.343 (+2561) | 0.359 (+1875) |
    | MaxPitch | 2.672 | 2.813 | 2.603 (−44) | 2.605 (−47) | 1.950 (+1098) | 2.176 (+229) |
    | MaxHeave | 2.989 | 3.122 | 2.922 (−41) | 2.924 (−42) | 1.950 (+2428) | 2.195 (+876) |

    - MaxFair: not demeaned and rms ≈ mean, so the cut is at m + 0.07s and the sample is
      about the peaks above the mean ("top half"), but not of the process's Normal, which
      gives y₉₉ = 0.343: the tail is much heavier. A truncated Normal fits only with
      location 509 kN and scale 165 kN (process: 685, 94 kN). The Weibull fits best (KS D
      0.011 against 0.02).
    - MaxPitch, MaxHeave (cut at m + s): the fitted truncated Normal and Rayleigh are almost
      the same and beat the Weibull (KS D 0.007–0.012 against 0.013–0.017), with 1.3–1.6× the
      process std. The Weibull overestimates the 99th percentile by ≈ 5 % (pitch 2.255°
      against 2.173° empirical and 2.133° truncated Normal; heave 0.680 against 0.662 and
      0.654 m), which explains `Np_diff` = 20, 25.
    - The parameter-free Gaussian-process models (Normal, Rayleigh, Rice) underestimate the
      tail for all three CETs (y₉₉ 1.95–2.2 against 2.67–2.99 for the motions): the
      responses are non-Gaussian and the shape has to be fitted. ε from the counts is not
      reliable for the tension (≈ 6.6 maxima per zero up-crossing, many small ripples).
    - One case only; MaxPitch has 51 peaks above its 99th percentile. Next: repeat on the 7
      cases once their `OFastResp_*.db` exist, then decide the threshold source (`thr_source`
      in `CETS`) for MaxPitch and MaxHeave. Script: `sandbox/peak_fits.jl` (git-ignored,
      local only; LAE paths, output in `sandbox/peak_fits_out/`). It rebuilds the samples as
      `BatchPostOFast` does and fits `truncated(Normal(a, b); lower = u)` and the Rayleigh
      exceedance S(x) = exp(−(((x − ℓ)/σ)² − ((u − ℓ)/σ)²)/2), ℓ ≤ u, by maximum likelihood.
    - The Rayleigh exceedance is the `peak_fit` of MaxPitch and MaxHeave (`CETS`,
      `RayleighExceedance` in `func/peak_dist.jl`, tests in `test/test_peak_dist.jl`); MaxFair
      keeps the Weibull. It set their threshold briefly (LAE pilot: MaxPitch 2.134°, 79 CWEs;
      MaxHeave 0.654 m, 99 CWEs), superseded the same day:
    - Decided *(2026-12-13, `methodology.md` §1.1)*: the threshold of every CET is the
      empirical 99th percentile (`thr_source = "Empirical"`); the fits are still stored in
      `thres_peaks_dist` and `Np_diff` compares them. Return periods take the counted CWE
      rate (`rcwe`) times a conditional tail (§1.6). Note: the empirical threshold is higher
      than the Weibull one for LCF–LEH (by 1.5–4.8 %), so those cases get fewer tension CWEs.
      - [x] Rerun `BatchPostOFast` for the 7 cases with the empirical threshold (MaxFair; the
        other CETs if wanted) and record the CWE counts here. *(2026-12-13, MaxFair, after the
        OFastResp schema change; 20 runs each.)* Threshold [kN] and CWEs (Weibull-threshold
        run in brackets): LAE 1014.4, 113 (108); LAF 1142.8, 105 (106); LCF 959.4, 171 (206);
        LCG 1087.3, 152 (198); LCH 1234.5, 148 (194); LEG 1107.0, 135 (159); LEH 1249.1,
        137 (166). `Np_99th` = 1 % of `Np_thr` in every case, as expected.
      - [ ] Compare the families on the 7 cases (descriptive now; for the tail modelling).
- Methodology log *(2026-12-13)*: methodological decisions moved from `decisions.md` to a new
  `docs/methodology.md`, written in detail (problem, evidence, reasoning, consequences, open
  points); `decisions.md` keeps the coding, data, database and workflow decisions.
- [x] **G. `Events.jl`** reads the linear elevation and the components from `Decomp_<case>.db`
  instead of calling `decompose_run`; rebuild the `CWEs_*.db` files.
  - [x] Code *(2026-12-11)*: `read_decomp_elev` (all five elevations, time from 0, stops if
    not) and `read_decomp_spectra` (fₚ = largest bin of the nonlinear spectrum, as
    `decomp_3rd`; plot axis only); ωᴴ, ω̄ from `instant_freq` of the stored `lin`, the call
    `decompose_run` makes. Checked the reads on LAE runs 1 and 20 (t from 0, dt 0.125 s,
    n = 62815, components sum to η within 3e-5 m). Not run end to end yet.
  - [x] Rebuild the `CWEs_*.db` files after step F (needs the new `OFastResp_*.db`), first on
    the LAE pilot in the same scratch mirror. *(2026-12-13, MaxFair, empirical threshold; the
    LAE pilot ran directly in `library/`, since `Events.jl` only reads `OFastResp` and
    `Decomp`.)* CWEs stored + skipped (median band ΔTₑᵥ): LAE 113 + 0 (106.1 s), LAF 105 + 0
    (156.8 s), LCF 166 + 5 (77.3 s), LCG 149 + 3 (92.9 s), LCH 146 + 2 (109.6 s), LEG 135 + 0
    (77.9 s), LEH 136 + 1 (82.2 s). Checked read-only against `OFastResp`: one CWE per
    `resp_extremes` row (`cwe_id` = `local_id`), `params_nln`/`params_lin` complete and
    finite, t = 0 strictly inside [`t_lb`, `t_ub`], both limits samples of `time`, dt =
    0.125 s, components sum to η within 1.3e-4 m (as in `Decomp`). Of the 11 skipped, 9 are
    truncated by the end of the record (response peak at 7782–7844 s); 2 (LCF) fall in a
    phase slip of the 1st-order elevation (`issues.md`, accepted).
- [ ] **R. Settings frontend and stage functions** *(added 2026-12-11; brought forward from
  phase 5, items 1 and 4)*. `WAVEGEM.jl` was meant to hold the settings of every batch script,
  and each batch script to have a function that processes one run or event (as
  `ERGEEs.ergees_event` / `BatchERGEEs`). Both were abandoned after `Events` and `ERGEEs`.
  Survey (2026-12-11):

  | Stage | Settings from | Single-run/event function |
  |---|---|---|
  | `BatchDecomposition` | own constants | `decompose_run` |
  | `BatchPostOFast` | own globals | none |
  | `Events` | `WAVEGEM.jl` | none (module that loops all runs on include) |
  | `BatchERGEEs` | `WAVEGEM.jl` (solver settings) and own loops | `ERGEEs.ergees_event` |
  | `BatchReEvent` | own globals | none |
  | `CleanDatasets`, `StatsERGEEs` | own globals | none |
  | `HyperGroup` | `WAVEGEM.jl` | one helper |
  | `DHGenerator` | `DHGen_IO.jl` | none |
  | `PostOFastCalibration` | `WAVEGEM.jl` (`Wave` only) and own globals | none |

  Why the frontend did not hold: `WAVEGEM.jl` describes one case and one run (`Hₛ`, `Tₚ`,
  `run_id`, `evID` are scalars; `fcut`, `tstart`, `tend` and `GlobPaths` are computed from
  them when it loads), so a batch script that loops over cases cannot use them. Including it
  re-runs it, with the stack-trace check of the calling file. Duplicated as a result: the
  `FOWTs` tuple (≥ 5 scripts), `Fᵢʳᵉᶠ` (2, plus 611.389 hard-coded as `RefVar` in
  `CleanDatasets` and `StatsERGEEs`), `T₀ₛ` (`WAVEGEM.jl`, `BatchPostOFast`), fcut as `17/32`,
  `2^-5 + 2^-1` and `1/Tcut`, γ = 3.3 (~5 scripts), the case lists (~12).
  - [x] **R1. Settings without case-dependent values.** *(done 2026-12-11)* `WAVEGEM.jl` keeps only constants and
    choices: physics (ρ, g, Ldom); one FOWT table (name, depth, T₀ₛ, T₀ₕ, T₀ₚ, Fᵢʳᵉᶠ); the
    case lists (brought forward from 4c; the calibration/validation roles stay in 4c); ERGEEs
    and RK solver settings; `CET`; flags. Drop `Hₛ`, `Tₚ`, `run_id`, `evID`, `GlobInp*`,
    `GlobPaths` and the stack-trace check. Scripts read these instead of defining copies.
    - [x] `WAVEGEM.jl` holds settings only *(2026-12-11)*: the FOWT table (`FOWT_depths`,
      `FOWT_periods`, `Fᵢʳᵉᶠ`; d now follows `whichFOWT`), `cases`, `γ₀`, `fgamma`,
      `SETTINGS`, `case(Hₛ, Tₚ; run_id)` and `ergees_inp(cs)` (fcˡᵖ, MinPeakDist and RK_Tlb
      depend on fcut and Tᵢ). The selection (Hₛ, Tₚ, `run_id`, `evID`) and the names derived
      from it moved to a new single-run frontend, `SingleRun.jl` (decided 2026-12-11: a
      separate file rather than a block in `WAVEGEM.jl`), used by `SeaState`,
      `Decomposition`, `ExtremeWaveStats`, `PostOpenFast`, `HyperGroup` and for now `Events`.
      `BatchERGEEs` calls `WAVEGEM.case` per case and dropped its copies. Hidden globals
      removed on the way: `time_lims` takes `g`, `Ldom`; `paths` no longer reads `γ` (not
      part of the case name); `write_ow3d_inp` takes Hₛ, Tₚ, d, g, ρ as keywords. Checked: for
      the 7 calibration cases every value the scripts read (`GlobInp0`, `GlobInp1`,
      `GlobPaths`, `Tᵢ`, `tₑ`, `tstart`, `tend`, `fcut`, `SeaStateInp`, `ERGEEsInp`,
      `HyperGroupInp`, flags, FOWT values) equals the old `WAVEGEM.jl`'s, types included;
      suite 255 pass, 7 broken.
    - [x] `BatchPostOFast` *(2026-12-11)*: reads `WAVEGEM.jl` and calls `WAVEGEM.case` per
      case (and per run for the paths); keeps only `NoRuns` and an optional `cases` subset.
      `T₀ₛ` is `WAVEGEM.FOWT[1]` (natural periods rounded to 3 decimals on 2026-12-11). The
      old `fgamma = true` (DNV γ and fcut = 5/Tₚ) is now WAVEGEM's `fgamma = true` with
      `fcoff = false`. Checked: for the 7 cases γ, fcut, the SeaState band, case names,
      both database paths, the 20 runs' paths, `T₀ₛ`, `Fᵢʳᵉᶠ`, `g`, `welch_nseg` and the CET
      equal the old values; suite 255 pass, 7 broken. Not yet run on data (campaign).
    - [x] `BatchDecomposition` *(2026-12-11)*: reads `WAVEGEM.jl` and calls `WAVEGEM.case`
      per case (and per run for `Decpath`); keeps `runs`, `fforce`, `fplot` and an optional
      `cases` subset. `nperseg` is kept an `Int` (WAVEGEM's `Tₑ` is a Float64). Checked: for
      the 7 cases γ, fcut, Tᵢ, tstart, tend, case names, depth folder, the database and
      OpenFAST paths, the 20 runs' `Decpath` and `nperseg` equal the old values, types
      included. Not rerun on data (its outputs exist and feed the running campaign).
    - [x] `BatchReEvent` *(2026-12-11)*: reads `WAVEGEM.jl` and calls `WAVEGEM.case` per
      case (and per run for the paths); keeps `cases` and its output flags. Only the settings
      are switched; the rework in the R3 pattern is step H. The ExtElev FOWT folder name
      (`OC4Semi`) is `WAVEGEM.FOWT_mdl` without its number. Checked: for the 7 cases fcut,
      case names, depth folder, the `ReEvent_<case>.db` path, the 20 runs' paths, the
      natural periods, `g`, `fₛ` and the CET equal the old values. Not run on data.
    - [x] `CleanDatasets`, `StatsERGEEs` *(2026-12-11)*: read `WAVEGEM.jl` and call
      `WAVEGEM.case` for the selected case and in the loops over `WAVEGEM.cases`; `RefVar` is
      `WAVEGEM.Fᵢʳᵉᶠ[whichFOWT]`; both stop unless `WAVEGEM.CET` is MaxFair (they normalise
      by the initial tension). Two corrections on the way: the case paths were
      `<case>/0/V02/`, a layout older than the depth and FOWT folders, and are now
      `<case>/<d>/0/<FOWT>/V02/` (where `BatchReEvent` writes, and where the archived
      outputs were); `T₀ₛ` was 102.338 (typo, unused). Their own `Tₑ`/`Tcut` (`StatsERGEEs`
      had `Tcut = 1.88`, unused) are gone; `CleanDatasets`' `Tcut` is `1/fcut` (32/17, as
      before). Checked: ρ, g, d, `T₀ₚ`, `RefVar`, case names, `Tcut`, the `TotStatsV02`
      path and the case list equal the old values. Not run on data (no ReEvent databases
      until step H). `RefVar` = Fᵢʳᵉᶠ here, while `BatchPostOFast` normalises the peaks by
      the rms (`resp_reference`): two intended normalisations, not a conflict (settled
      2026-12-13, `decisions.md`, Methodology).
    - [x] `PostOFastCalibration` *(2026-12-11)*: ρ, g, `whichFOWT`, d, `Fᵢʳᵉᶠ`, the
      calibration cases, `fₛ` (NewWave) and the `TotStatsV02` folder from `WAVEGEM.jl`; γ,
      fcut, case names and `CasePath` from `WAVEGEM.case` of the nominal case. Keeps its
      case data (`actual_*` medians, `case_F₉₉ₜₕ_*`, the d200m cases) and flags. Checked: the
      values equal the old ones for the 7 cases. Not run (needs the DHG/ReFoGWs responses).
      Pre-existing, not changed: `cases[whichFOWT]` and `actual[whichFOWT]` index the depth
      groups (d100m, d200m) and `case_F₉₉ₜₕ[whichFOWT]` the tuple (OC4, OC4_OG, IEA), so
      only FOWT 1 picks the right entries.
    - [x] `PostOFastValidation` *(2026-12-11)*: ρ, g, `fₛ`, `Tₑ`, `whichFOWT`, d,
      `Fᵢʳᵉᶠ`, the FOWT name and `pdir` from `WAVEGEM.jl`; fcut (5/Tₚ), case names and paths
      from `WAVEGEM.case_setup(Hₛⱼ, Tₚⱼ, VSETTINGS)`, with `VSETTINGS` =
      `merge(WAVEGEM.SETTINGS, (fcoff = false, fgamma = true))`. γ stays DNV of the 20-run
      medians (Hₛᴿ, Tₚᴿ), not `cs.γ` (nominal). The `depth` selector now follows the FOWT's
      depth (`case_setup` requires them to match). Keeps its case tables and flags. Checked
      for the 10 d100m cases (FOWT 1) and the 4 d200m cases (FOWTs 3, 4): case names and paths
      equal the old values; fcut differs by 1 ulp for Tₚ = 12, 14 s (`5*(1/Tₚ)` in
      `time_lims` against `5/Tₚ`), with the same spectrum length `Nₛⱼ`. Not run.
    - [x] `PostDHGsValidation` *(2026-12-11)*: as `PostOFastValidation`: settings from
      `WAVEGEM.jl` (ρ, g, `fₛ`, `Tₑ`, FOWT and its depth, `T₀ₚ`, `Fᵢʳᵉᶠ`, `Wave`, FOWT name,
      `pdir`), fcut, case names and the `OFastResp` path from `case_setup` with
      `VSETTINGS`; γ stays DNV of the 20-run medians; `depth` follows the FOWT. Keeps its
      case tables, counts and flags. Checked for the 10 d100m cases (FOWT 1) and the 4 d200m
      cases (FOWTs 3, 4): names, paths and `T₀ₚ` equal the old values, fcut to 1 ulp. Not
      run.
    - [x] `PostDHGsCalibration` *(2026-12-11)*: ρ, g, d, `Tₑ`, `T₀ₛ`, `T₀ₚ`, `Fᵢʳᵉᶠ`,
      `Wave`, the calibration cases, `TotStatsV02` and the FOWT folder name from
      `WAVEGEM.jl`; γ, fcut (`Tᶜᵘᵗ`), case names and `casedir` from `WAVEGEM.case` per case.
      Stops unless `whichFOWT` = 1 (its case data are FOWT 1's). `T₀ₛ` was 102.338 (typo,
      unused). Checked: the values equal the old ones for the 7 cases. Not run.
    - [x] `PostOpenFast` *(2026-12-11)*: its own `FOWTs` tuple and `dstr` are gone; the
      summary folder and its `<FOWT>` sub-folder (`FpeakExpDist`, `F99th_comp`) come from
      `SingleRun.cs.summ_dir` and `WAVEGEM.FOWT_mdl`. Checked: equal to the old paths for
      the SingleRun selection and every run of the 7 cases.
    - [x] `BatchDatabases` retired *(2026-12-11, to `sandbox/retired_src/`)*: it moved text
      outputs into databases. The one part kept, `resp_stats` (statistics of every OpenFAST
      channel per run), is now computed and stored by `BatchPostOFast` from `outD_`
      (`resp_channel_stats` in `func/openfast.jl`, also used by `PostOpenFast` for its
      `RespStats` file). `proc_stats` and `peak_exp_dist` are no longer filled (no reader).
      Checked: on LAE run 1 and LEH run 7 (archived `outD_`) the stored rows equal the
      archived `RespStats` exactly, names included; suite 260 pass, 7 broken. Then the
      kurtosis column was fixed (excess kurtosis; it was excess − 3, `issues.md`), so it now
      differs from the archived files by +3.
    - `DHGen_IO` stays as it is (decided 2026-12-11): it belongs with `DHGenerator` and
      `DHGFunctions`, a self-contained group that does not read `WAVEGEM.jl`.
    - [x] Older one-off scripts with literal copies (decided 2026-12-11):
      - Left as they are: the experimental-data scripts `DecompCustom`, `DecompFOWT`,
        `ExpFOWTEvents`, `IdentEvent`, `SpCrtFcsd`, `SpecCorrect` (their settings describe
        the experiments, e.g. Ldom = 20 m, d = 1 m; grouped in phase 5), and `custom_plots`
        (hard-coded counts).
      - Optional, switch when next used: the OW3D re-simulation scripts `EventRecreat`,
        `EventCorrect`, `HGRecreate`, `HGCorrect` (one case and event: would read
        `SingleRun.jl`), and `TemporalProcess` (reads `MaxFair_tinsts_1ptile`; with the
        `CWEs_<case>.db` events item of step H / phase 4).
  - [x] **R2. `case_setup(Hₛ, Tₚ; FOWT, …)`** *(done 2026-12-11 as `case_setup(Hₛ, Tₚ, S;
    run_id)` in `func/case_setup.jl`, called through `WAVEGEM.case`; tests in
    `test_wave_theory.jl`)* (e.g. in `func/directories.jl`): one function
    returning a named tuple of what depends on the case: `case_id`, `case_label`, `dstr`, γ
    (nominal or DNV, `fgamma`), fcut, Tᵢ, tₑ, tstart, tend, and the paths (summary folder,
    database paths). Replaces the module-level code of `WAVEGEM.jl` and the setup block of
    each batch script. A test checks that it gives today's values for the 7 calibration
    cases.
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
    | CleanDatasets, StatsERGEEs | `clean_case`, `stats_case` | case |
    | HyperGroup, DHGenerator | later, with phase 5 item 2 (database-driven model) | model |

  - [ ] **R4. Old single-pass scripts** (`Decomposition.jl` plot viewer, `PostOpenFast.jl`):
    thin viewers calling the stage functions, or retired. To decide per script.
  - Order: R1 and R2 first (small, no change in numbers, covered by the tests); then H's
    `BatchReEvent` rework written in the R3 pattern as its first user, and `Events` the same
    way once G's rebuild runs; the remaining stages (PostOFast, Clean, Stats) after the
    baseline of item 2, each checked against it.
  - Checks: a converted stage must reproduce its outputs (databases table by table, text
    files byte by byte, on one case against the item-2 baseline); `test/runtests.jl` after
    each stage.
  - Docs: `context.md` ("How the code is run", the hidden-globals pitfall), a `decisions.md`
    entry, `scripts.md`; overlaps phase 4b/4c and phase 5 items 1 and 4.
- [ ] **H.** Continue with item 1 (`BatchERGEEs`, `BatchReEvent`). The baseline of item 2 is
  recorded after this rerun: the old outputs rest on the old inputs. FOWT 2 and d200m
  (FOWTs 3, 4) are rerun later.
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
- Loose ends *(2026-12-11)*:
  - Which other batch scripts switch to GR with `.svg` only, like `BatchPostOFast`
    (`decisions.md`, Repository and workflow): not decided yet.
  - `~/OpenFAST_Simulations/full_calibration.fish`: its header comment still says 10 slots
    (it runs 5). Not to be touched while the campaign runs.
  - `ofpipe` could copy each run's edited `SeaState.dat` into its output folder, as a record
    of the band and cut-offs used (after the campaign).
  - Methodology caveat for the write-up: the CWE is identified on the first-order sea the
    model saw (`Wave1Elev1`, the band-passed `lin`) but described with the OW3D nonlinear
    sea, which the FOWT did not experience (OpenFAST adds its own 2nd order).

Then, in order:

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
   - [x] `BatchReEvent`: read the event from `CWEs_<case>.db` (not `event_lin`), loop over the
     events of `ERGEEs_<case>.db` (not `MaxFair_tinsts_1ptile`), read the GEEs from
     `gee_pars_dim`, and write its own per-event output to `EV_<run>_<id>/ReEvent/`
     (done in step 3 below, 2026-12-12). Until then, BatchReEvent reads the old run-folder `EV<n>/` data,
     so run the new `BatchERGEEs` and `BatchReEvent` together, after this step.
     Pin: drop BatchReEvent's after-the-fact time alignment (`BatchReEvent.jl:157-174`: `tₘ⁺`,
     `tᴴ`, `t₀`, `tᶜₛ`, `tᵢ .- t₀`, which snapped to the zero-crossing wave nearest the response
     peak): the stored event time is now zero at the response peak (next bullet).
   - [x] Event time zero at the extreme response, not at the highest crest: `Events.jl` stores
     `time` relative to the response peak and ERGEEs uses it as stored (and refuses time from 0).
     Checked: with the old time shifted to the old origin, ERGEEs reproduces the previous results
     exactly. *(2026-12-10)*
   - [x] Rerun `Events.jl` for every case (the 7 `CWEs_*.db` files now store time from the
     response peak). *(2026-12-10)* They are rebuilt again in item 0, step G.
   - ERGEEs database and normalisations, agreed 2026-12-12 (decisions.md, Database and the
     methodology entry after it). A first version (2026-12-12: pass from `ergees_event`
     through the kept indices of `regress_gauss_fun`, `gee_intervals`, `ERGEEs_<case>.db`
     with `G_pars`, `GEE_pars`, `peak_intervals` tables) is replaced by steps 2–3.
     - [x] **Step 1.** `CWEs_<case>.db`: `CET` in the keys of all tables, CWE limits `t_lb`,
       `t_ub` in `time_histories`/`skipped` (`Events.jl`, writers, `read_lin_elev`,
       `BatchERGEEs` queries). Checked: tests, parse of `Events.jl`; the 7 databases are
       rebuilt in step G anyway. *(2026-12-12)*
     - [x] **Step 2.** ERGEEs: peaks, fit, NMSEᵤ and the Hilbert-angle fit inside the band
       (`band` keyword of `ergees_event`; Hilbert transform and filters on the padded
       window; ω̃ₙ, ϕ̃ₙ on the padded window, where each FWG's Gaussian extends); `NMSE_u_1p`;
       `cet_periods` in `func/cet.jl`; `ergees_norm`; `ERGEEs_<case>.db` per CET with
       `cwe_pars`, `gee_pars`, `gee_pars_dim` and the `peak_intervals` view; text files,
       `gee_intervals`, pass 12 and the `ERGEEflags` setting dropped. Checked: tests, and
       the loop body of `BatchERGEEs` on a synthetic stored event (values checked by hand).
       *(2026-12-12)*
     - [x] **Step 3.** Downstream, with the `BatchReEvent` rework: drop the `_ev`
       normalisations (ReEvent and CleanDsets schemas, `read_reevent_db`, `CleanDatasets`,
       `StatsERGEEs` `Te`/`tce`/`Dtce`, `HyperGroup` `tce` fit and the (t̅ᶜ_ev, ·) joint
       PDFs, `PostDHGsCalibration`); BatchReEvent reads `ERGEEs_<case>.db` (drop its pass
       guess and `GEE_*`, `event_pars`, `peak_interv*` tables) and stores ReFoGWs and
       ReFoGWs_P1 in a database table as well as the `ExtElev` files; the readers of the
       interval and GEE tables switch to `ERGEEs_<case>.db`; drop `Hs_norm`, `Tp_norm`,
       `T2m_norm` (unused). Paper: drop the ΔT_HG normalisation.
       Done *(2026-12-12)*: `ReEvent.jl` (`reevent_event`, `recon_stats`) and a new
       `BatchReEvent.jl`; `ReEvent_<case>.db` per CET (`time_histories`, `recon_stats`);
       `read_ergees_datasets` replaces `read_reevent_db` and the old ReEvent readers;
       `read_tcr_dom`, `extract_preceding_intervals`, `calculate_ratios` read `gee_pars`
       (pass 1, `t_c_d`); CleanDsets columns, `StatsERGEEs`, `HyperGroup`,
       `PostDHGsCalibration` re-indexed. Fixed on the way: errors over the band, NMSEₜ of
       ReFoGWs_P1 by var(η), the P1 `.fronts` spectrum, open file handles. Checked: tests
       (`test_reevent.jl`, database tests), and Events→ERGEEs→ReEvent→CleanDatasets inputs on
       a synthetic stored event; parse of the batch scripts. Not run on data (no current
       `CWEs_*.db`; rebuilt in step G). Paper still to edit (the ΔT_HG normalisation).
2. **Record the pipeline baseline** (once item 1 runs). Pick one calibration case (e.g. `LAE`,
   d100m, FOWT 1; one or two runs). First copy its current outputs outside `library/` (case
   databases, its rows in the combined `TotStatsV02` databases, a few `ERGEEs_V02/` and
   `ReEvent_V02/` event folders), then rerun the main route on it and keep the new outputs.
   Write a small script that compares two sets of databases table by table (row counts, then
   values within a tolerance). Every later fix and phase 4 is checked against this baseline.
3. **Remove the dependency on `PostOpenFast.jl` text outputs** (`docs/issues.md`, "Main route
   depends on `src/PostOpenFast.jl` text outputs").
   - [x] `BatchReEvent`: take the events from `CWEs_<case>.db` (`time_histories`), as
     `BatchERGEEs` now does, instead of `postOFAST/MaxFair_tinsts_1ptile` (item 1,
     2026-12-12).
   - [x] `resp_stats` (read by `CleanDatasets` through `read_fairten2_rms`): `BatchPostOFast`
     computes and stores it *(2026-12-11, step R1)*. `peak_exp_dist` dropped (no reader).
   - Check against the baseline: the event list and all later outputs should be unchanged. If
     the two sources pick different events, find out why before switching.
   - Afterwards `PostOpenFast.jl` is no longer needed by the route: update `decisions.md`
     and `docs/src/scripts.md`, and decide whether to retire it (`BatchDatabases.jl` was
     retired on 2026-12-11).
4. **Reruns duplicate data**: `combine_clean_dbs` (`CleanDatasets`), `add_gev_quantiles`
   (`StatsERGEEs`): clear the tables, or delete and recreate the combined databases, at the
   start of a run.
5. [x] **Connections left open**: `init_ofastresp_db` closes its connection since 2026-12-13
   (called once per case, so no cost in the loops); `read_tcr_dom` since 2026-12-12.
6. **Hidden global**: `extreme_event_process` writes `enrg_2nd` (`PostOFastCalibration`); pass it
   in.
7. [x] **Regression scaling**: `gausgress.jl` now weights the descent rate with `dt`, as
   `fugees.jl` does (`decisions.md`, Numerics). *(2026-12-10)*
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

1. **Reconcile single-pass and batch scripts.** (Moved to phase 3, item 0, step R on
   2026-12-11; kept here for its history.) (Started: `ERGEEs` became a function called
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
     settings file or to arguments (phase 3, item 0, steps R1–R2).

## Open decisions (yours)

- Keep or delete the V01 data in `library/archive/` (it is local only).
- Whether `P1_Dirty` is still needed.
- Whether validation of FOWT 1 on the calibration cases (e.g. NCDHGs, ReFoGWs runs) counts as
  calibration or validation output.
- Target layout details in 4a.
- **Schema of `HyperGroupsResp_<case>[_<set>].db`** *(open since 2026-12-13)*. The tables
  `dhg_nln_resp`, `dhg_lin_resp` were moved out of `OFastResp_<case>.db` into this database
  (`init_hypergroupsresp_db`; writers `PostOFastCalibration`, `PostOFastValidation`; readers
  `PostDHGsCalibration`, `PostDHGsValidation`) with their columns unchanged. To decide: their
  new schema, and whether the input set (DHGs, NCDHGs, ReFoGWs, ReFoGWs_P1) becomes a key
  column or stays in the file name.
