# WAVEGEM decision log

Architectural, methodological and coding decisions, with the reason for each.
Newest entries go at the top of their section. Format: **Decision** — why. *(when / where)*

Seeded on 2026-12-10 from the Claude Code sessions of 2026-12-07 and 2026-12-09 and from the
code. Review and correct as needed.

## Methodology

- **CWE boundaries use a frequency band, not the zero crossings of ωᴴ.** An event extends while
  |ωᴴ/ω̄ − 1| ≤ α, i.e. 0 < ωᴴ < 2ω̄, with **α = 1**. ω̄ is the record mean of ωᴴ.
  — The old rule (ωᴴ ≤ 0) made some CWEs too long. α = 1 keeps the old lower bound and applies
  the same distance above ω̄, so it is easy to explain as a change to the existing method. It also
  supports the resonance hypothesis: median core duration is 108 s, close to the surge natural
  period of ~103 s (the old rule gave 152 s). The distribution of ω̃ (phase-regression slope)
  confirms α = 1 is wide enough that real carrier variation never sets a boundary; it checks α
  but does not choose it. Full notes: `Marine_Structures/Part_II/Supplementary/CWE_boundaries_frequency_band.md`.
  *(2026-12-09; `src/func/event_proc.jl`: `in_freq_band`, `cwe_bounds`, `instant_freq`)*
- **The CWE boundary rule is applied to the linear (1st-order) elevation.** — Bound harmonics
  push the nonlinear ωᴴ up at steep crests. Applied consistently in Events, Decomposition,
  TemporalProcess, ReEventAlt, BatchReEvent, PostOpenFast, BatchPostOFast and ExtremeWaveStats.
  *(2026-12-09)*
- **Reference JONSWAP for normalisation = the fit to the `Wave1Elev1` (linear) spectrum**, read
  from `inp_sea_state` in `OFastResp_<case>.db`; it normalises both the nonlinear and the linear
  elevations. — More physically consistent than the nominal or per-run spectrum and avoids
  refitting. Uses the fitted Hm0 and γ (not nominal γ = 3.3), one reference per case (all 20 runs
  joined). The same Hₛᴸ is the threshold for wave runs and Tₚᴸ is the SIWEH window.
  *(2026-12-09; `read_sea_state` in `SQLiteQuery.jl`, `Events.jl`)*
- **κₘₐₓ (local steepness) uses the 1st-order ωᴴ** at the envelope maximum. — The nonlinear ωᴴ
  is inflated at crests and κ ∝ ω², which gave `Smax_nrm` up to ~9. Applies in
  `spectral_parameters` (keyword `η¹`) and `spec_pars_NW_norm`. *(2026-12-09)*
- **Generation cut-off: the 7 existing cases (LAE, LAF, LCF, LCG, LCH, LEG, LEH) used
  fcut = 17/32 Hz; new cases use fcut = 5·fₚ (= 5/Tₚ) together with the DNV γ.**
  Controlled by `fgamma` in `BatchPostOFast.jl`. *(2026-12-09)*
- **`fcoff = true` (fixed cut-off fcut = 1/Tₑ + 1/2).** — Gives tstart = 340 s, matching the
  stored `Full.Elev`; `fcoff = false` would give 400 s and misalign the records.
  *(2026-12-09; `src/WAVEGEM.jl`)*
- **Groupiness:** Goda run-length GF for sea states (√p ≈ 0.37 benchmark at Hs), Goda's Qp and
  spectral bandwidth ν = √(m₀m₂/m₁² − 1) stored in `inp_sea_state`; for events, the SIWEH-based
  GF = σ(E)/Ē with a Bartlett window of length Tₚ. Qp/ν are computed over f ≤ fcut, without the
  f = 0 bin. — A per-event Goda GF is meaningless with so few runs per event.
  *(2026-12-09; `wave_theory.jl`: `goda_groupiness`, `goda_peakedness`, `spectral_bandwidth`, `siweh*`)*
- **Wave runs per event: store `N_high`, `N_runs`, `j_max`** (threshold = `Hs_ref`, no separate
  `Hc` column). — Mean run length is derivable; `Hc` would duplicate `Hs_ref`. *(2026-12-09)*
- **`dt_crest` = time of the max-wave crest − time of the response peak** is stored per event.
  — Helps separate wave-driven from resonance-driven extremes. On its own a small lag is
  ambiguous; read it with Hmax/Hs, `j_max`, `GF_siweh`. A SIWEH-maximum lag was suggested as a
  better resonance marker (not implemented). *(2026-12-09)*
- **The DHG parameter model in `DHGenerator.jl` replaces the earlier design-wave model of
  `DWGenerator.jl`, which was deleted.** — Nothing included it and its helper functions were
  older copies of those in `DHGFunctions.jl`. Its only unique content was the earlier model
  (input case Hₛ = 7 m, Tₚ = 12 s): intervals Δtᶜᵣ ~ LogNormal(−0.666, 0.414),
  Ω ~ LogNormal(0.078, 0.088), phase rate β̇ ~ Normal(−50.005, 9.945), A̅ given t̅ᶜᵣ Weibull with
  hard-coded interpolants, and T̅ᵣ given A̅ LogNormal with μ and σ cubic in A̅ (current model:
  Weibull, Gamma, InverseGaussian; see `DHGen_IO.jl`). The full file is in commit `0553b1c`:
  `git show 0553b1c:src/DWGenerator.jl`. *(2026-12-10)*

## Data handling and edge cases

- **Events are skipped (stored in the `skipped` table, not `time_histories`/`params_*`) when:**
  (a) there are fewer than two zero down-crossings (`fnowave`: not a complete wave), or
  (b) the CWE window reaches the start or end of the record (`ftrunc`). Folders and plots are
  still created for skipped events. — Incomplete events taint the statistics; truncated windows
  produced NaN steepness (11 events across the 7 cases). *(2026-12-09; `Events.jl`)*
- **Values written to the CWEs database are rounded to 3 digits.** *(2026-12-09)*
- **Events.jl loops over `run_id ∈ 1:20` itself**, rather than taking `run_id` from WAVEGEM.jl.
  *(2026-12-09)*
- **`decompose_run(...; tshift = false)`**: `tshift` is a keyword (true for experimental data),
  not a global. *(2026-12-09)*
- **`gather_outD` renumbers per-run `outD_EV*_<suffix>` files into one global event numbering**
  and writes an `EVmap.txt` (global id, run, local id) for traceability. *(2026-12-07;
  `src/func/directories.jl`; currently runs a fish script, a pure-Julia version was proposed)*

## Database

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

- **`dispersion` solves ω² = gk·tanh(kd) by Newton's method from Eckart's approximation.** —
  The old fixed-point iteration failed to converge for long periods and gave NaN for T = Inf.
  T = Inf now returns λ = Inf. *(2026-12-09; `wave_theory.jl`; the copy in
  `DHGFunctions.jl` uses the same Newton scheme)*
- **Welch PSD variance-spectrum scaling accounts for zero padding** (`L/Nfft` factor).
  *(2026-12-09; `spectral_analysis` in `signal_processing.jl`)*

## Repository and workflow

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
  databases; reading them from a database is planned (phase 5). *(2026-12-10)*
- **`PostOpenFast.jl` and `BatchDatabases.jl` are kept for now**: `BatchERGEEs`, `BatchReEvent`
  and (through `resp_stats`) `CleanDatasets` read their outputs (see `docs/issues.md`).
  *(2026-12-10)*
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
- **Code style:** plain `if ... end` blocks, no ternary `cond ? a : b`; Unicode identifiers for
  physical quantities.
