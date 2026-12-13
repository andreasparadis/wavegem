# WAVEGEM decision log

Architectural, methodological and coding decisions, with the reason for each.
Newest entries go at the top of their section. Format: **Decision** — why. *(when / where)*

Seeded on 2026-12-10 from the Claude Code sessions of 2026-12-07 and 2026-12-09 and from the
code. Review and correct as needed.

## Methodology

- **The threshold of pitch and heave is the 99th percentile of a Rayleigh exceedance fitted
  to the peaks over rms; fairlead tension keeps the Weibull.** Per CET in the registry
  (`peak_fit`, `thr_source` in `CETS`). For y = (x − μ)/ref − 1 ≥ 0,
  S(y) = exp(−((y − ℓ)² − ℓ²)/(2σ²)) with location ℓ ≤ 0 and scale σ fitted by maximum
  likelihood (`RayleighExceedance`, `func/peak_dist.jl`; stored as source `Rayleigh` with
  par1 = ℓ, par2 = σ). Not `Distributions.Rayleigh`, whose density is 0 at the threshold.
  — On the LAE pilot (2026-12-13; `plan.md`, step F) the Weibull overestimated the 99th
  percentile of pitch and heave by ≈ 5 % (y₉₉ 2.813 against 2.672 empirical for pitch);
  the Rayleigh exceedance and a truncated Normal fit equally well (AIC 44–47 below the
  Weibull, y₉₉ 2.605 and 2.924). Rayleigh rather than truncated Normal because it is the
  peak distribution of a narrow-band process (heave ε ≈ 0.45), and a fitted distribution
  rather than the empirical quantile for cross-case comparison and, later, return periods.
  The fitted scale is wider than the process's own (the responses are non-Gaussian), so
  the model is empirical in its parameters. For tension the Weibull fits best (the peaks are
  about those above the mean, rms ≈ mean). Thresholds on LAE: 2.134° and 0.654 m (were
  2.255°, 0.680 m), 79 and 99 CWEs (were 47, 67). Only the upper tail is used (Min CETs:
  `plan.md`, future consideration). *(2026-12-13)*
- **Two normalisations of the response peaks, both intended.** The threshold statistics of
  `BatchPostOFast` normalise the peaks over the rms by the rms ((peak − μ)/rms − 1), and its
  databases store the 99th-percentile threshold in that form. The extreme peaks (above the
  Weibull 99th percentile) are later normalised by Fᵢʳᵉᶠ, the initial mooring-line
  pre-tension (`RefVar` = `WAVEGEM.Fᵢʳᵉᶠ` in `CleanDatasets`, `StatsERGEEs`). The 99th
  threshold can be expressed with either. *(2026-12-13; stated by the author)*
- **Pitch and heave are taken about their case mean in the threshold statistics; fairlead
  tension is not.** For `demean = true` in `CETS` (MaxPitch, MaxHeave), μ = mean of the
  case's response after the transient clip, the reference is rms(x − μ), the peaks are those
  above μ + rms, the normalised peaks are (peak − μ)/rms − 1 and the threshold is
  X₉₉ = μ + (X̅₉₉ + 1)·rms; the extremes stay in absolute units. μ is stored in the new
  `resp_mean` column of `thres_peaks_dist` (NULL for MaxFair; `init_ref` keeps its meaning,
  the tension reference). — The mean of the tension is the load level the extremes are about;
  for the motions it is a static offset (initial pitch of another FOWT, set-down from the
  mooring weight) or a wave-induced mean, which would inflate the rms: on LAE runs 1–3 the
  heave mean is +0.136 m against std 0.13 m. Every CET stays on the rms threshold, since no
  comparison between CETs is needed. *(2026-12-11; `func/cet.jl`, `BatchPostOFast.jl`)*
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
  **The GEE parameters are normalised by the same reference** (Hm0 and Tp of `Wave1Elev1`), not
  by the per-run `sim_pars` of `Decomposition.jl` (4·std of the run's nonlinear elevation and
  the peak of that run's spectrum). — Consistent with the CWE parameters, one reference per
  case. Only the normalised outputs change (`GEE_norm_pars`, `G_pars`; checked on LEH run 1:
  `GEE_pars` identical, t̅ and T̅ ×0.969, A̅ ×1.013, Ω ×1.032), and with them, once rerun, the
  statistics and the coefficients hard-coded in `DHGen_IO.jl`.
  *(2026-12-10; `BatchERGEEs.jl`)*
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

- **The decomposition and the OpenFAST full-sea-state runs are redone** (FOWT 1, the 7
  calibration cases, runs 1–20; FOWT 2 and d200m later), because of the `decomp_3rd` bugs
  (Numerics). The old outputs are archived, not deleted (`src/ArchiveOutputs.jl`, manifest in
  `library/archive/`, on the `game_library` drive since 2026-12-11). *(2026-12-11)*
- **OpenFAST gets the linear (1st-order) elevation only.** — OpenFAST treats the input as 1st
  order and adds its own 2nd-order waves; a nonlinear input would add energy and not be
  physical. Calibration runs use `ofpipe full … --gamma 3.3` (the old runs' γ; ofpipe's
  default is the DNV γ). *(2026-12-11)*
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
- **The time of a stored CWE is relative to the extreme response: t = 0 at the response peak.**
  `Events.jl` stores `tOG[lb:ub] .- tᵢ[evID]` in `time_histories.time` (absolute time =
  `time` + `fairten_extremes.t`); its own calculations still use the window time from 0. ERGEEs
  uses the time as stored, so the GEE centre times `tᶜ`, `etaG` and `ReFoGWs` are on this axis.
  — ERGEEs used to put t = 0 at the event's highest crest, and `BatchReEvent` corrected that
  afterwards by snapping to the zero-crossing wave nearest the response peak; the response
  instant itself is the physically relevant origin and needs no correction. ERGEEs refuses time
  that does not satisfy t[1] < 0 < t[end], so databases from before this change (time from 0)
  fail instead of being misread; they must be regenerated with `Events.jl`.
  *(2026-12-10; `Events.jl`, `ERGEEs.jl`)*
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
- **Methodology agreed with the ERGEEs database (2026-12-12):** envelope peaks of both passes,
  the fit objective, NMSEᵤ and the Hilbert-angle fit (Ω, ϕ̃) are confined to the band; the
  padding is used only for the Hilbert transform and the low-pass filter. The 2nd pass serves
  the reconstruction (WaveGEn's first purpose); the DHG framework uses the 1st pass only,
  and the statistics treat each pass on its own, so the all-GEEs set (pass 12, `P12`) is
  dropped; N in the paper is the 1st-pass count. The normalisations by the hyper-group
  duration ΔT_HG (t̅ᶜ_ev, T̅_ev, Δt̅ᶜ_ev) are dropped from the code and the paper; ΔT_HG
  itself stays where `DHGenerator` sets the length of a generated train. The pass of each
  GEE comes from `ergees_event`, which carries it through the `Tcut` filter of the joint
  fit (BatchReEvent's after-the-fact guess fails when a 1st-pass GEE is dropped).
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
  Checked on LEH run 1: components sum to η within 2·10⁻⁵ m, the stored spectrum rebuilds lin
  within 3·10⁻¹² m, BLOBs read back exactly. *(2026-12-11)*
  Stored values rounded *(2026-12-13)*: `comp_pars` to 4 significant digits (the components
  span orders of magnitude; `round_comp_pars`), provenance Tᵢ, γ, γ_fit to 3 decimals and
  `recon_err` to 3 significant digits; the record limits, dt, fcut and Tₑ exact, the
  elevations and spectra (BLOBs) and `Full.Elev` not rounded. The Welch segment length is
  one setting, `WAVEGEM.welch_nseg` (4096), shared with `BatchPostOFast`.
- **Response extremes in one table, `resp_extremes`, keyed by `(CET, run_id, cwe_id)`**
  (`OFastResp_<case>.db`), with `CET` the label from the registry `func/cet.jl` (1 = MaxFair,
  2 = MaxPitch, 3 = MaxHeave; no CoM or wave CET). Replaces `fairten_extremes` and the
  per-CET tables `Events.jl` expected. No threshold-source key: the Empirical and Weibull
  99th percentiles are expected to pick the same CWEs in nearly every run, so the extremes
  are stored once, from the CET's source (`thr_source` in `CETS`: Weibull for tension; Rayleigh exceedance for pitch and heave since 2026-12-13).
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
  databases; reading them from a database is planned (phase 5). *(2026-12-10)*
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
