# Known issues

Bugs and loose ends noticed while reviewing or documenting the code. **Open entries only**;
each is a pointer to check. Line numbers are as of the date given and will drift.

When one is fully fixed, move it to `docs/issues-archive.md` (create it on first use; read
only when asked) with the date and how it was fixed; if the fix involved a choice, also add it
to the decision log. A partial fix stays here, with what remains.
Format: **file:line — `function`** · what is wrong · effect. *(date found)*

## Likely bugs: wrong results or errors

- **`src/SetsSummary.jl:436-444` — `generator_check`, figure `dist_Dtcr_dhg`** · Fits a shifted
  Weibull (shift floor(min, 3)) to the Δt̅ᶜ_d of the DHGs themselves, the check of the old interval
  model. Since 2026-12-17 the generator draws the interval through s (`DHGen_IO.interval_model =
  :s`, `methodology.md` §5.15): the panel is compared with neither the data nor the model, and
  says nothing about s. Effect: the `fgen` check of `PostSetsCalibration` does not check the
  spacing the generator uses; the s and Gₘₐₓ comparison of the DHGs with the data is only in
  `sandbox/compare_dhg_sets.jl`. Replace by s of the DHGs against the data's pairs (`pair_s`) and
  the stored 1/√2 + Gamma, and Δt̅ᶜ_d of the DHGs against the data's intervals. *(2026-12-18)*

- **`src/BatchPostOFast.jl:184` — `inp_sea_state.eps_ss`** · The steepness of the
  measured sources is 2πHₛ/(gTₚ²) with Hₛ = 4σ (`Hₛᴿ`), while the reference sea state that
  normalises the CWE and GEE parameters is Hm0 (`read_sea_state`); it is also rounded to 5
  digits. `ERGEEs.ergees_norm` computes ϵₛₛ from Hm0 itself, so the stored column is not
  the ϵₛₛ of ΔT̅ₑᵥ. Decide which Hₛ the column should use. *(2026-12-12)*
- **`src/func/event_proc.jl` — `cwe_bounds`, CWEs whose response peak is out of the band** · The
  sample of the peak itself is not tested: if ω_𝓗 is outside (0, 2ω̄) there, the band is one sample
  (0.125 s) and always counts as a CWE of its own. 2 of the 961 calibration CWEs, both LCF:
  `EV_6_9` (t = 563.0 s) and `EV_10_4` (t = 2296.5 s, 3.1 s before `EV_10_6`, which is kept, so
  probably one event counted twice). `Events` skips both (no complete wave), so the datasets are not
  affected, except that the larger peak of that pair (1034.0 against 986.8 kN) is the one left out.
  Effect: N_cwe of LCF may be 170 instead of 171. *(2026-12-26)*
- **`src/BatchPostOFast.jl` — an extreme in the start-up transient, FOWT 4 LEF** · The clip to
  mean ± 3 std does not keep the first 256 s below the threshold there: 8 peaks above it, stored as
  one CWE, `EV_2_10`, 2.25 s after the start of run 2 (43 CWEs in all; the only such case among the
  7 calibration cases and the 11 validation pairs). It counts in `Np_99th`, `Ncwe` and `rcwe`, while
  `Lr` leaves the transient out. The script warns since 2026-12-26. Leave such peaks out of
  `resp_extremes`, which changes the event ids of the run, so `Events` has to follow. *(2026-12-26)*
- **`src/ExtremeWaveStats.jl:106-108`** · `maximum(A̅00)` is recomputed for every sample in the band,
  as `instant_freq` did until 2026-12-26: about 1 s per record. Speed only. *(2026-12-26)*
- **`src/DHGFunctions.jl:532` — `spectral_parameters`; `src/HyperGroupsResponse.jl:553` —
  `train_figure`** · The JONSWAP amplitudes use the frequency step of the zero-padded record, so the
  curve is √2 too low against the train; `train_figure` draws the decomposition with a Hann window,
  which about doubles the magnitudes. Effect: quick-look plots only; P̅ and C̅ₛ are not affected.
  Fig. 8 of Part I is scaled correctly. *(2026-12-25)*
- **`src/func/stat_process.jl:1078` — `joint_pdf_hmap` (and its copy in `DHGFunctions.jl`)** ·
  `closed = :right` drops the smallest value of each variable; `range(…, length = N)` gives N − 1
  cells, wider than the Freedman–Diaconis width; `contourf` draws the cell values at the lower edges,
  half a cell off. Effect: the plots, and the cells in `DHGModel.most_probable`, whose ΔT̅ₑᵥ = 29.3
  the generator uses (the fullest cell of its row holds only 11 events). How much ΔT̅ₑᵥ would
  change is not tested. *(2026-12-25)*
- **`src/func/wave_theory.jl:768` — `spec_pars_NW_norm`; `src/func/jonswap.jl:56` — `spectrum`
  (and its copy in `DHGFunctions.jl`)** · Still take m₂ ≈ 0.043ωₚ²m₀, which gives Tz ≈ 4.8Tₚ
  instead of ≈ 0.785Tₚ (fixed in `HyperGroupsResponse.newwave` on 2026-12-16, `methodology.md`
  §5.13); the other moments of `spectrum` (m₋₁, m₁, m₃) come from the same table and are
  unchecked. No effect now: `spec_pars_NW_norm` has no caller, and `spectrum` computes the
  moments and T₁, Tz without using them. Remove them or compute the moments from the spectrum.
  *(2026-12-14; narrowed 2026-12-16)*
- **`src/func/signal_processing.jl:649` — `time_integration`** · Simpson's rule never sets
  `x[2]` or `x[end]` (they stay 0), so every even-index value is offset by the missing
  `x[2]`. Not called in `src/`; `trapez_integral` is correct. *(2026-12-10)*
- **`src/func/signal_processing.jl:613` — `derivatives`** · `ẋ[end]` and `ẍ[1]` are never
  computed and stay 0 (only `ẋ[1]` and `ẍ[end]` are extrapolated). *(2026-12-10)*
- **`src/func/signal_processing.jl:445` — `UpDownCross`** · Removes the mean from
  `indata[:, 1]` in place, so the caller's array changes; a `cs` other than 0 or 1 fails with
  `UndefVarError` (`iD`). *(2026-12-10)*

- **`src/func/stat_process.jl:2340` — `fourier_regression`** · The conjugate coefficients
  are written to the last `top_N` positions of the spectrum instead of the mirror positions
  N + 2 − k of the selected bins, and "skip DC" assumes bin 1 is the largest; `sortperm` over
  the full spectrum can also pick both members of a conjugate pair. The reconstruction is
  wrong in general. Not called in `src/`; `fourier_approx` does this correctly.
  *(2026-12-10)*
- **`src/func/gausgress.jl:114` — `recon`** with `prop = 0` · `fcsd_wg` in this file returns
  `(η, η̂)`, and the whole tuple is assigned to `ηₙ`; the clean-up loop then fails with a
  `MethodError` (reproduced). The `fugees.jl` version, whose `fcsd_wg` returns η only, works;
  `cosgress.jl` destructures correctly. *(2026-12-10)*
- **`src/func/cosgress.jl:62` — `dTdτ`** · `dCdT` returns a length(t) × N matrix, but it is
  indexed as `Cder[n]`, which is a single element, not column n (reproduced): the gradient of
  the cosine-envelope regression is wrong. It also weights the sum by `dτ`, not the time
  step. Used only by `ERCEEs.jl`, now retired to `sandbox/retired_src/`. *(2026-12-10)*
- **`src/func/SQLitePopulate.jl` — `add_gev_quantiles`** · Its table (`Fmoor_quants`) numbers
  rows with an auto-increment id, so `INSERT OR REPLACE` never matches an existing row: every
  rerun appends another copy (reproduced: 3 rows → 6). No duplicates in practice since
  2026-12-15: `BatchStatsERGEEs.jl`, its only caller, deletes and rewrites each database.
  (`combine_clean_dbs` had the same problem; replaced by `pool_clean_db` on 2026-12-14.)
  *(2026-12-10)*
- **`src/func/wave_theory.jl:315` — `stokes_sum`** vs **`:218` — `wave_group`** · Phases use
  `t + tᶜ` in `stokes_sum` but `t − tᶜ` in `wave_group`, so `tᶜ` shifts them in opposite
  directions. *(2026-12-10)*
- **`src/func/wave_theory.jl:218` — `wave_group`** · Amplitude `(H₁ + H₂)/2` on the product
  form equals the sum of the two components only when H₁ = H₂. *(2026-12-10)*
- **`src/func/signal_processing.jl:671` — `trapez_integral`** · Inline comment says
  "Simpson's rule"; the scheme is trapezoidal. *(2026-12-10)*

- **`src/func/stat_process.jl:605` — `gmm_cluster`** · Comment says "exact intersection",
  but `x_crit = (μ₂σ₁ + μ₁σ₂)/(σ₁ + σ₂)` is the point equally many σ from both means; it
  ignores the component weights and is the pdf intersection only when σ₁ = σ₂ and the
  weights are equal. *(2026-12-10)*
- **`src/func/stat_process.jl:209` — `value_range_logspace`** · Comment says "symmetric
  bounds", but the range is exp(μ − 4σ) to exp(μ + 3σ). *(2026-12-10)*
- **`src/func/stat_process.jl:2185` — `poly_from_maxima`**, **`:2283` —
  `fit_quadratic_polynomial`** · More conditions than coefficients, so `A \ B` is a
  least-squares fit and the stated conditions hold only approximately; `poly_from_maxima`
  also fixes the second derivative at the maxima to −1. *(2026-12-10)*

- **`src/func/cosgress.jl:37` — `dCdT`** · Ignores the cut-off of `cos_envelope`
  (zero outside |t − tᶜ| ≤ T/4), so the derivative is non-zero where the envelope is zero.
  *(2026-12-10)*
- **`src/func/fugees.jl:36` — `dGdL`**, **`src/func/gausgress.jl:25` — `dGdT`** · Return
  **minus** ∂gₙ/∂Tₙ, although the names suggest the derivative itself; the sign is what makes
  `dLdτ`/`dTdτ` a descent direction, so it is correct but easy to misread. *(2026-12-10)*
- **`src/func/fugees.jl:189`** · The Gaussian regression takes the integration weight `dt`
  of `dTdτ` from a global, not from its arguments (`gausgress.jl` now computes it from `t`).
  *(2026-12-10)*
- **`recon` (`fugees.jl:122`, `gausgress.jl:114`), `recon_cos` (`cosgress.jl:129`)** ·
  `prop = 2` uses a global depth `d`, and any other `prop` the globals `ω₁`, `ω₂`, `d`,
  which no script in `src/` defines any more (the retired V01 `ReEvent.jl` and `HyperGroup.jl`
  did). `recon_cos`'s comment
  says "Gaussian EWG envelope" but the envelope is a cosine lobe. *(2026-12-10)*
- **`fcsd_wg`, `recon`, `gauss_fun`, `dTdτ`** · Defined with the same names in several of
  `fugees.jl`, `gausgress.jl`, `cosgress.jl` (`DHGFunctions.jl` copies those of `gausgress.jl`), with
  different return values; whichever file a script includes last wins. *(2026-12-10)*

- **`src/func/text_process.jl:137`, `:323`, `:409` — `read_ow3d_inp`, `write_ow3d_inp`,
  `write_ow3d_inp_alt`** · Each calls `open(...)` without closing the handle (the reading
  and writing is done separately by `readdlm`/`writedlm`). `write_ow3d_inp_alt` takes Hₛ,
  Tₚ, d, g, ρ from script globals (`write_ow3d_inp` takes them as keywords since 2026-12-11).
  *(2026-12-10)*


- **`src/func/SQLitePopulate.jl` — `add_lin_elev!`** · Checks only that `nln` matches the
  time length. *(2026-12-10)* (`add_gee_clean`'s assert message and `add_ev_pars` were
  corrected or removed on 2026-12-12.)

- **`src/func/SQLiteQuery.jl` — `read_extremes`** · Leftover `@show db.file` prints on
  every call. *(2026-12-10)* (`read_tcr_dom` closes its connection since 2026-12-12.)
- **`src/func/SQLiteQuery.jl:715` — `read_GEV_distros`** · Returns the variable name of the
  first row only, but the parameters of every row (reproduced with two fits); correct only
  while `GEV_Distros` holds one fit. **`src/func/SQLiteQuery.jl:803` — `read_dhg_pars`** · Takes the
  number of GEEs per DHG from the first DHG and assumes it is the same for all. *(2026-12-10)*

- **`src/func/text_process.jl:137` — `read_ow3d_inp`** · Its wave-type table (1 wave theory,
  2 stream function, 3 JONSWAP, 4 PM, 5 wave file, 6 wavemaker) does not match OceanWave3D for
  IncWaveType = 2: the OW3D logs of the SE runs show id 2 means "incident wave read from file",
  so it prints "Stream Function" for every SE input. *(2026-12-10)*

- **`recon` (prop 0) and `dϕdτ` in `gausgress.jl`, `fugees.jl`, `cosgress.jl`** · Pass
  `0.5/df·MAG²` (an |H|² shape) to `fcsd_wg`, where ERGEEs passes the magnitude spectrum M(f);
  the two build different wave groups. None is on the current ERGEEs path. *(2026-12-10)*
- **`src/func/gausgress.jl:52` — `fcsd_wg` docstring** · Calls the amplitudes NewWave-type
  and the input a spectrum `Sⱼ`; ERGEEs passes the magnitude spectrum M(f) on purpose (the
  FWG then keeps the GEE width), which the docstring should say. *(2026-12-10)*
- **`src/func/runge_kutta.jl:106` — `RK4_nln_sys_mod1`** · Keeps the old bound handling and
  per-step stopping rule fixed in `RK4_nln_sys` (see the decision log). Not called in `src/`.
  *(2026-12-10)*

- **CET numbering in the legacy scripts** · The definitive list is 1 = MaxFair (fairlead
  tension), 2 = MaxPitch, 3 = MaxHeave, in the registry `src/func/cet.jl` (2026-12-11).
  `BatchPostOFast`, `Events`, `BatchERGEEs` and `BatchReEvent` use it. Still on the old
  numbering (3 = CoM, other = wave): `src/PostOpenFast.jl:77` (the V01 per-run route).
  `BatchReEvent` reads `WAVEGEM.CET` since 2026-12-11 (`BatchDatabases.jl`, which also set
  `CET` locally, is retired). Effect: with `CET = 3` these two select CoM events, not
  heave. *(2026-12-11)*
- **`src/func/stat_process.jl:126` — `distr_fit_metrics`** · Counts the parameters as
  `length(params(dist))`, which includes parameters held fixed in the fit: a GPD from
  `dist_fit` (location fixed at 0) gets k = 3 instead of 2. Effect: AIC and BIC too high by 2
  and log(n) for such fits. No effect now (only Weibull is fitted); matters when the GPD
  returns for the tail study. *(2026-12-11)*
- **`src/DHGModel.jl` — `most_probable`** · The MPVs are the centre of the fullest cell of a
  Freedman–Diaconis histogram, which on 473 events and 2982 GEEs is noisy: on the 2026-12-15
  data N̅ = 4.83 (was 6.253 in `DHGen_IO.jl`), A̅ = 0.88 (0.766), T̅_d = 0.18 (0.281). N̅ and
  ΔT̅ₑᵥ set the number of GEEs of a DHG (`DHGenerator`). The mode of a fitted marginal (or of a
  smoothed histogram) would be steadier. *(2026-12-15)* The author's alternative *(2026-12-16)*:
  drop the MPV of the joint PDF and choose N̅ and ΔT̅ₑᵥ from their marginals (the normalisations
  are meant to make a pooled fit represent every case, and their dependence is weak). Done for
  N̅ and ΔT̅ₑᵥ *(2026-12-16)*: N̅ the median of its Normal (6.051), ΔT̅ₑᵥ the fullest cell in the N̅
  row (29.31; `methodology.md` §5.2, addition). ΔT̅ₑᵥ is still a single cell (its Gamma: mean
  27.1, mode 22.3), and t̅ᶜ_d, A̅, T̅_d (used with `mpv = true`) are the fullest cells as before.
- **`src/func/wave_theory.jl:627` — `spectral_parameters`** · Reads the globals `ρ` (for the
  spectral power P̅) and `cb` (the plot palette) of the calling script; `HyperGroupsResponse`,
  `Events` and `DHGenerator` (its copy in `DHGFunctions.jl`) define both. Pass them in, in the
  source and the copy together. *(2026-12-15)*
- **`src/DHGModel.jl` — `jpd_figures`, the `*_chain` figures** · Kept as the script computed
  them: products of the row-normalised histograms (`conditional_matrix`), which are
  conditional on the row variable, not E_A[P(T̅_d | A̅) | t̅ᶜ_d] as the titles say; `ATt_chain`
  multiplies two joint histograms. To redo from the fitted models or drop. *(2026-12-15)*
- **`src/func/cond_model.jl:310` — `fit_gauss_fourier` with `bump = true`** · The curve is fitted
  at the bin centres only, and the width T₂ of the second Gaussian is not bounded below. On
  data without a second bump the search can place a narrow Gaussian between two bin centres:
  on a synthetic sample (`test_jpd.jl`, 1500 GEEs, bins of 75) λ of A̅ | t̅ᶜ_d fell to 0.005,
  and in a cross-validation fold below 0 (a `DomainError` in `cond_dist`), while every bin value
  was about 0.5. The pooled P1 data (with the preceding-group bump) fit well, but in one
  cross-validation fold of `fit_checks` (an earlier fold split) the refit scored about −6 per
  held-out GEE, against 0.34–0.44 in 15 other folds (`methodology.md` §5.11). A floor on T₂ of
  about the bin spacing, or a check that the curve stays positive between the bins, would make
  it safe for other FOWTs. *(2026-12-15; the direct variant, `fit_conditional_gf_ml`, has both
  and a window on μ₂, `methodology.md` §5.12; the binned variant keeps the issue)*
  *(2026-12-16)* The direct fit starts from the binned one, so the spike reached it too: on the
  P1 data without the GEE fences of `CleanDatasets` (3385 GEEs), cross-validation fold 1 of
  `fit_checks` (seed 1) got a binned λ with K₂ −0.97, T₂ 0.068 at t̅ᶜ_d 0.40, negative at one grid
  point, so every start had an infinite likelihood and `FitDHGModel` stopped. Since then
  `fit_conditional_gf_ml` starts again with K₂ = 0 when no start is finite (the other fits are
  unchanged); the binned fit itself still has the issue.
- **`src/func/SQLiteQuery.jl` — `read_tcr_dom`, `extract_preceding_intervals`** · Both take
  the dominant GEE as `n = 1` (the largest envelope peak), while the dominant is now the GEE
  closest to the response peak (`methodology.md` §5.14, `StatsERGEEs.dominant_tcd`); the two
  definitions agree in 60 % of the events. Neither is called anywhere; update them to the new
  definition or remove them. *(2026-12-16)*


## Unused arguments and values

- **`src/func/wave_theory.jl:102` — `rand_sea`** · Argument `Tₑ` is not used. *(2026-12-10)*
- **`src/func/wave_theory.jl:257` — `NewWave`** · Computes the space profile `η_x` but does
  not return its x-grid. *(2026-12-10)*
- **`src/func/event_proc.jl:145` — `sect_corr`** · `fmf` is computed and not used.
  *(2026-12-10)*
- **`src/func/jonswap.jl:19` — `spectrum`** · Computes α, the fetch/wind quantities
  (x̃, U₁₉, U₁₀, x), the spectral moments and T₁, Tz, which are used only in commented-out
  prints. The names `ωᵢ = 2π/Tₑ` and `ωₑ = 2π/Tᵢ` are swapped relative to `fᵢ`, `fₑ` (also
  unused). *(2026-12-10)*

- **`src/func/stat_process.jl:1100` — `compare_jpmds`** · Keyword `ϵ` is not used.
  *(2026-12-10)*
- **`src/func/stat_process.jl:2365` — `string_to_distribution`** · `par2` is silently ignored
  for `Exponential` and `Rayleigh`. *(2026-12-10)*

- **`src/func/directories.jl:153` — `js_case`** · Argument `γ` is not used. *(2026-12-10)*


## Unused or legacy code

- **`src/func/stat_process.jl` — `distros_from_jpd`, `poly_interp_jpd`, `fourier_approx`,
  `fourier_interp_jpd`** · No caller in `src/` since 2026-12-15: `func/cond_model.jl` replaced
  them (`DHGModel`). Known faults, if they are used again: `distros_from_jpd` never fits the last
  bin with enough samples and drops samples on bin edges; `fourier_approx` takes the mean as
  |mean| and its frequencies are too high by L/(L − 1); `fourier_interp_jpd` applies the phase as
  −ϕ, referenced to x = 0. `poly_interp_jpd` is still tested (`test_jpd.jl`). *(2026-12-15)*


- **`src/func/event_proc.jl:257` — `separate_duplicates`** · Not called anywhere in `src/`.
  *(2026-12-10)*
- **`src/func/jonswap.jl:121` — `height_scatter`** · Not called anywhere in `src/`.
  *(2026-12-10)*
- **`src/TemporalProcess.jl:112`** · Run loop fixed to `run_id ∈ 5:5` and event loop to
  `evID ∈ 1:1`: an investigation left in progress? *(2026-12-10)*
- **`src/DecompFOWT.jl`** vs **`src/ExpFOWTEvents.jl`** · Overlapping purpose; unclear which
  is current. *(2026-12-10)*

- **`src/func/stat_process.jl:1619` — `mean_spectra`**, **`:2185` — `poly_from_maxima`**,
  **`:2283` — `fit_quadratic_polynomial`**, **`:2340` — `fourier_regression`** · Not called
  in `src/`. `mean_spectra` also uses the old folder layout (no depth folder), the globals
  `libpath`, `case_str`, `Tcut`, `Øˢ`, and a hard-coded dt = 0.125 s. *(2026-12-10)* It can
  no longer run: its readers `read_reeventdb_stats` and `read_max_fair_99th` were removed with
  the old ReEvent schema (2026-12-12); rewrite it on `CWEs_<case>.db` or retire it.

- **`src/func/SQLitePopulate.jl:30` — `insert_rows`**, **`src/func/SQLiteQuery.jl:32` — `query_table`** · Generic writer and
  reader added with the split; not used by any script yet. *(2026-12-10)*

## Portability and data flow

- **Main route depended on `src/PostOpenFast.jl` text outputs** · Resolved in the code on
  2026-12-12: `BatchReEvent.jl` takes its events from `CWEs_<case>.db` and the ERGEEs
  results from `ERGEEs_<case>.db` (it read `postOFAST/MaxFair_tinsts_1ptile` and the run
  folders' `eta_nln`, `eta_lin`); `resp_stats` comes from `BatchPostOFast.jl` (2026-12-11).
  Still to do: the baseline check of plan item 3, then decide whether to retire
  `PostOpenFast.jl`. Off the route, `TemporalProcess`, `DecompCustom`, `EventCorrect`,
  `EventRecreat`, `HGCorrect`, `HGRecreate` still read its outputs. *(2026-12-10)*
- **`kurt` in `RespStats` / `resp_stats` written before 2026-12-11 is excess kurtosis − 3** ·
  StatsBase's `kurtosis` is already the excess kurtosis, and `PostOpenFast.jl` subtracted 3
  again. Fixed in `resp_channel_stats` (`src/func/openfast.jl`) on 2026-12-11; older files
  and rows are off by −3 (≈ −3 for a Gaussian record) until regenerated. *(2026-12-11)*
- **`src/IdentEvent.jl:31`, `:100`** · Absolute paths `/home/andreasp/WAVEGEM/…` instead of
  `pwd()`; fails on another machine. *(2026-12-10)*
- **`event_lin` files** · Read by `TemporalProcess.jl` and others off the route (no longer by
  `BatchReEvent.jl`, 2026-12-12), but no script in `src/` writes them any more. *(2026-12-10)*
- **`Decomposition/eta0`–`eta3`** · The step that writes them from the OceanWave3D output is
  not in `src/`. *(2026-12-10)*

- **`~/OW3D_Out/WAVEGEM/ReadKinematics.m`** · The step that turns the OW3D kinematics into
  `postOW3D/<probe>/` files and `Decomposition/eta0`–`eta3` lives outside the repository, so it
  is not versioned. *(2026-12-10)*

## Simulation artifacts (input data)

- **OceanWave3D runs (`src/func/text_process.jl:324` — `write_ow3d_inp`) — standing long wave
  in the domain** · A narrow spectral line at 0.0099–0.0106 Hz (T ≈ 95–101 s) in `nln` and
  `minus_2nd` (weaker in `lin`) of every calibration case: the same frequency for Tp 8, 10,
  12 s and every Hs, 1–3 bins wide at the record resolution (1.3e-4 Hz), 36–350 × the median
  level of 0.002–0.05 Hz, steady over the record (no growth). Not the analysis: the record
  means are < 2 mm and the Welch PSD is the same with the mean removed. Likely cause: free
  long waves from the linear generation (`IncWaveType = 2`) in the fully nonlinear model,
  poorly absorbed by relaxation zones of λ⁺/2 = 470 m (λ⁺ ≈ 935 m at Tₑ = 32 s) against a
  ≈ 3.1 km wavelength, so the domain resonates: f₁ = c/2L with c ≈ 31.1 m/s gives
  L ≈ 1540 m ≈ 2000 − 470 m (the whole 2000 m would give 0.0078 Hz). Its rms grows with Hₛ
  about as Hₛ², as a second-order wave should. Size (runs 1–20, band 0.0085–0.012 Hz, an
  upper bound since it includes some bound set-down): rms 2.4 cm (LAE) to 5.8 cm (LCH),
  median; |η| up to 0.23 m (LCH); 13–23 % (median per case; 6–43 % per run) of the variance
  of `minus_2nd`. Effect: none on OpenFAST (SeaState zeroes `Wave1Elev1` below `WvLowCOff`
  = 0.031 Hz, and the input is `lin`; the period near the surge period, 102.4 s, is a
  coincidence); negligible on the short waves (long-wave current ≤ 0.03 m/s: Doppler shift
  ≤ 0.25 % of ω, ≤ 0.5 % of c_g; depth modulation 1e-3); it contaminates `minus_2nd` as a
  measure of the bound set-down and shows as a spike at q = f/fₚ ≈ 0.08–0.12 in the
  nonlinear spectra. To confirm: its amplitude and phase at the four OW3D probes
  (`/run/media/data_storage/OW3D_out_secondary/SE/`) should follow one standing mode, or a
  run with another `Ldom` should move it as 1/L. Analysis scripts:
  `sandbox/lowfreq_*.jl`. *(2026-12-13)* Confirmed by the d200m validation runs (Ldom
  2500 m): the `minus_2nd` peak sits at 87–90 s in LEF, LGJ, LIL d200m against 95–104 s at
  d100m, independent of Hₛ and Tₚ, as T = 2L_eff/c predicts (99 s × 1.25/1.39 ≈ 89 s;
  `methodology.md` §2.1). The probe check is no longer needed. *(2026-12-18)*

## Accepted limitations

Known effects that were looked at and left as they are; kept here so they are not
rediscovered as bugs.

- **`src/func/event_proc.jl:175` — `cwe_bounds`** · Grows the band outward from the response
  peak i₀ and does not test i₀ itself, so a response peak that falls in a short excursion of
  ωᴴ out of the band (a phase slip at an envelope node) gets a band of one step, [0, dt]; the
  window is then only the padding (≈ 20 s) and `Events.jl` skips the event as `fnowave`.
  Seen in 2 of 171 LCF CWEs (MaxFair, empirical threshold): run 6 event 9 (t = 563 s,
  ωᴴ/ω̄ ≈ −0.2 for ≈ 1 s, envelope 0.91 m against a record mean of 1.8 m) and run 10 event 4
  (t = 2296.5 s, ωᴴ/ω̄ ≈ −0.8, envelope 0.29 m); in both a wave group lies just after the
  slip (band [≈ 1, 46] s, envelope up to 4.2 and 3.1 m). None in the other 6 cases.
  Accepted: 2 events do not justify changing the rule (methodology §3.1); the fixes
  considered were starting from the nearest in-band sample or bridging out-of-band gaps
  shorter than a fraction of Tₚ. *(2026-12-13)*
- **`src/DHGenerator.jl:226, 241` — the conditions of a DHG; `src/func/wave_theory.jl:466` —
  `Hs13`** · The generator tests E̅ > 1, Sₘₐₓ and Hmax ≤ Hrem on the synthesised ηᴳ as written to
  `DHG_<n>.Elev`, which keeps content below 1/32 Hz (a median 1.5 % of the variance, up to
  8.9 %; a mean of up to 0.07 m: the focused groups of narrow GEEs spread down to 0 Hz). OpenFAST
  zeroes everything outside WvLowCOff–WvHiCOff (1/32–17/32 Hz, `SeaState.dat`), the mean
  included, so its `Wave1Elv1` is ηᴳ band-passed (correlation 1.0000, no lag or change in the
  band), and that is what `PostOFastCalibration` measures. E = H₁₃²/16 is not spectral: H₁₃ is
  the mean of the `round(n/3)` highest zero down-crossing waves above 0.05·4σ. Without the slow
  part, small flank oscillations cross zero and pass the filter (130 of 200 LEH DHGs gain waves,
  median 9 → 10), and with about 10 waves one more can take a 4th, much smaller wave into the
  average (DHG 66: 10 → 11 waves, H₁₃ 8.22 → 6.94 m, E̅ 1.143 → 0.814). On the LEH set of
  2026-12-17 E̅ post/generator has median 0.985, 5 % quantile 0.776; 6 DHGs (#31, 66, 73, 124,
  138, 167) fall below 1 after passing E̅ > 1 in the generator. Band-passing the `.Elev` files
  reproduces the post E̅ of all 200. The post value is the one comparable with the CWEs (also
  measured on `Wave1Elv1`, methodology §2.2). Accepted (author, 2026-12-17). Fixes considered:
  band-pass ηᴳ to [1/Tₑ, 1/Tᶜᵘᵗ] in the generator before the conditions and the writing (the
  filter then needs its copy in `DHGFunctions.jl`); an energy measure less sensitive to the wave
  count on short records (m₀, or H₁₃ from a fixed number of waves). *(2026-12-17)*
