# WAVEGEM methodology log

Methodological decisions and changes: how the physics and the statistics are done, and why.
Coding, data-layout, database and workflow decisions are in `decisions.md`; bugs and open
loose ends in `issues.md`; the order of work in `plan.md`.

Each entry states the decision, then the problem it answers, the evidence, the reasoning,
what it changes downstream and what is still open. Entries are grouped by topic, newest
first within a topic. A decision that replaces an earlier one says so, and the earlier entry
is kept, marked as superseded, so the reasoning trail stays readable. Entries carried over
from `decisions.md` on 2026-12-13 keep their original, shorter form.

Created 2026-12-13.

---

## 1. Extreme responses: thresholds, peak distributions, return periods

### 1.1 The extreme-response threshold is the empirical 99th percentile of the peaks over rms, for every CET *(2026-12-13)*

**Decision.** For all three critical event types (MaxFair, MaxPitch, MaxHeave) the threshold
that selects the extremes, and with them the CWEs, is the empirical 99th percentile of the
normalised peaks over the rms threshold (`thr_source = "Empirical"` in `CETS`,
`func/cet.jl`). The parametric fit of each CET (`peak_fit`: Weibull for tension, Rayleigh
exceedance for pitch and heave, §1.2) is still computed and stored in `thres_peaks_dist`
next to the empirical row, and `Np_diff` in `ext_resp_stats` counts the peaks between the
two 99th percentiles. Supersedes §1.5 (Rayleigh threshold for pitch and heave, same day) and
the earlier Weibull threshold of every CET.

**Problem.** The threshold had been the 99th percentile of a 2-parameter Weibull fitted to
the peaks over rms. The fit was meant to give a smooth, comparable threshold across cases,
and a distribution for later return-period work. On the rerun campaign the fit misses the
empirical 99th percentile, and not by the same amount in every case.

**Evidence.** Fairlead tension, FOWT 1, the 7 calibration cases (20 × 8192 s each, after the
2026-12-11 rerun):

| Case | Empirical y₉₉ | Weibull y₉₉ | Empirical [kN] | Weibull [kN] | Weibull k | `Np_diff` | peaks above Weibull 99th |
|---|---|---|---|---|---|---|---|
| LAE | 0.467 | 0.476 | 1014.4 | 1020.6 | 1.156 | 15 | 228 |
| LAF | 0.601 | 0.599 | 1142.8 | 1141.4 | 1.099 | 4 | 228 |
| LCF | 0.446 | 0.425 | 959.4 | 945.4 | 1.096 | 65 | 289 |
| LCG | 0.606 | 0.557 | 1087.3 | 1054.1 | 1.050 | 78 | 292 |
| LCH | 0.787 | 0.705 | 1234.5 | 1177.8 | 1.018 | 80 | 283 |
| LEG | 0.694 | 0.659 | 1107.0 | 1084.2 | 0.974 | 36 | 215 |
| LEH | 0.874 | 0.836 | 1249.1 | 1223.8 | 0.953 | 35 | 210 |

(y = peak/rms − 1; the kN values are (y + 1)·rms.) From LCF on the Weibull 99th percentile
lies below the empirical one, by up to 0.08 in y (LCH, 4.6 % in tension), and the shape k
falls below 1 for the Tp = 12 s cases: the upper tail is heavier than any 2-parameter Weibull
anchored at the rms describes. For pitch and heave (LAE pilot) the Weibull overestimated the
99th percentile by ≈ 5 % and the Rayleigh exceedance underestimated it by ≈ 2.5 % (§1.2).

**Reasoning.**
1. *Accuracy.* With ~17,000–24,000 peaks per case the empirical 99th percentile is a
   precise estimate of the quantile it names; a parametric 99th percentile is only as good as
   the family, and no 2-parameter family tried fits all cases at that level.
2. *Return periods do not need a fitted threshold.* In the peaks-over-threshold framework
   the threshold u is only the level that is conditioned on; the probability of being above
   it comes from counting (§1.6). A fitted peak distribution would matter only to extrapolate
   the rate of peaks below the threshold or to smooth it between cases, and neither is needed.
3. *Cross-case comparability is kept.* The empirical threshold is still defined by a
   probability (1 % of the peaks over rms), the same in every case; what differs between
   cases is the rate of CWEs, which is stored (`rcwe`).
4. *An argument for the DHGs.* That standard 2-parameter families do not hold at the 99th
   percentile, in cases with 20 × 8192 s of simulation, illustrates how much long simulation
   a parametric description of these heavy-tailed responses needs, and still fails; the
   extreme tail itself (the CWE maxima, 100–200 per case) is less constrained still. This
   supports the cost argument for the DHGs, with the caveat in §1.6.

**Note on the number of CWEs.** Moving to the empirical threshold does *not* give more CWEs in
general: by construction exactly 1 % of the peaks lie above it, while the Weibull 99th
percentile, lying below the empirical one from LCF on, let 1.2–1.4 % through (e.g. LCH: about
202 peaks against 283). Only LAE gains slightly. For pitch and heave (LAE) the empirical
threshold lies between the Rayleigh one (lower) and the Weibull one (higher). The CWE
counts after the rerun are to be recorded in `plan.md`.

**Consequences.** `BatchPostOFast` must be rerun for the 7 cases (it replaces each run's
extremes and the threshold rows), and `Events.jl` then builds the CWEs from the new extremes.
`thres_peaks_dist` keeps both rows per CET; `ext_resp_stats.thr_source` reads `Empirical`.

**Open.** Threshold-sensitivity checks before the tail modelling: mean residual life and
parameter stability of a GPD above u, and the sensitivity of the tail to the percentile
(97.5, 99, 99.5). See also the separation of close CWE peaks in §1.6.

### 1.2 Distributions fitted to the peaks over rms: Weibull for tension, Rayleigh exceedance for pitch and heave *(2026-12-13)*

**Decision.** Each CET has a `peak_fit`, the family fitted to its normalised peaks over rms,
y = (x − μ)/ref − 1 ≥ 0, and stored (parameters, AIC, NMSE) in `thres_peaks_dist`:
the 2-parameter Weibull for fairlead tension, and for pitch and heave the Rayleigh exceedance
(`RayleighExceedance`, `func/peak_dist.jl`):

S(y) = exp(−((y − ℓ)² − ℓ²)/(2σ²)),  f(y) = (y − ℓ)/σ² · S(y),  y ≥ 0,  ℓ ≤ 0,

with location ℓ and scale σ fitted by maximum likelihood, stored as par1 = ℓ and par2 = σ in
the units of y. It is a Rayleigh distribution of the peaks above a location ℓ, conditioned on
exceeding the threshold. It is not `Distributions.Rayleigh`, whose density is zero at the
threshold while the peaks are densest there. Since §1.1 these fits are descriptive; they no
longer set the threshold.

**Evidence (LAE pilot, runs 1–20).** Models fitted to the same samples `BatchPostOFast` builds
(counts and the stored Weibull AIC reproduced): the Weibull, a truncated Normal and the
Rayleigh exceedance (location and scale fitted), and, with no fitted parameter, the Normal,
Rayleigh and Rice distributions of the process itself (its mean m, std s and bandwidth ε from
the counts of maxima and zero up-crossings). y₉₉, and AIC relative to the Weibull:

| CET | Empirical | Weibull | Trunc. Normal | Rayleigh exc. | Normal (m, s) | Rice (m, s, ε) |
|---|---|---|---|---|---|---|
| MaxFair | 0.467 | 0.476 | 0.454 (+105) | 0.452 (+90) | 0.343 (+2561) | 0.359 (+1875) |
| MaxPitch | 2.672 | 2.813 | 2.603 (−44) | 2.605 (−47) | 1.950 (+1098) | 2.176 (+229) |
| MaxHeave | 2.989 | 3.122 | 2.922 (−41) | 2.924 (−42) | 1.950 (+2428) | 2.195 (+876) |

**Reasoning.**
- *Tension.* Fairlead tension is not demeaned and its rms is close to its mean (691 against
  683 kN, std 90 kN), so the cut is at the mean + 0.07 std: the sample is essentially the
  peaks above the mean, the "top half". But not of the process's own Normal, which gives
  y₉₉ = 0.343 against 0.467: the tail is much heavier (skewness 0.56, excess kurtosis 1.3 in
  run 1). A truncated Normal fits only when centred at 509 kN with std 165 kN, i.e. as the tail
  of a different, wider Normal. On LAE the Weibull fits best (KS distance 0.011 against 0.02);
  on the steeper cases it falls short at the 99th percentile (§1.1).
- *Pitch and heave* (cut at μ + 1 std). The fitted truncated Normal and Rayleigh exceedance
  are practically the same model above the cut: both have a Gaussian-type tail, the Rayleigh
  exceedance exactly C·exp(−(x − ℓ)²/2σ²), the truncated Normal with an extra slowly varying
  factor. The data cannot separate them (AIC 3 apart, y₉₉ 2.603 against 2.605). The Rayleigh
  is preferred on physical grounds: it is the distribution of the *peaks* of a narrow-band
  process, while the Normal describes the *values* of a process (its peaks follow the Rice
  distribution, Normal only in the broad-band limit). Heave is narrow-band (ε ≈ 0.45 from the
  counts), pitch moderately broad (ε ≈ 0.80); both carry a lightly damped resonance
  (T₀ʰ = 17.4 s, T₀ᵖ = 26.3 s) on the wave-frequency motion, and the Rice fit for pitch falls
  back to the Rayleigh in the upper tail.
- *Non-Gaussianity.* With the process's own m and s, every Gaussian-process model
  underestimates y₉₉ by 25–35 %. The fitted scale is 1.3–1.6 times the process std
  (pitch 0.74° against 0.58°; heave 0.22 m against 0.13 m): it absorbs a non-Gaussian
  contribution, most likely the second-order difference-frequency forcing of the resonant
  motions, quadratic in the wave envelope (heave skewness 0.34 and excess kurtosis 0.55,
  pitch 0.20 and 0.48, run 1). The fitted parameters are therefore empirical: inside the
  data the model works, beyond it there is no physical reason to trust its tail.

**Open.** Physically based families for non-Gaussian responses, for the tail modelling:
the Hermite-transformed Rayleigh (Winterstein; the cubic transformation from skewness and
kurtosis, which `resp_stats` already stores), a 3-parameter Weibull with free location (the
current Weibull on y is a 3-parameter Weibull in x with its location fixed at the threshold),
and a GPD above a high threshold. Repeat the comparison on the 7 cases, judged on the upper
tail (y₉₉.₉, exceedance plots) rather than on AIC, which the peaks near the threshold
dominate. Script: `sandbox/peak_fits.jl`; the 2026-12-13 table is in `plan.md`, step F.

### 1.3 Only the upper tail of pitch and heave is used *(2026-12-13)*

**Decision.** MaxPitch and MaxHeave take the peaks of x − μ (positive excursions). Negative
extremes are not a CET for now; separate MinPitch and MinHeave CETs are pinned in `plan.md` as
a future consideration. Pooling |x − μ| was considered and rejected.

**Why both signs matter in principle.** Each direction belongs to a different limit state:
pitch both ways for fore-aft tower-base bending and nacelle accelerations; heave downward for
the air gap, upward for the fairlead geometry and line slack.

**Evidence (LAE).** The two tails are strongly asymmetric. y₉₉ upper/lower: pitch 2.67/2.04,
heave 2.99/1.96; record extremes in units of the rms: +5.4/−4.0 (pitch), +5.9/−4.4 (heave).
The lower tail behaves like a Gaussian process (heave: fitted ℓ ≈ 0, σ ≈ 0.92 of the rms, close
to the process's own Rayleigh), the non-Gaussian part is in the upper tail, in line with the
positive skewness. Pooling |x − μ| gives a mixture (y₉₉ 2.42 pitch, 2.61 heave) whose extremes
would be ≈ 88–96 % positive, with a worse fit.

**Reasoning.** The papers focus on mooring tension; the motions are kept minimal. Separate
Min CETs, if added, give one clean tail each and direction-specific return periods; the
registry needs no schema change for them. The author's hypothesis, to be shown: extreme maxima
and minima belong to the same CWE in the vast majority of cases (the CWE de-duplication keeps
one event per wave group), in which case the Max CETs alone suffice.

### 1.4 Two normalisations of the response peaks, both intended *(2026-12-13; stated by the author)*

The threshold statistics of `BatchPostOFast` normalise the peaks over the rms by the rms
((peak − μ)/rms − 1), and its databases store the 99th-percentile threshold in that form.
The extreme peaks (above the threshold) are later normalised by Fᵢʳᵉᶠ, the initial
mooring-line pre-tension (`RefVar` = `WAVEGEM.Fᵢʳᵉᶠ` in `CleanDatasets`, `StatsERGEEs`). The
99th threshold can be expressed with either. They are not in conflict: the rms normalisation
serves the threshold statistics, the pre-tension the description of the extremes.

### 1.5 *Superseded by §1.1:* the threshold of pitch and heave is the 99th percentile of a fitted Rayleigh exceedance *(2026-12-13)*

Briefly in force on 2026-12-13, after the LAE pilot showed the Weibull overestimating the
99th percentile of pitch and heave by ≈ 5 %: thresholds 2.134° and 0.654 m (Weibull 2.255°,
0.680 m), 79 and 99 CWEs (Weibull 47 and 67). It was chosen for cross-case comparability and
return periods; §1.1 shows that neither needs a fitted threshold.

### 1.6 Return periods: counted CWE rate × conditional tail *(2026-12-13; framework agreed, not implemented)*

**Question.** If the threshold is not taken from a fitted distribution, how is the probability
of the modelled tail (later from the DHGs) defined, given the probability of the sea state?

**Framework** (peaks over threshold). For a sea state s and threshold u:
1. λᵤ(s): the rate of independent events above u. In the data, `rcwe` = N_cwe/(N_r·L_r), a
   count over the simulated time (the stored product r₀·P₉₉·C_cwe reduces to it). Its
   uncertainty is roughly Poisson: ≈ ±14 % for 200 CWEs.
2. Ḡ(x | s) = P(X > x | X > u): the conditional tail of the CWE response maxima (a GPD, or a
   left-truncated GEV, fitted to the CWE responses).
3. The rate of exceeding any level x: ν(x | s) = λᵤ(s)·Ḡ(x | s).
4. The largest response in a sea state of duration T: P(M ≤ x | s) = exp(−ν(x | s)·T).
5. Long-term: ν(x) = ∫ ν(x | s) f(s) ds over the joint distribution of Hₛ and Tₚ; the return
   level x_R solves ν(x_R)·R = 1 (or, for design, the short-term extreme distribution at
   contour sea states, IFORM).

The threshold u only needs λᵤ to be counted at the same u; it can be chosen in any way, and
the empirical percentile is the usual practice in POT analysis.

**Role of the DHGs.** The DHGs are conditional on a critical event by construction: their tail
estimates Ḡ(x | s), not unconditional probabilities. Hence (a) compare on the same footing:
the DHGs whose maximum exceeds u, fitted as the CWEs are; (b) the occurrence rate λᵤ(s) always
comes from the long runs, never from the DHG efficiency p, which says how many generated
trains qualify, not how often such events occur at sea; (c) if the generator does not produce
events with their natural relative frequencies, Ḡ from the DHGs must be reweighted (the
importance-sampling analogy). A reviewer will raise the circularity (the DHGs are calibrated on
the same CWEs): the defence is hold-out validation, calibrating on 10 realisations and comparing
with the CWE tail of the other 10.

**Checks on the current data (MaxFair, Weibull-threshold extremes, 2026-12-13).**
- *Poisson arrivals.* The variance-to-mean ratio of the CWE counts per run is 0.39–0.89 in the
  7 cases, never above 1: no clustering between CWEs, so the Poisson assumption is safe (if
  anything conservative on the variance).
- *Close peaks.* 3–19 consecutive pairs of CWE response peaks per case (of 86–186) are less than
  one surge period (102.4 s) apart, the closest 5.1 s (LAE). The de-duplication works per wave
  event (the CWE lower bound), so one long response event can occasionally count twice. For the
  tail fit and λᵤ a minimum separation of about T₀ₛ between independent peaks may be needed.

### 1.7 Pitch and heave are taken about their case mean in the threshold statistics; fairlead tension is not *(2026-12-11; from `decisions.md`)*

For `demean = true` in `CETS` (MaxPitch, MaxHeave), μ = mean of the case's response after the
transient clip, the reference is rms(x − μ), the peaks are those above μ + rms, the normalised
peaks are (peak − μ)/rms − 1 and the threshold is X₉₉ = μ + (X̅₉₉ + 1)·rms; the extremes stay in
absolute units. μ is stored in the `resp_mean` column of `thres_peaks_dist` (NULL for MaxFair;
`init_ref` keeps its meaning, the tension reference). — The mean of the tension is the load
level the extremes are about; for the motions it is a static offset (initial pitch of another
FOWT, set-down from the mooring weight) or a wave-induced mean, which would inflate the rms: on
LAE runs 1–3 the heave mean is +0.136 m against std 0.13 m. Every CET stays on the rms
threshold, since no comparison between CETs is needed. *(`func/cet.jl`, `BatchPostOFast.jl`)*

---

## 2. Sea states and the input to the models

### 2.1 OceanWave3D runs carry a standing long wave of the domain *(2026-12-13; data caveat)*

A narrow line at 0.0099–0.0106 Hz (T ≈ 95–101 s), the same in every case, in the OW3D
nonlinear elevation and its 2nd− component: most likely free long waves from the linear wave
generation, trapped by relaxation zones too short for a ≈ 3 km wavelength (f = c/2L with
L ≈ 1540 m ≈ domain minus one zone). rms 2.4–5.8 cm, 13–23 % of the `minus_2nd` variance.
Methodological consequences: none for OpenFAST (its input is `lin`, band-passed above
0.031 Hz; the closeness of the period to the surge period, 102.4 s, is a coincidence);
negligible for the short waves and the group-forming interactions (long-wave current
≤ 0.03 m/s: Doppler shift ≤ 0.25 % of ω, ≤ 0.5 % of c_g); `minus_2nd` is not a clean measure of
the bound set-down, and nonlinear spectra show a spike at q = f/fₚ ≈ 0.08–0.12. Avoiding it
needs absorption of the long waves (zones of 1–2 long wavelengths, or long-wave damping) or
generation with the bound second-order components; a longer domain alone only lowers its
frequency. Details and the confirmation checks: `issues.md`, "Simulation artifacts".

### 2.2 OpenFAST gets the linear (1st-order) elevation only *(2026-12-11; from `decisions.md`)*

OpenFAST treats the input as 1st order and adds its own 2nd-order waves; a nonlinear input
would add energy and not be physical. Calibration runs use `ofpipe full … --gamma 3.3` (the
old runs' γ; ofpipe's default is the DNV γ). Caveat for the write-up: the CWE is identified on
the first-order sea the model saw (`Wave1Elev1`, the band-passed `lin`) but described with the
OW3D nonlinear sea, which the FOWT did not experience (OpenFAST adds its own 2nd order).

### 2.3 Reference JONSWAP for normalisation = the fit to the `Wave1Elev1` (linear) spectrum *(2026-12-09/10; from `decisions.md`)*

Read from `inp_sea_state` in `OFastResp_<case>.db`; it normalises both the nonlinear and the
linear elevations. — More physically consistent than the nominal or per-run spectrum and avoids
refitting. Uses the fitted Hm0 and γ (not nominal γ = 3.3), one reference per case (all 20 runs
joined). The same Hₛᴸ is the threshold for wave runs and Tₚᴸ is the SIWEH window.
*(2026-12-09; `read_sea_state` in `SQLiteQuery.jl`, `Events.jl`)*
**The GEE parameters are normalised by the same reference** (Hm0 and Tp of `Wave1Elev1`), not
by the per-run `sim_pars` of `Decomposition.jl` (4·std of the run's nonlinear elevation and
the peak of that run's spectrum). — Consistent with the CWE parameters, one reference per
case. Only the normalised outputs change (`GEE_norm_pars`, `G_pars`; checked on LEH run 1:
`GEE_pars` identical, t̅ and T̅ ×0.969, A̅ ×1.013, Ω ×1.032), and with them, once rerun, the
statistics and the coefficients hard-coded in `DHGen_IO.jl`. *(2026-12-10; `BatchERGEEs.jl`)*

### 2.4 Generation cut-off *(2026-12-09; from `decisions.md`)*

The 7 existing cases (LAE, LAF, LCF, LCG, LCH, LEG, LEH) used fcut = 17/32 Hz; new cases use
fcut = 5·fₚ (= 5/Tₚ) together with the DNV γ. Controlled by `fgamma` (now in `WAVEGEM.jl`).
**`fcoff = true`** (fixed cut-off fcut = 1/Tₑ + 1/2) for the calibration cases. — Gives
tstart = 340 s, matching the stored `Full.Elev`; `fcoff = false` would give 400 s and misalign
the records. *(2026-12-09; `src/WAVEGEM.jl`)*

### 2.5 Groupiness descriptors *(2026-12-09; from `decisions.md`)*

Goda run-length GF for sea states (√p ≈ 0.37 benchmark at Hs), Goda's Qp and spectral
bandwidth ν = √(m₀m₂/m₁² − 1) stored in `inp_sea_state`; for events, the SIWEH-based
GF = σ(E)/Ē with a Bartlett window of length Tₚ. Qp/ν are computed over f ≤ fcut, without the
f = 0 bin. — A per-event Goda GF is meaningless with so few runs per event.
*(`wave_theory.jl`: `goda_groupiness`, `goda_peakedness`, `spectral_bandwidth`, `siweh*`)*

---

## 3. Critical wave events (CWEs)

### 3.1 CWE boundaries use a frequency band, not the zero crossings of ωᴴ *(2026-12-09; from `decisions.md`)*

An event extends while |ωᴴ/ω̄ − 1| ≤ α, i.e. 0 < ωᴴ < 2ω̄, with **α = 1**. ω̄ is the record mean
of ωᴴ. — The old rule (ωᴴ ≤ 0) made some CWEs too long. α = 1 keeps the old lower bound and
applies the same distance above ω̄, so it is easy to explain as a change to the existing method.
It also supports the resonance hypothesis: median core duration is 108 s, close to the surge
natural period of ~103 s (the old rule gave 152 s). The distribution of ω̃ (phase-regression
slope) confirms α = 1 is wide enough that real carrier variation never sets a boundary; it
checks α but does not choose it. Full notes:
`Marine_Structures/Part_II/Supplementary/CWE_boundaries_frequency_band.md`.
*(`src/func/event_proc.jl`: `in_freq_band`, `cwe_bounds`, `instant_freq`)*

### 3.2 The CWE boundary rule is applied to the linear (1st-order) elevation *(2026-12-09; from `decisions.md`)*

Bound harmonics push the nonlinear ωᴴ up at steep crests. Applied consistently in Events,
Decomposition, TemporalProcess, ReEventAlt, BatchReEvent, PostOpenFast, BatchPostOFast and
ExtremeWaveStats.

### 3.3 The time of a stored CWE is relative to the extreme response: t = 0 at the response peak *(2026-12-10; from `decisions.md`)*

`Events.jl` stores `tOG[lb:ub] .- tᵢ[evID]` in `time_histories.time` (absolute time = `time` +
the extreme's `t`); its own calculations still use the window time from 0. ERGEEs uses the time
as stored, so the GEE centre times `tᶜ`, `etaG` and `ReFoGWs` are on this axis. — ERGEEs used
to put t = 0 at the event's highest crest, and `BatchReEvent` corrected that afterwards by
snapping to the zero-crossing wave nearest the response peak; the response instant itself is
the physically relevant origin and needs no correction. ERGEEs refuses time that does not
satisfy t[1] < 0 < t[end], so databases from before this change fail instead of being misread.

### 3.4 Incomplete events are skipped *(2026-12-09; from `decisions.md`)*

Events go to the `skipped` table (not `time_histories`/`params_*`) when (a) there are fewer than
two zero down-crossings (`fnowave`: not a complete wave), or (b) the CWE window reaches the start
or end of the record (`ftrunc`). Folders and plots are still created for skipped events. —
Incomplete events taint the statistics; truncated windows produced NaN steepness (11 events
across the 7 cases).

### 3.5 Event descriptors *(2026-12-09; from `decisions.md`)*

- **κₘₐₓ (local steepness) uses the 1st-order ωᴴ** at the envelope maximum. — The nonlinear ωᴴ
  is inflated at crests and κ ∝ ω², which gave `Smax_nrm` up to ~9. Applies in
  `spectral_parameters` (keyword `η¹`) and `spec_pars_NW_norm`.
- **Wave runs per event: `N_high`, `N_runs`, `j_max`** (threshold = `Hs_ref`, no separate `Hc`
  column). — Mean run length is derivable; `Hc` would duplicate `Hs_ref`.
- **`dt_crest` = time of the max-wave crest − time of the response peak.** — Helps separate
  wave-driven from resonance-driven extremes. On its own a small lag is ambiguous; read it with
  Hmax/Hs, `j_max`, `GF_siweh`. A SIWEH-maximum lag was suggested as a better resonance marker
  (not implemented).

---

## 4. Envelope regression (ERGEEs) and reconstruction

### 4.1 Band-confined regression; passes treated apart *(2026-12-12; from `decisions.md`)*

Envelope peaks of both passes, the fit objective, NMSEᵤ and the Hilbert-angle fit (Ω, ϕ̃) are
confined to the band; the padding is used only for the Hilbert transform and the low-pass
filter. The 2nd pass serves the reconstruction (WaveGEn's first purpose); the DHG framework uses
the 1st pass only, and the statistics treat each pass on its own, so the all-GEEs set (pass 12,
`P12`) is dropped from the statistics (the reconstruction from all GEEs, `ReFoGWs`, stays); N in
the paper is the 1st-pass count. The normalisations by the hyper-group duration ΔT_HG (t̅ᶜ_ev,
T̅_ev, Δt̅ᶜ_ev) are dropped from the code and the paper; ΔT_HG itself stays where `DHGenerator`
sets the length of a generated train. The pass of each GEE comes from `ergees_event`, which
carries it through the `Tcut` filter of the joint fit (BatchReEvent's after-the-fact guess fails
when a 1st-pass GEE is dropped). Database layout of these results: `decisions.md`, Database.

---

## 5. DHG model

### 5.1 The DHG parameter model of `DHGenerator.jl` replaces the design-wave model of `DWGenerator.jl` *(2026-12-10; from `decisions.md`)*

`DWGenerator.jl` was deleted: nothing included it and its helper functions were older copies of
those in `DHGFunctions.jl`. Its only unique content was the earlier model (input case
Hₛ = 7 m, Tₚ = 12 s): intervals Δtᶜᵣ ~ LogNormal(−0.666, 0.414), Ω ~ LogNormal(0.078, 0.088),
phase rate β̇ ~ Normal(−50.005, 9.945), A̅ given t̅ᶜᵣ Weibull with hard-coded interpolants, and T̅ᵣ
given A̅ LogNormal with μ and σ cubic in A̅ (current model: Weibull, Gamma, InverseGaussian; see
`DHGen_IO.jl`). The full file is in commit `0553b1c`: `git show 0553b1c:src/DWGenerator.jl`.
