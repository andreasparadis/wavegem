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

**Addition *(2026-12-14)*: band timing against the surge natural period, after the rerun.**

*What the T₀ˢ link is (stated by the author).* The correlation with fractions of a natural
period was made for the peak intervals, against the pitch natural period T₀ᵖ (the group-level
period of MaxFair, `func/cet.jl`). Relating the event duration to the surge natural period T₀ˢ
was a design means rather than a hypothesis: to set the duration of the DHGs so that a surge
resonance can develop and be observed. The "supports the resonance hypothesis" above should be
read in that sense.

*Evidence (MaxFair, FOWT 1, the 7 calibration cases, 950 CWEs; `t_lb`, `t_ub` of
`time_histories`, t = 0 at the response peak; T₀ˢ = 102.4 s).* Every band holds the response
peak.

| Case | Tₚ [s] | N | lead / T₀ˢ median (IQR) | duration / T₀ˢ median | lead / duration median |
|---|---|---|---|---|---|
| LAE | 8 | 113 | 0.52 (0.38–0.72) | 1.04 | 0.56 |
| LAF | 8 | 105 | 0.60 (0.44–1.06) | 1.53 | 0.52 |
| LCF | 10 | 166 | 0.34 (0.22–0.54) | 0.76 | 0.49 |
| LCG | 10 | 149 | 0.35 (0.22–0.61) | 0.91 | 0.50 |
| LCH | 10 | 146 | 0.38 (0.21–0.59) | 1.07 | 0.43 |
| LEG | 12 | 135 | 0.29 (0.18–0.54) | 0.76 | 0.45 |
| LEH | 12 | 136 | 0.34 (0.21–0.51) | 0.80 | 0.46 |
| All | | 950 | 0.39 (0.24–0.63) | 0.91 | 0.48 |

(Lead = −t_lb, the time from the start of the band to the response peak.)

- The duration is close to T₀ˢ in the median (0.91 T₀ˢ, as the 108 s of the old rule), but
  broad: 0.5–1.5 T₀ˢ holds 63 % of the events, 21 % last 1.5 T₀ˢ or more. A DHG length of about
  T₀ˢ covers the median CWE, not the long ones.
- The lead time has no preferred fraction of T₀ˢ: < 0.25: 28 %, 0.25–0.5: 34 %, 0.5–1: 28 %,
  ≥ 1: 10 %; its histogram is flat from ≈ 0.1 to 0.35 T₀ˢ and decays slowly beyond.
- The response peak sits near the middle of the band (lead / duration median 0.48; lead and the
  time after the peak are unrelated, r = 0.11), slightly later at Tₚ = 8 s (0.52–0.56) than at
  Tₚ = 12 s (0.45–0.46). A purely resonant build-up would put the peak towards the end of the
  group.
- The bands get shorter in seconds as Tₚ grows (lead ≈ 0.5–0.6 T₀ˢ at Tₚ = 8 s, ≈ 0.3–0.35 T₀ˢ
  at 10–12 s), the opposite of scaling with the wave-group length, and longer with Hₛ at fixed
  Tₚ (LCF → LCG → LCH: duration 0.76 → 0.91 → 1.07 T₀ˢ).

*Open.* An untested reading: at Tₚ = 8 s the tension extremes are more resonance-driven
(longer events, peak later in the group), at Tₚ = 12 s more wave-frequency driven; to test per
event with `dt_crest` and `Hmax/Hs` (`params_lin`). Scaling with T₀ˢ itself cannot be shown on
these cases, which all share T₀ˢ (FOWT 1): it needs FOWT 2. The peak intervals against
fractions of T₀ᵖ are to be checked on the new GEEs (`gee_pars`, Δtᶜ normalised by T₀ᵖ).

*CWEs against all wave events (LEH, 2026-12-14; `sandbox/random_window_control.jl`).* Of the
3973 bands the rule finds in the 20 runs, the 136 CWE bands have a median duration of 82 s
(10–90th percentile 44–164 s); the others 25 s (6.5–80 s), or 39 s counting only those at
least as long as the shortest CWE (16.8 s). Only 9 % of the other bands are as long as the
median CWE. Extreme fairlead tension selects the longest coherent wave groups of the sea
state, the strongest evidence so far that group length, not only wave height, matters to the
extreme response. Whether this is surge resonance, or just more large waves in a longer
group, is open: see §4.2 and the plan for the tests.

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

### 3.6 What drives the extreme fairlead tension: slow surge and the timing of the critical group *(2026-12-14; analysis, open)*

**Question.** The core hypothesis of the work is resonance: the extreme response depends not
only on wave height but on the spacing of the wave groups and on the point of the surge
oscillation cycle at which the critical group meets the structure.

**What the event duration can and cannot say (the author's caveat).** CWEs are much longer
than ordinary wave sequences (§3.1, addition of 2026-12-14: median 82 s against 25 s on LEH),
but the duration before the response peak does not point to resonance by itself. With ζ ≈ 2 %
the surge oscillation builds up over 1/(ζω₀) ≈ 800 s, about 8 periods, so a band starting a
median 0.39 T₀ˢ before the peak can at most push an existing oscillation, not build one; a
quarter period before the peak would be the ideal single push (positive work while the
velocity has the sign of the force, ending at the maximum offset), but the lead times show no
cluster there, and the band is set by the carrier phase, not by the forcing. A longer sequence
also simply holds more large waves. The claim the data support is: critical wave groups belong
to longer coherent sequences of wave groups. Whether length matters beyond the height of the
largest wave is a separate test (over all bands, does duration predict holding a CWE once Hmax
is known).

**Evidence: the slow part of the extreme tension (test 1; the 7 calibration cases, FOWT 1).**
FAIRTEN2 is split with zero-phase Butterworth filters into LF < 0.025 Hz (surge resonance at
0.0098 Hz and slow drift), 0.025–0.05 Hz (pitch, 0.038 Hz) and WF > 0.05 Hz (wave frequency and
heave, 0.058 Hz); at each peak the excess over the mean is split into the three parts. Shares
of the summed excess at the CWE peaks:

| Case | Tₚ [s] | CWEs | LF | Pitch band | WF | r(ΔT, LF) | r(ΔT, WF) | Surge X: percentile, X/σ | Ẋ/σ median |
|---|---|---|---|---|---|---|---|---|---|
| LAE | 8 | 113 | 0.63 | 0.02 | 0.35 | 0.71 | 0.62 | 99.2, 2.33 | 0.71 |
| LAF | 8 | 105 | 0.57 | 0.02 | 0.41 | 0.81 | 0.75 | 99.1, 2.28 | 0.83 |
| LCF | 10 | 171 | 0.30 | 0.01 | 0.69 | 0.32 | 0.77 | 96.2, 1.79 | 0.55 |
| LCG | 10 | 152 | 0.24 | 0.01 | 0.75 | 0.49 | 0.81 | 96.3, 1.75 | 0.52 |
| LCH | 10 | 148 | 0.24 | 0.01 | 0.75 | 0.49 | 0.79 | 97.6, 1.94 | 0.58 |
| LEG | 12 | 135 | 0.12 | 0.03 | 0.85 | 0.37 | 0.91 | 89.2, 1.22 | 0.24 |
| LEH | 12 | 137 | 0.11 | 0.03 | 0.86 | 0.41 | 0.89 | 92.0, 1.41 | 0.25 |

(X, Ẋ: slow surge displacement and velocity, low-passed at 0.025 Hz, at the CWE peaks.)

- The share of the slow surge falls with Tₚ: about 60 % at 8 s, where it also explains the peak
  height better than the wave-frequency part; about 25 % at 10 s; about 11 % at 12 s. The short
  waves load the mooring little at wave frequency, so slow drift carries the extreme; this
  agrees with the longer CWEs and later peaks of the Tₚ = 8 s cases (§3.1).
- The slow part is positive at every CWE peak at Tₚ = 8 and 10 s (130–131 of 135–137 at 12 s),
  and its share is about flat across peak levels within each case (from the median wave-cycle
  peak to the top 0.1 %): where resonance matters, it matters throughout the upper tail.
- On LEH, where it is smallest, the slow part at the CWE peaks is still high for itself: median
  1.6 of its std (49 kN), the 93rd percentile of its distribution. About 75 kN is 0.7 of the
  wave-frequency std, which changes the exceedance probability a lot in a steep tail.
- Extremes occur near the maximum downwave surge excursion, slightly before it: displacement at
  the 89th–99th percentile, velocity still positive, about 10–17° of phase before the turning
  point if the slow surge is taken as narrow-band. (Positive surge assumed to load FAIRTEN2;
  the signs of the slow tension and displacement agree.)
- Pitch contributes 1–3 %.

**Reading.** Resonance is the main mechanism at Tₚ = 8 s, a contribution at 10 s and secondary
at 12 s. What matters is the state of the surge oscillation when the critical group arrives,
not how long the band lasted before the peak.

**Open.** (2) Whether the critical group does positive work on the surge motion before the
peak (drift force ∝ u² times the surge velocity), CWEs against the duration-matched controls;
`TemporalProcess.jl` holds an earlier start on this (Hilbert phases of surge, velocity and
acceleration against η and the tension; loops set to one run and event). (3) A resonant
forcing index, the response of the surge oscillator at the peak to u² of the whole record
before it, against Hmax/Hₛ as an explanation of the peak height. Consequences for the DHGs
(the author, 2026-12-14): a generated DHG is not a single dominant group hitting the FOWT at
rest. It usually holds seven GEEs, about half of them before the dominant group, and OpenFAST
adds its own 2nd-order waves, so a low-frequency sea is present from the start. Earlier
results showed the DHGs only slightly less effective at Tₚ = 8 s. A dedicated driver group at
the start of a DHG is therefore not the only route, nor one an independent user of the
generator could justify for another FOWT without the analysis above.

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

**Addition *(2026-12-14; reasoning stated by the author)*: the 1st-pass GEEs are those of the
joint fit, not of a 1st-pass-only regression.**

*Decision.* The 1st-pass GEEs used by the DHG framework (and stored with `pass = 1` in
`gee_pars`, `gee_pars_dim`) are the 1st-pass GEEs as re-fitted jointly with the 2nd pass
(`ergees_event`, the second call of `regress_gauss_fun`), not the result of the 1st-pass
regression alone. NMSEᵤ₁ₚ is the envelope error of these GEEs without the 2nd-pass ones.

*Problem.* Without the 2nd-pass GEEs the jointly fitted 1st pass leaves gaps in the envelope,
which a 1st-pass-only fit would partly fill: NMSEᵤ₁ₚ is a pessimistic measure of the best fit
the 1st pass alone could reach (LEH median 0.124 against 0.059 with all GEEs).

*Reasoning.* A better envelope fit is not the goal; the parameters of the main wave groups
are. Fitted alone, a 1st-pass GEE has to cover its own group and a smaller neighbouring one:
its width stretches and its centre shifts, so A, T and tᶜ describe two distinct groups (a big
and a small) as one, in most events. In the joint fit the 2nd-pass GEEs take the small groups
and each 1st-pass GEE keeps the shape of its own group, which is what the statistics of A, T
and Δtᶜ, and the DHGs generated from them, should describe. Removing the 2nd-pass GEEs then
removes smaller wave groups that are expected not to affect the response significantly.

*Evidence (LEH, 136 events; `plan.md`, phase 3 item 0, step H).* At the main envelope peak the
jointly fitted 1st-pass GEEs err as little as all GEEs (median +2.7 % against +3.2 %; 119 of
136 events within 10 %): the 2nd pass corrects the flanks of the band, not the main group.
NMSEᵤ₁ₚ hardly follows the peak error (r = 0.25); its residual is mostly the small groups on
the flanks, so it overstates the loss that matters for the response.

*Open.* That the small groups do not matter for the response is a hypothesis. Extreme fairlead
tension comes with surge resonance (T₀ˢ ≈ 103 s), which the slow-drift forcing drives through
the sequence of groups, so a small group beside a large one could still contribute even if
its wave-frequency load is small. Test: the OpenFAST responses to ReFoGWs (all GEEs) and to
ReFoGWs_P1 (1st pass) of the same CWEs; if the extreme tension and its timing agree, the
hypothesis holds.

*Proxy check without OpenFAST (LEH, 2026-12-14; `sandbox/nmse_checks.jl`).* In Newman's
approximation the slow-drift force goes with the squared envelope, F ∝ u². Two measures over
the band, of the 1st-pass GEEs against the envelope: (a) the drift impulse, ∫G₁ₚ² dt / ∫u² dt;
(b) the response at the response peak (t = 0) of a surge oscillator (T₀ˢ = 102.4 s, ζ = 2 %)
driven by that force, x(0) ∝ ∫_{t<0} F(t) e^{ζω₀t} sin(−ω_d t) dt, which weights the forcing
by its timing (a group half a surge period before the peak works against the motion).

- (a) The small groups carry little of the forcing: ratio median 0.986, 10–90th percentile
  0.913–1.05 (all GEEs 1.04: the overlap overshoot, as at the main peak).
- (b) Unbiased but spread: median 0.999, IQR 0.905–1.05, 10–90th 0.82–1.16; 22 of 136 events
  off by more than 20 % (worst ≈ 0.42–0.56). Independent of ζ between 1 and 5 % (decay time
  ≈ 800 s against bands of minutes). Barely predicted by NMSEᵤ₁ₚ (r = 0.26) or by the
  main-peak error (r = 0.38): in EV_16_2 the peak is exact, NMSEᵤ₁ₚ 0.25, x(0) ratio 0.49.

So the hypothesis holds for the total forcing and for most events in its timing, not for all:
in about one event in six the dropped groups (or a missed main peak) change the late surge
forcing by more than 20 %. Limitation: the band starts only a median 35 s (90th percentile
74 s) before the response peak, about a third of a surge period, so the proxy sees only the
last part of the forcing cycle; motion built up before the band is outside both the envelope
and the GEEs. The events off by more than 20 % with a well-fitted peak (EV_16_2, EV_11_3,
EV_7_4, EV_17_1) are the first cases for the OpenFAST comparison.

*OpenFAST test (the 7 calibration cases, 950 events, 2026-12-15; `PostSetsCalibration`,
`SetsSummary.paired_recon`, tables `paired_recon.csv`, `paired_summary.csv` in
`TotStats/1_OC4Semi/PostSetsCalibration/P1/`).* Each event was run in OpenFAST with ReFoGWs
(all GEEs) and with ReFoGWs_P1 (1st pass only), and the peak fairlead tension over the whole
run compared (F_max, `decisions.md`).

| Case | n | F_P1/F_all median (10–90th) | \|F_P1/F_all − 1\| > 0.2 | r(F_P1, F_all) | F_P1/F_cwe median | F_all/F_cwe median |
|---|---|---|---|---|---|---|
| LAE | 113 | 0.977 (0.938–1.000) | 0 | 0.970 | 0.931 | 0.956 |
| LAF | 105 | 0.961 (0.907–0.997) | 0 | 0.964 | 0.925 | 0.963 |
| LCF | 166 | 0.991 (0.947–1.003) | 0 | 0.970 | 0.909 | 0.930 |
| LCG | 149 | 0.987 (0.930–1.009) | 1 | 0.942 | 0.915 | 0.933 |
| LCH | 146 | 0.982 (0.920–1.004) | 0 | 0.965 | 0.889 | 0.919 |
| LEG | 135 | 0.992 (0.945–1.010) | 0 | 0.966 | 0.933 | 0.950 |
| LEH | 136 | 0.993 (0.943–1.009) | 1 | 0.958 | 0.933 | 0.951 |
| All | 950 | 0.986 (0.930–1.005) | 2 | 0.975 | 0.920 | 0.940 |

- *Peak height.* Dropping the 2nd-pass GEEs lowers the peak tension by 1.4 % in the median;
  32 of 950 events change by more than 10 %, 2 by more than 20 %. In 156 events the 1st-pass
  reconstruction gives the larger peak. The loss is largest at Tₚ = 8 s (LAE, LAF: medians
  0.977, 0.961), where the slow surge carries most of the extreme (§3.6), and smallest at
  Tₚ = 12 s (0.992, 0.993).
- *Peak time.* Both reconstructions share the time axis of the event. In 845 events the two
  peaks come within 0.5 s of each other; in 100 they are more than 3 s apart (90th percentile
  of |Δt| ≈ 7.5 s, about one wave period): the peak moves to a neighbouring wave, and the
  ratio is then lower (median 0.959 against 0.987).
- *The proxy did not single out the events that differ.* Of the four LEH events with the
  largest proxy error, EV_16_2 (proxy ratio 0.49) responds almost identically to both
  reconstructions (0.988), as do EV_11_3 (0.970) and EV_17_1 (0.921). EV_7_4 is the largest
  difference of all 950, but the other way round: F_P1 = 1473 kN, F_all = 1119 kN, F_cwe =
  1446 kN, so the 1st pass alone rebuilds the CWE response and the 2nd-pass groups reduce it.
  The response depends on more than the squared envelope before the peak.

*Reading.* The hypothesis holds for the response: the 2nd-pass groups, the smaller groups on
the flanks of the band, change the extreme tension little, and the 1st-pass GEEs carry what
makes it extreme. This supports building the DHGs from the 1st pass only. Both
reconstructions, however, fall short of the CWE's own peak by 6–8 % in the median (§5.4);
the 2nd pass accounts for only about 2 points of that.

### 4.2 Peak intervals and the pitch natural period: open *(2026-12-14)*

**Question.** The intervals Δtᶜ between consecutive GEE centres of the 1st pass are normalised
by the pitch natural period T₀ᵖ (the group-level period of MaxFair, `func/cet.jl`;
`Delta_t_c_d` in `peak_intervals`), on the hypothesis that they relate to fractions of it.
`StatsERGEEs` fits a 2-component Gaussian mixture to Δtᶜ/T₀ᵖ (`gmm_cluster`,
`mixture_dist_fit`); the author reads its components as two physical modes driving the
distribution.

**Evidence (after the rerun; T₀ᵖ = 26.25 s).** LEH, 1st pass, 629 intervals: 10/25/50/75/90th
percentiles 0.35, 0.45, 0.57, 0.75, 0.95 T₀ᵖ, range 0.29–1.9. The distribution starts sharply
at 0.287 T₀ᵖ, which is the minimum peak distance of the peak detection (`MinPeakDist` = 4Tᵢ =
7.53 s), peaks broadly at ≈ 0.45–0.55 T₀ᵖ and decays slowly; there is no cluster at 0.25, 0.5
or 1 T₀ᵖ. Across the finished cases the median is the same in seconds: LCG 15.0 s, LCH 15.1,
LEG 14.9, LEH 15.0 (IQR ≈ 11.5–20 s in each), i.e. 0.57 T₀ᵖ, while Δtᶜ/Tₚ falls from 1.5
(Tₚ = 10 s) to 1.25 (Tₚ = 12 s).

**Reading.** The spacing does not scale with Tₚ, as envelope peaks of seas with a similar
spectral shape would. A length fixed in seconds has two candidates: T₀ᵖ (the same for all
cases; the selection of extreme responses could favour groups about half a pitch period
apart), or the scales of the method, which are also the same in all calibration cases because
fcut = 17/32 Hz is fixed: `MinPeakDist`, the envelope low-pass at fcut/2 and the bounds of the
GEE widths. The median is ≈ 2 × `MinPeakDist`, and a minimum-distance rule on a bumpy envelope
produces spacings tied to that distance.

**Open.** New FOWTs cannot separate the two (T₀ᵖ = 26.9 s for FOWT 2, 26.1 s for FOWT 3, 28.3 s
for FOWT 4). Tests: (1) the sensitivity of Δtᶜ, and of the two mixture components, to
`MinPeakDist`; (2) a control on windows of the linear record that are not CWEs, to see
whether the selection of extreme responses changes the spacing at all.

**Control (test 2, LEH, 2026-12-14; `sandbox/random_window_control.jl`).** Wave events that
are not CWEs, built with the rule of `Events.jl` and overlapping no CWE band, one per CWE with a
duration within ±10 % (the number of GEEs follows the duration), regressed with the same
settings. The 1st-pass intervals are the same: median 15.0 s (CWE) against 14.8 s (control),
quartiles 0.448–0.752 against 0.426–0.728 T₀ᵖ, same histogram and floor, KS D = 0.045
(p ≈ 0.54, optimistic since intervals within an event are not independent). The two mixture
components appear in both, at the same places and weights (means 0.51, 0.85 T₀ᵖ, weights
0.67, 0.33, against 0.49, 0.80 and 0.65, 0.35). So the selection of extreme responses does
not shape the spacing of the GEEs within an event: it is a property of the wave groups of the
sea state or of the method (test 1 separates the two), not of the FOWT's pitch response. The
two mixture components, if physical, describe the sea, not the selection. Two differences
remain: the CWEs are fitted better at the same duration (NMSEᵤ median 0.059 against 0.094),
and they are much longer than ordinary wave events (§3.1, addition of 2026-12-14).

**`MinPeakDist` sensitivity (test 1, LEH, 2026-12-14; `sandbox/minpeakdist_sensitivity.jl`).**
`ergees_event` rerun with `MinPeakDist` = 2Tᵢ, 4Tᵢ (current; reproduces the stored intervals),
6Tᵢ. Median Δtᶜ 14.1, 15.0, 18.5 s. Lowering the floor to 2Tᵢ adds ≈ 9 % of intervals in
0.15–0.29 T₀ᵖ, with no pile-up at the new floor, and leaves the rest of the distribution and
the mixture components nearly unchanged (means 0.49, 0.79 against 0.51, 0.85 T₀ᵖ); 6Tᵢ cuts
into the distribution and shifts everything. So the spacing is the envelope's, not the
setting's, and with the control, a property of the wave groups of the sea state. The current
4Tᵢ trims its short end slightly. Still open: why the spacing is the same in seconds at
Tₚ = 10 and 12 s; the fixed envelope low-pass (fcut/2) and GEE width bounds are untested.

**Two modes or one skewed distribution (LEH, 1st pass, 2026-12-14).** A 2-component Gaussian
mixture fitted to one right-skewed distribution returns a narrow main component and a wide
tail component of about a third of the weight, the pattern seen at every setting. Compared on
the same intervals (4Tᵢ), the mixture (5 parameters) has a log-likelihood of 57.5, a LogNormal
(2) 75.0, a Gamma shifted to the floor (2) 94.4 (BIC −82.8, −137.0, −175.8; the same order at
2Tᵢ). Single skewed distributions fit better outright, so on LEH the data do not support two
physical modes. To be repeated on the pooled clean data (`StatsERGEEs` pools the cases after
`CleanDatasets`), although the medians, equal in seconds in every case, make modes created by
pooling unlikely. If it holds, a shifted Gamma is a simpler interval model for the DHGs.

**The interval fits of `StatsERGEEs` *(2026-12-15; author's choices in the refactor)*.**
- *Shift at the floor.* Δt̅ᶜ and Δt̅ᶜ_d are fitted above the shortest interval the peak detection
  allows, MinPeakDist/Tₚ and MinPeakDist/T₀ᵖ (MinPeakDist = 4Tᵢ; for the pool, the smallest of
  its cases: Δt̅ᶜ's floor differs with Tₚ), the same floor `CleanDatasets` applies; the shift
  is stored with the fit. Before, the pooled fits were shifted by floor(min, 3) of the sample
  (≈ the floor, but a property of the sample), the per-case fits not at all, and `HyperGroup`
  added back 4Tᶜᵘᵗ/T₀ₚ. The high regime of the mixture (`Dtcd_2`) keeps floor(min, 3): it has
  no physical floor.
- *One mixture split.* The regimes of the 2-component Gaussian mixture are the sets without
  the ambiguous band (`gmm_cluster`, option 0: below x_crit − σ₁/2 and above x_crit + σ₂/2), for
  a case as for the pool; the per-case branch used the hard assignment before.
- *The comparison on every dataset.* Besides the mixture (now stored: `mixtures`) and the
  Weibull above the floor, Δt̅ᶜ_d is fitted with a Gamma and a LogNormal above the floor
  (`Dtcd_gamma`, `Dtcd_lognormal`), all on the same sample, so their AIC and BIC compare
  directly (a shift does not change the likelihood). The test above is then repeated on each
  case and the pool once the clean data exist; `HyperGroup` still uses the Weibull (`Dtcd`).
- *Student-t of t̅ᶜ_d.* The old fit could return its start values (`decisions.md`, Numerics);
  stored t̅ᶜ_d fits before 2026-12-15 may be the start (0.183, 2.918) and not the optimum.

---

## 5. DHG model

### 5.4 The reconstructions fall short of the response to the CWE *(2026-12-15; analysis, open)*

**Question.** How close is the response to a reconstructed event to the response to the CWE
it rebuilds, and how close is the distribution of the reconstruction responses of a case to
that of its CWE peaks?

**Evidence (the 7 calibration cases, 950 events; `PostSetsCalibration`).**
- *Event by event* (§4.1 table): F_P1/F_cwe has median 0.920 (10/25/75/90th percentiles 0.787,
  0.845, 0.984, 1.034), F_all/F_cwe median 0.940 (0.803, 0.876, 1.005, 1.058). 181 of 950
  ReFoGWs_P1 runs and 251 ReFoGWs runs reach or exceed the CWE peak. The shortfall is similar
  across Tₚ (P1 medians 0.889–0.933; the lowest, LCH, at Tₚ = 10 s), so it does not follow the
  share of the slow surge in the extreme, which falls from about 60 % at Tₚ = 8 s to 11 % at
  12 s (§3.6).
- *Per case, against the GEV of all CWE peaks* (`StatsERGEEs`, per case; reruns of
  2026-12-15 after the fix of §5.3):

  | Case | ΔQ₂ P1 [%] | ΔQ₂ all [%] | Δμ P1 [%] | Δμ all [%] | ΔF_NW [%] |
  |---|---|---|---|---|---|
  | LAE | −14.3 | −7.1 | −20.4 | −13.8 | −19.6 |
  | LAF | −9.9 | −1.3 | −14.8 | −6.3 | −14.8 |
  | LCF | −20.0 | −15.7 | −26.3 | −22.2 | −13.0 |
  | LCG | −16.5 | −10.6 | −21.4 | −15.7 | −18.3 |
  | LCH | −17.3 | −12.4 | −22.1 | −17.6 | −16.0 |
  | LEG | −8.7 | −5.8 | −14.2 | −11.0 | +17.0 |
  | LEH | −7.1 | −4.9 | −11.7 | −9.4 | +10.7 |

  The set's median lies below that of the long runs in every case, least at Tₚ = 12 s and in
  LAF, most at Tₚ = 10 s (LCF, LCH). The 2nd pass closes 2.2–8.7 points of ΔQ₂. Against the
  first, kept-only reference the ΔQ₂ were 4–10 points more negative (P1 −12.7 to −24.8 %,
  all −9.9 to −20.7 %). The NewWave falls below the median of the CWE peaks by 13–20 % at
  Tₚ = 8–10 s and lies above it at Tₚ = 12 s. Of the trains, EL₀ = 37–58 % (ReFoGWs_P1)
  and 43–70 % (ReFoGWs) exceed the threshold of the long runs.

**Possible causes, not tested.**
1. The reconstruction starts from rest, so any surge motion built up before the band is
   missing (§3.6, §4.1: the band starts a median 0.39 T₀ˢ before the peak). Against it: the
   shortfall does not grow with the share of the slow surge. For it: longer bands lose less
   (Spearman ρ of the band duration ΔTₑᵥ with F_P1/F_cwe +0.15 to +0.31 per case, +0.21
   pooled), as expected if more of the build-up lies inside the band; a longer band also
   holds more groups, so this is not conclusive.
2. The reconstruction rebuilds the envelope and carrier of the band, not the exact linear
   record: the time NMSE of the elevation (`recon_stats`) is not zero, and the wave-frequency
   peak, which dominates at Tₚ = 10–12 s (§3.6), is sensitive to the shape of the largest wave.
   Checked *(2026-12-15; 950 events, `recon_stats` of `ReEvent_<case>.db`, `cwe_pars`,
   `params_lin`, and Hmax of the `Wave1Elev1` of each reconstruction run)*: it explains little.
   - Spearman ρ with F_P1/F_cwe, per case (pooled): time NMSE −0.08 to −0.31 (−0.19), spectral
     NMSE −0.02 to −0.32 (−0.16), envelope NMSEᵤ₁ₚ 0.00 to −0.23 (−0.12), Hmax of the
     reconstruction over Hmax of the CWE +0.09 to +0.30 (+0.22). For ReFoGWs similar or weaker
     (NMSEᵤ −0.01 pooled).
   - The reconstructions are close: time NMSE median 0.056 (P1; 10–90th 0.032–0.108) and 0.038
     (all GEEs; 0.022–0.074); Hmax ratio median 0.995 (P1; 0.919–1.058) and 1.008 (all GEEs;
     0.959–1.060).
   - Near-exact reconstructions still fall short: ReFoGWs with time NMSE ≤ 0.02 (58 events)
     F_all/F_cwe median 0.960 (10–90th 0.795–1.081); ≤ 0.05 (674 events) 0.950; Hmax within
     2 % of the CWE's (378 events) 0.939.

   So a sharper envelope (a higher cut-off of the ERGEEs low-pass) would make the
   reconstructions closer to the record but would not remove most of the shortfall. Script:
   `sandbox/recon_shortfall_checks.jl` (reads `paired_recon.csv` of `PostSetsCalibration`).
3. Selection: the CWEs are the extremes of the long runs, so their peaks include the
   favourable part of the scatter of the response to a given wave group, and a
   reconstruction of the same group regresses towards the mean. Checked *(2026-12-15)*: the
   shortfall grows with the CWE peak within every case, but weakly (r(F_cwe, F_P1/F_cwe) =
   −0.11 to −0.28; pooled over the cases on the standardised F_cwe −0.18, ReFoGWs −0.13).
   F_P1/F_cwe in the lowest third of the CWE peaks of a case has median 0.912–0.949, in the
   highest third 0.855–0.919. So selection explains part of it; a shortfall of 5–9 % remains
   for the lowest CWE peaks of each case, which selection does not explain.

**Consequences.** The event condition of `CleanDatasets` (§5.2) compares F_rec with the
threshold of the long runs, so this shortfall decides a large part of which events stay.
The DHGs, built from the 1st-pass statistics, will be compared with the same long-run GEV;
a shortfall of the same size there would partly be this effect, not the generator's.

**Reading *(2026-12-15)*.** Neither reconstruction error (cause 2) nor selection (cause 3)
accounts for most of the shortfall; each explains a part. A shortfall of about 4–6 % remains
for events that are reconstructed almost exactly and are not among the highest CWE peaks,
which points to what the reconstruction leaves out: the state of the FOWT when the band
starts (cause 1). The author keeps the low-pass of ERGEEs and the margin of the event
condition as they are (§5.2).

**Open.** Test cause 1: a reconstruction preceded by the linear record of the 1–2 surge
periods before the band, or the surge displacement and velocity of the long run at the start
of the band against F_rec/F_cwe.

### 5.3 The responses to input wave trains are normalised by the equivalent JONSWAP, and compared per case *(2026-12-14)*

**Decision.** The wave parameters of each input wave train (DHGs, ReFoGWs, ReFoGWs_P1) are
normalised by the equivalent JONSWAP of the case, as the CWE parameters are in `Events.jl`
(`spectral_parameters`): the reference sea state is Hm0, Tp and the fitted γ of `Wave1Elev1`
(`inp_sea_state`, §2.3), E̅ = (H₁/₃²/16)/(Hₛᴿ²/16), S̅ₘₐₓ = Sₘₐₓ/(κₚHₛᴿ/2). The NewWave is no longer a
normaliser; it stays as one reference train per case (the `newwave` table), built from the same
reference and from the number and length of the long runs of the case (`ext_resp_stats`: 20
runs for calibration, 5 for validation, instead of 20 × 8192 s for every case). The threshold
F̅ⁱ₉₉ₜₕ is the empirical 99th percentile of `ext_resp_stats` (§1.1), not the hard-coded values of
an old exponential fit. Each set is compared with the GEV of the CWE peaks of its own case
(the per-case fit of `StatsERGEEs`, read, not refitted), not with a pooled fit.

**Problem.** The NewWave reference was rebuilt inside `spec_pars_NW_norm` for every train, on the
train's own frequency grid, so its energy depended on the record length. The DHGs all have the
same length, so their reference was constant per case; the reconstructions do not, so their
normalised energies mixed references.

**Evidence (archived LEH outputs, 2026-12-14).** Per train, F̅ᵢ, Hmax, H₁/₃ and Tₚ are identical.
DHGs (both sets): new E̅ = 0.9921 × old for every train, so the power law F̅ᵢ = aE̅₁ᵇ keeps b (0.958
unscreened, 0.903 screened) and a changes by the factor (0.782 → 0.790, 0.827 → 0.833).
ReFoGWs: new/old E̅ ranges over 0.99–2.95 between trains; b = 0.470 → 0.422, a = 1.116 → 0.940.
The GEV fits are unchanged (they use F̅ᵢ only). The 1st-order S̅ₘₐₓ changes by a constant factor
(2.90); the stored nonlinear S̅ₘₐₓ of the old DHG rows predated the κₘₐₓ fix of §3.5.

**Reasoning (author).** One reference for the CWEs and every set of trains, independent of the
train; the NewWave is a design-wave comparison, needed once per case. The GEV of the extreme
response changes from case to case, and a pooled GEV hides that, so the comparisons with the
long runs are made per case.

**Consequences.** E̅₉₉ₜₕ (`E1_power_law`) is now on the JONSWAP scale; `DHGenerator` still screens
with the NewWave normalisation and the hard-coded `case_E̅₉₉ₜₕ` of `DHGen_IO.jl` (issues.md): the
two must be brought together before a new screened set is generated. The power-law
coefficients of the reconstructions change; those of the DHGs only in a.

**Addition *(2026-12-15; author's decision, implemented the same day)*: the long-run reference
is the GEV of all CWE peaks of the case.** The per-case GEV that the sets are compared with must be
fitted to all CWEs, not to the events kept by the event condition of `CleanDatasets` (§5.2).
The target the DHGs are meant to reproduce is the tail of the extreme responses of the sea
state (§1.6, Ḡ(x | s) from the CWE responses), whatever the reconstruction of each event
achieves. From the first run of the event condition until the fix, the GEV was fitted to the
kept CWEs, whose median peak is 3.9–10.6 % above that of all CWEs (LAE 0.811 against 0.763,
LCH 1.305 against 1.180, LEH 1.276 against 1.228); the GEE statistics stay on the kept events.
`BatchStatsERGEEs` now fits the F̅ⁱ GEV to `read_cwe_peaks` (every `Fmoor` row) and
`PostOFastCalibration` draws its empirical curves from the same sample. Effect on the fit
(pass 1, computed before the reruns): μ from 0.776 to 0.731 (LAE), 1.071 to 0.973 (LAF), 0.654
to 0.623 (LCF), 0.943 to 0.889 (LCG), 1.212 to 1.129 (LCH), 0.899 to 0.871 (LEG), 1.231 to
1.165 (LEH); the 99th percentile moves both ways (LAF 2.23 to 3.31, LEG 3.06 to 2.99), since
the larger sample changes the fitted shape ξ.

**Open.** The Tz of the NewWave (issues.md: m₂ ≈ 0.043ωₚ²m₀ gives Tz ≈ 4.8Tₚ, the spectrum 0.785Tₚ),
which sets Nwaves and the NewWave height. The window of F_max (§5.2) and the samples skipped
before it (0 in the calibration chain, 511 in the validation chain).

### 5.2 The datasets are conditioned per event on the response to their reconstruction, then per GEE *(2026-12-14; implemented, event condition not yet run)*

**Decision.** Before the statistics, the events of each case are kept or dropped as a whole,
and the GEEs and intervals go with their event. The event condition comes from the OpenFAST
run of the event's reconstruction from the 1st-pass GEEs (ReFoGWs_P1): an event is kept if
that run reaches the threshold of the case's extremes, F_rec ≥ (1 − margin)·threshold, with
the threshold of `ext_resp_stats` (the empirical 99th percentile of the peaks over rms, §1.1)
and `margin` a fraction to allow if too many events fall out. An event without a run is
dropped. Then, on the GEEs of the kept events, the 1.5·IQR fences on T̅_d, t̅ᶜ_d and Ωₙ (each
variable fenced on its own, the GEE kept if inside all three), and on their intervals the
floor Δt̅ᶜ ≥ 4·Tcut/Tₚ. The IQR fences on the event duration ΔT̅ₑᵥ and the number of GEEs N̅
are dropped. The 2nd pass is conditioned without the event condition (the reconstructions
are of the 1st pass).

**Problem.** Until now each dataset was cleaned on its own: the events by the IQR fences of
ΔT̅ₑᵥ and N̅, the GEEs by those of T̅_d, t̅ᶜ_d, Ωₙ, the intervals by the IQR fences and the floor
of Δt̅ᶜ, so a GEE could stay in the data of an event that was removed, and nothing checked
that an event's GEEs carry what made the response extreme. The ΔT̅ₑᵥ and N̅ fences were added
against a few far too long CWEs of an earlier boundary rule; with the band rule (§3.1) long
events are part of the signal (CWEs are long coherent sequences of groups, §3.1, §3.6), so
cutting them by spread alone removes the events of interest.

**Reasoning (author).** The DHGs are built from the statistics of the GEEs; the GEEs of an
event are only worth learning from if, put back together, they drive the structure to an
extreme. The 1st-pass reconstruction is what the DHG model represents (§4.1), so its response
is the test. The GEE fences stay: they trim regression artefacts (very wide or far off-centre
envelopes, odd carrier frequencies) and help the marginal fits and the surrogate models of
the joint distributions. The marginal fits themselves are made only in `StatsERGEEs`.

**What it changes.** `CleanDatasets` keeps every row with a `kept` flag and, per event, the
two peak tensions, their ratio and the reason (so the dropped events can be inspected), and
the pipeline order: the OpenFAST runs of ReFoGWs_P1 and their post-processing come before
`CleanDatasets` (`decisions.md`). Until they exist, `fcond = false` keeps every event, so
the only change from before is that the event fences on ΔT̅ₑᵥ and N̅ and the IQR fences on the
intervals are gone, and the GEE fences are taken over the GEEs of the kept events. With
`fcond = false` on 6 cases (LAE missing) the GEE fences keep 4525 of 5125 1st-pass GEEs and
1759 of 2124 2nd-pass ones; the floor removes no interval (`MinPeakDist` = 4Tᵢ already
separates the peaks).

**F_rec is the maximum tension over the whole reconstruction run** (`train_response`), with no
window about the time the event's peak should come and no samples skipped at the start
*(2026-12-15, author's decision)*. The reconstructions and the DHGs build up slowly from rest,
so OpenFAST has no start-up transient in the first seconds; and if another part of a
reconstruction induces a larger peak than the rebuilt event, that peak is the response of the
input and is kept. `t_Fmax` stays stored.

**First run *(2026-12-15)*.** `fcond = true`, `margin = 0`, set `refogws_p1`: 473 of 950 events
kept (LAE 56/113, LAF 59/105, LCF 62/166, LCG 79/149, LCH 62/146, LEG 76/135, LEH 79/136),
the others `below_threshold`. The kept events' reconstructions reach a median 0.983 of the
CWE peak, the dropped ones 0.860. With half the events dropped, the condition removes much
more than events whose GEEs miss what made the response extreme: since the reconstructions
fall short of the CWE by 6–8 % in the median (§5.4), an event with a CWE peak just above the
threshold is dropped unless its reconstruction loses nothing. The statistics of
`StatsERGEEs` and `HyperGroup` are now on these 473 events.

**Margin kept at 0 *(2026-12-15; author's decision)*.** A margin would only keep more data
points for the surrogate models; it is not expected to improve, and more likely lowers, the
efficiency of the DHGs, and without any condition the datasets are back to the old version.
The 1st-pass ReFoGWs_P1 retention (EL₀ 37–58 % per case) is, in the author's reading, more
uniform across the cases than the old DHG efficiencies, and if it carries over to the new DHGs the Tₚ < 12 s cases should
gain; there is no equivalent retention of the old reconstructions to compare with, so this
waits for the new DHGs. The low-pass of ERGEEs is kept as well: the shortfall of §5.4 does not
follow the reconstruction error, and a rerun of all events is costly.

**Open.**
- *Resolution of the surrogate models.* The pooled 1st-pass dataset now holds 2982 of 6118
  GEEs and 2912 of 5168 intervals (473 events). The joint PDFs of `HyperGroup` are pooled, so
  this is workable in the body; the tails (high A̅, t̅ᶜ_d near 0), which matter most for the
  DHGs, are the sparse part. Test once `HyperGroup` is on the new data: fit the surrogates on
  the kept and on all events and compare them there.
- *An alternative to dropping events* (not decided): keep all events in the statistics and
  model the probability that an event's reconstruction exceeds the threshold given its
  parameters, so the surrogates keep their resolution and the generator can still favour
  configurations that exceed.
- Whether the condition should also bound F_rec from above (the ratio is stored).

### 5.1 The DHG parameter model of `DHGenerator.jl` replaces the design-wave model of `DWGenerator.jl` *(2026-12-10; from `decisions.md`)*

`DWGenerator.jl` was deleted: nothing included it and its helper functions were older copies of
those in `DHGFunctions.jl`. Its only unique content was the earlier model (input case
Hₛ = 7 m, Tₚ = 12 s): intervals Δtᶜᵣ ~ LogNormal(−0.666, 0.414), Ω ~ LogNormal(0.078, 0.088),
phase rate β̇ ~ Normal(−50.005, 9.945), A̅ given t̅ᶜᵣ Weibull with hard-coded interpolants, and T̅ᵣ
given A̅ LogNormal with μ and σ cubic in A̅ (current model: Weibull, Gamma, InverseGaussian; see
`DHGen_IO.jl`). The full file is in commit `0553b1c`: `git show 0553b1c:src/DWGenerator.jl`.
