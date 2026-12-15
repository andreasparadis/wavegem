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
  case and the pool once the clean data exist; `DHGModel` (was `HyperGroup`) still uses the Weibull (`Dtcd`).
- *Student-t of t̅ᶜ_d.* The old fit could return its start values (`decisions.md`, Numerics);
  stored t̅ᶜ_d fits before 2026-12-15 may be the start (0.183, 2.918) and not the optimum.

---

## 5. DHG model

### 5.14 The location of the dominant group: Student-t of the dominant GEEs, fitted with the model and truncated to the realisation *(2026-12-15; replacement asked by the author; the family and the truncation as implemented, open to review)*

**Decision.** `FitDHGModel` fits t̅ᶜ_d of the dominant GEE of each event (`n = 1`, the largest
A̅; the kept rows of the pooled `CleanDsets.db`) with a location-scale Student-t by maximum
likelihood (`DHGModel.dominant_location`, ν in [0.5, 100]) and stores it in `DHGModel.db` as the
marginal `tcd_dom`. `DHGenerator` draws the centre of the dominant GEE of each DHG from it,
truncated to the realisation, |t̅| ≤ t̅ₑ/2 (unless `mpv`, which keeps the most probable t̅ᶜ_d).

**Problem.** The draw came from `t̅ᵈᵒᵐᵣ_Fit = Normal(−0.089, 0.162)`, hard-coded in `DHGen_IO.jl`:
the first `CleanDatasets.jl` (commit `0553b1c`) fitted it to the dominant GEEs of the V02
`ReEvent` databases, after removing IQR outliers twice. That is before the reruns
(decomposition, CWE band rule, empirical threshold) and before t = 0 moved from the highest
crest to the response peak (§3.3, 2026-12-10), so on another time axis than the current GEEs. No
stage fitted it any more.

**Reasoning.** The dominant GEEs are concentrated just before the response peak but have heavy
tails; a Normal fitted to all of them is too wide at the centre (σ 0.83) and one fitted after
removing outliers drops the 8 % of events whose dominant group is more than one T₀ₚ away. The
Student-t follows both, and is the family of the marginal `tcd`. With ν near 1 its tails reach
past the realisation (about 1 % of draws beyond ±4.9), hence the truncation, where a draw would
otherwise place the dominant group outside the signal.

**Evidence (P1, 451 events, 2026-12-15).** Quantiles of the data 1, 5, 25, 50, 75, 95, 99 %:
−3.80, −1.01, −0.35, −0.15, −0.05, 0.52, 2.52; 83 % before the response peak, 3.1 % with
|t̅ᶜ_d| > 3. Student-t μ −0.145, σ 0.141, ν 1.02, log-likelihood −248.5 (Normal −556.9, Laplace
−336.3). The truncated draws (t̅ₑ/2 = 4.88): −2.40, −0.90, −0.28, −0.15, −0.01, 0.60, 2.16. By
case the mean runs from −0.63 (LAE) to −0.01 (LEG); the fit pools the cases, as the other
marginals do. 22 kept events have no kept `n = 1` GEE and do not enter. Figure `tcd_dom` of
`FitDHGModel`.

**Open.** The asymmetry about the mode (heavier before the peak) that a symmetric Student-t
does not follow; whether the location should depend on the case (Tₚ) or be conditioned on the
event like the other GEE parameters.

### 5.13 The generator screens a DHG on the JONSWAP scale: Sₘₐₓ ≤ 0.5 absolute, and optionally E̅ ≥ E̅₉₉ₜₕ of the reconstructions *(2026-12-15; author's decision)*

**Decision.** `DHGenerator` normalises each generated DHG by the equivalent JONSWAP of the case
(`spectral_parameters`, as `PostOFastCalibration` and `Events` do, §5.3): E̅ = H₁/₃²/Hₛ², Hₛ the
reference Hm0 of the long runs (now read from `CalibrationData.db`, with Tp and γ; before, the
20-run medians and γ = 3.3). A DHG is kept if
- its maximum local envelope steepness, absolute, is Sₘₐₓ ≤ `Sₘₐₓˡⁱᵐ` = 0.5 (the limit of the
  `qualified` and `PB_Smax` counts of `HyperGroupsResponse.set_stats`), in place of S̅ ≤ 1, the
  steepness of the NewWave of the expected maximum height;
- with `fscreen` (the `DHGs_E99` set), E̅ ≥ E̅₉₉ₜₕ, the threshold of the power law F̅ᵢ = aE̅₁ᵇ of
  the set `e99_source` (`refogws_p1`, the 1st-pass reconstructions, until the unscreened DHG
  set has its own). Without `fscreen` there is no energy condition (the `DHGs` set).

**Problem.** The screening compared E/Eᴺᵂ with `case_E̅₉₉ₜₕ` of `DHGen_IO.jl`, from the
NewWave-normalised power law of the old DHGs, while the responses are normalised by the JONSWAP
since 2026-12-14 (§5.3): the generator and the post-processing were on different scales. On the
JONSWAP scale S̅ = Sₘₐₓ/(κₚHₛ/2) of a DHG is 2–3.5, so S̅ ≤ 1 would reject every DHG; a limit on
S̅ would also depend on the case through κₚHₛ.

**Reasoning (author).** A steepness limit is a breaking limit and should not depend on the sea
state: the absolute Sₘₐₓ. The energy threshold of the reconstructions is a starting point only;
the author may drop the energy screening altogether.

**Evidence (LEG, the direct model, 71 candidates, 2026-12-15).** E̅ 0.63–5.27 (median 1.63);
with E̅₉₉ₜₕ = 1.567 (`refogws_p1`) 40 of 71 kept. Sₘₐₓ 0.14–0.34 (median 0.21): the limit of 0.5
never binds. Thresholds of `refogws_p1` per case 1.23–1.75, of `refogws` 1.05–1.59
(`CalibrationData.db`).

**Open.** Whether the energy screening stays; if it does, the threshold of the unscreened DHG
set (`dhg`, once run through OpenFAST and `PostOFastCalibration`) in place of that of the
reconstructions, whose power law differs (b 0.25–0.86 for ReFoGWs_P1, against ≈ 0.9 for the old
DHGs). Whether a breaking limit of 0.5 is the right one for the linear input of OpenFAST.

### 5.12 Two variants of the DHG model: `binned` and `direct`, the direct one with Ωₙ conditioned on t̅ᶜ_d as well *(2026-12-15; author's decision; `direct` the default, `binned` kept to revert to)*

**Decision.** `FitDHGModel` fits the model in one of two variants (`variant`; each written to
`FitDHGModel/P<fgee>/<variant>/`, `decisions.md`), and `DHGen_IO.model_variant` chooses the one
the generator reads. The default is `direct`.
- `binned` (§5.5–5.8): the curves through the maximum-likelihood fits of equal-count bins;
  Ωₙ | T̅_d.
- `direct`: the curves fitted by maximum likelihood on all GEEs, Σᵢ log f(x₂ᵢ | x₁ᵢ), in place of
  least squares through the bin values (the bins are still fitted, for the start, the figures and
  the checks):
  - A̅ | t̅ᶜ_d: the curves of §5.6, but one second Gaussian (μ₂, T₂) shared by κ and λ, its centre
    kept in a window set by the group spacing, and its width at least the median spacing of the
    bin centres (0.24); 12 parameters (`fit_conditional_gf_ml`). The window runs from two long
    spacings to one short spacing before the main peak, (μ − 2Δ₉₀, μ − Δ₁₀), with μ the main
    peak of κ in the binned fit and Δ₁₀, Δ₉₀ the 10 and 90 % quantiles of the fitted
    Δt̅ᶜ_d marginal (`DHGModel.spacing_window`; setting `qΔ`); on P1 (−2.11, −0.52);
  - T̅_d | A̅: as binned;
  - Ωₙ | (T̅_d, t̅ᶜ_d) ~ Gamma with mean P_m(T̅_d)·g(t̅ᶜ_d) and shape P_k(T̅_d)·h(t̅ᶜ_d), P_m quadratic
    and P_k linear as in §5.8, and
    g(t) = 1 + a(t − t₀) exp(−((t − t₀)/w_g)²),  h(t) = exp(b exp(−((t − μ_h)/w_h)²));
    11 parameters (`ProductCondModel`, `fit_conditional_product`). g is odd about t₀: it raises
    the mean carrier before the dominant group and lowers it after; h sharpens the distribution
    near the peak. Both go to 1 away from the peak, where the model is Ωₙ | T̅_d again.

**Why.** §5.11 found that the chain misses the dependence of Ωₙ on t̅ᶜ_d (ρ −0.162 in the data,
0.001 in the chain), and that refits of A̅ | t̅ᶜ_d on cross-validation folds are unstable: the
second Gaussian of κ took the preceding group in some folds and a broad component near the main
peak in others, and one fold failed (`issues.md`). The author had modelled Ωₙ | t̅ᶜ_d before, with
Gamma fits per bin and Gaussian + Fourier curves, and found it hard because the asymmetry about
the peak is on both axes (mean and spread). Both factors above are one feature each, so the
model stays small; in the binned two-stage fit they would have to be fitted to bins of two
variables, so they are fitted directly. The direct fit also lets the second Gaussian of
A̅ | t̅ᶜ_d be constrained where the bins cannot constrain it.

The author's criterion: the model will be handed to designers, and researchers may refit it for
another FOWT or sea, so models of many parameters and fitting methods that need specialised
packages count against a choice. The direct fits need only Nelder–Mead (`Optim`) and the
log-densities of `Distributions`.

**Method.**
- *Ωₙ forms compared* (scratch, pooled P1, 5-fold cross-validation against Ωₙ | T̅_d), the
  held-out log-likelihood gain per GEE: h alone (8 parameters) +0.026; two Gaussians in g (11)
  +0.063; two Gaussians in g and h (14) +0.095; odd g and h (11) +0.094 ± 0.008, BIC −5788.8
  against −5271.2. The odd g with h was chosen: the gain of the 14-parameter form with 3
  parameters fewer. The data had shown before: the ratio Ω/m(T̅_d) is about +7 % at t̅ᶜ_d = −0.9
  and −6.5 % at +0.4, and its s.d. is 0.06 near the peak against 0.10–0.12 away from it; the median
  T̅_d does not change with t̅ᶜ_d.
- *Start and search.* Ωₙ: the polynomials from the binned mean–shape fit, g and h from 1 (a =
  ±0.1, b = 0.5, centres at the median of t̅ᶜ_d, widths from its interquartile range), both signs
  of a tried. A̅: the binned fit, and μ₂ started at 3 points of its window; the best kept.
  Nelder–Mead restarted until it gains less than 10⁻⁶. The parameters must be positive on a grid
  of the fitted range and at the GEEs, or the likelihood is −∞.
- *The window from the group spacing.* At first the window was set by hand, (−1.6, −0.5): the
  upper edge one main width (T ≈ 0.33) before the main peak at −0.17, to keep out the broad
  component near the main peak that the second Gaussian took in some binned folds; the lower
  edge with no rule. To carry over to another FOWT or sea it is now set from the spacing
  Δt̅ᶜ_d, a marginal the model stores anyway. Where the bump sits in terms of spacing (471 kept
  events; spacing quantiles 10/25/50/75/90 % 0.36/0.44/0.58/0.76/0.98): the GEE just before the
  dominant one has median t̅ᶜ_d −0.71 to −0.81 (dominant = nearest the response peak or largest
  A̅), the one before that −1.27 to −1.38. The bump at −1.01 lies between the two, about 1.5
  median spacings before the main peak: not "one spacing", but within the region of the GEEs
  that precede the dominant one, which the window spans.
- *Sensitivity to the window* (`DHGModel.window_sensitivity`, with `fchecks`; rows in
  `fit_metrics`): refits with each edge moved by ±0.2 (setting `δw`). All four give the same
  fit, μ₂ = −1.012, T₂ = 0.279, the log-likelihood within 10⁻¹⁴ and the curves within 10⁻⁶
  (relative), also with the upper edge at −0.32, inside the region of the broad component. On
  the full data the window does not bind; it acts on subsets (the folds below), and this check
  is of the full fit only.
- *Shared or separate second Gaussian* (A̅ | t̅ᶜ_d, two 5-fold splits, the hand-set window): with the window, separate
  bumps (14 parameters) degenerated in 5 of 10 folds (μ₂ at the window edge, T₂ from 1.0 to
  1490); shared (12) gave μ₂ = −1.00 ± 0.03 and T₂ 0.27–0.33 in all 10, and the higher held-out
  log-likelihood (0.3787 and 0.3790 against 0.3776 and 0.3762). Without the window, the
  separate bumps of the full fit also split: κ's at the preceding group, λ's at −0.57.
- Both variants checked as in §5.11 (seed 1); the checks take 315 s for `direct` (the
  cross-validation and the window refits), about 1 min for `binned`. The fit and the checks are
  the same with the hand-set and the spacing window.

**Evidence (pooled P1, 2982 GEEs).** The direct model: κ and λ share μ₂ = −1.012, T₂ = 0.279;
g: a = −0.124, t₀ = −0.319, w_g = 1.06; h: b = 1.08, μ_h = 0.098, w_h = 0.64 (the shape about 3
times larger at the peak); P_m = 1.143 − 0.387 T̅_d + 0.374 T̅_d² (binned −0.481, 0.468).

| | A̅ \| t̅ᶜ_d binned | A̅ \| t̅ᶜ_d direct | Ωₙ \| T̅_d (binned) | Ωₙ \| (T̅_d, t̅ᶜ_d) (direct) |
|---|---|---|---|---|
| Parameters | 14 | 12 | 5 | 11 |
| Log-likelihood per GEE, in-sample / CV (s.e.) | 0.382 / 0.376 (0.018) | 0.383 / 0.379 (0.018) | 0.891 / 0.887 (0.016) | 0.985 / 0.981 (0.016) |
| PIT: Anderson–Darling p | 0.030 | 0.048 | 0.001 | 0.179 |
| ρ(PIT, t̅ᶜ_d) | – | – | −0.157 (p 6·10⁻¹⁸) | −0.003 (p 0.89) |
| Coverage 10 / 50 / 90 % | 0.098 / 0.525 / 0.889 | 0.094 / 0.523 / 0.893 | 0.090 / 0.532 / 0.891 | 0.093 / 0.513 / 0.897 |
| Largest bin deviation | 0.162 | 0.143 | 0.092 | 0.112 |
| Histogram D_KL / floor | 0.131 / 0.123 | 0.130 / 0.125 | 0.138 / 0.131 | 0.137 / 0.135 |

Dependence of the chain, data [95 %] | binned | direct (bold: outside the data's interval):

| Pair | Spearman ρ | Distance correlation | MI [nats] |
|---|---|---|---|
| t̅ᶜ_d, Ωₙ | −0.162 [−0.204, −0.121] \| **0.001** \| −0.150 | 0.185 [0.159, 0.215] \| **0.033** \| 0.175 | 0.099 [0.063, 0.141] \| **0.020** \| 0.108 |
| A̅, Ωₙ | 0.011 [−0.026, 0.045] \| −0.021 \| **−0.036** | 0.169 [0.154, 0.189] \| **0.037** \| **0.076** | 0.088 [0.048, 0.126] \| **0.018** \| **0.027** |
| T̅_d, Ωₙ | −0.207 [−0.242, −0.173] \| −0.186 \| **−0.154** | 0.204 [0.173, 0.233] \| 0.184 \| **0.155** | 0.038 [0.005, 0.074] \| 0.042 \| 0.036 |

The other pairs are as in §5.11 in both variants (t̅ᶜ_d–A̅ and A̅–T̅_d inside the data's
intervals).

**Reading.**
- Ωₙ | (T̅_d, t̅ᶜ_d) removes the misfit of Ωₙ | T̅_d: the held-out log-likelihood rises by 0.094
  per GEE (6 parameters more, BIC −518), the PIT is uniform and no longer depends on t̅ᶜ_d, and the
  chain reproduces the dependence of Ωₙ on t̅ᶜ_d in all three statistics. It agrees with the phase
  model, found independently: the carrier slope is higher before the crest than after it (Ω₋ =
  1.041, Ω₊ = 0.979, §5.10), and g is above 1 before t₀ and below after.
- The chain now falls short on T̅_d–Ωₙ. A likely reason, not tested: T̅_d and t̅ᶜ_d are weakly
  dependent in the data (ρ 0.034, MI 0.063) but not in the chain (−0.010, 0.024; no model links
  them), and with t̅ᶜ_d in the Ωₙ model the T̅_d polynomial is flatter, so the part of the T̅_d–Ωₙ
  dependence that ran through t̅ᶜ_d is lost. A̅–Ωₙ is recovered only in part (distance correlation
  0.076 of 0.169).
- A̅ | t̅ᶜ_d: the direct fit gains no likelihood worth the name (+0.003 held-out, within the
  s.e.), but it is stable, and it has 2 parameters fewer. The fitted shared bump is where the
  binned κ put it (−0.94), and λ then also rises there (K₂ > 0), where the binned fit had a dip
  at −0.58.
- The histogram distances stay at their floor in both variants (§5.7): they do not separate the
  variants, though the other checks do.

**Consequences.** `direct` is the default of `FitDHGModel` and of `DHGen_IO`; `binned` is
kept and rerun with it, so the generator can go back to it by changing `model_variant`.
`DHGenerator` passes t̅ᶜ_d to the Ωₙ model (`cond_samp(m, T̅_d; x₃ = t̅ᶜ_d)`; a binned model ignores
it). `DHGModel.db`: `cond_models` gains `x3` and `fit`, and `kind` may be `product`
(`decisions.md`).

**Open.** (1) T̅_d–Ωₙ in the chain: model T̅_d | (A̅, t̅ᶜ_d), or check whether the shortfall
matters for the generated DHGs. (2) The window of μ₂ follows the group spacing (above); the
sensitivity check covers the full fit, not the cross-validation folds, where the window acts. (3) `DHGenerator` not yet run on the direct model; the figures
`Omn_Td_factors` and `Omn_Td_jpd_x3` not yet reviewed.

### 5.11 Checks of the DHG model: dependence statistics and fit metrics, stored with the model *(2026-12-15; author's decision)*

**Decision.** `FitDHGModel` stores with the model (`DHGModel.db`, `dependence` and
`fit_metrics`, `decisions.md`) the dependence statistics of the data against those of the
generator's chain, and per conditional model a set of fit metrics; all are kept, and the paper
picks the most conclusive. For the paper the proposal is Spearman ρ and the mutual information
(MI) of each pair, data with its interval against the chain with its spread, together with the
figure of the model's conditional quantiles over the bin quantiles (`<model>_jpd`); the
dependence statistics are scalars of strength, not of shape, so the figure is needed beside
them. The histogram distances of the paper (§5.7) are stored with the floor of a perfect model.

**Method** (`DHGModel.dependence_table`, `fit_checks`; seed 1; about 1 min).
- *Dependence*, for every pair of t̅ᶜ_d, A̅, T̅_d, Ωₙ: Spearman ρ, Kendall τ, the distance
  correlation (zero only under independence, so it sees non-monotone dependence) and the MI by
  the k-nearest-neighbour estimator of Kraskov et al. (2004), on ranks (no grid; the binned MI of
  `joint_pdf_hmap` depends on the bins). The data's 95 % interval by half-sampling (200
  subsamples of n/2 without replacement; the bootstrap repeats GEEs, which the nearest-neighbour
  MI reads as close neighbours: 0.28 became 1.0). The model: 200 draws of the chain t̅ᶜ_d → A̅ →
  T̅_d → Ωₙ from the data's t̅ᶜ_d, each of the data's size, mean and 2.5–97.5 %. Pairs not
  modelled directly check the chain.
- *Fit metrics*, per model, x₁ from the data so each conditional is checked alone: mean
  log-likelihood in-sample and in 5-fold cross-validation; the probability integral transform
  uᵢ = F(x₂ᵢ | x₁ᵢ), which is Uniform(0, 1) under a correct model (Anderson–Darling and KS tests),
  and its Spearman ρ with x₁ (0 if the model carries the dependence on x₁); the coverage of the
  model's 10, 50, 90 % quantiles, overall and its largest deviation over the bins; the pinball
  loss; the energy two-sample test of (x₁, x₂) against (x₁, a draw); the histogram distances of
  `generator_check` and their floor (50 draws).

**Evidence (pooled P1, 2982 GEEs).** Dependence, data [95 %] | chain [2.5–97.5 %]:

| Pair | Spearman ρ | Distance correlation | MI [nats] |
|---|---|---|---|
| t̅ᶜ_d, A̅ (modelled) | −0.093 [−0.130, −0.059] \| −0.083 [−0.112, −0.055] | 0.285 [0.268, 0.304] \| 0.293 [0.281, 0.305] | 0.283 [0.243, 0.323] \| 0.272 [0.233, 0.303] |
| A̅, T̅_d (modelled) | 0.106 [0.075, 0.144] \| 0.110 [0.070, 0.144] | 0.110 [0.088, 0.139] \| 0.114 [0.085, 0.143] | 0.031 [−0.003, 0.066] \| 0.035 [0.006, 0.066] |
| T̅_d, Ωₙ (modelled) | −0.207 [−0.242, −0.173] \| −0.186 [−0.219, −0.154] | 0.204 [0.173, 0.233] \| 0.184 [0.158, 0.213] | 0.038 [0.005, 0.074] \| 0.042 [0.016, 0.072] |
| t̅ᶜ_d, T̅_d | 0.034 [−0.003, 0.075] \| −0.009 [−0.043, 0.026] | 0.059 [0.043, 0.081] \| 0.048 [0.035, 0.066] | 0.063 [0.027, 0.100] \| 0.024 [−0.004, 0.050] |
| **t̅ᶜ_d, Ωₙ** | **−0.162 [−0.204, −0.121] \| 0.001 [−0.034, 0.032]** | **0.185 [0.159, 0.215] \| 0.033 [0.025, 0.047]** | **0.099 [0.063, 0.141] \| 0.020 [−0.006, 0.046]** |
| **A̅, Ωₙ** | 0.011 [−0.026, 0.045] \| −0.021 [−0.051, 0.011] | **0.169 [0.154, 0.189] \| 0.037 [0.023, 0.055]** | **0.088 [0.048, 0.126] \| 0.018 [−0.008, 0.043]** |

Fit metrics:

| Model | LL in-sample / CV (s.e.) | PIT: AD p, KS p | ρ(PIT, x₁) | Coverage 10/50/90 % (s.e. 0.005–0.009) | Largest bin deviation | Energy p | Histogram D_KL / floor |
|---|---|---|---|---|---|---|---|
| A̅ \| t̅ᶜ_d | 0.382 / 0.376 (0.018) | 0.030, 0.041 | −0.013 | 0.098 / 0.525 / 0.889 | 0.162 | 0.55 | 0.128 / 0.124 |
| T̅_d \| A̅ | 0.966 / 0.964 (0.010) | 0.041, 0.057 | −0.001 | 0.104 / 0.497 / 0.889 | 0.102 | 0.65 | 0.123 / 0.119 |
| Ωₙ \| T̅_d | 0.891 / 0.887 (0.016) | 0.001, 0.0004 | −0.018 | 0.090 / 0.532 / 0.891 | 0.092 | 0.83 | 0.139 / 0.133 |

**Reading.**
- The three modelled pairs are reproduced by every statistic: the chain's values lie inside the
  data's intervals. The models generalise: the held-out log-likelihood is within 0.006 of the
  in-sample one.
- **The chain misses the dependence of Ωₙ on t̅ᶜ_d and on A̅.** In the data the carrier frequency
  falls with t̅ᶜ_d (ρ −0.162): GEEs before the dominant group have a higher carrier than those
  after it. The phase model finds the same independently: a carrier slope Ω₋ = 1.041 before the
  crest and Ω₊ = 0.979 after it (§5.10). The chain passes the dependence only through T̅_d, so it
  leaves ρ at 0.001. A̅–Ωₙ is non-monotone (ρ ≈ 0, distance correlation 0.169), most likely the
  same effect seen through A̅ | t̅ᶜ_d: the large GEEs sit near the crest. The misfit of Ωₙ | T̅_d
  alone (PIT p 0.001, median coverage 0.532, 3.5 s.e. off) fits a missing conditioning variable.
- The PIT tests see small departures with 2982 GEEs (p 0.03–0.04 for the other two models); the
  coverages are within 0.035 of their targets overall. A̅ | t̅ᶜ_d deviates by up to 0.16 in one bin
  (binomial s.d. 0.03–0.05 for a bin of about 100, among 87 bin–quantile pairs).
- The histogram distances sit at their floor for all three models (§5.7): they cannot tell these
  models from perfect ones. The energy test does not reject any model (p 0.55–0.83); with x₁
  shared between the samples it has little power against a conditional misfit, so it is no
  evidence of fidelity on its own.

**Consequences.** The checks run with every `FitDHGModel` (`fchecks`). The note in §5.7 on the
paper's metrics stands; the floor is now stored next to each value.

**Open.** (1) Ωₙ conditioned on t̅ᶜ_d as well as T̅_d (or on the side of the crest), to carry the
dependence the chain misses; check against the phase slopes Ω±. *Done in the direct variant,
§5.12.* (2) The bin of A̅ | t̅ᶜ_d with the
deviation of 0.16. (3) In an earlier run with another fold split, one cross-validation fold of
A̅ | t̅ᶜ_d scored about −6 per GEE (mean −0.89 ± 1.26): an unstable refit of the two Gaussians
(`issues.md`, `fit_gauss_fourier`); across 15 folds of three other splits the second Gaussian of κ
was the preceding group at −0.94 in some and a broad component near the main peak in others.

### 5.10 ϕₙ: von Mises about one carrier through the elevation crest, its concentration falling with the distance *(2026-12-15; author's decision; supersedes the erf of §5.9)*

**Decision.** The phase of a GEE is drawn as ϕₙ | u ~ VonMises(c − 2πΩ±u, κ(|u|)), with u =
(tᶜ − tₗ)/Tₚ the distance of its centre from the elevation crest in periods (unwrapped; tₗ the
crest lag of §5.9), Ω₋ for u < 0 and Ω₊ for u > 0, and κ(d) = κ₀/(1 + (d/L)^p).
Fitted by maximum likelihood (`fit_phase_model`, `func/phase_model.jl`; `DHGModel.db`,
`phase_model`): c = 0.079 rad, Ω₋ = 1.041, Ω₊ = 0.979, κ₀ = 59.6, L = 0.291 Tₚ, p = 1.75. Every
DHG gets its own phases; near the crest they are locked to it (κ ≈ 60, circular s.d. 0.13 rad),
beyond about 4 periods nearly uniform.

**Problem.** The erf of §5.9 is deterministic: it gives every GEE of every DHG the phase of the
curve, at any distance from the crest. The data are locked to the crest only near it.

**Evidence (pooled P1, 2982 GEEs; R the mean resultant length of the residuals about a model, 1
when all lie on it).**
- *Shape near the crest* (1043 GEEs within 2 periods of the response peak): −π erf(e u) R =
  0.851; with its scale fitted, −π erf(k u), R = 0.888 at k = 2.12–2.19 (not e); a straight line
  −2πu R = 0.897, with its slope fitted 2π · 1.006. In every case the line beats erf(e u) (R
  0.881–0.924 against 0.815–0.875). Binned circular means do not flatten towards ±π: from
  u = −0.375 to −0.475 the phase still rises ≈ 0.36 rad per 0.05, the line's slope (the erf
  0.11–0.15).
- *Coherence against the distance* (line −2πu): R = 0.983 within half a period, 0.951 at 0.5–1,
  0.806 at 1–2, 0.471 at 2–4, 0.155 at 4–8, 0.101 beyond; 65 % of the GEEs are more than 2
  periods from the crest.
- *The measured Ωₙ of each GEE as its slope* does not help: −2πΩₙ wrap(u) R 0.886 against 0.896
  (better only within half a period, 0.989 against 0.983); unwrapped −2πΩₙu falls to 0.68 at 1–2
  periods and 0.26 at 2–4.
- *Model comparison* (all GEEs; k parameters):

  | Slopes | κ(\|u\|) | k | log-likelihood | AIC | BIC |
  |---|---|---|---|---|---|
  | Ω = 1 | one curve | 4 | −3813.2 | 7634.5 | 7658.5 |
  | Ω = 1 | per side | 7 | −3780.9 | 7575.7 | 7617.7 |
  | one Ω fitted (0.999) | per side | 8 | −3780.8 | 7577.6 | 7625.6 |
  | **Ω₋, Ω₊** | **one curve** | **6** | **−3703.2** | **7418.4** | **7454.4** |
  | Ω₋, Ω₊ | per side | 9 | −3693.0 | 7404.0 | 7458.0 |

  Forms of κ (Ω = 1): κ₀/(1 + (d/L)^p) AIC 7634.5; stretched exponential 7664.1; exponential
  7702.3; Gaussian 7852.0. The decay length is not constant across the cases, in Tₚ (0.57–1.09)
  or in seconds (5.7–10.3 s, exponential form).
- *Fit by bands* (`phase_bands`): R of the data against the model's A(κ) within 0.01 up to 1.5
  periods; at 1.5–3 periods the data lie below the model before the crest (0.645, 0.460 against
  0.758, 0.571) and above it after (0.814, 0.647): the coherence decays faster before the crest,
  which a κ per side describes (AIC −14, BIC +4).

**Reasoning.** ϕₙ is the phase of the carrier of a GEE at its centre, relative to a crest there
(`fcsd_wg`: η = Σ η̂ cos(−ω(t − tᶜ) + ϕₙ)). For a train with one carrier ω and a crest at tₗ,
ϕₙ = −ω(tᶜ − tₗ): the line, with slope ωₚ, is kinematics, and the fitted Ω ≈ 1 says the groups of a
CWE share one carrier, in phase with the crest. What the erf drew, the author's observation of the
phases flattening towards ±π, is the scatter growing with the distance: in the wrapped plot the
phases cannot pass ±π, and a curve drawn through a widening cloud flattens. π in −π erf is the
half-width of the wrap; e is not supported by the fit. The model keeps the observation as κ(|u|):
phase locking near the focus of the event, decorrelated groups away from it. Two slopes: the
carrier runs about 4 % above ωₚ before the crest and 2 % below after it, which is also the
dependence of Ωₙ on t̅ᶜ_d found in §5.11; a single fitted slope gains nothing (0.999).

**Consequences.** `DHGenerator` samples ϕₙ with `phase_samp` from `DHGModel.db`; its sanity check
4 draws the model's mean. The DHGs of one case now differ in their phases, and their far groups are
no longer locked to the crest. `phase_figures` (`t_phin_scat`, `phase_coherence`) replace the erf
figure of `jpd_figures`. `SetsSummary.generator_check` still draws the erf (`issues.md`).
The exploratory scripts were not kept; the model comparison can be rerun with
`fit_phase_model(...; split_Ω, split_κ)`.

**Open.** (1) A κ per side (`split_κ = true`): better by AIC, not by BIC. (2) Far after the crest
(|u| ≥ 8, 276 GEEs) R = 0.16 at a mean residual angle −1.26 rad, against 0.05 for uniform phases:
some coherence the model does not describe. (3) The physics of the two slopes, a carrier falling
through the crest, and whether Ω± and κ hold per case and per FOWT. (4) The spread of the crest lag
between events is still not sampled (§5.9). (5) Ωₙ of the GEEs is sampled from Ωₙ | T̅_d, which
does not know the side of the crest (§5.11), so the carrier of a generated GEE and the slope of
its phase are not tied together.

### 5.9 ϕₙ = −π erf(e t̅) about the elevation crest, which leads the response peak by the most probable lag *(2026-12-15; author's decision; the erf superseded the same day by §5.10, the crest lag kept)*

**Decision.** The phase model of the generator stays ϕₙ = −π erf(e t̅) (the author's model, kept
for the wave physics it suggests), but t̅ is measured from the crest of the elevation and not from
the response peak: ϕₙ = −π erf(e · wrap((tᶜ − tₗ)/Tₚ)), wrap into [−½, ½), tₗ the most probable
lag of the highest 1st-order crest behind the response peak. tₗ = −0.0557 T₀ₚ = −1.46 s (the
crest comes first), the mode of a kernel density estimate over the 473 kept events of pass 1;
median −1.50 s. It is stored in units of T₀ₚ, like t̅ᶜ_d, as `tlag` in table `mpv` of
`DHGModel.db` (`DHGModel.crest_lag`, `BatchDHGModel.jl`) and dimensionalised with T₀ₚ by
`DHGenerator`.

**Problem.** Until 2026-12-10 ERGEEs put t = 0 at the event's highest crest; since then t = 0 is
the response peak (§3.3). The erf, centred at t = 0, no longer passed through the data: the
scatter of ϕₙ against tᶜ/Tₚ was offset to the left of the curve in every period
(`figures/t_phin_scat.svg` of the first run of `BatchDHGModel`).

**Evidence (pass 1, kept events; `dt_crest` of `params_lin` in `CWEs_<case>.db`, the time of the
highest crest of the 1st-order elevation from the response peak, MaxFair).** In the two Tₚ = 8 s
cases the highest crest is often one period earlier (raw median −9.6 s), so each lag is wrapped
into [−Tₚ/2, Tₚ/2) about the response peak. R = |mean exp(i(ϕₙ − model))| over the GEEs with
|t̅ᶜ| < 2; "ϕ-fit" is the shift that maximises the agreement of the erf with ϕₙ directly.

| Case | Events | Lag, median [s] | [Tₚ] | IQR [s] | ϕ-fit shift [s] | R, no shift | R, lag | R, ϕ-fit |
|---|---|---|---|---|---|---|---|---|
| Hs5_Tp8 | 113 | −1.62 | −0.203 | 0.78 | −1.37 | 0.813 | 0.829 | 0.828 |
| Hs6_Tp8 | 105 | −1.75 | −0.215 | 0.69 | −1.30 | 0.867 | 0.832 | 0.844 |
| Hs6_Tp10 | 166 | −1.38 | −0.137 | 0.53 | −1.19 | 0.848 | 0.866 | 0.863 |
| Hs7_Tp10 | 149 | −1.38 | −0.137 | 0.33 | −1.18 | 0.819 | 0.843 | 0.840 |
| Hs8_Tp10 | 146 | −1.50 | −0.149 | 0.50 | −1.07 | 0.814 | 0.815 | 0.813 |
| Hs7_Tp12 | 135 | −1.38 | −0.115 | 0.31 | −1.24 | 0.858 | 0.874 | 0.873 |
| Hs8_Tp12 | 136 | −1.38 | −0.115 | 0.38 | −1.33 | 0.851 | 0.873 | 0.874 |
| Pooled | 473 | −1.50 (mode −1.46) | −0.137 (mode −0.130) | | | | | |

**Reasoning.** The lag measured on the elevation does as well as the shift fitted to the phases
(R within 0.01 in six cases), so the offset of the phases is the crest-to-response lag and not a
free parameter: in t̅ measured from the crest the erf holds as it did before §3.3. The lag is
nearly constant in seconds (−1.38 to −1.75 s) but not as a fraction of Tₚ (−0.115 to −0.215),
which points to the response of the structure rather than to the waves; hence T₀ₚ units. Most
probable value rather than mean: the wrapped lags have tails to ±Tₚ/2.

**Consequences.** `DHGenerator` places the crest of the generated elevation tₗ before t = 0 (the
response peak), as in the data. `jpd_figures(...; lag)` draws the shifted curve and the lag
(`t_phin_scat`, lag in Tₚ: the pooled mode −0.130); sanity check 4 of `DHGenerator` likewise.
Script: `sandbox/crest_lag.jl`.

**Open.** (1) In Hs6_Tp8 the shift lowers R (0.867 to 0.832); in the steep Tₚ = 8 s cases the
crest nearest the response peak is not always the highest. (2) The lag is one constant; its
spread between events (IQR 0.3–0.8 s) is not sampled. (3) A linear sawtooth ϕₙ = −2π Ω t̅ (Ω
≈ 0.98–1.00, with its own fitted shift) fits better than the erf (R 0.89–0.92 against 0.81–0.87);
kept as a comparison, not adopted.

### 5.8 Ωₙ | T̅_d: the mean and the shape of the Gamma as the fitted curves *(2026-12-15; author's decision)*

**Decision.** The curves of Ωₙ | T̅_d ~ Gamma(α, θ) are fitted to the mean m = αθ (quadratic in
T̅_d) and the shape α (linear) of the bin fits, instead of to α and θ (quadratic each, §5.5);
θ = m/α when evaluated (`fit_conditional(...; parametrisation = :mean_shape)`,
`func/cond_model.jl`; stored as `parametrisation` in `cond_models` of `DHGModel.db`). The same
option exists for the Weibull (mean λΓ(1 + 1/κ), shape κ); the InverseGaussian's parameters
already are its mean and shape, so T̅_d | A̅ is unchanged.

**Problem.** In a bin of 100 the maximum-likelihood α and θ are strongly anticorrelated (their
product, the sample mean, is well fixed; α is uncertain by about ±14 %). Fitted as separate
polynomials, their noise does not cancel in the product: below T̅_d ≈ 0.17 two bins (α 74,
θ 0.0148; α 80, θ 0.0137) pulled the model mean up to 1.217 in the lowest bin, against 1.118 in
the data, and widened the 10–90 % band there (`figures/Omn_Td_jpd.svg` of the first run).

**Evidence (pooled P1, 2982 GEEs; 5-fold CV, held-out log-likelihood per GEE, paired against
the natural quadratic; mean of Ωₙ of the model against the bins on all data).**

| Curves, degrees | LL | ΔLL all | ΔLL T̅_d < 0.17 (480 GEEs) | Folds positive | Mean, lowest bin (data 1.118) | RMS of the mean over the bins |
|---|---|---|---|---|---|---|
| α, θ: 2, 2 (§5.5) | 0.8563 | 0 | 0 | | 1.217 | 0.0298 |
| α, θ: 3, 3 | 0.8558 | −0.0005 ± 0.0077 | +0.015 ± 0.009 | 1 | 1.130 | 0.0235 |
| m, α: 1, 1 | 0.8872 | +0.0309 ± 0.0144 | +0.033 ± 0.006 | 5 | 1.099 | 0.0085 |
| **m, α: 2, 1** | **0.8881** | **+0.0318 ± 0.0146** | **+0.035 ± 0.006** | **5** | **1.111** | **0.0066** |
| m, α: 2, 2 | 0.8877 | +0.0315 ± 0.0134 | +0.035 ± 0.008 | 5 | 1.111 | 0.0066 |
| m, α: 3, 1 | 0.8882 | +0.0320 ± 0.0145 | +0.036 ± 0.006 | 5 | 1.115 | 0.0064 |

Fit on all data: m = 1.15839 − 0.481248 T̅_d + 0.467844 T̅_d², α = 64.1939 + 204.578 T̅_d, over
T̅_d 0.111 to 0.516.

**Reasoning.** The gain is the largest of the model changes (three times that of the two
Gaussians of §5.6) and holds in every fold and at low T̅_d. The degree hardly matters once the
mean and the shape are separated; quadratic and linear is the smallest that follows the bin
means (the linear mean is 0.02 low at the lowest bin). The mean of Ωₙ sets the carrier
frequency of a GEE, the quantity that matters most of the two; it is now fitted directly.

**Consequences.** `DHGModel.fit_models` defaults to it; `DHGenerator` reads it from
`DHGModel.db` and samples as before. The `<model>_pars` figures show the fitted curves (mean and
shape here). Script: `sandbox/cond_model_meanshape.jl`.

**Open.** A̅ | t̅ᶜ_d (Weibull) in mean and shape, with its two-Gaussian curves, was not tested.

### 5.7 The paper's JPMD metrics measure the sample size as much as the model: the text needs fixing *(2026-12-15; analysis, to fix in the paper)*

**Finding.** The four metrics of the paper's table of empirical against modelled JPMDs (D_KL,
NRMSE, Hellinger H, Log-MSE; `compare_jpmds`, called by `SetsSummary.generator_check`) are
dominated by the sampling noise of the 2-D histograms, and their values depend on how many DHGs
are generated. They cannot rank models that fit the data about equally well, and the thresholds
and claims the paper attaches to them do not hold.

**Evidence (A̅ | t̅ᶜ_d only, pooled P1 data, 2982 GEEs).** Each model draws A̅ at the empirical
t̅ᶜ_d values, so only the conditional differs; grid and metrics as in `generator_check`
(Freedman–Diaconis edges of the generated set); mean of 50 repetitions, s.d. 0.004–0.009. The
"perfect model" row is the floor: the empirical set is replaced by a draw of the same size from
the two-Gaussian model, which is then compared with that model.

| Model | Generated / empirical size | D_KL | NRMSE | H | Log-MSE |
|---|---|---|---|---|---|
| DHGen_IO coefficients (in the generator now) | 1 | 0.168 | 0.061 | 0.318 | 0.087 |
| One Gaussian, refitted | 1 | 0.135 | 0.054 | 0.294 | 0.078 |
| Gaussian + 4 Fourier, refitted | 1 | 0.124 | 0.053 | 0.285 | 0.073 |
| Two Gaussians (§5.6) | 1 | 0.131 | 0.054 | 0.291 | 0.077 |
| Perfect model (floor) | 1 | 0.125 | 0.053 | 0.281 | 0.074 |
| DHGen_IO coefficients | 20 | 0.279 | 0.037 | 0.528 | 0.168 |
| Two Gaussians | 20 | 0.258 | 0.036 | 0.504 | 0.161 |
| Perfect model (floor) | 20 | 0.260 | 0.039 | 0.495 | 0.160 |

- Every refitted model sits at the floor; the differences between them (≈ 0.01 in D_KL) are of the
  order of the spread between repetitions. The gain over the generator's present coefficients
  comes from refitting on the current data, not from the form of the model.
- With 20 times more generated DHGs, D_KL and H about double for every model, the perfect one
  included: the Freedman–Diaconis grid of the generated set gets finer, and the 2982 empirical
  GEEs spread thinner over it. A value of these metrics without the sample sizes and the grid
  says little about the model.

**To fix in the paper text.**

1. "the standard threshold for high-fidelity 2D distribution matching (D_KL < 0.30)": no such
   standard is known to us; drop it unless a source exists. Here a perfect model reaches 0.26.
2. "the joint covariance and dependence structure are faithfully preserved" does not follow from
   a histogram D_KL; state it from a direct check of the dependence (e.g. the conditional
   quantiles against the bin quantiles, as in the figure of §5.6) or drop it.
3. Report the number of generated DHGs and of empirical GEEs and how the grid is set, and give the
   floor of a perfect model next to the values, so that 0.222 or H = 0.337 can be read.
4. "H ≤ 0.337 … low" and "NRMSE … highest localized peak accuracy": H = 0.3 is moderate on its
   [0, 1] scale, and here it is mostly noise; NRMSE is a global measure over all cells, not a
   peak accuracy. Rank the JPMDs only if their differences exceed the floor's spread.
5. D_KL and Log-MSE are computed on the cells where both histograms are non-zero, renormalised
   there (`compare_jpmds`): the text should say so, since empty model cells under data are
   ignored rather than penalised.

**Open.** The same check for P(A̅, T̅_d) and P(T̅_d, Ωₙ), and for the full chain of the generator
(t̅ᶜ_d drawn from its marginal). A held-out log-likelihood, or a test with a known null
distribution, would rank the models better than histogram distances. Script:
`sandbox/metrics_A_tcd.jl`.

### 5.6 A̅ | t̅ᶜ_d: Weibull parameters on two Gaussians, the second one the preceding group *(2026-12-15; author's decision)*

**Decision.** The Weibull shape κ and scale λ of A̅ | t̅ᶜ_d are each a constant plus two
Gaussians of t̅ᶜ_d,

  Π(t) = s + K exp(−((t − μ)/T)²) + K₂ exp(−((t − μ₂)/T₂)²),  Π ∈ {κ, λ},

7 coefficients per curve, 14 in all, replacing a Gaussian + 4 Fourier terms per curve (32). They
are fitted by least squares through the Weibull MLEs of equal-count bins (§5.5): s, K, K₂
linearly, μ, T, μ₂, T₂ by Nelder–Mead with μ₂ started at every bin centre
(`fit_conditional_gf(t, A, Weibull; nf = 0, bump = true)`, `func/cond_model.jl`). Beyond the
fitted range the parameters are held (§5.5). Fourier terms and a split (two-width) Gaussian stay
options of the same function.

**Problem.** The old fit was done in two stages (Gaussian, then Fourier terms on its residual),
which biases both, and its frequencies are the strongest FFT lines of the residual, i.e. multiples
of 2π/L for the length L of the fitted range. With fixed-width bins of ≥ 100 GEEs it had 8–9 bin
values for 16 coefficients per curve (underdetermined). Its evaluation also carried a sign error
in the check (`−ϕ`) and the Fourier mean added twice (`issues.md`).

**Evidence (pooled P1, 2982 GEEs; 5-fold CV, held-out log-likelihood per GEE, paired per fold
against one symmetric Gaussian per curve; all held-out GEEs; Fourier fitted jointly).**

| Curves (κ and λ) | Coefficients | ΔLL (mean ± s.e.) | Folds positive |
|---|---|---|---|
| Gaussian + 4 Fourier (the old form) | 32 | +0.0082 ± 0.0050 | 4 of 5 |
| Split Gaussian | 10 | +0.0022 ± 0.0014 | |
| Split + 1 Fourier | 16 | +0.0117 ± 0.0030 | 5 of 5 (one +0.001) |
| **Two Gaussians** | **14** | **+0.0104 ± 0.0022** | **5 of 5** |
| Two Gaussians + 1 Fourier | 20 | +0.0180 ± 0.0030 | 5 of 5 |
| Second Gaussian in κ only | 11 | +0.0013 ± 0.0006 | |
| κ two Gaussians, λ split | 12 | +0.0047 ± 0.0023 | 4 of 5 |
| Split + second Gaussian | 16 | −0.061 ± 0.041 | unstable (−0.17 in two folds) |

Fit on all data: κ: s 2.937, K 3.988, μ −0.160, T 0.332, K₂ 0.813, μ₂ −0.943, T₂ 0.271;
λ: s 0.489, K 0.446, μ −0.341, T 0.678, K₂ −0.188, μ₂ −0.577, T₂ 0.251; fitted range
−4.757 to 4.795. The model's median and 10–90 % quantiles follow those of the bins across the
range, the plateau included. On the paper's JPMD metrics all refitted forms are equal within
noise (§5.7).

- Between about −1.1 and −0.65 T₀ᵖ both κ and λ form a plateau (κ ≈ 3.6–3.75, λ ≈ 0.62–0.69),
  with a slight dip before the main peak at −0.16. One Gaussian, or a wider left flank, cannot
  make a plateau with a dip after it. The residual of κ about one Gaussian is +0.5 to +0.65 at
  −1.10 to −0.80 (about 2.5 s.e. of a bin of 100 each), and nothing comparable on the right
  (+0.55 to +0.95: +0.01, +0.02, −0.25).
- The Fourier sums of the old form do place a maximum there (DHGen_IO coefficients: −0.92;
  refitted on current data: −0.84), so the old model did capture the preceding group. But a
  periodic sum also places maxima where the data have none, with similar amplitude: DHGen_IO κ at
  −0.34, +0.80, ±1.4–2.8 (sum within ±0.28); the refit at +0.40, +1.46, −2.04, +2.74. Its periods
  (DHGen_IO κ: 1.38, 6.22, 0.59, 0.89; refit: 4.78, 2.39, 1.20, 1.59) are the FFT lines of the
  fitted range, not a group spacing, and they differ between the two fits.

**Reasoning.** The preceding group is one-sided: GEEs about 0.8–0.9 T₀ᵖ before the dominant group
are larger and more regular than those further out, and no such effect shows after it, which is
consistent with the preceding group setting up the platform before the extreme response (§3.6).
A second Gaussian describes one bump at one place, and κ's μ₂, K₂ and T₂ are its position,
strength and width; a periodic term repeats the bump on both sides and over the whole range. A
fixed group spacing would also be blurred on the pooled data, where Tₚ/T₀ᵖ is 0.30, 0.38 or 0.46
by case (§5.5). Two Gaussians gain more than the old form with less than half its coefficients
and in every fold. Two Gaussians + 1 Fourier gains more again (+0.018), but brings back a periodic
term; it is kept as an option, not the default. λ builds the same plateau as a broad peak minus a
narrow Gaussian at −0.58, so λ is to be described by its shape, not by its component parameters.

**Consequences.** `DHGModel` fits it with `fit_conditional_gf` (`BatchDHGModel`, the values
above), and `DHGenerator` samples it with `cond_samp` from `DHGModel.db`, the parameters held at
the edges (done 2026-12-15, `decisions.md`).
Scripts: `sandbox/cond_model_gf.jl`, `sandbox/cond_model_asym.jl`; figure of the model on the
empirical JPD: `sandbox/model_on_jpd.jl`.

**Open.** The +1 Fourier variant if a further gain is wanted; whether μ₂ scales with Tₚ when
the cases are fitted apart (a test of the preceding-group reading); the same per FOWT.

### 5.5 Conditional models of the GEE parameters: equal-count bins, the parameters held at the edge of the fitted range *(2026-12-15; author's decision)*

**Decision.** The conditional models of the DHG parameter model (A̅ | t̅ᶜ_d, T̅_d | A̅, Ωₙ | T̅_d)
are fitted in bins of the conditioning variable that hold the same number of GEEs, 100 by
default (`bin_conditional`, `binning = :count`, `func/cond_model.jl`), instead of bins of fixed
(Freedman–Diaconis) width with at least 100 GEEs. The centre of a bin is the median of its
conditioning values. Beyond the fitted range (the outer bin centres) the parameters are held at
their values at the nearest end, not extrapolated, in the model checks and in the generator.
The polynomial degree is chosen per model: cubic for T̅_d | A̅, quadratic for Ωₙ | T̅_d (was
cubic; then fitted in its mean and shape, §5.8). The count, the binning and the degrees stay
options.

**Problem.** After `CleanDatasets` kept 473 of 950 events (§5.2), the pooled 1st-pass dataset
holds 2982 GEEs. Fixed-width bins put 200–290 GEEs in the centre and 20–50 in the tails, so the
rule of at least 100 per bin confined the fitted range to 66 % (t̅ᶜ_d), 88 % (A̅) and 74 % (T̅_d)
of the data, and the code dropped the last qualifying bin as well (`issues.md`). Outside the
range the polynomials were extrapolated: in the first run of `DHGModel` the check of A̅ | T̅_d
drew a Weibull shape of 7·10⁻⁵ and an infinite A̅ (`decisions.md`, Numerics), and
`DHGenerator` evaluates its polynomials at any sampled A̅ or T̅_d. The largest groups lie there,
so they cannot be excluded from the generation: every A̅ needs a T̅_d.

**Evidence (pooled P1 data, 2982 GEEs; 5-fold cross-validation, mean log-likelihood per
held-out GEE; within the range on the GEEs inside the ranges of all settings).**

| Model, binning, count, degree | Bins | Data within the range | LL within the range | LL outside: extrapolated / held |
|---|---|---|---|---|
| T̅_d \| A̅, width, ≥ 100, 3 (before) | 15 | 82 % | 0.9842 | 0.778 (32 of 538 invalid) / 0.855 |
| T̅_d \| A̅, count, 100, 3 | 29 | 96 % | 0.9850 | 0.762 / 0.770 |
| T̅_d \| A̅, count, 200, 3 | 14 | 91 % | 0.9853 | 0.794 / 0.812 |
| Ωₙ \| T̅_d, width, ≥ 100, 3 (before) | 12 | 68 % | 0.851 | −28.3 (227 of 964 invalid) / 0.932 |
| Ωₙ \| T̅_d, count, 100, 3 | 29 | 96 % | 0.843 | −6.79 / 0.875 |
| Ωₙ \| T̅_d, count, 100, 2 | 29 | 96 % | 0.854 | 0.760 / 1.000 |
| Ωₙ \| T̅_d, count, 200, 3 | 14 | 91 % | 0.857 | −34.8 / 0.967 |
| Ωₙ \| T̅_d, count, 50, 3 | 59 | 98 % | 0.771 | 0.440 / 0.817 |

(Extrapolated: the mean over the GEEs where the extrapolated parameters are valid.)

- Within the range the binning hardly changes the fit (a few thousandths of a nat per GEE);
  equal-count bins of 100 cover 96 % of the data instead of 68–82 %.
- For Ωₙ | T̅_d the degree matters more than the binning: the Gamma shape (≈ 74) is uncertain
  by about ±14 % per bin of 100, and a cubic follows that noise; 50 per bin is too few.
- Outside the range, holding the parameters at the edge describes the held-out GEEs about as
  well as the model describes those inside; extrapolating the cubic of Ωₙ | T̅_d fails even over
  the short distance beyond 96 % of the data.
- A̅ | t̅ᶜ_d (bin fits only; its parameter curves are Gaussian + Fourier): equal-count bins are
  narrow where the GEEs are dense, which is where the Weibull shape peaks: κ reaches 7.3 at
  t̅ᶜ_d ≈ −0.15 (bins ≈ 0.06 wide), against 6.4 averaged over a fixed bin of 0.33; the peak spans
  about −0.4 to +0.2. Beyond about ±1.5 both give κ ≈ 3 and λ ≈ 0.47–0.55, flat.

**Reasoning.** With equal counts every bin is about equally precise, so an unweighted
polynomial fit through the bin parameters is the right one, and the polynomial pools the bins:
about 30 noisier points (100 each) constrain it about as well as 15 less noisy ones (200
each), with a finer resolution and a wider range. The fixed widths had no physical basis in the
code (Freedman–Diaconis, changing with the data), and a link to Tₚ could not hold on the pooled
data, where Tₚ/T₀ᵖ is 0.30, 0.38 or 0.46 depending on the case. Holding the parameters at the
edge states that the GEEs beyond the last bin centre are distributed like those in the last
bin; the held-out data support it, and it cannot produce invalid or extreme parameters.

**Consequences.** `DHGModel` and `DHGenerator` use `func/cond_model.jl`; the coefficients and
the fitted ranges are refitted and stored in `DHGModel.db` (done 2026-12-15, `decisions.md`).
Script: `sandbox/cond_model_binning.jl`.

**Open.** Whether the per-model degrees hold on new data (the cross-validation is cheap to
repeat); the CV differences within the range have no standard error attached.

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
of the band against F_rec/F_cwe. Deferred to the next version of `DHGenerator` *(2026-12-15;
author's decision)*: pinned in `plan.md` as a future consideration, not part of the current
paper.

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
two must be brought together before a new screened set is generated. *Done 2026-12-15, §5.13.* The power-law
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
`StatsERGEEs` and `DHGModel` (was `HyperGroup`) are now on these 473 events.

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
  GEEs and 2912 of 5168 intervals (473 events). The joint PDFs of `DHGModel` are pooled, so
  this is workable in the body; the tails (high A̅, t̅ᶜ_d near 0), which matter most for the
  DHGs, are the sparse part. Test once `DHGModel` is on the new data: fit the surrogates on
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
