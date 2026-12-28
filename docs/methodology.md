# WAVEGEM methodology log

Methodological decisions and changes: how the physics and the statistics are done, and why.
Coding, data-layout, database and workflow decisions are in `decisions.md`; bugs and open
loose ends in `issues.md`; the order of work in `plan.md`.

Each entry states the decision, then the problem it answers, the evidence, the reasoning,
what it changes downstream and what is still open. Entries are grouped by topic, newest
first within a topic. A decision that replaces an earlier one says so; the earlier entry,
marked as superseded, moves to `methodology-archive.md` (read only when asked), leaving a
one-line pointer here, so the reasoning trail stays readable. An entry only partly superseded
stays. Entries carried over from `decisions.md` on 2026-12-13 keep their original, shorter
form.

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

### 1.5 *Superseded by §1.1; moved to `methodology-archive.md`:* the threshold of pitch and heave was briefly a fitted Rayleigh exceedance *(2026-12-13)*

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

### 1.8 The arrival rates leave the start-up transient out of the peaks as well as of the length *(2026-12-26; author's decision)*

**Decision.** The first nextpow2(T₀ˢ) of each run (128 s for FOWTs 1 and 3, 256 s for FOWT 4) are left
out of the run length L_R and of N_F, the peaks over the rms behind r₀ (`Np_thr`). r_cwe is stored as
N_cwe/(N_R·L_R) from the counts, with 6 decimals, not as the product of the rounded factors. The
threshold does not change: its sample is still every peak over the rms, the clipped transient
included.

**Problem.** L_R = 7723.75 s left the transient out, but the peaks of r₀ included it, so r₀ was
1.4–1.7 % too high. The stored r_cwe had 5 decimals in 1/s, up to 0.6 % off.

**Evidence (MaxFair, FOWT 1, 20 runs per case).**

| Case | N_F, whole record | of these in the first 128 s | r₀ [1/s] before | r₀ now | r_cwe [1/s] before | r_cwe now |
|---|---|---|---|---|---|---|
| LAE | 24313 | 390 | 0.1574 | 0.1549 | 0.00073 | 0.000732 |
| LAF | 22375 | 312 | 0.1448 | 0.1428 | 0.00068 | 0.000680 |
| LCF | 22302 | 340 | 0.1444 | 0.1422 | 0.00110 | 0.001107 |
| LCG | 21322 | 311 | 0.1380 | 0.1360 | 0.00098 | 0.000984 |
| LCH | 20177 | 336 | 0.1306 | 0.1284 | 0.00096 | 0.000958 |
| LEG | 17883 | 273 | 0.1158 | 0.1140 | 0.00087 | 0.000874 |
| LEH | 17477 | 279 | 0.1131 | 0.1113 | 0.00089 | 0.000887 |

**Reasoning.** The alternative was the whole length, 7851.75 s, for both. In these cases no CWE can
peak in the transient: the clip to mean ± 3 std lies below the threshold in every run (unclipped, 134
peaks would exceed it there). The whole length would count time in which a CWE cannot occur and
lower r_cwe by 1.6 %. Taking the transient out of the threshold's sample as well would raise the
threshold by 0.7–4 kN and lose 11 of the 961 CWEs (14 with the rms recomputed), and the calibration
chain would have to be rerun for a level that is a choice anyway (§1.6).

**Consequences.** CWEs, threshold and L_R are unchanged, so nothing downstream of `resp_extremes`
moves. P₉₉ = N_Fx/N_F becomes 1.02 % instead of 1 %, since the two samples differ. The records are
7851.75 s long (t = 0 … 7851.75 s, from 340.0 s of the OW3D run); the paper's 7851.625 s is one step
short.

**Open.** On FOWT 4 LEF the clip does not keep the transient below the threshold: one CWE peaks there
(`issues.md`). *(`func/cet.jl`: `count_after_transient`, `cwe_rates`; `BatchPostOFast.jl`)*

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

*Addition (2026-12-18): confirmed as a mode of the domain by the d200m runs.* The redone
validation decompositions put the `minus_2nd` peak at 95–104 s in every d100m case (LEF, LGJ,
LIL, as in the calibration cases) and at 87–90 s in every d200m case (LEF, LGJ, LIL; Ldom =
2500 m), independent of Hₛ and Tₚ: a bound set-down would follow the difference frequencies
of the spectrum instead. With T = 2L_eff/c and L_eff a fixed fraction of Ldom (≈ 0.77), the
d100m period scales by 2500/2000 = 1.25 over a long-wave celerity √(gh) larger by ≈ 1.39
(√2, less a little for finite kh): 99 s × 1.25/1.39 ≈ 89 s, as observed. The surge periods
of FOWTs 3 and 4 (112 s, 134 s) are not near it, and their OpenFAST input is `lin` above
0.031 Hz as well.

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

### 2.6 The per-run Tₚ is unstable for low γ; Tm₋₁,₀ describes those sea states *(2026-12-18; data caveat)*

**Observation.** In the redone validation decompositions the Tₚ of `lin` (`comp_pars`, the
refined argmax of the run's Welch PSD, df = 1/512 Hz) scatters across runs with γ: LEF
(γ 1.12) 10.7–13.2 s at d200m and 11.6–12.8 s at d100m, LGJ (γ 1.93) ±0.3 s, the calibration
cases (γ 3.3) ±0.3 s. Tₚ of the 5-run average spectrum: LEF 11.9/12.2 s, LGJ 14.4/14.1 s, LIL
16.8/15.5 s (d100m/d200m). Tm₋₁,₀ = m₋₁/m₀ (0.03–0.5 Hz) is steady and the same at both
depths: LEF 10.50–10.66 s, LGJ 12.59–12.75 s, LIL 14.25–14.55 s over all runs.

**Cause.** The estimator, not the seas: for low γ the top of the spectrum is flat (γ ≈ 1:
within ±10 % of fₚ the PSD is only 8–12 % below the peak), less than the Welch noise of
≈ 30 segments (≈ ±18 %), so the argmax jumps. The frequency resolution is the same at both
depths and does not explain the depth difference; LIL's (2.5 bins on a flat top, Tm₋₁,₀ within
≈ 1 %) is a small difference in shape.

**Consequences.** The normalisations do not use the per-run Tₚ: they use the Tₚ of the
JONSWAP fitted to the case's pooled `Wave1Elev1` spectrum (§2.3), which the whole spectrum
determines. In the paper the validation cases are described by the nominal Tₚ or Tm₋₁,₀, not
the per-run Tₚ (`comp_pars`, `sim_pars`), which is not a descriptor for γ ≲ 2.

**Tm₋₁,₀ and Tₚ.** For a JONSWAP spectrum Tm₋₁,₀/Tₚ = r(γ) depends on γ only: r = 0.859
(γ 1), 0.863 (1.12), 0.875 (1.55), 0.883 (1.93), 0.899 (2.87), 0.904 (3.3), 0.920 (5)
(σ = 0.07/0.09; the cut-off 5/Tₚ changes it by < 0.1 %). Within the calibration cases (one
γ) a normalisation by Tₚ and one by Tm₋₁,₀ differ by a constant factor, so the calibration
models do not depend on the choice. It matters on transfer to another γ: for the validation
cases (γ 1.12–2.87) the two time scales differ from the calibration ratio by up to 4.6 %
(LEF). Which one makes the normalised group statistics independent of γ cannot be decided
from the calibration cases, which share one γ. *Open:* the measured Tm₋₁,₀ of `lin` is
2–3 % above r(γ)·Tₚ in every case checked (LEF, LGJ, LIL against the nominal Tₚ; LCF d100m
against the fitted one), not yet explained.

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
median CWE. *(Reading corrected 2026-12-24, below.)* Whether the longer bands of the CWEs come
from surge resonance, or just from more large waves in a longer group, is open: see §4.2 and the
plan for the tests.

*Correction (2026-12-24, all 7 cases; check by Claude, scratch script).* The comparison above
counts every band once, but a tension peak at a random instant falls in a band with probability
proportional to its duration, so CWE bands would be longer than the others even without any
selection. The fair control is the band that holds a random instant (all bands weighted by their
duration):

| Case | Bands | CWE bands, median [s] | Other bands, median by count [s] | Band at a random instant, median [s] | CWEs longer than it |
|---|---|---|---|---|---|
| LAE | 3614 | 106.1 | 28.4 | 68.4 | 76 % |
| LAF | 2979 | 156.8 | 33.4 | 85.1 | 78 % |
| LCF | 4042 | 77.3 | 25.4 | 58.5 | 69 % |
| LCG | 3682 | 92.9 | 27.8 | 64.9 | 68 % |
| LCH | 3240 | 109.6 | 29.1 | 78.8 | 66 % |
| LEG | 4240 | 77.9 | 23.4 | 56.8 | 73 % |
| LEH | 3973 | 82.2 | 25.2 | 60.4 | 75 % |

The extreme tension does select longer coherent group sequences, in every case, but by a factor of
≈ 1.3–1.8 in the median, not 3–5 (66–78 % of the CWEs are longer than the control's median, 50 %
without selection). It is supporting evidence, not proof, that group length matters: the
control does not separate length from wave height, since large waves may themselves be more
frequent in long bands.

**Addition *(2026-12-19)*: what "coherence" means here (question by the author).** For a single
signal there is no standard definition. In signal processing coherence is a two-signal measure
(the magnitude-squared coherence |S_xy|²/(S_xx S_yy)), which does not apply. The nearest notion
is temporal coherence (from optics): how long the phase stays predictable. Its global measure is
the coherence time, e.g. τ_c = ∫|ρ(τ)|² dτ ≈ 1/Δf, longer for narrower spectra. The band rule is
its local counterpart, phase coherence of the carrier: with the analytic signal x + i𝓗[x] =
a·e^{iθ} and ωᴴ = θ̇, the phase advances regularly (ωᴴ near ω̄) while the envelope a is well
above zero, and slips, with ωᴴ spiking either way, near the nodes of the groups (a → 0). An
excursion out of |ωᴴ/ω̄ − 1| ≤ α marks such a phase slip; α is a choice, not a standard constant.
Theory scales it: for a Gaussian sea the instantaneous frequency has a heavy-tailed
distribution whose width is the spectral bandwidth, σ = ω̄ν with ν = √(m₀m₂/m₁² − 1) (Rice;
Longuet-Higgins 1957), so the fraction of time in the band is ≈ α/√(α² + ν²): with α = 1 and
ν ≈ 0.4, ≈ 7 % of the time out of the band. *To check against the source before citing:* the
form of that distribution was quoted from memory. For the paper: call it phase coherence of the
carrier, defined by the band; cite Rice for the distribution, to justify α relative to the
bandwidth; mention the coherence time as the global counterpart.

**Addition *(2026-12-28)*: the effect of α on the durations, and the near misses of the limits (paper
item II-118; table and near-miss definition agreed with the author).** The 950 CWEs and their response peaks
are kept and only the bounds are recomputed, with `cwe_bounds` on η₁ of the whole record; α = 1 reproduces the
stored `t_lb`, `t_ub` exactly. T₀ˢ = 102.4 s.

| α | Duration, median (quartiles) [s] | Median / T₀ˢ | Case medians [s] | CWEs changed by > 10 % | Their duration / that for α = 1, median |
|---|---|---|---|---|---|
| 0.5 | 52 (36–73) | 0.51 | 40–79 | 76 % | 0.51 |
| 0.75 | 74 (51–110) | 0.72 | 60–116 | 39 % | 0.64 |
| 0.9 | 84 (58–129) | 0.82 | 69–133 | 16 % | 0.68 |
| 1 | 93 (61–140) | 0.91 | 77–157 | – | – |
| 1.1 | 102 (66–154) | 0.99 | 81–163 | 16 % | 1.44 |
| 1.25 | 114 (74–169) | 1.11 | 98–175 | 33 % | 1.51 |
| 1.5 | 132 (84–195) | 1.29 | 110–192 | 52 % | 1.67 |

- The median grows steadily with α; no value of α stands out. For a single CWE the change is mostly all or
  nothing: at α = 0.9 or 1.1 most bounds move by a few samples, but one CWE in six loses or gains a
  whole piece of the wave train.
- *Consequence for the choice of α.* The closeness of the median duration to T₀ˢ depends on α, so it is not
  evidence for α = 1, and the "supports the resonance hypothesis" above does not hold on this ground either.
  α = 1 rests on its other reasons: it keeps the lower limit ωᴴ = 0 of the old rule, it is symmetric about ω̄,
  and the carrier variation does not reach its limits. Durations are to be quoted with their α.
- *Near misses.* A CWE has one if, in its band, ωᴴ/ω̄ comes within δ of 0 or 2 and moves away without crossing
  (the approach to the crossing that ends the band is not counted). δ = 0.01: 19 CWEs (2.0 %); δ = 0.05:
  87 (9.2 %). The duration changes by more than 10 % in 15 CWEs (1.6 %) at α = 0.99 and in 78 (8.2 %) at
  0.95. `EV_15_2` (LEG; δ = 0.0014) is one of only two that close. So near misses are rare within 0.01, but
  not within 0.05.

*Not tested:* the effect of α on what follows the bounds (the GEEs, the reconstructions and the DHG model all
use the bands of α = 1). *(`src/PaperFigsPartII.jl`: `tabN5_alpha`, `case_alpha`, `near_miss`; values per case in
`library/paper_figures/Part_II/tabN5_alpha/source.txt`)*

### 3.2 The CWE boundary rule is applied to the linear (1st-order) elevation *(2026-12-09; from `decisions.md`)*

Bound harmonics push the nonlinear ωᴴ up at steep crests. Applied consistently in Events,
Decomposition, TemporalProcess, ReEventAlt, BatchReEvent, PostOpenFast, BatchPostOFast and
ExtremeWaveStats.

**Addition *(2026-12-26; author's decision)*.** `BatchPostOFast`, which groups the peaks over the
threshold into CWEs by the lower bound of their band, takes the bounds from η₁ of the decomposition,
as `Events`, and no longer from OpenFAST's `Wave1Elev1`. The two signals differ by up to 2 m at the
ends of the records and up to 0.4 m more than 100 s inside, and ω̄ by up to 0.35 %. On the 7 calibration
cases (1462 peaks) the lower bound moves for 210 peaks, by up to 55 s, but the grouping is the same:
the same 961 events, with the same peaks. The 11 validation pairs also keep their events.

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
| LAF | 8 | 105 | 0.56 | 0.02 | 0.41 | 0.81 | 0.75 | 99.1, 2.28 | 0.83 |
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
- The slow part is positive at every CWE peak at Tₚ = 8 s and at nearly every one at 10 s (all but
  2 of the 171 of LCF; 130–131 of 135–137 at 12 s) *(corrected 2026-12-24, with the share of LAF,
  0.5649, given as 0.57 before)*, and its share is about flat across peak levels within each case (from the median wave-cycle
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

**Addition *(2026-12-17; discussion, the framing corrected by the author; checks by Claude,
read-only: `sandbox/surge_index.jl`, `x0_spread.jl`, `x0_peak.jl`, `tau_leh.jl`, the shared
`surge_index_lib.jl`)*: resonance is energy delivered in a mode's band, in phase; two forcing
channels.** First checks of open item (3), and the direction they suggest for a future DHG
generator with an explicit structural parameter.

*Checks.* A 1-dof surge oscillator (T₀ˢ = 102.388 s, ζ = 2 %, from rest before the first GEE,
Newman-type force ∝ G², G the summed 1st-pass GEE envelope in Hₛ): X₀ its displacement at the
response peak (t = 0), Xₘₐₓ its maximum over the train; on the ReFoGWs_P1 of the 7 cases and the
LAF DHGs (s set, §5.15). R² of Fi ~ Hmax/Hₛ + E̅ and what each index adds:

| Set | Tₚ | base | +E2m | +X₀ | +Xₘₐₓ | +∫G² | τ = X₀/Xₘₐₓ median | partial r(Fi, X₀ \| E̅) |
|---|---|---|---|---|---|---|---|---|
| LAE P1 | 8 | 0.51 | +0.01 | +0.05 | +0.11 | +0.09 | 0.80 | 0.30 |
| LAF P1 | 8 | 0.30 | +0.02 | +0.19 | +0.09 | +0.09 | 0.75 | 0.51 |
| LCF / LCG / LCH P1 | 10 | 0.55 / 0.21 / 0.25 | 0 – +0.03 | +0.09 / +0.11 / +0.10 | +0.09 / +0.11 / +0.04 | +0.04 / +0.06 / +0.01 | 0.43–0.50 | 0.36–0.41 |
| LEG / LEH P1 | 12 | 0.48 / 0.36 | +0.03 / +0.02 | +0.01 / +0.03 | +0.09 / +0.16 | +0.03 / +0.04 | 0.35 | 0.16 / 0.21 |
| LAF DHGs | 8 | 0.54 | 0 | +0.06 | +0.11 | 0 | 0.71 | 0.29 (0.33 at their own peak) |

(Partial r: the residual of Fi on Hmax/Hₛ and E̅ against the residual of X₀ on E̅. LEH DHGs of the
Weibull sets in `bench/`: τ 0.69–0.70, partial r 0.11–0.14.) E2m, the energy of the
difference-frequency elevation, explains nothing: the bound set-down, unfiltered, is not what the
hull picks up. At given E̅ the DHGs' X₀ varies no less than the reconstructions' (LAF, common E̅
range: residual sd 0.200 against 0.162, Brown–Forsythe p 0.02; τ KS p 0.40); their higher
r(X₀, E̅), 0.65 against 0.20, comes from their wider E̅ range and steeper slope. The pooled model
gives the LEH DHGs the τ of Tₚ = 8 s. Caveats: crude kernel (1-dof, no frequency dependence of
the drift coefficient, no surge–pitch coupling: the fairlead excursion is x + z_f·θ, and
mooring, added mass and the drift moment couple the two modes); X₀ needs a defined response
time; τ depends on the window (from rest); n 100–200 per set, a gain of ±0.03 is noise.

*Reading (the author).* Timing and energy are not two mechanisms. x(0) = ∫G²(t)h(−t)dt is the
projection of the energy flux on the structure's kernel: its size is the content of G² near the
natural frequency, the amplitude; whether it adds up at the peak, the phase. τ isolates the
phase, Xₘₐₓ is close to the amplitude: a band-filtered energy, a resonant quantity (at LEH +0.16
against +0.04 of the broadband ∫G²). What falls with Tₚ is mostly the phase part; the amplitude
part matters in every case. The scales of the flux (FOWT 1): one group in G² ≈ 4.6 s (half-width
T̅_d·T₀ᵖ/√2, T̅_d median 0.25), an impulse against T₀ˢ; the groups about 15 s apart (Δt̅ᶜ_d median
0.56 T₀ᵖ), about 6 per surge cycle (N̅ = 6.05); the cluster, the CWE or hyper-group, about one
cycle long (median 0.9 T₀ˢ; lead before the peak 0.5–0.6 T₀ˢ at Tₚ = 8 s, 0.3–0.35 at 12 s);
the build-up time 1/(ζω₀) ≈ 800 s, about 8 cycles. At the surge frequency the groups are not
resolved: the surge sees the cluster's G² as one pulse of about a period, and the pocket of
energy is the whole hyper-group, with the largest single increment when its flux is concentrated
in about half a cycle, in phase with the motion present (positive work ∫F·ẋ dt).
And the falling slow-drift share with Tₚ is not a falling share of resonance: as Tₚ/T₀ → 1 the
linear elevation drives the modes nearer to it, heave (0.058 Hz, inside the WF band of the split
above, so counted as WF) and pitch (Tₚ/T₀ʰ 0.46–0.69, Tₚ/T₀ᵖ 0.30–0.46 on these cases). Two
channels to the same kind of response: surge only through the 2nd-order difference frequency
(G²); pitch and heave through both, the linear one gaining with Tₚ. Tₚ moves the dominant
resonant channel, from difference-frequency surge to linear heave and pitch. (Unchecked: the
group spacing, about 15 s, lies near the heave period, 17.4 s.)

*Direction for a future generator.* The structural parameter is the response kernel of each
mode, applied to its forcing channel: per event, the amplitude and phase of G² at f₀ˢ (and f₀ᵖ,
f₀ʰ) and of η at f₀ʰ and f₀ᵖ; the controls the group time scales over T₀ (2nd order) and Tₚ/T₀
(linear). This partly supports the normalisation of the generator (widths and spacing by T₀ᵖ,
duration by T₀ˢ): the sea, not the selection, sets the spacing (§4.2; but its scale is fixed in
seconds across Tₚ, unlike the sea's: the addition of 2026-12-17 there), but the response to it
goes with these ratios. Not a measure of the timing alone (the first reading of the checks
above, withdrawn), and not a match of X₀ | E̅ (the DHGs do not lack its spread).

*Open, left for another time.* Per case, the amplitude and phase of the forcing at each natural
frequency (G² at f₀ˢ; η at f₀ʰ, f₀ᵖ; G² at f₀ʰ, f₀ᵖ) and what each adds over Hmax/Hₛ and E̅ from
Tₚ = 8 to 12 s: if the linear heave and pitch terms gain where the surge term loses, the channel
switch is shown. The coupling with pitch first by a decomposition of the slow fairlead tension
on surge and surge + pitch at the CWE peaks, if the platform motions are stored. The validation
cases (other FOWTs, longer Tₚ) test the kernel: X₀ with each FOWT's own T₀ˢ against FOWT 1's.

**Addition *(2026-12-18; discussion: the author's idea, comments by Claude)*: a dynamic
amplification factor as the scaling quantity of the response.** *The idea (the author).* A
scaling quantity of the form of the dynamic amplification factor or the accelerance of a 1-dof
system, ~1/(1 − q²) or ~q²/(1 − q²) with q = Tₚ/T₀ᵖ, to take in all the mechanisms that drive the
tension (steepness, wave height, resonance). It led to the weight W = √Hₛ/(1 − (Tₚ/T₀ᵖ)²) of the
per-case power-law coefficient a (`SetsSummary.set_table`, `power_law_fits`: a = λ·W·F̅ⁱ₉₉ₜₕ + β),
which seemed to lead somewhere; not explored further.

*Comments.*

- *The two forms are the two transfer functions of a 1-dof system above resonance.* With
  r = ω/ω₀ = T₀/Tₚ = 1/q: q²/(1 − q²) = 1/(r² − 1), the displacement amplification |x/x_st|;
  1/(1 − q²) = r²/(r² − 1), the accelerance (acceleration over F/m). All modes of FOWT 1 lie above
  resonance relative to the wave peak (r > 1, the wave-frequency motion mass-dominated,
  x ≈ F/(mω²)), and both rise towards q = 1. Which one fits says whether the tension follows the
  excursion of the fairlead (stiffness: displacement) or the inertial loading (accelerance).
- *With T₀ᵖ the factor barely varies on these cases.* q = 0.30–0.46, 1/(1 − q²) = 1.10–1.27 (×1.16)
  against √Hₛ ×1.30: W is mostly √Hₛ here, and its apparent success may be mostly the Hₛ term.
  More leverage: heave, q = Tₚ/T₀ʰ = 0.46–0.68, 1/(1 − q²) = 1.27–1.88 and q²/(1 − q²) 0.27–0.88
  (×3.2), heave lying in the WF band that carries 75–86 % of the extreme at Tₚ = 10–12 s; or the
  displacement form with pitch, 0.10–0.27 (×2.7).
- *Two refinements.* Damping: the form diverges at q = 1, which the custom cases approach
  (Tₚ = 14–16 s: q = 0.80–0.92 for heave, 1/(1 − q²) = 2.8–6.5); bounded,
  1/√((1 − q²)² + (2ζq)²). The spectrum rather than its peak: the tail of the spectrum reaches
  T₀ʰ and T₀ᵖ long before Tₚ does, which smooths the singularity; the consistent quantity is a
  spectral DAF per mode, ∫S(ω)|H(ω)|²dω/∫S(ω)dω, which takes in Hₛ, Tₚ and γ (the groupiness)
  at once and follows from the JONSWAP of each case.
- *The 1-dof form cannot carry the slow-surge channel.* Tₚ/T₀ˢ = 0.08–0.12, so the linear DAF of
  surge is ≈ q² and says nothing; slow surge is reached through the difference frequency, its
  resonant amplification about 1/(2ζ), its forcing ∝ Hₛ⁴ (Hₛ² in amplitude) × the drift
  coefficient at Tₚ × the group content at f₀ˢ. The drift coefficient of a semi-sub falls steeply
  as the waves grow long against the columns (≈ (kR)⁴ in the long-wave limit): a likely cause of
  the falling slow-surge share of the extreme with Tₚ, diffraction rather than less resonance (not
  checked against the OC4 drift coefficients).
- *A general scaling quantity is a sum over the channels,* roughly
  c_WF·Hₛ·DAF_spec(Tₚ/T₀ʰ, Tₚ/T₀ᵖ, ζ) + c_LF·Hₛ²·C_drift(Tₚ)·(group content at f₀ˢ)/√ζ; W is its
  first term with one mode at the peak frequency. With 7 cases on 3 Tₚ levels the form must come
  from the physics, with one or two fitted weights at most.
- *Where it can be tested.* Not on FOWTs 2–4 for a pitch q (T₀ᵖ 26.1–28.3 s); on the custom cases
  at Tₚ = 14–16 s, which push q towards 1 for heave (0.53–0.61 for pitch): a right form keeps
  predicting a there, a wrong one diverges or flattens.

*Open, left for another time.* On the per-case a and F̅ⁱ₉₉ₜₕ, by leave-one-out error: √Hₛ alone,
W, the displacement against the accelerance form, T₀ʰ against T₀ᵖ, and the spectral DAF; seven
points rank the forms only roughly, but show whether the gain is the DAF's or √Hₛ's.

**Summary of the discussion *(2026-12-18; the author's conclusions, refined with Claude)*: how
the FOWT's dynamics enter the DHGs.**

1. *A crossing of the dominant tension driver between Tₚ = 8 and 10 s.* The slow-surge share of
   the extreme is ≈ 60 % at 8 s (LAE 0.63, LAF 0.56) and 24–30 % at 10 s (11 % at 12 s): from 10 s on
   the linear component dominates, at 8 s the 2nd-order difference-frequency component. A shift of
   the main driver, not a switch: at 8 s the wave-frequency part still carries 35–41 %; at 12 s the
   slow part is high for itself at the CWE peaks (1.6 of its own std at LEH) and the surge-band
   index still adds R² +0.09 to +0.16.
2. *What carries it on each side.* Below the crossing, the energy the envelope delivers in the
   surge band, in phase with the motion: the G² of the whole cluster of groups, about one surge
   period long, not a single group (the "excursion" of the envelope). Above it, the carrier: the
   largest wave and its frequency relative to heave and pitch (Tₚ/T₀ʰ up to 0.69); the envelope
   still matters there, through which waves are large, not through its duration.
3. *Caveats.* The resonance on the linear side is inferred, not shown: the WF share holds both the
   resonant heave and pitch response and the quasi-static wave-frequency tension (the split about
   the heave band not done). The crossing is FOWT 1's: it moves with T₀ʰ, T₀ᵖ and the drift
   coefficients of another hull.
4. *In the generator these features are included implicitly, statistically:* through models
   fitted on CWEs that the FOWT's response selected. The shape of the envelope (the low-Tₚ
   feature): A̅ | t̅ᶜ_d (Weibull parameters on two Gaussians in time, the second the preceding
   group, §5.6), T̅_d | A̅, the interval through s, the location of the dominant group (`tcd_dom`)
   and the count N ∝ ϵₛₛ, which together set the cluster's G² and its content in the surge band.
   The carrier (the high-Tₚ feature): Ωₙ | (T̅_d, t̅ᶜ_d) in units of ωₚ, so the case's Tₚ/T₀ enters
   through ωₚ, and the phases ϕₙ (von Mises about one carrier through the crest, §5.10), which
   decide how the largest wave focuses.
5. *Limits of the implicit route.* The models are pooled over the seven cases in normalised
   units: the generator reproduces their mix of regimes, not the regime of the case (τ of the LEH
   DHGs 0.70 against 0.35 of the LEH reconstructions, above). Per case only N (ϵₛₛ), the scaling by
   Hₛ and ωₚ and the screens (E̅ > 1, Hmax ≤ Hrem) differ, nothing in the timing of the sequence
   against the surge cycle; no structural kernel enters; the widths and spacing are fixed in
   seconds (§4.2); Ωₙ above about 1.4 ωₚ is not generated (accepted, §5.15).
6. *Consequence for a future generator.* Below the crossing a DHG must reproduce the cluster (its
   duration, the number and spacing of its groups over about one surge cycle), which the generator
   partly does through N ∝ ϵₛₛ; above it, the extreme wave and its carrier. The pooled model treats
   both alike: the gap that a generator with structural parameters (the kernels of the modes on
   their forcing channels, the additions above) would close.
7. *Open (the author): why the crossing lies where it does.* How the crossing point relates to the
   structural dynamics: why there, about 9 s for FOWT 1 (linear between the shares at 8 and 10 s,
   0.60 and ≈ 0.26: equal shares near 8.6 s; two Tₚ levels only, and Hₛ differs between the cases).
   Candidates, none checked: the falling drift coefficient (kR of the columns at 9 s, λ ≈ 126 m)
   against the rising wave-frequency amplification of heave and pitch (Tₚ/T₀ʰ ≈ 0.52, Tₚ/T₀ᵖ ≈ 0.34
   at 9 s), the slow-surge damping, and the mooring's stiffness to each motion; the channel sum of
   the DAF addition above, with its two weights, would place a crossing, and so test the
   explanation. Another FOWT, or the custom cases of FOWT 1 at other Tₚ, would show whether it moves
   as predicted.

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

**Addition *(2026-12-17; the question by the author, check by Claude, read-only:
`sandbox/width_scaling.jl`)*: the GEE widths and spacing are fixed in seconds, the sea's
envelope scale is not.** *Question.* Why do the widths T normalised by Tₚ vary from case to
case, while those normalised by T₀ᵖ are steady? Any constant would do the same (the author);
so is the normalisation by T₀ᵖ an arbitrary insertion of the FOWT into a geometry the sea state
governs, or does the selection by the structure leave a scale in the groups?

*Evidence (P1, kept GEEs and the intervals of kept pairs; the sea's scale: the envelope
correlation time of the case's JONSWAP, Hₛ, Tₚ, γ, truncated at fcut, where |ρ| falls to e⁻¹
and ½):*

| Case | Tₚ [s] | γ | T [s] 25 / 50 / 75 % | T/Tₚ median | T/T₀ᵖ median | Δtᶜ median [s] | Envelope correlation e⁻¹ / ½ [s] |
|---|---|---|---|---|---|---|---|
| LAE | 8.00 | 3.46 | 4.96 / 6.27 / 8.02 | 0.784 | 0.239 | 15.0 | 12.4 / 8.2 |
| LAF | 8.13 | 3.81 | 4.95 / 6.64 / 8.89 | 0.817 | 0.253 | 16.1 | 13.4 / 8.8 |
| LCF | 10.04 | 3.25 | 4.85 / 6.46 / 8.46 | 0.644 | 0.246 | 15.0 | 14.9 / 9.8 |
| LCG | 10.04 | 3.40 | 5.13 / 6.65 / 8.75 | 0.663 | 0.253 | 15.4 | 15.4 / 10.1 |
| LCH | 10.04 | 3.67 | 5.05 / 6.82 / 8.92 | 0.679 | 0.260 | 15.4 | 16.2 / 10.6 |
| LEG | 11.91 | 3.20 | 4.89 / 6.62 / 8.75 | 0.556 | 0.252 | 14.6 | 17.5 / 11.5 |
| LEH | 11.91 | 3.19 | 5.13 / 6.53 / 8.12 | 0.548 | 0.249 | 14.5 | 17.5 / 11.5 |

*Reading.* T (6.3–6.8 s) and Δtᶜ (14.5–16.1 s) are constant in seconds: hence T/T₀ᵖ steady and
T/Tₚ falling as 1/Tₚ; on one FOWT any constant divisor shows it. The sea's envelope scale grows
with Tₚ, ×1.41 from 8 to 12 s (Tₚ ×1.49); the GEEs change by ×1.04. So the widths and spacing are
not set by the sea state alone, but by something fixed in seconds on these cases. This revises
the reading of the control above ("a property of the wave groups of the sea state"): the control
was within LEH and on the spacing only, and cannot say why the scale does not follow Tₚ. Two
candidates, both fixed in seconds here:

1. *The structure, through the selection.* The FOWT's periods are the same in all seven cases; if
   the CWE selection favours groups of a given duration, the GEEs keep a FOWT scale, and a
   normalisation by a natural period is physics, not an arbitrary insertion (which period, T₀ᵖ,
   T₀ʰ or a mix, cannot be identified on one FOWT).
2. *The method.* fcut = 17/32 Hz in every calibration case, so the scales of ERGEEs are the same in
   seconds: the envelope low-pass fcut/2, MinPeakDist = 4Tᵢ = 7.53 s (Tᵢ = 1/fcut), Tcut = 1.88 s
   and the width bounds. The median width (≈ 6.5 s) lies near MinPeakDist, the spacing (≈ 15 s)
   near twice it; against it, MinPeakDist halved on LEH moved the spacing only from 15.0 to
   14.1 s (above); the low-pass and the width bounds are untested.

*Consequence beyond FOWT 1.* Custom and validation cases use fᶜᵘᵗ = 5/Tₚ (`DHGen_IO.jl`), which
scales with Tₚ. If the method sets the widths, they change with fcut in validation, and the T₀ᵖ
normalisation fitted on FOWT 1 mis-predicts them; if the selection does, the normalisation
stands (FOWTs 2–4, T₀ᵖ 26.1–28.3 s, cannot challenge it).

*Groupiness (the author's question: do widths and spacing follow the groupiness of the sea, and
does that not follow Tₚ?; `sandbox/groupiness.jl`).* ν the spectral bandwidth, Qₚ the
peakedness, both of the case's JONSWAP truncated at fcut; τₑ the envelope correlation time (e⁻¹):

| Case | Tₚ | γ | fcut/fₚ | ν | Qₚ | τₑ [s] | τₑ/Tₚ | CWE GF_siweh 25 / 50 / 75 % | GEE T median [s] |
|---|---|---|---|---|---|---|---|---|---|
| LAE | 8.00 | 3.46 | 4.25 | 0.333 | 3.24 | 12.4 | 1.55 | 0.64 / 0.76 / 0.88 | 6.27 |
| LAF | 8.13 | 3.81 | 4.32 | 0.331 | 3.40 | 13.4 | 1.65 | 0.71 / 0.80 / 0.90 | 6.64 |
| LCF | 10.04 | 3.25 | 5.33 | 0.353 | 3.12 | 14.9 | 1.48 | 0.64 / 0.72 / 0.84 | 6.46 |
| LCG | 10.04 | 3.40 | 5.33 | 0.351 | 3.20 | 15.4 | 1.53 | 0.67 / 0.77 / 0.88 | 6.65 |
| LCH | 10.04 | 3.67 | 5.33 | 0.348 | 3.33 | 16.2 | 1.61 | 0.68 / 0.79 / 0.90 | 6.82 |
| LEG | 11.91 | 3.20 | 6.33 | 0.363 | 3.10 | 17.5 | 1.47 | 0.61 / 0.72 / 0.83 | 6.62 |
| LEH | 11.91 | 3.19 | 6.33 | 0.363 | 3.09 | 17.5 | 1.47 | 0.63 / 0.71 / 0.83 | 6.53 |

- Groupiness, dimensionless, is nearly the same in all seven cases (ν 0.33–0.36, Qₚ 3.1–3.4, CWE
  GF_siweh medians 0.71–0.80, τₑ/Tₚ 1.47–1.65): it is set by the shape of the spectrum, γ
  (3.2–3.8 here) and a little the tail the fixed fcut admits, not by Tₚ. The group duration in
  seconds is Tₚ times that shape factor, and so is the expected envelope about a high maximum
  (it follows the envelope autocorrelation, as NewWave): extreme groups too should be ≈ 1.4 times
  longer at Tₚ = 12 s than at 8 s.
- Within a Tₚ the widths do follow the groupiness: LAE → LAF (γ 3.46 → 3.81) T +5.9 %, τₑ +8.1 %;
  LCF → LCG → LCH (γ 3.25 → 3.67) T 6.46 → 6.65 → 6.82 s (+5.6 %), τₑ +8.4 %; LEG and LEH (γ
  equal) about equal. The differences are about 2 standard errors of a median (≈ 300–450 GEEs per
  case), a hint, but consistent over the three Tₚ levels.
- Groupiness follows Tₚ in nature only through γ (steeper, younger seas more peaked; the
  custom-case rule γ = exp(5.75 − 1.15·Tₚ/√Hₛ)), weakly here, and in the direction of shorter
  groups relative to Tₚ, not of a scale fixed in seconds.

So the GEEs carry the sea's relative group structure (γ) while their absolute scale is pinned:
groupiness does not explain the scale fixed in seconds. Either candidate above, the selection or
the method's fixed fcut, could pin the scale and still pass the relative differences.

*The widths against the DAF factor (2026-12-18; the author's question, `sandbox/width_daf.jl`).*
The case medians of T divided by 1 − q², q = Tₚ/T₀ᵖ as in the weight W of the power law (§3.6,
the DAF addition):

| Case | Tₚ [s] | T [s] | q | 1 − q² | T/(1 − q²) [s] | T/(Tₚ(1 − q²)) | T/(1 − qₕ²) [s], qₕ = Tₚ/T₀ʰ |
|---|---|---|---|---|---|---|---|
| LAE | 8.00 | 6.27 | 0.305 | 0.907 | 6.91 | 0.864 | 7.95 |
| LAF | 8.13 | 6.64 | 0.310 | 0.904 | 7.35 | 0.904 | 8.49 |
| LCF | 10.04 | 6.46 | 0.382 | 0.854 | 7.57 | 0.754 | 9.69 |
| LCG | 10.04 | 6.65 | 0.382 | 0.854 | 7.79 | 0.776 | 9.98 |
| LCH | 10.04 | 6.82 | 0.382 | 0.854 | 7.98 | 0.795 | 10.22 |
| LEG | 11.91 | 6.62 | 0.454 | 0.794 | 8.33 | 0.700 | 12.45 |
| LEH | 11.91 | 6.53 | 0.454 | 0.794 | 8.22 | 0.691 | 12.28 |

Coefficient of variation over the cases: T 2.6 % (12 s over 8 s ×1.02), T/(1 − q²) 6.5 % (×1.16),
T/(Tₚ(1 − q²)) 10.1 %, T/Tₚ 15.3 %, T/(1 − qₕ²) 16.9 %. The widths hold no (1 − q²) dependence:
flat in seconds, any factor that varies with Tₚ comes back as a trend of its own size. Nor does
T/(Tₚ(1 − q²)), the combination of a sea scale (∝ Tₚ) modified by the DAF, flatten them (it
falls 0.86–0.90 → 0.69–0.70). Within a Tₚ the factor is constant, so the differences with γ
above stay. The DAF form was built for the response (the coefficient a of the power law), not
for the group geometry; the widths remain pinned in seconds, by the selection or the method.

*Open, tests for later.* (a) The structure out: ERGEEs on non-CWE windows of the linear
long-run records of a Tₚ = 8 s case (`sandbox/random_window_control.jl`, so far LEH), widths as
well as spacings; widths still ≈ 6.5 s means not the selection. (b) Method against sea: ERGEEs on
synthetic linear seas of two Tₚ, with fcut fixed and with fcut ∝ 1/Tₚ: constant with fixed fcut
and following fcut, the method; growing with Tₚ in synthetic seas but not in the CWEs, the
selection.

---

## 5. DHG model

### 5.17 Validation, FOWT 1: the DHGs reach the long-run tail on LEF and LGJ, not on LIL, where the extreme tension stops following the wave group *(2026-12-21; analysis, open; observation by the author, numbers and hypotheses by Claude)*

**Observation.** `PostOFastValidation` on the three FOWT 1 pairs (d100m, 200 DHGs each, `DHGs`
set; `TotStats/1_OC4Semi/PostOFastValidation/DHGs_post.db`). The author judges the results much
better than those of the previous generator, except for LIL, which shows, as before, the limit of
applicability of the current DHG framework.

| | LEF (Tₚ 11.9 s) | LGJ (Tₚ 14.2 s) | LIL (Tₚ 16.5 s) |
|---|---|---|---|
| DHGs with F̅ᵢ ≥ F̅ⁱ₉₉ₜₕ | 133 of 200 | 117 | 50 |
| GPD Q₂, DHGs / long runs | 0.758 / 0.703 | 2.344 / 2.206 | 3.111 / 3.280 |
| GPD Q₉₉, DHGs / long runs | 1.42 / 1.00 | 3.77 / 3.85 | 6.17 / 4.72 |
| GPD ξ, DHGs / long runs | −0.06 / −0.19 | −0.25 / −0.01 | +0.20 / −0.32 |
| Power-law exponent b (F̅ᵢ = aE̅₁ᵇ) | 0.78 | 0.83 | 0.37 |
| False negatives (E̅₁ < E̅₉₉ₜₕ, F̅ᵢ ≥ F̅ⁱ₉₉ₜₕ) | 22 | 27 | 45 of 50 |
| Pearson r(F̅ᵢ, E̅), DHGs / CWEs | 0.65 / 0.45 | 0.76 / 0.65 | 0.38 / 0.23 |

LGJ matches the long-run tail best. LEF exceeds it at the top, the overshoot of the calibration
cases (§5.15), on the fewest CWEs (42). On LIL the energy of the train no longer sets the
response: the power law flattens, few DHGs pass the threshold, and the ones that do reach above
the long runs (positive ξ). The CWEs of the long runs show the same thing: every wave metric
correlates weakly with their peak (E 0.23, Hₘₐₓ 0.19, Sₘₐₓ −0.20). So the limit is not only the
generator's. At this sea state the extreme tension of the long runs is not mainly set by the
local wave group, which the framework assumes.

**Open: why LIL (hypotheses, none checked).**

1. *Heave resonance.* Tₚ = 16.5 s is almost FOWT 1's heave natural period (T₀ₕ = 17.35 s; pitch
   26.3 s). A resonant response builds over several waves and carries a memory of them, not of
   one group, which fits the weak correlations of both the CWEs and the DHGs. LGJ (14.2 s) is
   further off. FOWTs 3 and 4 separate it: FOWT 3 has nearly the same T₀ₕ (17.37 s); FOWT 4
   (T₀ₕ = 20.67 s) puts LIL below resonance. Checks: the heave and pitch spectra of the LIL long
   runs at Tₚ; heave at the CWE peaks against the other pairs (`state_snapshots`, §5.16).
2. *Extrapolation of the DHG model.* It is fitted on Tₚ 8–12 s and Hₛ 5–8 m; LIL is Tₚ 16.5 s,
   Hₛ 12 m. LGJ is outside the range too and works, so extrapolation alone does not explain it,
   but it may add to it.
3. *Isolation.* The penalty of starting from rest (§5.16, the slow-surge state at the peak)
   should grow with the sea state and is largest on LIL.

To be taken up with the results of FOWTs 3 and 4 (the author).

**Addition *(2026-12-21; check by Claude, the author's request)*: the DHGs correlate better than
the CWEs mostly because the CWEs are truncated on the response.** Every CWE is a peak over
F̅ⁱ₉₉ₜₕ, while the DHGs span the whole response range (25–67 % above it). Truncating a sample on
the response weakens its correlation without any change in the relation itself. Check
(read-only, a scratch script on the stored responses): Pearson r of each metric with F̅ᵢ for all
200 DHGs, for the DHGs with F̅ᵢ ≥ F̅ⁱ₉₉ₜₕ, and for 2000 random subsamples of the latter of the
CWE count, against the CWEs (`cwe_metrics` without ERGEEs).

| Pair | Metric | All DHGs | DHGs ≥ F̅ⁱ₉₉ₜₕ | Subsample median (5–95 %) | CWEs |
|---|---|---|---|---|---|
| LEF (133 above, 42 CWEs) | E̅ | 0.65 | 0.40 | 0.41 (0.19…0.60) | 0.45 |
| | Hₘₐₓ | 0.70 | 0.48 | 0.50 (0.26…0.69) | 0.41 |
| | Sₘₐₓ | 0.26 | 0.18 | 0.18 (−0.01…0.39) | 0.36 |
| LGJ (117 above, 30 CWEs) | E̅ | 0.76 | 0.61 | 0.61 (0.33…0.79) | 0.65 |
| | Hₘₐₓ | 0.65 | 0.45 | 0.46 (0.22…0.64) | 0.58 |
| | Sₘₐₓ | 0.36 | 0.31 | 0.31 (0.06…0.56) | 0.08 |
| LIL (50 above, 30 CWEs) | E̅ | 0.38 | 0.33 | 0.34 (0.11…0.52) | 0.23 |
| | Hₘₐₓ | 0.35 | 0.34 | 0.35 (0.13…0.49) | 0.18 |
| | Sₘₐₓ | 0.37 | 0.25 | 0.26 (−0.07…0.50) | −0.20 |

H₁/₃ follows E̅. Gₘₐₓ falls from 0.67 to 0.47 (LEF) and from 0.68 to 0.56 (LGJ) when truncated,
with no CWE value to compare (no ERGEEs).

*Reading.*

1. Once truncated, the DHG correlations of E̅, H₁/₃ and Hₘₐₓ fall to the CWE level. The CWE
   value lies inside the 5–95 % range of the subsamples on all three pairs. On these pairs the
   range restriction explains most of the gap, and no isolation penalty on these metrics is
   measurable.
2. Sₘₐₓ is the exception, and it is mixed. On LGJ and LIL the CWEs sit at or below the low end of
   the range (0.08, −0.20): in a CWE the steepest local wave is a short irregular wave the
   mooring barely feels (§5.16, cause 2). On LEF they sit above it.
3. On LIL truncation changes little (E̅ 0.38 → 0.33): the DHG response is already weakly coupled
   to the train. The low correlations of LIL are real, not sampling.
4. With 30–42 CWEs the 5–95 % range is about ±0.2 wide, so gaps of 0.1–0.15 are not resolved. A
   small isolation effect may still be hidden in it.

### 5.16 The wave metrics correlate better with the response of isolated trains than with the CWE response in the long runs; the FOWT's slow-surge state explains part of the gap *(2026-12-19; analysis, open; question by the author, check by Claude)*

**Observation.** `resp_correlations` (`PostOFastCalibration/P1`, FOWT 1, MaxFair): Pearson r of
each wave metric with F̅ᵢ, median over the 7 calibration cases:

| Metric | CWEs, long runs | ReFoGWs P1 (same events) | DHGs |
|---|---|---|---|
| `Gmax` | 0.39 | 0.64 | 0.55 |
| `Hmax_nrm` | 0.41 | 0.58 | 0.59 |
| `E_nrm` | 0.36 | 0.46 | 0.64 |
| `Smax` | 0.09 | 0.38 | 0.30 |
| `GF_siweh` | 0.23 | 0.06 | 0.28 |

The rise is already there in the reconstructions of the same events (same n), so it comes from
taking the train out of the long run, not from the generator. ReFoGWs → DHGs, `E_nrm` rises
further (0.46 → 0.64): more likely the wider spread of the DHG set (200 generated trains, the
screens) than physics, since a wider range of the metric raises r by itself.

*Note (2026-12-21, from §5.17):* the comparison above is biased by truncation on the response.
The CWEs are selected as peaks over F̅ⁱ₉₉ₜₕ of the long runs, so their F̅ᵢ is cut at the threshold.
The ReFoGW and DHG responses are not cut; they spread below it (F_P1/F_long median 0.92). A
sample truncated on the response correlates less with any metric. On the FOWT 1 validation pairs,
cutting the DHGs at F̅ⁱ₉₉ₜₕ brings their correlations down to the CWEs' (§5.17, addition). So part
of the CWE → ReFoGW rise read here as isolation and reconstruction is this range restriction. A
fair test on the same events would cut the ReFoGW responses at F̅ⁱ₉₉ₜₕ too, or correct r for range
restriction. Not done yet.

**Candidate origins.** (1) *Isolation:* in a long run a CWE meets the FOWT already moving
(slow-drift surge built up over minutes, T₀ˢ ≈ 102 s, and the rest of the sea), which no
metric of the CWE holds; an isolated train starts from the same state every time (§3.6:
slow surge and the timing of the critical group drive the extreme). (2) *Reconstruction:* a
ReFoGW is a sum of Gaussian-envelope groups without the irregular content the regression does
not capture, so its metrics describe it almost completely; `Smax` shows it most (≈ 0 → ≈ 0.4:
in the real CWE the largest local steepness is set by short irregular waves).

**Implications.** The response to an isolated group is largely set by its energy, height and
group overlap (`Gmax`), which supports controlling the DHGs by those (the E̅ screens, §5.13).
But in situ the same metrics explain ≈ 15 % of the variance of the peak (r ≈ 0.4) against
≈ 40 % in isolation (r ≈ 0.6). A DHG set cannot reproduce the part set by what the train does
not carry, so its response distribution may be narrower, with a lighter upper tail: in line
with §5.4 (the reconstructions fall short of the CWE response) and §5.15. For the paper: the
higher correlation shows what governs the response to a train, not better realism; the gap
measures how much of the extreme the sea's history sets.

**Check (a): residuals against the slow-surge state** (950 CWEs, the 7 cases; scripts
`sandbox/surge_residuals.py`, `surge_lags.py`, Python, with their CSV outputs). Per event ΔF̅ᵢ = F̅ᵢ(CWE, long run) −
F̅ᵢ(ReFoGW P1, `refogws_p1_lin_resp`), against the surge of the long run (`outD_`) low-passed
below 0.03 Hz: position x and velocity v relative to the run mean, amplitude
A = √(x² + (v/ω₀)²), ω₀ = 2π/102.4 s, at the start of the CWE band (t_pk + t_lb; median 40 s
before the peak) and earlier. Correlations pooled over the cases after standardising within
each case.

- The reconstruction's response explains little of the CWE's: r(F̅ᵢ CWE, F̅ᵢ ReFoGW) =
  0.42–0.65 per case, R² = 0.27 pooled. The long run is higher on average: mean ΔF̅ᵢ =
  0.14–0.26 per case.
- ΔF̅ᵢ grows with the slow-surge amplitude when the band starts, not with its position
  (x: ρ = 0.02; v: 0.28; A: 0.48 with a zero-phase filter). The zero-phase filter looks
  ≈ 30 s ahead and so takes in the train's own forcing. With a causal filter (lag ≈ 14 s),
  ρ = 0.31 pooled (−0.01–0.61 per case). Taken 20, 40, 60 and 100 s earlier: ρ = 0.27, 0.20,
  0.14, 0.11. Mean ΔF̅ᵢ by quartile of the causal A: 0.13, 0.13, 0.17, 0.27.
- Adding the causal A to the reconstruction raises R² only from 0.27 to 0.29 (0.34 with the
  zero-phase A).
- The events with a large slow surge at the start have weaker trains: ρ(F̅ᵢ ReFoGW, A) =
  −0.24. A selection effect: when the platform is already surging, a weaker train is enough to
  make the extreme of the run.
- The median A at the band start falls with Tₚ: 1.9–2.0 m at Tₚ = 8 s, 1.1–1.3 m at 10 s,
  0.8–0.9 m at 12 s.

**Reading.** The history effect is real and acts through the slow-surge amplitude, mostly over
the last ≈ 20–40 s before the band, and it decides which trains become extremes. But it
explains only a small part of the gap: the reconstruction still accounts for only ≈ 30 % of
the CWE response, and the long run exceeds it even when the slow surge at the start is small.

**Open.** (1) Check (b): the exact CWE elevation (cut out and tapered, not reconstructed) run
in OpenFAST from rest. Its correlation with the metrics, and its response against the CWE's,
separates the reconstruction from the isolation; this check suggests the reconstruction (and the
sea within the band that it leaves out) carries most of the gap. (2) The selection effect
(ρ = −0.24) argues for DHG sets that start from a surging platform, or for comparing them
with CWEs at a similar slow-surge state; for the 99th threshold it bears on the lighter upper
tail of §5.15.

**Proposal *(2026-12-19; idea by the author, not decided)*: randomise the FOWT's state when the
dominant group arrives.** The author's first idea, an impulse (Dirac) in the elevation within
the first T₀ˢ/4 of the DHG, is set aside. SeaState removes the input below `WvLowCOff` =
0.031 Hz, while slow surge (0.0098 Hz) is driven by the 2nd-order difference forcing of the
groups, not by a 1st-order pulse. A band-limited delta is one large steep wave, at odds with the
Hmax ≤ Hrem and Sₘₐₓ screens, and it adds a peak of its own to the tension. The amplitude and
phase at arrival could not be controlled. The alternative, which the author had also
considered but found intrusive: set the state through the initial conditions. ElastoDyn takes
an initial platform displacement (`PtfmSurge`; no initial velocities, as far as known). Released
Δt before the dominant group, it decays freely at T₀ˢ (light damping), so x₀ (with its sign)
and Δt (calm water padded at the start, e.g. uniform in [0, T₀ˢ)) set the amplitude and phase
at arrival. The target distribution can be measured in the long runs (the scripts of check
(a)). *Which distribution:* the CWEs' state at the band start is conditional on the extreme and
depends on the train (ρ = −0.24). Drawn independently of a train from the CWE-train model it
would overstate the extremes. The unconditional slow-surge state of the sea (at random times)
is what a train meets, and lets the selection come out of the responses: probably the more
defensible choice, though not exact either. Judge it on the 99th threshold, not on the
correlations. *Worth it?* The R² gain of check (a) is small (+0.02 to +0.07), but the top
quartile of A doubles the excess of the long run (ΔF̅ᵢ 0.13 → 0.27): it acts on the upper
tail, where §5.15 falls short. *Test first:* rerun the ReFoGWs P1 of LEH (136 runs), each
from its own CWE's state at the band start (x₀ and the release time chosen so that the free
decay gives the measured x, v when the band starts). If their responses move clearly towards
the CWEs', the change to the generator is worth making; if not, the gap is in the
reconstruction (check (b)).

**Check *(2026-12-19)*: the slow-surge state when the extreme builds, DHGs against CWEs.**
*Hypothesis (author).* What precedes the dominant FWG differs from DHG to DHG, and so does when
it arrives (usually near the centre, not always nor exactly). This randomises the FOWT's
state, but roughly the dominant group finds the FOWT displaced in the positive direction with
a positive velocity, which may partly explain the slightly inflated tail (§5.15). *Mechanism
proposed (Claude).* A DHG starts from rest at the unloaded equilibrium, 0.5–1.1 m behind the
long run's mean offset (x̄ = 0.46–1.12 m per case). The first groups switch the mean drift on
about as a step, x(t) = x_s(1 − cos ω₀t), so near the centre (≈ 128 s ≈ 1.25 T₀ˢ) the
platform passes its mean offset at the largest forward velocity. *Data:* the 7 calibration
cases, 200 DHGs each (`DHGs`, `dhg_lin_resp`, `outD_DHG<n>`); the 950 CWEs; the long runs.
Surge low-passed below 0.03 Hz, x measured from the long run's mean, A = √(x² + (v/ω₀)²). The
dominant GEE is the central one of `gee_place` (index ⌈(N − 1)/2⌉ + 1 of the sorted
centres), at t̅ᶜ·T₀ₚ + ΔT/2 on the `.Elev` time axis (median 125 s; its front tᶜ − T 118 s;
the response peak 128 s). Scripts `sandbox/dhg_state.py`, `dhg_leads.py` (Python, with their
CSV outputs; run order in their headers).

- *The ensemble mean of the DHGs swings, locked to their start.* Mean x stays at −x̄ to
  ≈ 64 s, then rises to +0.5…+1.9 m at 128 s and falls to −0.9…−2.1 m at 192 s. The mean
  exceeds the spread across DHGs (s.d. 0.5–1.3 m at 128 s).
- *At the front of the dominant group the author's picture holds.* x > 0 and v > 0 in 62 % of
  the DHGs (causal filter; 65 % zero-phase), against 21 % of the CWEs at their band start and
  25 % at random times. But the front is only ≈ 10 s before the DHG's peak, while a CWE band
  starts ≈ 40 s before its peak, so these instants do not correspond.
- *At equal leads before the peak, the long runs show the same phase* (zero-phase filter;
  CWE / DHG):

  | Before the peak [s] | 0 | 10 | 20 | 30 | 40 | 60 | 80 |
  |---|---|---|---|---|---|---|---|
  | P(v > 0) | 0.73 / 0.62 | 0.93 / 0.86 | 0.93 / 0.92 | 0.86 / 0.90 | 0.63 / 0.85 | 0.27 / 0.75 | 0.30 / 0.61 |
  | median x [m] | +1.64 / +1.32 | +1.08 / +0.98 | +0.28 / +0.42 | −0.31 / −0.07 | −0.69 / −0.37 | −0.44 / −0.62 | +0.33 / −0.69 |
  | median A [m] | 1.85 / 1.51 | 1.76 / 1.39 | 1.50 / 1.12 | 1.21 / 0.81 | 1.13 / 0.70 | 1.19 / 0.73 | 1.15 / 0.75 |

  In situ, the extreme also comes on a forward slow-surge swing: 20 s before the peak 93 % of
  the CWEs have v > 0, and at the peak 99 % are ahead of the mean. The forward swing belongs to
  the physics of the extreme; the DHGs reproduce its phase.
- *The difference is in amplitude and history, not in phase.* In the long runs the swing rides
  on an oscillation already under way: A ≈ 1.15–1.2 m from 80 to 30 s before the peak, with v < 0
  at 60–80 s, half a cycle earlier. In the DHGs the platform sits at its unloaded position until
  ≈ 60 s before the peak (x ≈ −x̄, v ≈ 0; A ≈ 0.75 m is mostly that offset) and is then pushed
  forward once. At the extreme the DHGs have less slow surge than the CWEs: A 1.12 against
  1.50 m 20 s before the peak, median v 0.049 against 0.075 m/s. Per case A is 0.64–0.82 and v
  0.55–0.81 of the CWEs' (lowest at Tₚ = 8 s).
- *Within the DHGs* the response grows with the forward velocity at the dominant front
  (Spearman 0.40 pooled, 0.25–0.53 per case; amplitude of the dominant GEE 0.47). Part of this
  is the train itself: the front is 10 s before the peak, and the groups that push the platform
  are those of the train. At 40 s before the peak the state is unrelated to the response (≈ 0).

*Reading.* The positive displacement and velocity of the FOWT when the dominant group arrives is
real and locked to the DHG's start, but the long runs share it at the same lead: it does not
make the DHGs' extremes larger than in situ. The DHGs carry less slow surge when the extreme
builds, which would lower their responses, not raise them. So the inflated tail of §5.15 comes
from elsewhere, from the overlap of the groups as found there. It may even be partly offset by
the missing slow surge. *For the proposal above:* starting the DHG at the case's mean offset
removes the start-up step. Adding a slow-surge oscillation from the sea's distribution
(A ≈ 0.7–1.7 m) would bring the slow surge at the extreme towards the CWEs', and with it raise
the DHG responses. If the overlap of the groups is not fixed first, that would inflate the tail
further: the two discrepancies should be corrected together, and judged on the 99th
threshold.

*In brief.* The dominant group does find the FOWT displaced forward and moving forward (62 % of
the DHGs at its front, 21 % of the CWEs at their band start), locked to the DHG's start-up from
the unloaded position. At equal times before the peak the long runs show the same forward swing
(93 % of the CWEs with v > 0 20 s before), so the state is not what inflates the DHG tail. The
DHGs differ in amplitude and history: about 2/3 of the CWEs' slow-surge amplitude at the
extreme, from one push after rest instead of an oscillation already under way. The tail's
excess stays with the group overlap of §5.15; restoring the slow surge must be done together
with fixing that overlap.

**Proposal *(2026-12-19; idea by the author, not decided; comments by Claude)*: string the DHGs
into one continuous elevation, a "DHG sea".** *The idea (the author).* Instead of 200 separate
DHGs, each from rest, join them end to end into a record as long as a long run (8192 s) and run
OpenFAST on it. The one change to the generator: the duration is no longer a fixed record (256 s)
but set by the DHG itself. Its start and end are where the envelope of the first and last GEE (in
time) falls below a threshold, e.g. A = 10⁻⁴, or a quantile of the Gaussian, 0.001 for the first
and 0.99999 for the last. The durations then vary, with a mean expected near that of the case's
CWEs (≈ 128 s for the rough numbers; it is actually less): ≈ 64 DHGs per 8192 s; run 2 such
records. What it brings: (1) the FOWT's state when each DHG arrives is random and comes from the
DHGs before it (slow surge under way, not one push from rest), the problem of the check above;
(2) the bound components that OpenFAST adds act over a whole record; (3) the number of DHGs and
the simulated time compare directly with the CWEs and the duration of the case's long runs, which
shows the time saving. *Next point (the author).* From the GPD of the DHG responses, the
probability that n DHGs exceed a tension y, e.g. the n needed to exceed y with 95 % certainty, so
that focused simulations, iterative design and experiments can run an even smaller subset.

*Comments (Claude).*

- *The state no longer needs to be imposed.* It answers the proposal above (x₀ and a calm lead
  before each DHG) without choosing a distribution for the state, and the selection effect
  (ρ = −0.24, check (a)) can come out of the responses. The first DHG of each record still
  starts from rest: drop the first ≈ 1–2 T₀ˢ or start the record with a JONSWAP spin-up of the
  case.
- *But the state is that of a DHG sea, not of the case's sea.* In the long run a CWE is rare and
  sits in an ordinary sea; here every ≈ 100 s holds a hyper-group with E̅ > 1. The mean drift and
  the slow-surge amplitude will likely exceed the long run's (surge build-up time
  1/(ζω₀) ≈ 800 s ≈ 6–8 DHGs, so the energy of the DHGs accumulates). This could overshoot the
  CWEs' A at the extreme (1.50 m 20 s before the peak; DHGs from rest 1.12 m) and inflate the tail
  on top of the group overlap (§5.15). Check: x̄, A and v at the same leads as the table above,
  against the CWEs. If it overshoots, put stretches of the case's JONSWAP between the DHGs (a
  gap drawn from the CWEs' spacing in the long runs), which also makes the count per 8192 s
  that of the case.
- *Alternative to the JONSWAP gap (the author, 2026-12-19): an auxiliary bridge GEE at the end of
  each DHG,* leading into the next. Its amplitude should be small, from the A̅ | t̅ᶜ_d model.
  *Comments (Claude).* It stays within the generator's own models (A̅, T̅_d and the interval
  through s), and it smooths the junctions as well. Three points to check:
  (1) *Whether A̅ | t̅ᶜ_d gives a small amplitude there.* The bridge sits after the last GEE,
  further from the dominant group than most of the data, and §5.5 holds the parameters at the
  edge of the fitted range. So it gets the edge value, which does not keep falling with distance.
  Read off the model what A̅ the bridge's t̅ᶜ_d gives against the case's JONSWAP scale.
  *Answered (the author, 2026-12-19): it is not small, median A̅ ≈ 0.45 Hₛ.* For comparison
  (Claude, assuming A̅ is the envelope amplitude in units of Hₛ): the envelope of a Gaussian sea is
  Rayleigh with σ = Hₛ/4, so its median is ≈ 0.29 Hₛ and its mean ≈ 0.31 Hₛ. A bridge from the model
  would be ≈ 1.5 times the sea's typical envelope, ≈ 2.3 times its energy (∝ A²). It would add
  surge forcing rather than dilute it, the opposite of what the bridge is for. If a bridge is kept,
  take its A̅ from the sea, not from the CWE model: e.g. a draw from the Rayleigh envelope of the
  case's JONSWAP, or a low quantile of A̅ | t̅ᶜ_d. Otherwise the JONSWAP gap remains.
  (2) *Whether one GEE dilutes enough.* It adds roughly one group's time, ≈ 10–15 % of a DHG,
  while the surge integrates the energy over ≈ 800 s. If the overshoot is large, one bridge may
  not be enough: judge it by A and v at the extreme, as above. Several bridges, or a bridge
  followed by a gap, are the fallbacks.
  (3) *What the bridge contains.* Between CWEs the long-run sea is irregular, not Gaussian groups:
  the bridge reproduces the envelope's scale, not that content. It does not count as part of a
  DHG, so the response windows exclude it, and it is not screened (E̅ > 1 applies to the DHG
  only).
- *Joins.* The record is a sum, so the Gaussian tails of neighbouring DHGs overlap a little at
  the 10⁻³ quantile: harmless, but either fix the junctions (abut at the thresholds) or draw a gap.
  The screen that rejects a DHG whose GEE envelope the record cuts no longer applies; the
  threshold replaces it. A shorter mean duration than 128 s means more DHGs per record (≈ 90
  at the CWEs' median cluster of 0.9 T₀ˢ ≈ 92 s).
- *Attributing the responses.* One peak per DHG, in a window from its start to the next one's.
  A late peak (slow surge, LAF §5.15) can fall into the next DHG's window, so the window needs a
  rule, e.g. the dominant GEE ± a lag. The response of one DHG spills into the next; that is
  the point, but it makes the comparison with the isolated DHGs not one to one.
- *The responses are no longer independent.* Neighbours share the slow surge (correlation over
  ≈ 800 s). The GPD and the n-of-y calculation assume independent draws: check the serial
  correlation of the peaks and decluster, or count an effective sample size.
- *The probability calculation.* With p_y = P(F > y) per DHG from the fit (rate above the
  threshold u times the GPD exceedance): P(at least one of n exceeds y) = 1 − (1 − p_y)ⁿ, so
  n = ln(1 − 0.95)/ln(1 − p_y). "95 % certainty" has two meanings to keep apart: a 95 % probability
  of exceedance given the fit, or a 95 % confidence bound on n from the uncertainty of the GPD
  parameters (bootstrap or profile likelihood; ξ dominates it in the tail). For the paper, give
  both, and n against y next to the long-run time needed for the same exceedance.
- *Test first.* One record on LEH and one on LAF (the two ends of the slow-surge share): A at the
  extreme against the CWEs', the 99th percentile against the isolated DHG sets and the long runs.

**Addition *(2026-12-19; the author's decision, design by Claude)*: the exact CWEs, run from rest,
become the benchmark of the reconstructions (check (b), now part of the current paper).**
*The point (the author).* Every reconstruction is run in OpenFAST from a FOWT at rest, while the
CWE it rebuilds met a FOWT already moving in the long run. Judging WaveGEn (ERGEEs + reconstruction)
against the long-run CWE peaks therefore charges it with a penalty that is not its own. The fair
reference for WaveGEn is the same CWE run in the same way, isolated and from rest.

*What the three responses of each event separate.*

| Run | Contains |
|---|---|
| F_long: the CWE in the long run (`resp_extremes`) | the waves of the band, and the history before it (slow surge under way, the rest of the sea) |
| F_iso: the exact 1st-order CWE elevation, from rest (set `cwe_iso`) | the waves of the band only |
| F_P1: the ReFoGW_P1, from rest | the reconstructed waves of the band only |

- F_long − F_iso is the cost of isolation, the start at rest. Every isolated-train method pays it
  (NewWave, DHGs, any design wave); it is not WaveGEn's.
- F_iso − F_P1 is what ERGEEs and the reconstruction lose.
- OpenFAST is deterministic and gets the 1st-order elevation only (§2.2). For fixed waves in the
  band, the response can therefore vary only through what lies outside it. The selection effect
  of §5.4 (cause 3: the CWEs keep the favourable part of the scatter) is the history effect seen
  from the other side, not a separate cause. F_iso holds causes 1 and 3 together; cause 2
  (reconstruction error) is what is left between F_iso and F_P1.
- Isolation also removes the 2nd-order forcing between the components inside the band and those
  outside it, which OpenFAST computes over the whole record. That belongs to the isolation part,
  correctly, but should be stated in the paper.

*What the data so far predict.* §5.4: near-exact reconstructions (time NMSE ≤ 0.02) still give
F/F_cwe ≈ 0.96 in the median, pointing to ≈ 4–5 % of bias from the start at rest and ≈ 3–4 % from
the reconstruction (F_P1/F_cwe median 0.92). Check (a) above: the slow-surge amplitude explains
little of the scatter (R² 0.27 → 0.29), pointing to the reconstruction. The two do not conflict:
one is about the bias (median ratios), the other about the scatter (correlations). The benchmark
measures both: median F_iso/F_long against median F_P1/F_iso, and r(F_iso, F_P1) against
r(F_long, F_P1) = 0.42–0.65. A high r(F_iso, F_P1) would mean the reconstruction is sound and the
unexplained scatter comes from the history.

*The input, as it already exists.* `event.Elev` of `BatchReEvent` (`ReEvent.reevent_event`), next to
the reconstructions in `ExtElev/<case>/d100m/<run>/OC4Semi/MaxFair/EV<n>/`, one for each of the
950 events. It is the `lin` column of `time_histories` (`CWEs_<case>.db`), i.e. the 1st-order
elevation of the long run (`Events.jl`): the band [t_lb, t_ub] extended back to the zero
up-crossing before it and then to the zero down-crossing before that, and forward to the next
up-crossing and then the next down-crossing (½–1½ waves at each end, about one wave), so that both
ends lie on zero down-crossings. It is spline-resampled at fₛ onto the record of the
reconstructions (nextpow(2, window), the window centred, zeros outside) on the same time axis. So
the cut CWE and its reconstructions differ only in the wave content. There is no taper: the
elevation is continuous at the ends and its slope jumps there. The author inspected some of the
files and judged them fair as they are (2026-12-19): no taper, no change. The reconstructions also
reach beyond the band, through the Gaussian tails of their GEEs. Both start from rest on the same
axis, and any difference in what precedes the band is part of the reconstruction's effect, which
is what is being measured.

*How it is run.* `ofpipe cwe` (repointed 2026-12-19 from the old `<run>/0/postOFAST/` layout)
writes `outD_EV<run>_<n>_cwe_iso` into
`<FOWT>/HyperGroupsResponse/MaxFair/cwe_iso/`; the campaign script is
`~/OpenFAST_Simulations/cwe_iso_calibration.fish` (10 slots by default). `PostOFastCalibration`
(set `cwe_iso`, tables `cwe_iso_nln_resp`, `cwe_iso_lin_resp`, `CWEs_iso_post.db`) and
`PostSetsCalibration` (`SetsSummary.SETS`) read it like the reconstructions. Its Gₘₐₓ and s_min are
taken from the 1st-pass GEEs, as for the CWEs of the long runs (`cwe_metrics`).

*How it will be reported.* The long runs remain the final target: the DHGs are meant to predict
the long-run extremes, so a DHG set is still judged against the long-run GPD. The benchmark
splits the gap rather than replacing that comparison:
- the efficiency of WaveGEn: P1 against iso (EL₀(P1)/EL₀(iso), ΔQ₂, Δσ and Δξ of the GPDs over the
  same u);
- the isolation penalty: iso against long, a property of isolated trains in general and the
  ceiling of any from-rest method;
- the DHGs against both.

*Open.* The event-by-event comparison (F_P1/F_iso, F_iso/F_long, as `paired_recon` of
`PostSetsCalibration` does for P1 against all GEEs), once the runs exist. The variant with a lead-in
(the band preceded by 1–2 T₀ˢ of the long run's 1st-order record, §5.4 "Open") would show how much
history has to be restored. It needs new input files, cut again from `Full.Elev` or the `lin`
column of `Decomposition_*.db`. Not decided.

**Addition *(2026-12-19; the author's idea, the alignment by Claude)*: the state of the FOWT at the
start and the peak of each run (`StateSnapshots.jl`).** *The idea (the author).* The runs of the
sets all start at rest, so the fair comparison is the state of the FOWT in the long run at the
equivalent of that start, and at the peaks. The author proposed placing that start in the long
run by the time the cwe_iso run takes from its start to its peak, counted back from the long-run
peak. *Refinement (Claude, agreed).* The start is known exactly without the isolated runs:
`event.Elev` and the reconstructions are the long-run window on the grid of `record_grid`
(`ReEvent.reevent_event`), on the CWE's time axis (t = 0 at the long-run peak). So their OpenFAST
runs start at t_peak + t₀ of the long run, t₀ the first time of that grid. The two rules agree
only when the isolated run peaks on the same wave as the long run. The ReFoGWs_P1 do so in 71 %
of the 950 events within 2 s (51 % LAF to 88 % LEH; offsets 10–90th −8.2 to +10.2 s), and the
first 79 cwe_iso runs of LEH in 94 %. When the peak moves, the peak-based rule would read the long
run up to ≈ 10 s away from the moment the same waves began. *Stored (author's choices).* Raw
values only: surge, heave [m], pitch [deg] and their rates by central differences, in
`state_snapshots` of `HyperGroupsResp_<case>.db`. No slow-surge low-pass: in long run 1 the
wave-frequency motion holds 87 % (LAF) and 99 % (LEH) of the variance of the surge velocity and
6 % and 68 % of the displacement's, so a raw velocity mostly gives the phase of the current wave;
the slow state (A of check (a)) needs the time series, not these points. On LEH the long-run start
lies 22–339 s before the peak (median 62 s).

**Results *(2026-12-19)*: the first split of the gap, isolation against reconstruction.** The 950
cwe_iso runs (`cwe_iso_calibration.fish`), `PostOFastCalibration` (`cwe_iso`, `fresp` and `fstats`,
calibration settings), `StateSnapshots` (the 7 cases, every source) and `PostSetsCalibration`
(`CWEs_iso_summary.csv`) were run by the author. The event-by-event numbers below were computed by
Claude from the 1st-order response tables and `resp_extremes` (inline, not yet a script; F the
peak fairlead tension):

| Case | Tₚ [s] | F_iso/F_long median (10–90th) | F_P1/F_iso median (10–90th) | F_P1/F_long | r(long, iso) | r(long, P1) | r(iso, P1) | F_iso ≥ F_long |
|---|---|---|---|---|---|---|---|---|
| LAE | 8 | 0.951 (0.831–1.046) | 0.974 (0.918–1.025) | 0.931 | 0.45 | 0.46 | 0.89 | 27 % |
| LAF | 8 | 0.970 (0.844–1.063) | 0.973 (0.884–1.035) | 0.925 | 0.74 | 0.65 | 0.83 | 36 % |
| LCF | 10 | 0.966 (0.879–1.078) | 0.951 (0.842–1.037) | 0.909 | 0.64 | 0.55 | 0.70 | 28 % |
| LCG | 10 | 0.982 (0.859–1.080) | 0.934 (0.812–1.022) | 0.915 | 0.67 | 0.42 | 0.65 | 36 % |
| LCH | 10 | 0.964 (0.841–1.096) | 0.925 (0.808–1.030) | 0.889 | 0.63 | 0.51 | 0.69 | 35 % |
| LEG | 12 | 0.992 (0.898–1.067) | 0.959 (0.835–1.044) | 0.933 | 0.78 | 0.50 | 0.63 | 41 % |
| LEH | 12 | 0.998 (0.893–1.094) | 0.947 (0.834–1.045) | 0.933 | 0.67 | 0.54 | 0.70 | 49 % |
| Pooled (950) | | 0.977 | 0.953 | 0.920 | 0.66 | 0.52 | 0.72 | 36 % |

(Pooled r on F̅ᵢ standardised within each case. F_P1/F_long pooled 0.920 is the §5.4 value, a check
of the pairing.)

Per case against the long runs (`PostSetsCalibration`; cwe_iso / ReFoGWs_P1):

| Case | ΔQ₂ [%] | EL₀ [%] | EL₀(P1)/EL₀(iso) | Δσ [%] | Δξ |
|---|---|---|---|---|---|
| LAE | −8.8 / −14.2 | 61 / 50 | 0.81 | +54 / +8 | −0.42 / −0.15 |
| LAF | −5.6 / −10.7 | 73 / 56 | 0.77 | +25 / +25 | −0.17 / −0.21 |
| LCF | −7.3 / −20.7 | 60 / 37 | 0.63 | +71 / +54 | −0.19 / −0.15 |
| LCG | −3.3 / −15.7 | 73 / 53 | 0.72 | +43 / −14 | −0.17 / −0.14 |
| LCH | −3.4 / −16.8 | 68 / 42 | 0.63 | +73 / +4 | −0.30 / −0.13 |
| LEG | −0.7 / −7.9 | 79 / 56 | 0.72 | +60 / +40 | −0.17 / −0.25 |
| LEH | −0.3 / −9.2 | 83 / 58 | 0.70 | +40 / +53 | −0.08 / −0.28 |

*Reading.*
- *Bias.* Of the median shortfall of the reconstructions against the long runs (F_P1/F_long 0.920),
  isolation (the start at rest) accounts for ≈ 2.3 % (F_iso/F_long 0.977) and the reconstruction
  for ≈ 4.7 % (F_P1/F_iso 0.953). The §5.4 estimate from the near-exact reconstructions (≈ 4–5 %
  isolation, 3–4 % reconstruction) had the split the other way round.
- *The isolation penalty follows Tₚ, i.e. the share of the slow surge in the extreme (§3.6: ≈ 60 %
  at 8 s, 11 % at 12 s).* F_iso/F_long is 0.951–0.970 at Tₚ = 8 s, 0.964–0.982 at 10 s and 0.992–0.998
  at 12 s; on the set medians ΔQ₂ falls from −5.6…−8.8 % to −0.3…−0.7 %. The reconstruction loss
  runs the other way: smallest at 8 s (0.973–0.974), largest at 10 s (0.925–0.951). The two together
  explain why the total shortfall did not follow the slow-surge share (§5.4, cause 1, "Against it").
- *Scatter.* Isolation alone keeps r(long, iso) = 0.66 pooled (R² ≈ 0.44), the reconstruction of the
  isolated event r(iso, P1) = 0.72 (R² ≈ 0.52): both lose a similar part of the variance, which
  compounds to r(long, P1) = 0.52 (R² 0.27, as in check (a)). At LAE the history dominates (r(long,
  iso) 0.45 against r(iso, P1) 0.89); at Tₚ = 10–12 s the reconstruction loses more.
- *Isolation is not a one-way loss.* 36 % of the isolated CWEs respond at least as strongly as in the
  long run (27 % LAE to 49 % LEH): the state the history leaves can also oppose the train.
- *Efficiency.* From rest, the exact CWEs exceed the long-run threshold in 60–83 % of the events,
  the ceiling of any from-rest method on these events; the ReFoGWs_P1 reach 63–81 % of it
  (EL₀(P1)/EL₀(iso)). Over the threshold both sets have a wider body and a lighter, bounded upper
  tail than the long runs (Δσ > 0 and Δξ < 0 in almost every case), cwe_iso as much as the
  reconstructions: the lighter tail of the from-rest sets is not the reconstruction's.

*For the DHGs.* Judged against the long runs they carry the isolation penalty too: ≈ 3–5 % of the
median at Tₚ = 8 s, ≈ 2–4 % at 10 s and < 1 % at 12 s, independent of the generator.

*Open.* The state snapshots (`state_snapshots`, the 7 cases) are stored, not yet analysed: the state of
the long run at the start of the isolated runs against F_iso/F_long, and the states at the peaks of
the sets against the long runs'. Four long-run starts lie before their runs, with NULL values
(see the addition below; first logged as one). The event-by-event table above is not yet produced by
a script (`paired_recon` of `PostSetsCalibration` takes the reconstructions only).

**Addition *(2026-12-19; questions by the author, numbers by Claude)*: first readings of
`state_snapshots`, the surge at the response peak.** Medians over the events (the DHGs: 200 per
case) of the rows at `instant = 'peak'`. The numbers were computed inline from the 7
`HyperGroupsResp_<case>.db` and `resp_stats` (`PtfmSurge`) of `OFastResp_<case>.db`; no script yet.
Four long-run starts lie before t = 0 and hold NULL values: LAE EV_9_3 (−9.4 s), LAF EV_14_5
(−29.3 s), LCF EV_1_1 (−16.4 s) and LCG EV_8_1 (−21.3 s). They are early peaks with long windows
(t_to_peak −149 to −198 s) and are left out.

*Surge velocity at the peak [m/s]:*

| Case | Tₚ [s] | long | cwe_iso | refogws | refogws_p1 | dhg |
|---|---|---|---|---|---|---|
| LAE | 8 | 0.543 | 0.542 | 0.555 | 0.536 | 0.611 |
| LAF | 8 | 0.657 | 0.649 | 0.675 | 0.678 | 0.711 |
| LCF | 10 | 0.919 | 0.889 | 0.876 | 0.876 | 0.938 |
| LCG | 10 | 1.101 | 1.077 | 1.090 | 1.082 | 1.055 |
| LCH | 10 | 1.124 | 1.100 | 1.134 | 1.119 | 1.118 |
| LEG | 12 | 1.267 | 1.236 | 1.245 | 1.233 | 1.250 |
| LEH | 12 | 1.365 | 1.325 | 1.387 | 1.380 | 1.319 |

- Within a case the sources agree to about 3–4 %, and their 10–90th ranges overlap almost
  entirely. The exception is the DHGs at Tₚ = 8 s, 8–12 % faster. cwe_iso lies 1–3 % below the
  long run in every case.
- The velocity is positive in every case, so the peak comes while the platform moves downwave.
  Across cases it grows with the sea state (×2.5 from LAE to LEH). It is mostly wave-frequency
  motion (87–99 % of the variance of the surge velocity, above), so it marks the phase of the
  current wave. It does not separate the sources and says little about the slow-drift state.

*Surge displacement at the peak: two scales, both valid (the author's point on the raw one).* Raw
surge is the physical offset of the platform, and the fairlead tension responds to the total
offset, mean included. Raw medians therefore compare both between the sources of a case and
across cases: "how far the platform goes at an extreme". Within a case, all sources share the
case's μ and σ, so normalising does not change their comparison. Normalising by the long-run mean
and std of the case, (x − μ)/σ, answers a different question: how unusual the offset is for its
own sea state. The long-run means and stds differ between cases: μ = 0.92, 1.12, 0.64, 0.78, 0.90,
0.46, 0.58 m and σ = 1.23, 1.45, 0.96, 1.11, 1.27, 1.08, 1.24 m (LAE … LEH; `resp_stats`, the mean
over runs 1–20). At the peak, μ is 15–25 % of the median surge, most at Tₚ = 8 s.

Median surge at the peak, raw [m]:

| Case | Tₚ [s] | long | cwe_iso | refogws_p1 | dhg | long − iso | iso − P1 |
|---|---|---|---|---|---|---|---|
| LAE | 8 | 3.82 | 3.59 | 3.33 | 3.65 | 0.22 | 0.26 |
| LAF | 8 | 4.70 | 4.48 | 4.03 | 4.09 | 0.22 | 0.45 |
| LCF | 10 | 2.58 | 2.46 | 2.08 | 2.53 | 0.12 | 0.38 |
| LCG | 10 | 3.31 | 3.03 | 2.55 | 3.30 | 0.28 | 0.48 |
| LCH | 10 | 3.85 | 3.73 | 3.09 | 3.75 | 0.12 | 0.64 |
| LEG | 12 | 2.59 | 2.55 | 2.24 | 2.39 | 0.03 | 0.31 |
| LEH | 12 | 3.27 | 3.33 | 2.96 | 3.14 | −0.06 | 0.37 |

The same medians as (x − μ)/σ, with the long run at the start of the isolated runs:

| Case | long | cwe_iso | refogws_p1 | dhg | long, start |
|---|---|---|---|---|---|
| LAE | 2.35 | 2.17 | 1.96 | 2.22 | −0.30 |
| LAF | 2.47 | 2.32 | 2.01 | 2.05 | 0.00 |
| LCF | 2.02 | 1.90 | 1.50 | 1.97 | −0.21 |
| LCG | 2.29 | 2.03 | 1.60 | 2.27 | −0.35 |
| LCH | 2.32 | 2.23 | 1.72 | 2.24 | −0.27 |
| LEG | 1.97 | 1.94 | 1.65 | 1.79 | −0.11 |
| LEH | 2.17 | 2.21 | 1.91 | 2.06 | −0.21 |

- *Across cases (raw), the offset at the extreme follows Tₚ before Hₛ.* LAF (Hₛ 6 m, Tₚ 8 s)
  reaches 4.7 m, more than LCH or LEH (Hₛ 8 m). LCF and LEG are the lowest. This fits slow surge
  carrying more of the extreme at short Tₚ (§3.6). Normalised, the long-run peaks fall in a narrow
  band, 2.0–2.5 σ.
- *Between sources the order is the same in every case: long ≥ cwe_iso > refogws_p1.* The start at
  rest costs 0.1–0.3 m at Tₚ = 8–10 s and nothing at 12 s. The reconstruction costs more,
  0.26–0.64 m, most at 10 s, as in the split of the tension above. The DHGs lie near cwe_iso,
  except at LAF and LEG.
- *The long run at the start.* In the median it stands at or slightly below its mean (−0.35 to
  0 σ) at the instant the isolated runs start.
- *Caveat for the from-rest sets on the normalised scale.* They start at surge 0, not at μ.
  Subtracting the long-run μ from them treats them as if they had the full offset. The error is
  smaller than μ suggests: their shortfall at the peak (≤ 0.3 m) is well below μ (0.46–1.12 m).
  Either most of the offset builds up during the run, or the long run is not fully at its mean
  either. The sets compare with each other on either scale, as they all start from rest.
- The velocities are not normalised: σ of the surge velocity is not stored and would have to come
  from the long-run outputs.

**Addition *(2026-12-19; question by the author, numbers by Claude)*: the isolation penalty is a
surge deficit at the peak, and the raw state at the start does not predict it.** Event by event
(946 events, the four NULL starts left out; inline, the 1st-order `cwe_iso_lin_resp.F_max` against
`resp_extremes`, the per-case medians of F_iso/F_long reproduce the table above).

*(a) F_iso/F_long against the long-run state at the start of the isolated runs.* Spearman ρ per
case, with surge as (x − μ)/σ and surge velocity over its std at the start: |ρ| ≤ 0.25 for every
variable (surge, surge velocity, heave, pitch, pitch rate, t_to_peak) and case. Most are not
significant; the largest are at LEH (surge velocity +0.22, pitch rate −0.25, surge +0.17). A
pooled linear fit on all six (F_iso/F_long over its case median) gives R² = 0.02. Binned on the
start surge, the pooled medians stay within 0.98–1.02 of the case median, and 0.998 against 1.002
for start velocities upwave and downwave.

*(b) F_iso/F_long against the difference at each run's own peak, cwe_iso − long.* Spearman ρ of
the surge difference: 0.84–0.97 per case (pooled 0.88), and 0.95–0.98 over the events whose
isolated run peaks on the same wave (start-to-peak times within 2 s: 63 % LAF to 94 % LEH). The
median surge difference: −0.38 (LAE), −0.29 (LAF), −0.16 to −0.18 (Tₚ = 10 s), +0.03 to +0.04 m
(Tₚ = 12 s). The pitch difference explains nothing (|ρ| ≤ 0.17).

*Reading.*

- The missing history acts on the fairlead tension through the surge offset at the peak. When
  both runs peak on the same wave, the tension ratio and the surge difference rank almost the same.
- The raw state at the start does not carry that information, for three reasons:
  - The start lies 75–200 s before the peak, about one slow-surge period or more. The effect of a
    start state on the peak then depends on the slow-surge phase over that interval, and a plain
    correlation averages it out.
  - The raw values are mostly wave-frequency motion (87–99 % of the velocity variance, above).
  - Part of the penalty is the mean-drift build-up that every from-rest run lacks. That is a common
    bias and cannot correlate with the differences between events.

*Idea (the author, 2026-12-19; not decided): chain the DHGs into one elevation record*, with rest
or a small auxiliary group between them, so each DHG meets a FOWT already in motion. It addresses
the isolation penalty, ≈ 3–5 % of the median at Tₚ = 8 s, where the DHGs are weakest (§5.15 LAF).
By (b), it helps only if it restores the *slow* surge state (offset and phase) that the long run
has when the group arrives:

- Rest between DHGs lets the mean offset decay, since the drift force needs waves. A low-energy
  filler keeps it.
- A DHG is an extreme group, so the state it leaves is larger than the long run's typical one
  (median near μ at the start). The gap must be long against the slow-surge decay, or the DHGs stop
  being independent samples.
- The state can also oppose the group: 36 % of the isolated CWEs respond at least as strongly as in
  the long run.
- An initial mean offset in OpenFAST would fix the bias but not the scatter.
- The target for any such design: the distribution of the start state, low-passed, of the long runs.

*Open.* The next test: low-pass the long-run surge, take its displacement and velocity at the start,
propagate them to the peak as a free slow-surge oscillation, and compare with the surge difference
of (b). It needs the long-run time series (≈ 3 min per case to read, as `StateSnapshots`) and the
slow-surge period and damping of the platform. Whether ElastoDyn takes initial platform velocities
is not checked.

### 5.15 The first DHG set (LEH): the median reaches the CWEs, the upper tail comes from overlapping groups *(2026-12-16; analysis, open; observations and ideas by the author, checks by Claude)*

**What was run.** `DHGenerator` on the direct model (§5.12), LEH, 200 DHGs of 256 s, no energy
screening (`DHGs`), Sₘₐₓ ≤ 0.4 (§5.13); OpenFAST with its 2nd-order waves; `PostOFastCalibration`
(set `dhg`). Peak fairlead tension as Fi = (F − F_ref)/F_ref, F_ref = 611 kN:

| Set | n | min | 5 % | 25 % | median | 75 % | 95 % | 99 % | max |
|---|---|---|---|---|---|---|---|---|---|
| CWEs (long runs) | 136 | 1.05 | 1.07 | 1.12 | 1.23 | 1.38 | 1.68 | 1.90 | 2.25 |
| ReFoGWs_P1 | 136 | | | | 1.12 | | | | 1.98 |
| ReFoGWs | 136 | | | | 1.13 | | | | 2.12 |
| DHGs | 200 | 0.34 | 0.56 | 0.86 | 1.29 | 1.90 | 3.22 | 4.38 | 5.41 |

**What works.**

- The median reaches the CWE level (1.29 against 1.23), which the reconstructions do not
  (1.12–1.13, §5.4).
- The response peak comes where it is placed: median time 127.75 s, the centre of the realisation.
- The steepness limit holds: linear Sₘₐₓ at most 0.37; with OpenFAST's 2nd-order waves at most
  0.43, 4 of 200 above 0.4, none above 0.5 (§5.13).
- The energy predicts the response much better than for the reconstructions: F̅ᵢ = 0.89·E̅^0.945,
  r(Fi, E̅) = 0.83 (reconstructions b 0.41–0.44, r 0.51–0.54). The set's own E̅₉₉ₜₕ is 1.183
  (the screening used 1.315 of ReFoGWs_P1). 131 of 200 DHGs exceed the 99th percentile of the
  long runs (ReFoGWs 86/136, ReFoGWs_P1 79/136).

**Observations (author).**

1. *Unrealistic wave heights.* #142 (Fi 5.41), #198, #96 have Hmax above 20 m. Three such trains
   in 200 is far more than the sea state produces.
2. *The phase model in the generator.* Its dry-run figure looked wrong, while the phases stored in
   `DHG_<case>.db` look normal.
3. *Energy and steepness against the reconstructions.* The energy of the DHGs is shifted to lower
   values, and the steepness limit is still high.

**Checks (2026-12-16).**

- *The wave heights against the sea.* The linear elevation of the 20 LEH runs holds 15,275 waves
  (`comp_pars` of `Decomp_<case>.db`, T_z ≈ 10.3 s). The Rayleigh most probable maximum,
  √(ln N/2) = 2.19 Hₛ (16.9 m, Hₛ = Hm0 = 7.69 m), is above what the runs reach: the largest wave
  is 14.89 m = 1.94 Hₛ, the run maxima about 14 m (per run the Rayleigh value is 1.82 Hₛ). The
  largest CWE has Hmax 1.94 Hₛ, the reconstructions at most 1.95 Hₛ. In the DHGs 11 have
  Hmax > 2.35 Hₛ, up to 2.93 Hₛ. A wave of 2.6 Hₛ (20 m) has a Rayleigh exceedance probability
  of about 1.4·10⁻⁶ per wave, about 0.02 expected in all 20 runs; 2.93 Hₛ about 3.5·10⁻⁸. (A
  value of 2.33 Hₛ given in the session before was wrong. The NewWave of `HyperGroupsResponse`
  takes T_z ≈ 4.8 Tₚ, `issues.md`, so about 2,700 waves instead of 15,000.) These DHGs drive the
  GEV of the set to ξ = 0.22, σ = 0.53 and a 99th percentile of 5.25 (long runs σ = 0.11, 2.65).
  The response follows Hmax closely (r 0.90).
- *The amplitudes are not the cause; their overlap is.* The GEE amplitudes of the DHGs are those
  of the data: largest A̅ per event mean 0.849, max 1.175 (LEH kept CWEs 0.862, 1.109); events with
  two or more GEEs above A̅ = 0.75, 27 % (32 %). The peak of their summed envelope
  Gₘₐₓ = maxₜ Σ A̅ₙ exp(−((t − t̅ᶜₙ)/T̅ₙ)²) (normalised units, as `gauss_fun`) is not:

  | Set | median | 95 % | 99 % | max |
  |---|---|---|---|---|
  | CWEs, all kept (P1, 471) | 0.892 | 1.088 | 1.179 | 1.212 |
  | CWEs, LEH kept (79) | 0.914 | 1.117 | 1.186 | 1.212 |
  | DHGs, LEH (200) | 0.948 | 1.384 | 1.577 | 1.703 |

  Gₘₐₓ predicts the Hmax of a DHG (r 0.91) and its response (r 0.87). 28 DHGs have Gₘₐₓ above the
  largest of the data (1.212): all 11 with Hmax > 2.35 Hₛ are among them, median Fi 2.90; the
  other 172 reach at most 2.09 Hₛ, median Fi 1.17. In #142, #198, #96 (Gₘₐₓ 1.49–1.59, at
  t̅ ≈ −0.36 to 0.12) two to four GEEs of A̅ ≈ 0.65–1.0 lie within about one T₀ₚ of the crest,
  and the phase model locks all of them to it (§5.10). Why they overlap more than in the data is
  the next check: not their amplitudes, but their spacing against their widths. The fixed count
  of 7 GEEs per DHG (LEH kept CWEs 4.9 on average; `issues.md`) adds to the overlap. The
  dominant group of the three lies near the crest (t̅ᶜ_d −1.0 to +0.27), so the heavy tails of
  `tcd_dom` (§5.14) are not their cause.
- *Neighbouring GEEs: the amplitudes are not tied, the spacing and the widths are* (the author
  asked whether A̅ | t̅ᶜ_d misses the interplay of the dominant GEE and its neighbours, e.g. "if
  A̅₁ > x then A̅₂ < y"; kept GEEs of the kept CWEs, P1, against the LEH DHGs, whose amplitudes are
  independent given t̅ᶜ_d and so give the model's baseline). j = 1 the dominant GEE (largest A̅),
  j = 2 its nearest neighbour in t̅ᶜ_d:

  | | CWEs pooled (434) | CWEs LEH (67) | DHGs LEH (200) |
  |---|---|---|---|
  | Median A̅₁ / A̅₂ | 0.863 / 0.579 | 0.866 / 0.619 | 0.863 / 0.553 |
  | Spearman ρ(A̅₁, A̅₂) | +0.10 | +0.06 | +0.31 |
  | Median A̅₂, lower → upper tercile of A̅₁ | 0.569 → 0.584 | 0.573 → 0.578 | 0.476 → 0.593 |
  | Spacing d₁₂, median (10–90 %) | 0.52 (0.34–0.84) | 0.46 (0.34–0.73) | 0.47 (0.33–0.73) |
  | Neighbour's envelope at the dominant centre / A̅₁, 90 % / 99 % | 0.05 / 0.12 | 0.06 / 0.08 | 0.25 / 0.45 |

  In the data A̅₂ does not depend on A̅₁ (A̅₂/A̅₁ falls only because A̅₁ grows), and consecutive GEEs
  are weakly positively correlated (ρ +0.20 pooled, +0.32 LEH; DHGs +0.14): there is no "large
  then small" to model. The amplitudes and the spacing match; the neighbour's contribution at the
  dominant centre is five times larger in the DHGs, which with the same amplitudes and spacing
  comes from the widths. Over all consecutive pairs, s = Δt̅ᶜ/(T̅_a + T̅_b):

  | | ρ(Δt̅ᶜ, T̅_a + T̅_b) | s at 1 / 5 / 50 % | pairs with s < 0.75 |
  |---|---|---|---|
  | CWEs pooled (2511 pairs) | +0.79 | 0.80 / 0.87 / 1.09 | 0.4 % |
  | CWEs LEH (308) | +0.81 | 0.83 / 0.86 / 1.04 | 0 % |
  | DHGs LEH (1200) | −0.02 | 0.43 / 0.55 / 1.13 | 18 % |

  In the data the spacing grows with the widths and s has a floor near 0.8, most likely a
  property of the regression: two Gaussians closer than that cannot be told apart, and ERGEEs fits
  them as one wider, larger GEE. The generator draws the centres first (t̅ᶜ_d, Δt̅ᶜ_d), then
  A̅ | t̅ᶜ_d and T̅_d | A̅, so nothing ties the widths to the spacing: 153 of 200 DHGs have a pair
  with s < 0.8. All 28 DHGs with Gₘₐₓ above the data's maximum have such a pair; of the 47 DHGs
  without one, none exceeds it. Most such pairs are harmless; they give the extreme envelope
  peaks when both GEEs are large and near the crest. The missing dependence is therefore between
  the placement and the widths, not between the amplitudes.
- *The resolution floor of ERGEEs.* The 1st-pass GEEs start from the local maxima of the
  envelope above `MinPeakVal` and at least `MinPeakDist` = 4Tᵢ (0.287 T₀ₚ) apart, with no
  prominence condition (`peaks_max_ext`). Two GEEs are therefore told apart if their summed
  envelope has two maxima at least `MinPeakDist` apart: a deterministic test of
  (A̅₁, T̅₁, A̅₂, T̅₂, Δt̅ᶜ). In terms of s it depends on the amplitude and width ratios; the smallest
  s with two maxima (two Gaussians A exp(−((t − t̅ᶜ)/T̅)²)):

  | A̅₂/A̅₁ \ T̅₂/T̅₁ | 0.5 | 0.75 | 1.0 | 1.5 | 2.0 |
  |---|---|---|---|---|---|
  | 1.0 | 0.70 | 0.76 | 0.71 | 0.75 | 0.70 |
  | 0.8 | 0.67 | 0.71 | 0.81 | 0.79 | 0.72 |
  | 0.6 | 0.63 | 0.87 | 0.89 | 0.83 | 0.75 |
  | 0.4 | 0.92 | 0.99 | 0.97 | 0.88 | 0.79 |
  | 0.2 | 1.17 | 1.15 | 1.09 | 0.96 | 0.85 |

  Equal amplitudes and widths give 1/√2; a small neighbour on the flank of a large group needs up
  to about 1.2. The floor near 0.8 of the data is the mix of these. Pairs that pass the test:
  CWEs pooled 94 % (events with every pair passing 73 %), CWEs LEH 94 % (77 %), DHGs LEH 76 %
  (20 %) (*recomputed 2026-12-17* with the exact pointwise test: CWEs pooled 94.1 % (72 % of the
  events with two or more GEEs), LEH 93.8 % (76 %); without the condition of `MinPeakDist`, two
  maxima only, 96.7 % (83 %) and 96.8 % (88 %); the DHG figures not rechecked, their files are
  gone); the smallest s of a failing pair is 0.66 in the data (most above 0.75) and 0.34 in the
  DHGs. The test is not exact on the data, since ERGEEs detects the peaks on the measured envelope
  (other groups included) and the joint fit then moves and widens the GEEs; the data's failures
  are marginal, the DHGs' far off. The 39 LEH DHGs whose pairs all pass respond like the CWEs
  above the median: Fi 5/25/50/75/95 % and max 0.49, 0.67, 1.20, 1.46, 1.74, 2.16, Hmax at most
  1.90 Hₛ (CWEs 1.07, 1.12, 1.23, 1.38, 1.68, 2.25, 1.94 Hₛ; the other 161 DHGs 0.56, 0.87, 1.32,
  2.06, 3.35, 5.41, 2.93 Hₛ). The lower tail stays wide (idea 3). An indication only: n = 39, and
  keeping whole DHGs is not the same as redrawing a GEE.
- *The phases.* The stored phases follow the model (#96: n = 4 model mean 2.01 rad, stored 2.04;
  n = 5, 1.99 against 1.71, within the spread at |u| ≈ 0.7). Sanity check 4 plots the 7 phases
  of the last DHG only, over |t̅| ≤ 3 Tₚ, against the model's mean, so it shows few points, some of
  them far from the crest where the phases are nearly uniform (fixed 2026-12-16: all the DHGs kept,
  with the model's 10–90 % band; in a dry run of 20 LEH DHGs 80.0 % of the 140 phases lie inside it).
- *Energy and steepness.* E̅ < 1: 40 of 200 DHGs, 10/136 ReFoGWs_P1, 4/136 CWEs (CWE min 0.79,
  mean 1.74). The largest linear Sₘₐₓ: DHGs 0.37, ReFoGWs_P1 about 0.52, CWEs about 0.54. The DHGs
  are not steeper than the data at the top; the limit of 0.4 does not bind on them, and it would
  reject trains as steep as real CWEs. About a quarter of the DHGs (52) have Fi < 0.86, below the
  smallest CWE peak (1.05); 34 of them have E̅ < 1.
- *Wave descriptors of the CWEs against their peak tension* (the author asked about the SIWEH
  groupiness; `params_lin` joined to `resp_extremes`, linear elevation, Spearman ρ within each
  case):

  | Case | GF_siweh | E_siweh | Hmax/Hₛ | E̅ | Sₘₐₓ | ΔTₑᵥ | N_runs | j_max |
  |---|---|---|---|---|---|---|---|---|
  | LAE | +0.27 | +0.24 | +0.30 | +0.33 | +0.05 | +0.07 | +0.10 | +0.35 |
  | LAF | +0.26 | +0.16 | +0.43 | +0.22 | +0.02 | +0.21 | +0.10 | +0.24 |
  | LCF | +0.22 | +0.32 | +0.43 | +0.31 | +0.21 | +0.13 | +0.05 | +0.23 |
  | LCG | +0.21 | +0.17 | +0.31 | +0.13 | +0.03 | +0.14 | +0.16 | +0.25 |
  | LCH | +0.21 | +0.25 | +0.41 | +0.26 | +0.05 | +0.11 | +0.01 | +0.25 |
  | LEG | +0.19 | +0.34 | +0.48 | +0.32 | +0.16 | +0.03 | −0.00 | +0.18 |
  | LEH | +0.14 | +0.35 | +0.35 | +0.27 | +0.15 | −0.00 | +0.01 | +0.23 |
  | Median | +0.21 | +0.25 | +0.41 | +0.27 | +0.05 | +0.11 | +0.05 | +0.24 |

  The groupiness factor GF = σ(E)/Ē is positive in every case but weak (median 0.21), a little
  stronger at Tₚ = 8 s (0.26–0.27) than at 12 s (0.14–0.19), in the direction of the share of the
  slow surge (§3.6), but by little. Hmax/Hₛ is the strongest descriptor (0.41); Sₘₐₓ is nearly
  unrelated to the peak tension (0.05), as expected if it follows the local frequency (§5.13,
  addition). All are weak partly by construction: the CWEs are selected as extremes, so the range
  of the response is restricted; over the wider range of the DHGs the correlations are much
  higher (Hmax 0.90). GF does not depend on the energy level, so it can say whether the shape of
  the energy in time matters once the energy is known: a partial correlation (GF given E̅ or Hmax)
  would test it. GF was not stored for the DHGs and the reconstructions (`HyperGroupsResp`); it
  belongs in the table of idea 8 (stored since 2026-12-17, `GF_siweh`: idea 8).
- *The number of GEEs per DHG (2026-12-16; kept GEEs of the kept events, pooled P1, 471 events;
  a scratch script, not kept).* The generator gives every DHG of every case 7 GEEs, 3 + 1 + 3 about
  the central one (`issues.md`). Kept GEEs per event in the data: mean 6.33, median 6, 90 % 11,
  range 1–38, most often 4–5; per case LAE 6.20, LAF 9.27, LCF 5.27, LCG 6.56, LCH 6.65, LEG 6.00,
  LEH 4.90. Before / after the central GEE (the one closest to the response peak, §5.14): pooled
  2.63 / 2.70; more before at LAE (2.89 / 2.30) and LCG (3.04 / 2.52), about even at LAF (4.24 /
  4.03), more after at LEG (2.20 / 2.80) and LEH (1.61 / 2.29). No GEE before the central one in 12
  % of the events (LEG 23 %, LEH 28 %), none after in 15 %.

  A band-fill rule was tested: draw the band (lead before and lag after t = 0) and place GEEs from
  the central one outward with draws of Δt̅ᶜ_d while their centres stay inside it, so that the count
  follows from the band and the spacing. All kept GEE centres lie inside their band, and the
  model's Δt̅ᶜ_d matches the data (median 0.574 against 0.576 T₀ₚ). Filled up to the edges, the
  rule overcounts by 1.2 GEEs (mean 7.5): the outer GEEs of the data lie a median 0.39 T₀ₚ (10–90 %
  0.17–1.0) inside the edges. With that margin on each side and each event's own band, the means
  per case are reproduced (6.30, 9.68, 4.67, 6.50, 6.82, 5.71, 5.05; all 6.31), Spearman 0.84
  event by event; a fixed margin leaves a side empty too often (none before 20 % against 12 %).
  Lead and lag are independent (ρ 0.05), each best fitted by a LogNormal (KS D 0.047, 0.038). From
  the pooled fits the rule gives mean 5.8, median 5, the same for every case: the case differences
  come from the band length (mean lead + lag 4.61, 6.77, 3.58, 4.75, 4.97, 4.16, 3.85 T₀ₚ, same
  order of cases), which would need a model of the band conditioned on the sea state.

  *Not adopted (the author, 2026-12-16):* unnecessarily convoluted. The duration of a DHG stays
  fixed per case, rounded to the next power of 2, a standardisation for the OpenFAST runs and the
  analysis (ofpipe reads the duration from the input elevation), and the count follows from it by
  inverting the normalisation N̅ = N/(ΔTₑᵥ/T₀ˢ), so that the FWGs fit within that duration: simple,
  if not elegant. On the placement (the author): what comes after the dominant GEE matters less, so
  an asymmetric, left-heavy placement can be considered, which would also give the FOWT an initial
  velocity more consistently before the dominant FWG arrives; a GEE after it cannot be ruled out as
  the one that drives the extreme, it is only less likely. The pooled data are not left-heavy
  (above), so such a placement would be a design choice rather than a fit; open.

  *Decided (the author, 2026-12-17): the count from the most probable duration, not from the
  rounded record; any count, the extra GEE of an even count before the central one; the record the
  duration the GEEs take, to the next power of 2, at least 256 s.*
  - *The rule* (`DHGenerator`): N = ⌊N̅·ΔT̅ₑᵥ·ϵₛₛ⌋ (at least 1), with N̅ and ΔT̅ₑᵥ the most probable
    values of `DHGModel.db`; the record ΔTₑᵥ = max(nextpow2(T₀ₛ·N/N̅), 256 s), T₀ₛ·N/N̅ the duration
    of N GEEs by the definition of N̅ (GEEs per T₀ₛ). `tcr_cond_samp` (since the same day `gee_place`,
    idea 7b) places ⌈(N − 1)/2⌉ GEEs before the central one and ⌊(N − 1)/2⌋ after it.
  - *Before* (until 2026-12-16): the band W = max(nextpow2(ΔT̅ₑᵥ·ϵₛₛ·T₀ₛ), 128 s), N = ⌊N̅·W/T₀ₛ⌋ + 1
    made odd, the record 2W ≥ 256 s. The count followed the power of 2 of W, so it took only the
    values 7 and 15: with the MPVs of 2026-12-16 (N̅ 6.051, ΔT̅ₑᵥ 29.31) the most probable duration
    exceeds 128 s in LAE, LAF and LCH (138, 154, 141 s), where W, the count and the record doubled
    (15 GEEs, 512 s).
  - *The counts* (reference Hₛ, Tₚ of `CalibrationData.db`; the data: GEEs per kept event, P1,
    all 1st-pass GEEs / those within the fences):

    | Case | N̅·ΔT̅ₑᵥ·ϵₛₛ | N (before + central + after) | T₀ₛ·N/N̅ [s] | Record [s] | Before | Data, mean |
    |---|---|---|---|---|---|---|
    | LAE | 8.13 | 8 = 4 + 1 + 3 | 135.4 | 256 | 15 / 512 s | 7.1 / 6.2 |
    | LAF | 9.11 | 9 = 4 + 1 + 4 | 152.3 | 256 | 15 / 512 s | 10.2 / 9.3 |
    | LCF | 6.46 | 6 = 3 + 1 + 2 | 101.5 | 256 | 7 / 256 s | 5.7 / 5.3 |
    | LCG | 7.40 | 7 = 3 + 1 + 3 | 118.4 | 256 | 7 / 256 s | 7.3 / 6.6 |
    | LCH | 8.30 | 8 = 4 + 1 + 3 | 135.4 | 256 | 15 / 512 s | 7.6 / 6.6 |
    | LEG | 5.44 | 5 = 2 + 1 + 2 | 84.6 | 256 | 7 / 256 s | 6.8 / 5.8 |
    | LEH | 6.16 | 6 = 3 + 1 + 2 | 101.5 | 256 | 7 / 256 s | 6.0 / 4.9 |

    Against the all-GEE means the count is off by +0.9, −1.2, +0.3, −0.3, +0.4, −1.8, 0: the floor
    (−0.5 on average) about offsets the product of the two MPVs, which lies above the median of
    N̅·ΔT̅ₑᵥ over the events (177 against 156). Variants compared: the same rule with + 1 (9, 10, 7,
    8, 9, 6, 7) and made odd (9, 9, 7, 7, 9, 5, 7) are high in most cases; the median of N̅·ΔT̅ₑᵥ
    times ϵₛₛ follows the all-GEE medians in 6 of 7 cases (not LAF) but needs a new stored value.
  - *Why the 256 s floor.* A record of nextpow2(T₀ₛ·N/N̅) alone would be 128 s for 5–7 GEEs, with no
    room for the widths of the outer groups, the offset of the central one and the spread of the
    intervals: in 10⁵ draws of the placement (intervals 0.287 + Weibull(1.464, 0.355), the central
    GEE from `tcd_dom`), an outer GEE centre falls outside a 128 s record in 11 % (6 GEEs) and 16 %
    (7 GEEs) of the DHGs, and an outer envelope is cut (within 2T̅ of the edge, T̅ ≈ 0.28 T₀ₚ) in 52
    and 68 %; the record would also start inside a group, with a median 15 s before the first
    centre. At 256 s none is outside and 0.1 % are cut (8–9 GEEs), with a median 63 s before the
    first centre. The floor holds up to about 12 GEEs with that room; beyond, the next power of 2
    takes over with less. Twice the power of 2 (the old record) was not kept: it doubles the
    OpenFAST runs of LAE, LAF and LCH for no gain in what the record holds.
  - *The left-first placement* applies only to an even count (LAE, LCF, LCH, LEH here) and is a
    design choice, not a fit (pooled before / after 2.63 / 2.70; LEG and LEH lean after).
  - *Checked:* `test_dhgen.jl` (the counts before and after for N = 1, 5–8); dry runs of the
    generator on LAE (8 GEEs, 256 s) and LEG (5, 256 s), 20 DHGs each, nothing written.
  - *Open.* The count is fixed per case (not sampled per DHG); the DHG sets generated before
    (LEH, 7 GEEs) are on the old rule, and with 6 GEEs the LEH DHGs carry one fewer group.

**Ideas, to discuss (not decided).**

1. *Wave statistics of the sets as targets* (author). Fit distributions to the wave parameters of
   the ReFoGWs_P1 (E̅, Sₘₐₓ, Hmax/Hₛ), to know what to expect of the DHGs; not as thresholds.
   Proposed with it: the CWEs' own (`params_lin`) as the main target, ReFoGWs_P1 as what the 1st
   pass can represent, and Gₘₐₓ from the GEEs; `SetsSummary` already reads the set tables.

   *Decided (the author, 2026-12-17): `StatsERGEEs` fits the wave metrics of the ReFoGWs_P1 of the
   kept events, per case and pooled, one family per metric. Implemented the same day
   (`stats_dataset(…; rp1)`, `RP1_FITS`, `recon_p1_metrics`; `decisions.md`, Database).*
   - *The rule.* `BatchStatsERGEEs` (not `SetsSummary`: the fits are to inform the modelling before
     the generator, and the stage already reads the case databases) takes the metrics of
     `HyperGroupsResponse.WAVE_METRICS` but s_min: E̅ (`E_nrm`), Sₘₐₓ (absolute), Hmax/Hₛ, H₁/₃/Hₛ and
     GF_siweh from `refogws_p1_lin_resp` of `HyperGroupsResp_<case>.db`, Gₘₐₓ from the pass-1 GEEs of
     `gee_pars` of `ERGEEs_<case>.db` (`gee_metrics`, all the GEEs of the event, as
     `resp_correlations`). Only the events kept by the event condition of `CleanDatasets` (§5.2;
     `kept` of `event_flags`, pass 1), so `BatchCleanDatasets` must run first; no fences (the tails
     are what the DHGs are compared on, idea 2). The family of each metric is the best of the pooled
     comparison below: E̅ a GEV, in `GEV_Distros` (its fitted ξ is about 0, the Gumbel); Sₘₐₓ, H₁/₃/Hₛ
     and Gₘₐₓ a LogNormal; Hmax/Hₛ and GF_siweh a Gamma, in `distributions`. The variables are named
     with the suffix `_rp1` (`E_nrm_rp1`, …), so the tables need no schema change. ReFoGWs (both
     passes) and the CWEs' own metrics are not fitted.
   - *The comparison* (read-only scratch script, not kept; 473 kept events: LAE 56, LAF 59, LCF 62,
     LCG 79, LCH 62, LEG 76, LEH 79; maximum likelihood, the Gumbel and the GEV by Nelder–Mead, the
     shifted families with the shift profiled below the minimum; KS p optimistic, the parameters
     being estimated). Pooled data, 1, 5, 25, 50, 75, 95, 99 %, max, skewness:

     | Metric | 1 % | 5 % | 25 % | 50 % | 75 % | 95 % | 99 % | max | skew |
     |---|---|---|---|---|---|---|---|---|---|
     | E̅ | 0.867 | 1.007 | 1.282 | 1.492 | 1.793 | 2.479 | 3.018 | 3.805 | 1.23 |
     | Sₘₐₓ | 0.161 | 0.175 | 0.226 | 0.265 | 0.308 | 0.363 | 0.429 | 0.564 | 0.82 |
     | Hmax/Hₛ | 1.165 | 1.267 | 1.424 | 1.552 | 1.687 | 1.910 | 2.013 | 2.202 | 0.22 |
     | H₁/₃/Hₛ | 0.931 | 1.003 | 1.132 | 1.221 | 1.339 | 1.574 | 1.737 | 1.951 | 0.73 |
     | GF_siweh | 0.640 | 0.833 | 1.040 | 1.225 | 1.410 | 1.662 | 1.851 | 2.112 | 0.20 |
     | Gₘₐₓ | 0.680 | 0.738 | 0.830 | 0.900 | 0.971 | 1.100 | 1.215 | 1.457 | 0.79 |

     Pooled fits, ΔBIC from the best, and the fitted 99 % against the empirical (2-parameter: Normal,
     LogNormal, Gamma, Weibull, InverseGaussian, Gumbel; 3-parameter: GEV, shifted LogNormal, Gamma,
     Weibull):

     | Metric | Best (KS p; q₉₉) | Within ΔBIC 2 | Then | Rejected (ΔBIC > 20) |
     |---|---|---|---|---|
     | E̅ (q₉₉ 3.018) | Gumbel (0.59; 2.961) | – | LogNormal 5.9 (2.834), GEV 6.1 (2.984), InvGaussian 6.4 | Gamma, sh-Weibull, Normal, Weibull |
     | Sₘₐₓ (0.429) | LogNormal (0.51; 0.439) | InvGaussian 0.5, Gamma 2.1 | sh-LogNormal 5.8, GEV 10.5 | Normal, Weibull |
     | Hmax/Hₛ (2.013) | Gamma (0.98; 2.049) | InvGaussian 1.3, LogNormal 1.3 | Normal 4.2, GEV 5.3 | Gumbel, Weibull |
     | H₁/₃/Hₛ (1.737) | LogNormal (0.16; 1.683) | InvGaussian 0.2, sh-LogNormal 1.4 (1.719), GEV 1.4 (1.723) | sh-Gamma 2.7, Gumbel 5.7 | sh-Weibull, Normal, Weibull |
     | GF_siweh (1.851) | Gamma (0.39; 1.937) | Normal 1.4 (1.845) | GEV 2.4, sh-Weibull 3.3, LogNormal 10.0 | – |
     | Gₘₐₓ (1.215) | LogNormal (0.66; 1.204) | InvGaussian 0.5 | sh-LogNormal 3.8, Gamma 6.3, GEV 8.1 | Normal, sh-Weibull, Weibull |

     The GEV of E̅: μ 1.374, σ 0.344, ξ 0.008 (per case −0.15 at LAF, −0.03 to +0.03 in the others),
     so its BIC loses to the Gumbel only by the extra parameter; stored as the GEV. Mean ΔBIC of the
     2-parameter families over the 7 cases and the pool: E̅ Gumbel 0.5, LogNormal 1.3, InvGaussian 1.3;
     Sₘₐₓ LogNormal 1.9, InvGaussian 2.2; Hmax/Hₛ Gamma 0.5, InvGaussian 0.8, LogNormal 0.8; H₁/₃/Hₛ
     LogNormal 0.1, InvGaussian 0.1; GF_siweh Gamma 1.2, Normal 1.5; Gₘₐₓ LogNormal 2.0, InvGaussian
     2.1. Per case (56–79 trains) 3–5 families lie within ΔBIC 2 in most cases and the best changes
     between cases, so the family is chosen on the pool. A LogNormal for every metric would lie
     within a mean ΔBIC of 3.6 of the best.
   - *s_min is not fitted.* Its distribution is not a smooth family: a sharp peak at 0.85–0.95, an
     edge near 0.8 (the resolution floor of ERGEEs, idea 7), a thin lower tail (19 of 468 trains
     below 0.75) and a long upper one; every family is rejected on the pool (KS p 0.00, a GEV of the
     minima, −s_min, as well), though most pass per case. Its empirical quantiles (min, 1, 5, 25,
     50, 75, 95, 99 %, max; trains with one GEE have none):

     | Case | n | min | 1 % | 5 % | 25 % | 50 % | 75 % | 95 % | 99 % | max | < 0.75 | < 0.8 |
     |---|---|---|---|---|---|---|---|---|---|---|---|---|
     | LAE | 56 | 0.555 | 0.585 | 0.695 | 0.855 | 0.897 | 0.947 | 1.125 | 1.198 | 1.218 | 4 | 7 |
     | LAF | 59 | 0.496 | 0.560 | 0.706 | 0.844 | 0.894 | 0.961 | 1.041 | 1.106 | 1.144 | 4 | 7 |
     | LCF | 62 | 0.664 | 0.720 | 0.818 | 0.875 | 0.927 | 1.016 | 1.146 | 1.359 | 1.456 | 1 | 2 |
     | LCG | 79 | 0.719 | 0.748 | 0.812 | 0.862 | 0.912 | 0.983 | 1.056 | 1.134 | 1.170 | 1 | 4 |
     | LCH | 61 | 0.612 | 0.658 | 0.744 | 0.863 | 0.922 | 0.967 | 1.170 | 1.386 | 1.568 | 4 | 5 |
     | LEG | 73 | 0.682 | 0.724 | 0.801 | 0.863 | 0.898 | 0.973 | 1.167 | 1.354 | 1.384 | 2 | 3 |
     | LEH | 78 | 0.341 | 0.525 | 0.789 | 0.867 | 0.932 | 0.963 | 1.066 | 1.268 | 1.526 | 3 | 5 |
     | All | 468 | 0.341 | 0.608 | 0.774 | 0.862 | 0.912 | 0.971 | 1.121 | 1.312 | 1.568 | 19 | 33 |

     (LCH 1, LEG 3, LEH 1 trains with one GEE.) The pooled kept GEEs of the data (idea 7, every pair,
     not the smallest per event) have s at 1 / 5 / 50 % of 0.80 / 0.87 / 1.09.
2. *How to judge the DHG GEV* (author's question: should its tail reproduce the long-run tail, or
   is that tail uncertain because of the moderate number of CWEs, an argument for the
   DHGs?). Proposed: first the inputs, whose check involves no response and is not circular: the
   wave statistics of the DHGs within those of the CWEs (Hmax/Hₛ, Gₘₐₓ, E̅). A heavier response
   tail built on waves outside that range is an artefact, not efficiency. Then the response:
   within the range the CWEs constrain (up to about their largest, the 1/136 level) the DHG tail
   should follow the long-run GEV; beyond it, compare with the confidence interval of the
   long-run GEV rather than its point estimate, and with the hold-out validation of §1.6. With
   200 DHGs against 136 CWEs the sample-size argument does not hold yet.
3. *A lower threshold from the JONSWAP energy* (author): E̅ ≥ 1, the energy of the equivalent
   JONSWAP of the case. Not circular, and independent of the power laws, whose values and trends
   vary across cases and FOWTs in ways that cannot be modelled. On LEH it removes 40 DHGs, 34 of
   them among the 52 below Fi = 0.86, and 3 % of the CWEs' energies. It does not touch the upper
   tail. *Decided 2026-12-16:* E̅ > 1 in every DHG, the set still called unscreened;
   `fscreen` adds the stricter thresholds (§5.13, addition).
4. *The steepness limit* (author): it acts as the only upper bound of the DHGs and should be
   revised (the checks above: it binds on none of them). *Decided 2026-12-16:* back to 0.5, a
   rule of thumb against breaking, not a bound of the tail; data ranges of a case are guides,
   not enforced thresholds, since another FOWT or sea state has none; a robust breaking guard is
   a future item (§5.13, addition).
5. *The location of the dominant group* (author): the old Normal was fitted to a heavily
   conditioned set of the dominant t̅ᶜ_d (outliers removed in two stages, so the tail was not
   heavy); the Student-t of §5.14 has ν ≈ 1. Not expected to change the results much, since the
   other GEEs are placed relative to it, but to compare on the set. *Decided 2026-12-16
   (§5.14, addition):* the dominant is the GEE closest to the response peak (ERGEEs defines
   none; n = 1 is only the largest), its t̅ᶜ_d within the 1.5·IQR fences once ~ Student-t
   (μ −0.096, σ 0.115, ν 13.9), fitted in `StatsERGEEs`. On LEH the location did matter: the
   DHG response follows the group at the drawn location, and the DHGs whose central group lies
   more than 0.3 T₀ₚ from t = 0 respond less (median Fi 1.12 and 0.99 against 1.38), their
   response peak a median 11.5 and 35 s from the centre. (The "dominant" in the checks above is
   the largest GEE, the definition of 2026-12-15.)
6. *A bound on the overlap* (proposed first): Gₘₐₓ has a distribution known from the data,
   without any response. In order of change: reject DHGs with Gₘₐₓ beyond the range of the data;
   rescale the amplitudes so that Gₘₐₓ follows a distribution fitted to the CWEs; draw each A̅
   conditional on the envelope already built. The count of GEEs per DHG first (`issues.md`).
   Gₘₐₓ is a local quantity, the peak of the envelope energy, while E̅ goes with ∫G² dt over the
   record (r with E̅ 0.84 and 0.92 on LEH): a bound on Gₘₐₓ bounds the peak height rather than
   the energy, and is to be kept apart from an energy threshold. Since the checks above trace the
   excess Gₘₐₓ to unresolvable pairs, the options of 7 act on the cause; Gₘₐₓ stays as a check.
7. *Tie the placement to the widths* (the author's options; the widths cannot be drawn first,
   since T̅_d | A̅ and A̅ | t̅ᶜ_d, and T̅_d | t̅ᶜ_d was tried by the author and the dependence is weak,
   Spearman ρ 0.034 in §5.11):
   - (a) Keep the chain and enforce a threshold on s when placing each GEE next to one already
     placed (the dominant first). Simple, but the floor runs from 0.63 to 1.17 with the ratios,
     so a fixed value rejects pairs that ERGEEs resolves and accepts small neighbours it merges.
   - (b) The same place in the chain, with the resolution test itself: after A̅ and T̅_d of the
     new GEE are drawn, test it against the placed neighbour and redraw if it fails. No fitted
     parameters, cheap, and it carries over to other FOWTs and seas through `MinPeakDist`. The
     data hold only resolvable pairs, so the generator then draws from its chain conditioned on
     what ERGEEs can see. To decide: redraw the whole GEE (Δt̅ᶜ_d, A̅ | t̅ᶜ_d, T̅_d | A̅; keeps the
     chain) rather than move the interval outward (distorts Δt̅ᶜ_d); the marginals were fitted on
     resolvable data, so conditioning again may lengthen the spacing (check the generated Δt̅ᶜ_d
     and s against the data); with redraws the outer GEEs move further out, so the fixed count of
     7 (`issues.md`) matters more.
   - (c) A Markov chain of the GEEs (A̅ⱼ, T̅ⱼ, Δt̅ᶜⱼ given the GEE before): a future item. (b) is
     its simplest form, the dependence on the previous GEE through a constraint only; a full
     transition model on about 2,500 pairs is thin, and is worth it only if (b) leaves a
     dependence the checks still see.

   *Decided (the author, 2026-12-17): (b), each new GEE redrawn whole until the pair with its
   placed neighbour has two envelope maxima.*
   - *The rule* (`gee_place`, `gee_pair_resolved` of `DHGFunctions.jl`, replacing `tcr_cond_samp`).
     The central GEE first (t̅ᶜ_d from `tcd_dom`, then A̅ | t̅ᶜ_d, T̅_d | A̅), then outward, first the
     ⌈(N − 1)/2⌉ before it, then the ⌊(N − 1)/2⌋ after it. Each new GEE takes Δt̅ᶜ_d, A̅ | t̅ᶜ_d and T̅_d | A̅,
     and is redrawn whole until A̅₁g₁ + A̅₂g₂ with the GEE placed before it on its side has two maxima
     (adjacent pair only). After 100 redraws of one GEE the DHG is rejected and counted. Ωₙ and ϕₙ
     follow as before, since they do not change the envelope.
   - *The test.* All stationary points of the sum lie between the two centres, so there are one
     or three; two maxima if three (sign changes of the derivative on 4001 points). For equal
     widths T the exact condition is that of a mixture of two normal densities (σ = T/√2): with
     Δ = √2 d/T and r = A̅₂/A̅₁, two maxima iff Δ > 2 and |ln r| < 2 ln x₋ + Δ√(Δ²/4 − 1),
     x₋ = Δ/2 − √(Δ²/4 − 1) (from the stationary-point equation ln r = ln(x/(Δ − x)) + Δ²/2 − Δx,
     odd about Δ/2). So two equal groups need s = d/(T̅_a + T̅_b) > 1/√2 whatever the amplitudes, and
     s* rises as r falls (0.81, 0.89, 0.97, 1.09 for r = 0.8, 0.6, 0.4, 0.2), as in the table
     above. Classical results on the bimodality of normal mixtures (Robertson & Fryer 1969;
     Schilling, Watkins & Watkins 2002; to check before citing). `test_dhgen.jl` checks the
     numerical test against this condition.
   - *Why the floor of Δt̅ᶜ_d does not suffice* (the author's question). The shift of Δt̅ᶜ_d
     (MinPeakDist/T₀ₚ = 0.287) keeps the centres apart, not the groups: with T̅ ≈ 0.25–0.33 two
     equal groups need d of about 0.35–0.47 to show two maxima, and a smaller neighbour more.
   - *Not required: the two maxima MinPeakDist apart*, as ERGEEs' peak detection also asks. A
     scratch comparison (below) gave the same parameters within about 0.01 with and without it:
     most failing draws of the chain are far inside the merged region (s 0.45–0.8), not at its
     edge. The data pass the test without it 96.7 % of their pairs, with it 94.1 % (ERGEEs' joint
     fit moves and widens the GEEs after the detection). *(Corrected 2026-12-17; were 94.3 % and
     91.7 %:* the scratch script evaluated the derivative by broadcasting over the time range, which
     leaves t − tᶜ ≈ 10⁻¹⁵ at the centres, larger than the derivative there for distant groups, so
     well-separated pairs were counted as one maximum. The exact pointwise evaluation, as in
     `gee_pair_resolved`, gives the values above; `sandbox/compare_dhg_sets.jl` uses it.)
   - *Evidence* (scratch script, not kept: the GEE parameters of the chain, 5000 DHGs per case, no
     synthesis or screening; data: the kept GEEs of the 471 kept events, pooled P1, sorted by
     t̅ᶜ_d within each event; LEH, 6 GEEs; LAF, 9 GEEs, within about 0.01 of LEH):

     | | Data | Chain, no test | Two maxima ≥ MinPeakDist apart | Two maxima (adopted) |
     |---|---|---|---|---|
     | Δt̅ᶜ_d 5 / 50 / 95 % | 0.324 / 0.576 / 1.197 | 0.334 / 0.560 / 1.029 | 0.395 / 0.631 / 1.092 | 0.384 / 0.628 / 1.080 |
     | T̅_d median | 0.251 | 0.250 | 0.236 | 0.237 |
     | A̅ median | 0.512 | 0.554 | 0.543 | 0.542 |
     | s 1 / 5 / 50 % | 0.80 / 0.87 / 1.09 | 0.45 / 0.56 / 1.09 | 0.69 / 0.80 / 1.25 | 0.67 / 0.78 / 1.24 |
     | Gₘₐₓ 50 / 99 %, max | 0.892 / 1.179, 1.212 | 0.968 / 1.577, 2.20 | 0.891 / 1.269, 1.61 | 0.888 / 1.250, 1.56 |
     | Gₘₐₓ > 1.212 (the data's max) | 0 % | 13.7 % | 1.8 % | 1.4 % |
     | Pairs with two maxima | 96.7 % | 76.6 % | 100 % | 100 % |

     About 0.3 redraws per placed GEE; no DHG reached the cap. (Data corrected 2026-12-17, was
     94.3 %: see above. The chain's 76.6 % came from the same scratch script and may be low by a
     similar amount, about 2–3 points; not rechecked.)
   - *Reading.* The envelope peaks come back to the data's (median Gₘₐₓ 0.89; 1.4 % of the DHGs
     above the data's largest against 13.7 %). The price is a selection applied twice: the data
     hold only pairs ERGEEs resolved, the marginals and conditionals were fitted on them, and the
     test selects again. The spacing in the body rises by about 10 % (median Δt̅ᶜ_d 0.628 against
     0.576 in the data) and the widths fall by about 5 % (median T̅_d 0.237 against 0.251); the
     amplitudes hardly move (the redraws remove small groups beside large ones, so if anything
     towards similar amplitudes, not smaller ones). The upper tail of Δt̅ᶜ_d stays below the data's
     with or without the test (95 %: 1.08 against 1.20), a property of the fitted Weibull
     (*corrected 2026-12-17:* the data column of this table pairs the kept GEEs across fenced ones;
     from the intervals Δt̅ᶜ_d is 0.324 / 0.562 / 1.024 and 96.5 % of the pairs have two maxima, so the
     Weibull is not short in the tail: *The pairing*, under "Next: the interval through s"). Accepted
     by the author (option 1); the alternative, refitting the Δt̅ᶜ_d marginal and T̅_d | A̅ so that
     the chain matches the data after the filter (by simulation, or a likelihood truncated by the
     probability of resolution), is left to (c).
   - *Dry run of the generator* (LEH and LAF, 100 DHGs each, nothing written): LEH 122 candidates,
     22 failing E̅ > 1, none Hmax ≤ Hrem, Sₘₐₓ ≤ 0.5 or the cap; LAF 134, 33, 0, 1, 0; 0.3 redraws per
     placed GEE. Before (LEH, 2026-12-16, 7 GEEs): 118 candidates, 10 failing E̅ > 1, 8 Hmax ≤ Hrem.
     The count also fell to 6, so the change in E̅ is not the test's alone.
   - *Variants: the test on fewer pairs* (the author's suggestion; same scratch comparison, LEH,
     5000 DHGs each, two maxima, another draw than the table above):

     | Pairs tested | Δt̅ᶜ_d 5 / 50 / 95 % | T̅_d median | s 1 / 50 % | Gₘₐₓ 50 / 99 % | Gₘₐₓ > 1.212 | Pairs with two maxima | Redraws per placed GEE |
     |---|---|---|---|---|---|---|---|
     | None | 0.334 / 0.560 / 1.029 | 0.250 | 0.45 / 1.09 | 0.968 / 1.577 | 13.7 % | 76.6 % | – |
     | Every pair (adopted) | 0.384 / 0.626 / 1.090 | 0.237 | 0.68 / 1.24 | 0.897 / 1.263 | 1.8 % | 100 % | 0.32 |
     | Central + its left neighbour | 0.339 / 0.578 / 1.051 | 0.247 | 0.46 / 1.12 | 0.933 / 1.451 | 6.9 % | 81.8 % | 0.07 |
     | **Central + both neighbours** | 0.351 / 0.596 / 1.058 | 0.244 | 0.49 / 1.17 | 0.909 / 1.338 | 3.4 % | 88.0 % | 0.15 |

     (Data: 0.324 / 0.576 / 1.197, 0.251, 0.80 / 1.09, 0.892 / 1.179, 0 %, 96.7 % (corrected
     2026-12-17, was 94.3 %; the shares of the variants not tested on every pair, 76.6, 81.8 and
     88.0 %, may be low by 2–3 points for the same reason, not rechecked). LAF, 9 GEEs:
     13.5, 1.7, 7.1 and 3.6 % above 1.212.) The fewer pairs tested, the closer the spacing and the
     widths stay to the data, and the more excess envelope peaks remain: the left neighbour alone
     leaves the overlap with the GEE after the central one (the extreme LEH DHGs had large groups on
     both sides of the crest). *Central + both neighbours* is the option the author favours (2026-12-17):
     about half the excess of the left-only variant, with a spacing shift of about 3 % instead of 9 %
     and widths 3 % narrower instead of 5 %. To decide after the set generated with every pair has
     been run through OpenFAST. In `gee_place` it would test only the first GEE on each side.
     *Implemented 2026-12-17* as `gee_place(…; resolve = :central)`, chosen by `resolve_pairs` of
     `DHGen_IO.jl` (`:all`, every pair, the set of 2026-12-17 now in `bench/`; `:central`, the
     default for the next set). Dry run (LEH, 100 DHGs, nothing written): 121 candidates, 21
     failing E̅ > 1, none the other conditions or the cap; 0.15 redraws per placed GEE (0.38 per
     tested GEE). With `:all` on the same day 119 candidates, 19 failing E̅ > 1, 0.37 per placed GEE.
   - *Open.* The next DHG set through OpenFAST: s, Gₘₐₓ, Hmax and the response tail against the data
     (`resp_correlations`, s_min); the share failing E̅ > 1; non-adjacent overlap (the remaining
     Gₘₐₓ above the data's largest); the §5.14 definition (a neighbour closer to t = 0 than the
     central GEE) is still not enforced. *Run 2026-12-17: the second LEH set, below; `:central`,
     the third LEH set, below it; both variants on LAF, after them.*
8. *Store the correlations of the wave metrics with the response.* Per set and case, the
   Pearson and Spearman coefficients and n of each wave metric (E̅, Sₘₐₓ, Hmax/Hₛ, H₁/₃, Gₘₐₓ, the
   smallest s, GF_siweh, …) with Fi, in a table of each `<Set>_post.db` (`PostOFastCalibration`),
   long format like `fit_metrics`, so a metric is added without a schema change; the CWEs as the
   reference row, from `params_lin` against their peaks, with Gₘₐₓ from `ERGEEs_<case>.db`. On
   LEH: r(Fi, E̅) 0.83, r(Fi, Gₘₐₓ) 0.87, r(Fi, Hmax) 0.90 for the DHGs; r(Fi, E̅) 0.51–0.54 for
   the reconstructions. *Implemented 2026-12-16* (`resp_correlations`, `decisions.md`; the
   author chose all CWEs as the reference, and GF_siweh, which needed the responses rerun:
   done by the author, the 7 cases, checked 2026-12-17; first values for a set in the second LEH
   set below). A read-only run on LEH with the stored responses (no GF_siweh yet for the trains); Pearson /
   Spearman:

   | Metric | DHGs (200) | ReFoGWs_P1 (136) | ReFoGWs (136) | CWEs (136) |
   |---|---|---|---|---|
   | E̅ | 0.83 / 0.83 | 0.49 / 0.48 | 0.52 / 0.51 | 0.39 / 0.27 |
   | Sₘₐₓ | 0.60 / 0.58 | 0.38 / 0.39 | 0.41 / 0.41 | 0.13 / 0.15 |
   | Hmax/Hₛ | 0.89 / 0.89 | 0.58 / 0.58 | 0.60 / 0.60 | 0.41 / 0.35 |
   | H₁/₃/Hₛ | 0.83 / 0.83 | 0.50 / 0.48 | 0.53 / 0.51 | 0.37 / 0.27 |
   | GF_siweh | | | | 0.19 / 0.14 |
   | Gₘₐₓ | 0.87 / 0.85 | 0.67 / 0.69 | 0.71 / 0.70 | 0.39 / 0.37 |
   | s_min | −0.41 / −0.38 | −0.05 / −0.08 | −0.03 / −0.03 | 0.05 / 0.11 |

   The DHG Gₘₐₓ quantiles are those above (0.948, 1.384, 1.577, 1.703) and the CWE Spearman values
   those of the descriptor table. The earlier figures, from throw-away scripts, differ slightly:
   Hmax 0.89 against 0.90, and E̅ of ReFoGWs_P1 0.49 against the 0.51–0.54 quoted for both
   reconstructions. Gₘₐₓ is the best single predictor in every set of trains, not for the CWEs,
   where Hmax/Hₛ leads; s_min is tied to the response only in the DHGs (the unresolvable pairs).

**The second LEH set: every adjacent pair resolved, 6 GEEs *(2026-12-17; analysis; the reference
for the next set)*.** `DHGenerator` on the direct model with the rules of 2026-12-17 (the count
N = 6 = 3 + 1 + 2, record 256 s; idea 7b, every adjacent pair with two envelope maxima; E̅ > 1,
Sₘₐₓ ≤ 0.5, Hmax ≤ Hrem, no energy screening: `DHGs`), 200 DHGs, OpenFAST with its 2nd-order waves,
`PostOFastCalibration` (set `dhg`). The *first set* below is the one of 2026-12-16 analysed above
(7 GEEs, no resolution test, Sₘₐₓ ≤ 0.4, none of the conditions of §5.13 of 2026-12-16). Since
2026-12-17 the second set is in the `bench/` folders and the first set's files are gone (its `DHGs_post.db` is in
git history).
Read-only scratch scripts, not kept.

*Response*, Fi = (F − F_ref)/F_ref:

| Set | n | min | 5 % | 25 % | median | 75 % | 95 % | 99 % | max |
|---|---|---|---|---|---|---|---|---|---|
| CWEs (long runs) | 136 | 1.05 | 1.07 | 1.12 | 1.23 | 1.38 | 1.68 | 1.90 | 2.25 |
| ReFoGWs_P1 | 136 | 0.61 | 0.68 | 0.96 | 1.11 | 1.37 | 1.61 | 1.87 | 1.98 |
| DHGs, first set | 200 | 0.34 | 0.56 | 0.86 | 1.29 | 1.90 | 3.22 | 4.38 | 5.41 |
| **DHGs, second set** | 200 | 0.47 | 0.70 | 0.92 | 1.17 | 1.45 | 1.91 | 2.14 | 2.50 |

| | First set | Second set | Long runs |
|---|---|---|---|
| GEV ξ / σ / μ | 0.216 / 0.534 / 1.045 | −0.084 / 0.325 / 1.045 | 0.395 / 0.114 / 1.165 (NMSE 0.146) |
| GEV median / 99 % | 1.248 / 5.254 | 1.162 / 2.286 | 1.21 / 2.652 |
| Above the long-run 99th (1.043) | 131 / 200 | 125 / 200 | |
| Fi < 0.86 / < 1.05 (the smallest CWE) | 52 / – | 43 / 79 | |
| Power law F̅ᵢ = aE̅ᵇ: a, b, E̅₉₉ₜₕ | 0.89, 0.945, 1.183 | 0.853, 0.796, 1.288 | |
| Response peak time, median | 127.75 s | 127.9 s (IQR 116.8–128.2) | |

*Wave inputs* (GEEs from `gees` of `DHG_<case>.db`; the data: kept GEEs of the kept events, pooled
P1, as in idea 7):

| | First set | Second set | Data |
|---|---|---|---|
| Gₘₐₓ 50 / 95 / 99 %, max | 0.948 / 1.384 / 1.577, 1.703 | 0.904 / 1.075 / 1.131, 1.193 | 0.892 / 1.088 / 1.179, 1.212 |
| DHGs with Gₘₐₓ > 1.212 | 28 | 0 | – |
| s 1 / 5 / 50 % | 0.43 / 0.55 / 1.13 | 0.67 / 0.79 / 1.24 | 0.80 / 0.87 / 1.09 |
| Pairs with s < 0.75 | 18 % | 3.4 % | 0.4 % |
| Adjacent pairs with two maxima | 77 %¹ | 100 % | 97 % (was 94 %; corrected 2026-12-17, idea 7b) |
| Hmax/Hₛ (linear) max; > 2.35; > Hrem/Hₛ (2.195) | 2.93; 11; – | 1.99; 0; 0 | 1.94 (CWEs) |
| Sₘₐₓ linear / with 2nd order, max | 0.37 / 0.43 | 0.39 / 0.42 (2 above 0.4) | ≈ 0.54 (CWEs) |
| Central GEE the largest | 51 % | 65 % | |

¹ From the same scratch computation as the data's former 94 %; may be low by a few points, not
rechecked (the first set's files are gone).

Quantiles of the second set (linear elevation): Hmax/Hₛ 1.07, 1.20, 1.31, 1.47, 1.60, 1.82, 1.96,
1.99 (min, 5, 25, 50, 75, 95, 99 %, max; ReFoGWs_P1 1.07, 1.17, 1.36, 1.50, 1.62, 1.80, 1.91,
1.95); E̅ 0.81, 1.02, 1.19, 1.47, 1.76, 2.22, 2.53, 2.68 (ReFoGWs_P1 0.71, 0.96, 1.25, 1.50, 1.81,
2.62, 3.31, 3.81); Sₘₐₓ 0.12, 0.16, 0.20, 0.22, 0.25, 0.31, 0.36, 0.39; GF_siweh 1.18, 1.35, 1.51,
1.64, 1.77, 2.04, 2.13, 2.19.

*Correlations with Fi* (`resp_correlations`, Pearson / Spearman; first set and CWEs from idea 8):

| Metric | First set (200) | Second set (200) | CWEs (136) |
|---|---|---|---|
| E̅ | 0.83 / 0.83 | 0.61 / 0.63 | 0.39 / 0.27 |
| Sₘₐₓ | 0.60 / 0.58 | 0.25 / 0.31 | 0.13 / 0.15 |
| Hmax/Hₛ | 0.89 / 0.89 | 0.68 / 0.69 | 0.41 / 0.35 |
| H₁/₃/Hₛ | 0.83 / 0.83 | 0.61 / 0.63 | 0.37 / 0.27 |
| GF_siweh | – | 0.41 / 0.48 | 0.19 / 0.14 |
| Gₘₐₓ | 0.87 / 0.85 | 0.63 / 0.63 | 0.39 / 0.37 |
| s_min | −0.41 / −0.38 | −0.18 / −0.20 | 0.05 / 0.11 |

*Reading.*

- The resolution test removes the cause of the heavy tail: no DHG has an envelope peak above the
  data's largest (1.4 % were expected from the scratch comparison of idea 7b; non-adjacent overlap
  did not show), every pair is resolved, and the largest wave is 1.99 Hₛ, against 1.94 Hₛ in the
  CWEs and the bound 2.195 Hₛ, which no longer binds. The fitted GEV of the set has a bounded tail
  (ξ −0.08), its 99 % value 2.29 against 5.25 of the first set and 2.65 of the long runs.
- The upper tail lies 5–13 % above the CWE quantiles from the 75 % level up (first set: two to three
  times above); the median, 1.17, is now slightly below that of the CWEs (1.23; first set 1.29) and
  above that of ReFoGWs_P1 (1.11).
- The lower tail stays wide: 79 of 200 DHGs below the smallest CWE peak, 43 below 0.86 (first set
  52). E̅ > 1 in the generator did not remove it, partly because E̅ measured on OpenFAST's elevation
  is lower (6 DHGs below 1, `issues.md`, accepted limitations).
- The correlations fall in every metric with the narrower range, towards those of the CWEs, as the
  restriction of range predicts. Hmax/Hₛ is now the best single predictor, as in the CWEs (Gₘₐₓ in
  the first set). GF_siweh, stored for the first time for a set, is clearly tied to the response
  (0.41 / 0.48, against 0.19 / 0.14 in the CWEs).
- The spacing: s in the body at 1.24 against 1.09 in the data, the price of the test predicted in
  idea 7b.
- The central GEE (n = 4 of the time-ordered `gees`): t̅ᶜ_d 1, 5, 25, 50, 75, 95, 99 %: −0.370,
  −0.296, −0.175, −0.094, −0.004, 0.118, 0.209 (the fenced `tcd_dom` data −0.381 … 0.209). It is
  the GEE closest to t = 0 in 189 DHGs; in the other 11 a neighbour is closer (median Fi 1.05
  against 1.18; the §5.14 definition, still not enforced). The 9 DHGs with the central GEE more
  than 0.3 T₀ₚ from t = 0 respond less (median Fi 0.98).
- Most responsive DHGs: #156 (Fi 2.50, Hmax 1.67 Hₛ, E̅ 1.30, Gₘₐₓ 1.10), #173 (2.34, 1.44, 1.40,
  0.90), #104 (2.14, 1.68, 2.02, 1.02); all with their peak at 128 ± 0.5 s. The two largest come
  with moderate waves and energy, unlike the first set, whose largest responses had the largest
  waves.

*To compare with the next set* (the variant *central + both neighbours* of idea 7b, or another
case): the tables above, the share of Gₘₐₓ above 1.212 and of pairs not resolved, the spacing s
against the data, and the response quantiles against the CWEs.

**The third LEH set: only the central GEE resolved from its two neighbours *(2026-12-17;
analysis)*.** As the second set (direct model, N = 6 = 3 + 1 + 2, record 256 s, E̅ > 1,
Sₘₐₓ ≤ 0.5, Hmax ≤ Hrem, no energy screening: `DHGs`), but with `resolve_pairs = :central`
(idea 7b, the variant *central + both neighbours*): only the first GEE on each side of the central
one is tested, the outer GEEs are placed without the test. 200 DHGs, OpenFAST with its 2nd-order
waves, `PostOFastCalibration` (set `dhg`). The tables come from `sandbox/compare_dhg_sets.jl`
(git-ignored), which reproduces those of the second set above; the split by resolution and the
tests from read-only scratch scripts, not kept.

*Response*, Fi = (F − F_ref)/F_ref:

| Set | n | min | 5 % | 25 % | median | 75 % | 95 % | 99 % | max |
|---|---|---|---|---|---|---|---|---|---|
| CWEs (long runs) | 136 | 1.05 | 1.07 | 1.12 | 1.23 | 1.38 | 1.69 | 1.88 | 2.25 |
| ReFoGWs_P1 | 136 | 0.61 | 0.68 | 0.96 | 1.11 | 1.37 | 1.61 | 1.87 | 1.98 |
| DHGs, second set (`:all`) | 200 | 0.47 | 0.70 | 0.92 | 1.17 | 1.45 | 1.91 | 2.14 | 2.50 |
| **DHGs, third set (`:central`)** | 200 | 0.47 | 0.69 | 0.96 | 1.23 | 1.63 | 2.15 | 2.42 | 2.68 |

| | Second set | Third set | Long runs |
|---|---|---|---|
| GEV ξ / σ / μ | −0.084 / 0.325 / 1.045 | −0.054 / 0.389 / 1.113 | 0.395 / 0.114 / 1.165 |
| GEV median / 99 % | 1.162 / 2.286 | 1.254 / 2.695 | 1.21 / 2.652 |
| Above the long-run 99th (1.043) | 125 / 200 | 133 / 200 | |
| Fi < 0.86 / < 1.05 (the smallest CWE) | 43 / 79 | 33 / 67 | |
| Fi > 1.5 / > 2.0 | 44 / 3 | 70 / 22 | |
| Power law F̅ᵢ = aE̅ᵇ: a, b, E̅₉₉ₜₕ | 0.853, 0.796, 1.288 | 0.867, 0.813, 1.256 | |
| Response peak time, median (IQR) | 127.9 s (116.8–128.2) | 127.9 s (116.6–128.2) | |

Third against second set (each one draw of 200): Mann–Whitney p 0.037, KS p 0.040; above the
long-run 99th z 0.84, above 1.05 z 1.25 (two-proportion), above 1.5 z 2.88, above 2.0 z 3.92.

*Wave inputs* (data: kept GEEs of the kept events, pooled P1; pairs with two maxima by the exact
test, corrected above):

| | Second set | Third set | Data |
|---|---|---|---|
| Gₘₐₓ 50 / 95 / 99 %, max | 0.904 / 1.075 / 1.131, 1.193 | 0.931 / 1.150 / 1.277, 1.357 | 0.892 / 1.088 / 1.179, 1.212 |
| DHGs with Gₘₐₓ > 1.212 | 0 | 5 | – |
| s 1 / 5 / 50 % | 0.67 / 0.79 / 1.24 | 0.50 / 0.65 / 1.14 | 0.80 / 0.87 / 1.09 |
| Pairs with s < 0.75 | 3.4 % | 9.4 % | 0.4 % |
| Adjacent pairs with two maxima (trains with all) | 100 % (100 %) | 89.9 % (62 %) | 96.7 % (83 %) |
| Hmax/Hₛ (linear) 99 %, max; > Hrem/Hₛ (2.195) | 1.96, 1.99; 0 | 2.16, 2.21; 1 | 1.94 (CWEs, max) |
| Sₘₐₓ linear / with 2nd order, max | 0.39 / 0.42 | 0.49 / 0.47 (5 above 0.4) | ≈ 0.54 (CWEs) |
| Central GEE the largest | 64 % | 68 % | |

Quantiles of the third set (linear elevation; min, 5, 25, 50, 75, 95, 99 %, max): Hmax/Hₛ 0.99,
1.14, 1.34, 1.52, 1.71, 1.94, 2.16, 2.21; E̅ 0.74, 0.96, 1.23, 1.52, 1.92, 2.68, 3.05, 3.86 (second
set 95 % 2.22, max 2.68); Sₘₐₓ 0.15, 0.17, 0.20, 0.23, 0.26, 0.32, 0.38, 0.49; GF_siweh 1.22, 1.40,
1.60, 1.72, 1.87, 2.09, 2.17, 2.28. E̅ and Hmax measured on OpenFAST's elevation fall below what
the generator tests on its own (E̅ 0.74, one Hmax just above Hrem; `issues.md`, accepted
limitations).

*Correlations with Fi* (`resp_correlations`, Pearson / Spearman): E̅ 0.72 / 0.70 (second set 0.61 /
0.63), Sₘₐₓ 0.19 / 0.20 (0.25 / 0.31), Hmax/Hₛ 0.80 / 0.81 (0.68 / 0.69), H₁/₃/Hₛ 0.72 / 0.70
(0.61 / 0.63), GF_siweh 0.48 / 0.49 (0.41 / 0.48), Gₘₐₓ 0.70 / 0.72 (0.62 / 0.63), s_min −0.17 /
−0.19 (−0.18 / −0.20).

*Split by resolution* (Fi 5 / 25 / 50 / 75 / 95 %, max):

| Third set | n | Fi | Hmax/Hₛ median |
|---|---|---|---|
| Every adjacent pair resolved | 124 | 0.65 / 0.94 / 1.21 / 1.59 / 2.12, 2.68 | 1.51 |
| An unresolved pair | 76 | 0.74 / 0.99 / 1.32 / 1.65 / 2.17, 2.47 | 1.55 |
| … with a GEE within 1 T₀ₚ of t = 0 | 50 | 0.78 / 1.00 / 1.35 / 1.65 / 2.13, 2.47 | 1.55 |
| … only farther out | 26 | 0.73 / 0.98 / 1.22 / 1.63 / 2.22, 2.42 | 1.53 |
| *Second set, all resolved* | 200 | 0.70 / 0.92 / 1.17 / 1.45 / 1.90, 2.50 | 1.46 |

Of the 20 most responsive DHGs, 11 hold an unresolved pair (9 with a GEE within 1 T₀ₚ of t = 0).

*The central GEE (§5.14, counted only).* t̅ᶜ_d 1, 5, 25, 50, 75, 95, 99 %: −0.281, −0.245, −0.166,
−0.105, −0.029, 0.094, 0.240. A neighbour closer to t = 0 in 9 of 200 DHGs (second set 11), median
Fi 1.52 against 1.21; 3 DHGs with the central GEE more than 0.3 T₀ₚ from t = 0. Most responsive
DHGs: #18 (Fi 2.68, Hmax 2.11 Hₛ, E̅ 2.04, Gₘₐₓ 1.06), #16 (2.47, 1.64, 2.32, 1.01), #197 (2.42, 2.07, 2.52,
1.09), #192 (2.38, 1.65, 1.96, 1.05; peak at 115.5 s), #43 (2.35, 2.02, 2.86, 1.10; 116.75 s).

*Reading.*

- *Efficiency is about the same; the upper tail is heavier.* The share above the long-run 99th
  (133 against 125) and below the smallest CWE peak (67 against 79) differ within sampling
  noise. Above Fi = 1.5 and 2.0 the difference is clear (z 2.9, 3.9), and the distributions differ
  as a whole (p ≈ 0.04). The median now equals that of the CWEs (1.230 against 1.228).
- *The tail against the long run.* The fitted GEV of the set reaches 2.70 at 99 %, against 2.65 of
  the long-run GEV (second set 2.29); the empirical quantiles lie above the CWEs' from 75 % up (95 %:
  2.15 against 1.69), where the 136 CWEs constrain the long-run tail little (idea 2).
- *Not mainly the overlap.* The DHGs with every pair resolved carry the heavier tail too (75 / 95 %
  1.59 / 2.12 against 1.45 / 1.90 in the second set); those with an unresolved pair respond a
  little more (median 1.32 against 1.21), and none reaches the extremes of the first set (Gₘₐₓ at
  most 1.36 against 1.70). Testing fewer pairs keeps the spacing of the outer GEEs closer to the
  data, and with it more energy in the record (E̅ 95 % 2.68 against 2.22), as expected from the
  scratch comparison of idea 7b.
- *Inputs beyond the CWEs.* Hmax/Hₛ reaches 2.16 at 99 % and 2.21 at most, above the largest CWE
  wave (1.94 Hₛ) and up to Hrem; the three largest responses come with 2.11, 2.07 and 2.02 Hₛ. By
  idea 2 the part of the tail built on waves outside the range of the CWEs is not efficiency, so the
  upper tail is to be read with this in mind. The correlations rise with the wider range, Hmax/Hₛ
  still the best single predictor.

*Not decided:* `:central` or `:all`. The next step is a case at Tₚ = 8 s (LAF, started by the author
2026-12-17), where the slow surge carries most of the extreme (§3.6): below. The third set is the
current `DHGs` set of LEH (`library/DHGs/1_OC4Semi/DHGs/DHG_Hs8_Tp12.db`,
`HyperGroupsResp_Hs8_Tp12.db`); its rows of the pooled `DHGs_post.db` are now in
`PostOFastCalibration/P1/bench/DHGs_post_LAF.db` (the pooled file was moved there, not copied, before
the LAF `:central` run, so the current `DHGs_post.db` holds LAF only).

**The LAF sets: `:all` and `:central`, 9 GEEs *(2026-12-17; analysis)*.** LAF (Tₚ = 8 s, Hₛ = 6 m),
the rules of the LEH sets (direct model; E̅ > 1, Sₘₐₓ ≤ 0.5, Hmax ≤ Hrem, no energy screening: `DHGs`),
N = 9 = 4 + 1 + 4, record 256 s; 200 DHGs with `resolve_pairs = :all`, then 200 with `:central`
(each run through OpenFAST with its 2nd-order waves and `PostOFastCalibration`, set `dhg`). With 9
GEEs `:central` tests 2 of the 8 adjacent pairs (LEH: 2 of 5). Files: `:all` in `bench/`
(`library/DHGs/1_OC4Semi/DHG_Hs6_Tp8_bench.db`, `HyperGroupsResp_Hs6_Tp8_bench.db`,
`MaxFair/DHGs/bench/`, its post rows in `PostOFastCalibration/P1/bench/DHGs_post_LAF.db`); `:central`
the current `DHGs` set (`DHGs/DHG_Hs6_Tp8.db`, `HyperGroupsResp_Hs6_Tp8.db`,
`PostOFastCalibration/P1/DHGs_post.db`). Tables from a copy of `sandbox/compare_dhg_sets.jl` pointed
at LAF, the post rows selected by case; the tests and the split by resolution from a read-only
scratch script, not kept.

*Response*, Fi = (F − F_ref)/F_ref:

| Set | n | min | 5 % | 25 % | median | 75 % | 95 % | 99 % | max |
|---|---|---|---|---|---|---|---|---|---|
| CWEs (long runs) | 105 | 0.87 | 0.88 | 0.94 | 1.04 | 1.24 | 1.60 | 1.70 | 1.89 |
| ReFoGWs_P1 | 105 | 0.27 | 0.56 | 0.74 | 0.93 | 1.07 | 1.43 | 1.54 | 1.76 |
| DHGs, `:all` | 200 | 0.35 | 0.56 | 0.70 | 0.89 | 1.15 | 1.88 | 2.22 | 2.64 |
| **DHGs, `:central`** | 200 | 0.36 | 0.51 | 0.75 | 0.95 | 1.35 | 2.21 | 2.56 | 2.87 |

| | `:all` | `:central` | Long runs |
|---|---|---|---|
| GEV ξ / σ / μ | 0.165 / 0.256 / 0.793 | 0.168 / 0.334 / 0.859 | 0.559 / 0.108 / 0.973 (NMSE 0.642) |
| GEV median / 99 % | 0.889 / 2.559 | 0.986 / 3.177 | 1.017 / 3.308 |
| Above the long-run 99th (0.869) | 104 / 200 | 125 / 200 | |
| Fi < 0.86 / < 0.87 (the smallest CWE) | 94 / 96 | 74 / 77 | |
| Fi > 1.2 / > 1.5 / > 2.0 (CWEs 31 / 11 / 0 of 105) | 47 / 19 / 7 | 67 / 40 / 15 | |
| Power law F̅ᵢ = aE̅ᵇ: a, b, E̅₉₉ₜₕ | 0.640, 1.232, 1.281 | 0.631, 1.290, 1.282 | |
| Response peak time, median (IQR) | 132.25 s (128.1–144.4) | 128.5 s (128.1–137.0) | |
| Peak more than 5 s from 128 s | 140 | 116 | |

`:central` against `:all`: Mann–Whitney p 0.021, KS p 0.030; above the long-run 99th z 2.12, above
1.5 z 2.96, above 2.0 z 1.75 (two-proportion).

*Wave inputs* (data: kept GEEs of the kept events, pooled P1; pairs with two maxima by the exact
test; the CWEs of LAF from `params_lin`):

| | `:all` | `:central` | Data |
|---|---|---|---|
| Gₘₐₓ 50 / 95 / 99 %, max | 0.915 / 1.055 / 1.112, 1.143 | 0.951 / 1.164 / 1.259, 1.406 | 0.892 / 1.088 / 1.179, 1.212 |
| DHGs with Gₘₐₓ > 1.212 | 0 | 5 | – |
| s 1 / 5 / 50 % | 0.69 / 0.80 / 1.23 | 0.50 / 0.63 / 1.14 | 0.80 / 0.87 / 1.09 |
| Pairs with s < 0.75 | 2.2 % | 13.4 % | 0.4 % |
| Adjacent pairs with two maxima (trains with all) | 100 % (100 %) | 85.8 % (31.5 %) | 96.7 % (83 %) |
| Hmax/Hₛ (linear) 99 %, max; > Hrem/Hₛ (2.231) | 1.98, 2.05; 0 | 2.13, 2.20; 0 | 1.95 (CWEs, max) |
| Sₘₐₓ linear / with 2nd order, max (> 0.4 with 2nd order) | 0.50 / 0.60 (42) | 0.51 / 0.59 (76) | 0.77 (CWEs, linear, max) |
| E̅ max | 2.22 | 3.28 | 2.66 (CWEs) |
| Central GEE the largest | 61 % | 60 % | |

Quantiles (linear elevation; min, 5, 25, 50, 75, 95, 99 %, max), `:all` / `:central` (ReFoGWs_P1):
Hmax/Hₛ 1.16, 1.26, 1.43, 1.55, 1.71, 1.87, 1.98, 2.05 / 1.14, 1.28, 1.47, 1.62, 1.78, 2.05, 2.13,
2.20 (1.05, 1.18, 1.41, 1.52, 1.61, 1.79, 1.87, 1.91); E̅ 0.97, 1.05, 1.16, 1.29, 1.48, 1.90, 2.18,
2.22 / 0.91, 1.04, 1.18, 1.40, 1.70, 2.19, 2.56, 3.28 (0.74, 1.02, 1.14, 1.34, 1.48, 1.79, 1.96,
2.10); Sₘₐₓ 0.21, 0.25, 0.29, 0.32, 0.35, 0.42, 0.46, 0.50 / 0.21, 0.25, 0.29, 0.33, 0.38, 0.46,
0.50, 0.51 (0.16, 0.23, 0.27, 0.30, 0.33, 0.38, 0.46, 0.56); GF_siweh 1.02, 1.13, 1.26, 1.40, 1.54,
1.75, 1.85, 2.01 / 1.10, 1.22, 1.33, 1.47, 1.61, 1.81, 2.07, 2.36 (0.73, 0.87, 1.06, 1.26, 1.41,
1.70, 2.06, 2.11).

*Correlations with Fi* (`resp_correlations`, Pearson / Spearman):

| Metric | `:all` (200) | `:central` (200) | CWEs (105) |
|---|---|---|---|
| E̅ | 0.64 / 0.61 | 0.77 / 0.70 | 0.25 / 0.23 |
| Sₘₐₓ | 0.24 / 0.26 | 0.36 / 0.37 | 0.06 / 0.02 |
| Hmax/Hₛ | 0.57 / 0.57 | 0.60 / 0.58 | 0.40 / 0.43 |
| H₁/₃/Hₛ | 0.65 / 0.61 | 0.77 / 0.70 | 0.27 / 0.24 |
| GF_siweh | 0.30 / 0.33 | 0.38 / 0.36 | 0.25 / 0.26 |
| Gₘₐₓ | 0.45 / 0.41 | 0.53 / 0.53 | 0.47 / 0.42 |
| s_min | −0.14 / −0.13 | −0.17 / −0.11 | −0.25 / −0.19 |

*Split by resolution* (Fi 5 / 25 / 50 / 75 / 95 %, max):

| | n | Fi | Hmax/Hₛ median |
|---|---|---|---|
| `:central`, every adjacent pair resolved | 63 | 0.56 / 0.77 / 0.97 / 1.24 / 1.80, 2.29 | 1.58 |
| `:central`, an unresolved pair | 137 | 0.51 / 0.74 / 0.94 / 1.42 / 2.34, 2.87 | 1.63 |
| *`:all`, all resolved* | 200 | 0.56 / 0.70 / 0.89 / 1.15 / 1.88, 2.64 | 1.55 |

Of the 20 most responsive `:central` DHGs, 17 hold an unresolved pair.

*The central GEE (§5.14, counted only).* t̅ᶜ_d 1, 5, 25, 50, 75, 95, 99 %: `:all` −0.370, −0.302,
−0.199, −0.112, −0.034, 0.093, 0.206; `:central` −0.385, −0.280, −0.172, −0.085, −0.009, 0.084,
0.160. A neighbour closer to t = 0: `:all` 16 of 200 (median Fi 0.95 against 0.89), `:central` 18
(0.78 against 0.96); the central GEE more than 0.3 T₀ₚ from t = 0: 13 (median Fi 0.93) and 8 (0.72).
Most responsive DHGs (Fi, Hmax/Hₛ, E̅, Gₘₐₓ, peak time): `:all` #184 (2.64, 1.67, 1.41, 1.13,
128.5 s), #198 (2.43, 2.00, 1.93, 1.07, 128.6 s), #43 (2.22, 1.86, 1.93, 1.05, 136.6 s);
`:central` #189 (2.87, 2.05, 2.60, 1.09, 120.4 s), #96 (2.69, 2.16, 2.56, 1.17, 128.8 s), #136
(2.56, 1.97, 3.28, 1.12, 128.3 s), #62 (2.51, 2.09, 2.30, 1.13, 103.0 s).

*Reading.*

- *Efficiency is the problem at LAF, in both sets.* The DHG medians (0.89, 0.95) lie below the CWE
  median (1.04) and the reconstructions' (0.93) is not far off; about half the DHGs (96 and 77 of
  200) respond below the smallest CWE peak (LEH 79 and 67). The power law is steeper than at LEH
  (b 1.23–1.29 against 0.80–0.81), so a DHG of moderate energy loses more of the response.
- *`:central` again: more efficient and a heavier upper tail* (125 against 104 above the long-run
  99th, p ≈ 0.02–0.03 as a whole), the same direction as at LEH.
- *But at LAF the heavier tail comes from the overlap*, unlike at LEH. With 9 GEEs only 2 of 8
  pairs are tested: 137 of 200 DHGs hold an unresolved pair (LEH 76), 17 of the 20 most responsive
  ones. The 63 fully resolved `:central` DHGs respond like the `:all` set (95 % 1.80 against 1.88);
  the excess lies in the others (95 % 2.34, max 2.87). Pairs resolved 85.8 % against 96.7 % of the
  data, s < 0.75 in 13.4 % of the pairs (data 0.4 %).
- *Inputs beyond the CWEs.* `:central` reaches 2.20 Hₛ (99 % 2.13) and E̅ 3.28, against 1.95 Hₛ and
  2.66 in the CWEs; its four most responsive DHGs carry 1.97–2.16 Hₛ. `:all` stays at most 2.05 Hₛ,
  E̅ 2.22. By idea 2 that part of the `:central` tail is not efficiency. Both sets exceed the
  largest CWE response (1.89): `:all` 7 above 2.0, `:central` 15, the CWEs none.
- *The steepness limit binds at Tₚ = 8 s.* Linear Sₘₐₓ reaches 0.50–0.51; with OpenFAST's 2nd-order
  waves up to 0.60, 42 and 76 DHGs above 0.4 (LEH 2 and 5). The CWEs reach 0.77 (linear), so the
  limit still rejects trains as steep as real CWEs (idea 4).
- *The response peak comes late.* `:all` median 132 s, IQR 128–144 s, 140 of 200 more than 5 s
  from the centre (LEH: 128 s, the peak where the group is placed): at Tₚ = 8 s the slow surge
  builds the extreme after the group (§3.6).
- *Energy, not the largest wave, predicts the response.* E̅ and H₁/₃/Hₛ lead (0.77 / 0.70 in
  `:central`), Hmax/Hₛ falls to 0.57–0.60 (LEH 0.80); in the CWEs Gₘₐₓ and Hmax/Hₛ lead (0.47, 0.40),
  all weakly. In keeping with a slow-surge response to the energy over the record.
- *The long-run GEV of LAF is a poor benchmark*: ξ 0.56, NMSE 0.64 (LEH 0.15), its 99 % 3.31 far
  above the largest CWE (1.89). Compare LAF with the empirical CWEs.

*Not decided:* `:central` or `:all`. With LAF the case for `:central` weakens: at LEH its heavier
tail looked like energy kept in the record, at LAF it rests mostly on untested overlap and waves
above the CWE range; `:all` is the cleaner set. Either way, the larger issue at LAF is the half of
the DHGs below the CWE range.

**Decided (the author, 2026-12-17): `resolve_pairs = :all`, every adjacent pair resolved.** The
spacing of the GEEs to be modelled next through s (below); the window, a left-heavier placement and
the energy screening not pursued for this.

- *The author's reasons for `:central`, and what was checked* (read-only scratch scripts, not kept):
  - *Efficiency, a metric of the paper.* The fully resolved `:central` DHGs have the energy of the
    `:all` set (Mann–Whitney p of E̅ 0.94 at LEH, 0.70 at LAF) and about its response; those with an
    unresolved pair respond as their higher energy predicts. log Fi on log E̅ and the group (reference
    `:all`): resolved `:central` +0.051 ± 0.028 (LEH), +0.065 ± 0.041 (LAF); unresolved −0.026 ±
    0.034, −0.026 ± 0.032. Above the long-run 99th: LEH `:all` 62.5 %, resolved `:central` 64.5 %,
    unresolved 69.7 %; LAF 52.0, 66.7 (n = 63, z ≈ 2), 60.6 %. So the gain of `:central` is mostly the
    overlap acting as energy, which takes the inputs beyond the CWEs (Hmax/Hₛ 99 % 2.13–2.16 against
    the largest CWE wave 1.94–1.95); a hint of a gain apart from the overlap at LAF only. Overlapping
    groups are physical, but ERGEEs merges them into one larger, wider GEE, so the data already carry
    them: the untested pairs add overlap on top (Gₘₐₓ and Hmax beyond the data).
  - *The long-run GEV is no ground truth* (agreed): it argues neither way; the check of the inputs
    (idea 2) does not use it.
  - *The `:all` trains look less clustered than the CWEs.* Measured by s = (t̅ᶜ_d,ᵢ₊₁ − t̅ᶜ_d,ᵢ)/(T̅ᵢ +
    T̅ᵢ₊₁) of adjacent GEEs (s < 0.9 close, s > 1.5 a wide gap): data of the case LEH 10 % / 7.5 %, LAF
    7 % / 16 % (*corrected 2026-12-17*, from the intervals: LEH 10.5 % / 3.4 %, LAF 7.8 % / 11.9 %;
    *The pairing*, below); `:all` 15 % / 29 % in both; `:central` 23 % / 26.5 %, 27 % / 27 %. Both
    sets have more close pairs than the data, `:central` the most; what both get wrong is the wide
    gaps, three to four times too many at LEH (about eight times, corrected). The chain draws the interval apart from the widths (data ρ(Δt̅ᶜ_d,
    T̅ₐ + T̅_b) 0.78, chain about 0), so narrow groups end up behind long gaps; `:central` does not
    change this.
- *A crest window* (a pair tested if its inner GEE lies within w·T₀ₚ of t = 0; chain simulation, 5000
  DHGs per rule, no synthesis): pairs resolved / Gₘₐₓ > 1.212 / median ∫G² against `:all`, LEH: `:all`
  100 % / 1.9 % / 1.00, w = 1.5 98.3 / 1.7 / 1.00, w = 1.0 95.1 / 1.7 / 1.02, w = 0.5 89.7 / 2.9 /
  1.05, `:central` 87.7 / 3.3 / 1.06; LAF 100 / 1.8 / 1.00, 93.6 / 2.3 / 1.04, 89.7 / 2.3 / 1.05,
  85.5 / 2.9 / 1.08, 83.7 / 3.9 / 1.11 (the simulation reproduces the `:central` sets: 87.7 and 83.7
  against 89.9 and 85.8 % measured). The energy comes only with the untested overlap, so the window
  is a dial between the two variants. *Not adopted* (the author): a hack; `:all` is the
  methodologically straightforward rule.
- *Where the overlap that lifts the response lies* (OpenFAST `:central` sets, unresolved pairs by
  their midpoint): at LAF 0.5–1.5 T₀ₚ before the peak (63 pairs, DHG Fi median 1.15, 90 % 2.34; after
  the peak or at it 0.72–0.94), in keeping with the slow surge (§3.6); at LEH less clear (after the
  peak 1.47, before 1.32).
- *A left-heavier placement* (more GEEs or energy before the central one, suggested on that
  evidence). *Not adopted* (the author): the models are most uncertain there, for lack of data, with
  no guarantee that the FOWT is caught at the right timing; and more GEEs on the left would push the
  outermost against the start of the record.
- *The energy screening* (`DHGs_E99`) stays a demonstration of how the efficiency can be raised after
  the fact (the author), not the remedy.

**Next: the interval through s *(2026-12-17; analysis, the author's earlier idea; the marginal of s
and the record rule decided by the author, below)*.**
The author had tried to tie the intervals to the widths with a measure like s and dropped it; the
link is not one to one. Data: the 2511 adjacent pairs of kept GEEs of the kept events, pooled P1.
*Corrected 2026-12-17:* these "pairs" are the kept GEEs taken in time order, which pairs two GEEs
across one removed by the fences between them; the data values of the first three items below
(and the s sample of the feasibility check) are kept as written, the corrected ones are in *The
pairing* further down.

- *The interval follows the widths, s does not.* Spearman ρ with Δt̅ᶜ_d: T̅ₐ + T̅_b +0.78, the width
  of the GEE placed first (the inner one) +0.59, of the new one +0.51, max/min of the two +0.74 /
  +0.60, A̅ inner / outer +0.14 / 0.00, the location of the pair (|midpoint|) +0.04.
  log Δt̅ᶜ_d = 0.205 + 1.076·log(T̅ₐ + T̅_b), R² 0.48 (linear Δt̅ᶜ_d = −0.005 + 1.249(T̅ₐ + T̅_b), R² 0.26: proportional on
  average, with a wide scatter, hence "not one to one"). With s: T̅ₐ + T̅_b +0.16, width ratio +0.11,
  amplitude ratio −0.07, |midpoint| +0.16. s is as variable as Δt̅ᶜ_d (CV 0.51 against 0.54), but
  nearly independent of the widths, so one marginal of s carries the dependence. Quantiles of s
  (5, 25, 50, 75, 95 %): 0.87, 0.98, 1.09, 1.26, 1.96.
- *The location: tighter just before the peak, locally* (the author's question, Δt̅ᶜ_d | t̅ᶜ_d). By the
  midpoint of the pair (T₀ₚ units): n, Δt̅ᶜ_d median, s 10 / 50 / 90 %, s < 0.9, s > 1.5:

  | Midpoint | n | Δt̅ᶜ_d | s | s < 0.9 | s > 1.5 |
  |---|---|---|---|---|---|
  | < −1 | 670 | 0.58–0.59 | 0.93 / 1.12 / 1.67 | 6 % | 17 % |
  | (−1, −0.5] | 274 | 0.63 | 0.94 / 1.14 / 1.50 | 4 % | 10 % |
  | (−0.5, 0] | 297 | 0.50 | 0.87 / 1.01 / 1.27 | 17 % | 3 % |
  | (0, 0.5] | 350 | 0.59 | 0.89 / 1.06 / 1.35 | 11 % | 6 % |
  | (0.5, 1] | 243 | 0.58 | 0.91 / 1.06 / 1.61 | 9 % | 12 % |
  | > 1 | 677 | 0.58–0.60 | 0.89 / 1.11 / 1.67 | 10 % | 13 % |

  Per case, median s within 0.5 T₀ₚ of t = 0 against beyond 1 T₀ₚ: 0.98–1.10 against 1.08–1.19, in
  six of the seven cases (not LCF). Away from the peak the location adds nothing once the widths are
  known (partial Spearman ρ(Δt̅ᶜ_d, |midpoint| | T̅ₐ + T̅_b) −0.01): a local bump, as the second
  Gaussian of A̅ | t̅ᶜ_d, not a trend. Probably in part the selection of the CWEs by their response,
  which is what a DHG is to reproduce.
- *Feasibility in the chain* (scratch, 5000 DHGs per rule, `DHGModel.db`, no synthesis; s
  bootstrapped from the data pairs, nothing fitted). The new GEE is drawn (A̅ | t̅ᶜ_d, T̅_d | A̅) at a
  provisional position (the interval from the Δt̅ᶜ_d marginal), placed at s·(T̅placed + T̅new) from its
  neighbour, and redrawn at the new position with the same s up to 3 times while it moves by more
  than 0.05 T₀ₚ (fresh random numbers each time; an arbitrary threshold of the scratch script,
  replaced by the fixed point below). LEH (6 GEEs; LAF, 9 GEEs, within about 0.02 unless given):

  | | Data (pooled) | Δt̅ᶜ_d, no test | Δt̅ᶜ_d, `:all` (now) | s, no test | s, `:all` | s by location, `:all` |
  |---|---|---|---|---|---|---|
  | Δt̅ᶜ_d 5 / 50 / 95 % | 0.32 / 0.58 / 1.20 | 0.33 / 0.57 / 1.03 | 0.38 / 0.63 / 1.08 | 0.35 / 0.57 / 1.13 | 0.36 / 0.58 / 1.16 | 0.36 / 0.57 / 1.10 |
  | ρ(Δt̅ᶜ_d, T̅ₐ + T̅_b) / ρ(s, T̅ₐ + T̅_b) | +0.78 / +0.16 | −0.02 / −0.58 | +0.23 / −0.45 | +0.71 / −0.02 | +0.73 / −0.01 | +0.72 / −0.03 |
  | s 10 / 50 / 90 % | 0.91 / 1.09 / 1.55 | 0.63 / 1.09 / 1.95 | 0.85 / 1.25 / 2.09 | 0.91 / 1.09 / 1.55 | 0.92 / 1.10 / 1.57 | 0.92 / 1.10 / 1.53 |
  | s < 0.9 / > 1.5 | 9.1 / 11.5 % | 33.0 / 24.5 % | 14.8 / 31.6 % | 8.9 / 11.5 % | 6.8 / 12.1 % | 7.6 / 11.1 % |
  | s median, midpoint in (−0.5, 0] | 1.01 | 0.92 | 1.08 | 1.05 | 1.05 | 1.02 |
  | T̅_d median | 0.251 | 0.250 | 0.235 | 0.245 | 0.247 | 0.245 |
  | Gₘₐₓ 50 / 99 %; > 1.212 | 0.892 / 1.179; 0 % | 0.964 / 1.560; 13.6 % | 0.893 / 1.258; 1.7 % | 0.890 / 1.176; 0.5 % | 0.892 / 1.179; 0.5 % | 0.896 / 1.188; 0.7 % |
  | Pairs with two maxima | 96.7 % | 76.8 % | 100 % | 94.2 % | 100 % | 100 % |
  | Redraws per placed GEE | – | – | 0.31 (LAF 0.29) | – | 0.06 (0.07) | 0.07 (0.07) |
  | An outer centre outside the record / an envelope cut (2T̅ of the edge) | – | 0 / 0 % (LAF 0 / 0.2) | 0 / 0 % (0 / 0.4) | 1.1 / 2.2 % (3.9 / 7.4) | 0.9 / 2.0 % (4.2 / 7.6) | 1.3 / 2.1 % (4.9 / 8.6) |

  (A̅ median 0.55 at LEH in every rule against 0.512 in the pooled data: the model A̅ | t̅ᶜ_d, not the
  placement.)
- *Reading.* Drawn through s, the chain reproduces the dependence of the interval on the widths
  (ρ 0.73 against 0.78; −0.45 now: the current chain gives the narrow groups the wide gaps), the
  wide gaps (12 % against 11.5 %; now 32 %), the widths (0.247 against 0.251; now 0.235) and the
  envelope peaks of the data (Gₘₐₓ 0.892 / 1.179 exactly; 0.5 % above the data's largest, now
  1.7 %). Without any test 94 % of the pairs are resolved (data 96.7 %), so with the test of `:all`
  it rarely acts (0.06 redraws per GEE against 0.31) and its price (+10 % spacing, −5 % widths,
  above) goes. The upper tail of Δt̅ᶜ_d comes back towards the data's (95 % 1.16 against 1.20; the
  Weibull marginal 1.03–1.08). The provisional position: one draw moves the GEE by a median 0.19 T₀ₚ,
  up to 3 by 0.047, with the same results, so A̅ | t̅ᶜ_d hardly depends on it. s by location (a crude
  version: the near-peak s for a pair placed from within 0.5 T₀ₚ) brings the s just before the peak
  to the data's (1.02 against 1.01) and changes little else. The interval is what changes: it
  follows from s and the widths instead of the Δt̅ᶜ_d marginal, which only gives the provisional
  position; A̅ | t̅ᶜ_d and T̅_d | A̅ are unchanged, re-evaluated at the final position only.
- *The position of A̅ and T̅_d: a fixed point (the author's choice, 2026-12-17).* The fresh redraws
  above are no convergence (each round a new draw, ending when a move happens to be small, a mild
  selection) and their threshold is arbitrary. Adopted instead: the new GEE's uniform random numbers
  (quantiles) of A̅ and T̅_d and its s are drawn once and held; A̅ = F⁻¹(u_A | t̅ᶜ_d), T̅_d = F⁻¹(u_T | A̅)
  (truncated as in the generator) are re-evaluated at the position, and the position c = c_placed ±
  s·(T̅placed + T̅_d) is iterated until it moves by less than 10⁻⁴ T₀ₚ, a numerical tolerance. So A̅
  and T̅_d change only as far as the position changes their conditional distributions, and each GEE's
  parameters belong to its final position. The resolution test of `:all` then applies to the placed
  pair as before (a failing GEE is redrawn whole: new quantiles, s and provisional position). Chain
  check (scratch, 5000 DHGs per option, `:all`; "near": GEEs within 0.5 T₀ₚ of t = 0, pairs with the
  midpoint within 0.5 T₀ₚ), LEH (LAF within about 0.01 unless given):

  | | Data (pooled) | One draw, kept | Fixed point | Fresh redraws (≤ 3, 0.05 T₀ₚ) |
  |---|---|---|---|---|
  | A̅ near the peak, 10 / 50 / 90 % | 0.463 / 0.760 / 0.968 | 0.447 / 0.746 / 0.957 | 0.478 / 0.755 / 0.960 | 0.463 / 0.752 / 0.963 |
  | T̅_d near the peak, 10 / 50 / 90 % | 0.168 / 0.257 / 0.433 | 0.156 / 0.242 / 0.383 | 0.157 / 0.242 / 0.383 | 0.158 / 0.244 / 0.380 |
  | Δt̅ᶜ_d / s near the peak, median | 0.543 / 1.030 | 0.559 / 1.076 | 0.561 / 1.076 | 0.553 / 1.074 |
  | T̅_d, all GEEs, 10 / 50 / 90 % | 0.154 / 0.251 / 0.412 | 0.157 / 0.250 / 0.399 | 0.157 / 0.250 / 0.398 | 0.158 / 0.246 / 0.383 |
  | ρ(Δt̅ᶜ_d, T̅ₐ + T̅_b) | +0.78 | +0.74 | +0.74 | +0.73 |
  | s < 0.9 / > 1.5 | 9.1 / 11.5 % | 6.4 / 12.4 % | 6.5 / 12.3 % | 6.9 / 12.0 % |
  | Gₘₐₓ 50 / 99 % | 0.892 / 1.179 | 0.895 / 1.174 | 0.888 / 1.171 | 0.890 / 1.167 |
  | Position error, 50 / 90 % [T₀ₚ] | – | 0.193 / 0.559 | 0 (iterations 50 / 99 %: 3 / 4; LAF 2 / 4) | 0.047 / 0.244 |
  | Redraws per placed GEE (the test) | – | 0.07 | 0.06 | 0.07 |

  The fixed point converged in every placement (about 5·10⁴ per case). The three options agree
  within sampling noise: one draw leaves the conditioning position a median 0.19 T₀ₚ off with no
  visible effect beyond a slightly lower 10 % of A̅ near the peak. The fixed point is chosen as exact
  by construction, without a modelling threshold, at almost no cost; one draw is the fallback if
  the simpler code matters more. The differences from the data near the peak are the same in every
  option, so they come from the models, not the placement: T̅_d narrower (median 0.24 against 0.26,
  90 % 0.38 against 0.43; T̅_d | A̅ does not depend on the location), s wider (1.08 against 1.03; the
  local packing of the location table, s | location), and fewer close pairs (s < 0.9 6.5 % against
  9.1 %: the test removes the data's close pairs that ERGEEs resolved).

  *The fixed point, step by step.* A draw X from a distribution F is the same as X = F⁻¹(u) with u
  uniform on (0, 1), the u-quantile of F. For a conditional model, A̅ = F⁻¹(u_A | t̅ᶜ_d): with u_A held,
  A̅ is no longer random but a function of the position, and a GEE drawn at the 80th percentile stays
  at the 80th percentile of A̅ | t̅ᶜ_d wherever it is moved. Given the GEE placed before (c_p, T̅_p) and
  the side (− before the central GEE, + after it):

  1. Draw the random numbers once: u_A and u_T uniform, and s from its distribution. Nothing random
     is drawn after this step.
  2. A first guess of the position: c⁽⁰⁾ = c_p ± Δ, Δ from the Δt̅ᶜ_d marginal (the shifted Weibull).
     Only a starting point; the iteration forgets it.
  3. The GEE at the guess c⁽ᵏ⁾: A̅⁽ᵏ⁾ = F⁻¹(u_A | t̅ᶜ_d = c⁽ᵏ⁾) from A̅ | t̅ᶜ_d, then
     T̅⁽ᵏ⁾ = F⁻¹(u_T | A̅⁽ᵏ⁾) from T̅_d | A̅, truncated to the generator's limits.
  4. The position this width implies: c⁽ᵏ⁺¹⁾ = c_p ± s·(T̅_p + T̅⁽ᵏ⁾).
  5. If c⁽ᵏ⁺¹⁾ differs from c⁽ᵏ⁾ by less than 10⁻⁴ T₀ₚ, stop; otherwise back to 3, with the same
     u_A, u_T and s.
  6. The resolution test of `:all` on the placed pair. If it fails, the GEE is discarded and drawn
     again from 1 with new random numbers (at most `cap_redraw` times, as now).
  7. The new GEE becomes the placed one for the next GEE outward on its side; the other side
     starts again from the central GEE.

  *Why it converges.* With the random numbers held, 3–4 are a fixed function of the position (from
  a position, the width there; from the width, the position it implies). Its solution c\* =
  c_p ± s·(T̅_p + T̅(c\*)) is the position where the GEE lies s times the summed widths from its
  neighbour with the width drawn for that very position. A̅ | t̅ᶜ_d and T̅_d | A̅ change slowly with the
  position, so each round changes the width a little and the position less: 2–4 rounds in the
  check, every placement converged.

  *Against the fresh redraws.* New random numbers in each round are no iteration: each round is a
  new GEE, and the loop stopped when one happened to land within 0.05 T₀ₚ of where it was drawn,
  which favours some draws (a selection), with a threshold that is a modelling choice. With the
  numbers held, the percentile of the GEE is set once and the loop only finds where it belongs; the
  tolerance only says how precisely the position is computed, and any small value gives the same
  result.

  *A subtlety.* The final position depends on the width (a wider new GEE lies farther out), so the
  widths of the GEEs that end at a given position are not exactly a fresh draw of T̅_d | A̅ there.
  This is intended: it is how the interval comes to depend on the widths, as in the data. It holds
  for any rule that ties the position to the width, the fresh redraws included; the quantiles make
  the tie exact and free of selection.
- *The price: the record* (from the false pairs; corrected below: with the intervals the record
  hardly binds). With the longer intervals, 9 GEEs no longer fit in 256 s as often: at
  LAF an outer centre lies outside the record in 4 % of the DHGs and an envelope is cut in 7.6 %
  (LEH 0.9 and 2.0 %; now 0 and 0.4 %). The 256 s floor was checked on the Weibull intervals (above,
  the number of GEEs per DHG). To decide with the model: reject such DHGs (which would bias against
  the long intervals), a longer record for the larger counts, or another rule. *Decided (the
  author, 2026-12-17): a DHG with a GEE envelope cut by the record edge (|t̅ᶜ| + 2T̅ > t̅ₑ/2) is rejected
  and counted, like the other conditions; the record stays as it is.*
- *The pairing (correction, 2026-12-17; the author's question).* `CleanDatasets` keeps the intervals
  per event apart from the GEE fences (`Dt`: all 2912 intervals of the 473 kept events kept, the
  floor removes none), and each is the gap between two GEEs adjacent in time before fencing (the
  `peak_intervals` view ranks the GEEs by t̅ᶜ; `n` of `GEE` is not the time order); a fenced GEE stays
  in `GEE` with `kept = 0`, its width with it. So the pairing is never lost in the data, and the
  Δt̅ᶜ_d marginal is fitted on these intervals. The scratch scripts of this session formed pairs from
  the kept GEEs only: where a GEE inside a train was fenced, its two neighbours became a pair across
  a double gap (every "pair" with s > 3, 38 % of those between 1.69 and 3). Taken from the
  intervals, with both GEEs kept (2391; all 2912 within about 0.01 unless given) against the
  kept-only pairing (2511):

  | | Intervals, both GEEs kept | Kept-only pairing (before) |
  |---|---|---|
  | s 1 / 5 / 50 / 90 / 95 / 99 %, max | 0.801 / 0.868 / 1.079 / 1.425 / 1.579 / 2.000, 2.78 | 0.803 / 0.872 / 1.092 / 1.551 / 1.96 / 4.39, 9.68 |
  | s < 0.75 / < 0.9 / > 1.5 | 0.4 / 9.6 / 7.3 % | 0.4 / 9.1 / 11.5 % |
  | Pairs with two maxima | 96.5 % (all 2912: 96.3 %) | 96.7 % |
  | Δt̅ᶜ_d 5 / 50 / 95 % | 0.324 / 0.562 / 1.024 | 0.32 / 0.58 / 1.20 |
  | ρ(Δt̅ᶜ_d, T̅ₐ + T̅_b) / ρ(s, T̅ₐ + T̅_b) | +0.85 / +0.17 (all: +0.86 / +0.14) | +0.78 / +0.16 |
  | log Δt̅ᶜ_d = a + b·log(T̅ₐ + T̅_b) | a 0.169, b 1.094, R² 0.71 | a 0.205, b 1.076, R² 0.48 |
  | Gₘₐₓ of the events 50 / 95 / 99 %, max | 0.900 / 1.100 / 1.215, 1.457 (every GEE of the event) | 0.892 / 1.088 / 1.179, 1.212 (kept GEEs) |

  The tie of the interval to the widths is stronger than the first item says: the widths explain
  71 % of the log-variance of the interval, with a slope of about 1. The location table, from the
  intervals (n, Δt̅ᶜ_d median, s 10 / 50 / 90 %, s < 0.9, s > 1.5): < −1: 624, 0.56, 0.93 / 1.10 /
  1.53, 6.1 %, 11.4 %; (−1, −0.5]: 268, 0.62, 0.94 / 1.14 / 1.46, 4.5 %, 7.8 %; (−0.5, 0]: 294, 0.50,
  0.88 / 1.01 / 1.26, 17.3 %, 2.4 %; (0, 0.5]: 343, 0.59, 0.89 / 1.05 / 1.30, 11.4 %, 3.8 %;
  (0.5, 1]: 228, 0.56, 0.91 / 1.05 / 1.43, 9.6 %, 6.6 %; > 1: 634, 0.56, 0.90 / 1.10 / 1.42, 10.6 %,
  7.4 %. Per case, median s within 0.5 T₀ₚ of t = 0 / beyond 1 T₀ₚ: LAE 1.06 / 1.13, LAF 1.03 / 1.13,
  LCF 1.09 / 1.08, LCG 1.02 / 1.11, LCH 1.05 / 1.10, LEG 1.01 / 1.07, LEH 0.98 / 1.07. The tighter
  packing just before the peak stands; the wide gaps away from it are 7–11 %, not 10–17 %.
  Consequences for the record of this session: the data's wide gaps are 7.3 % (per case LEH 3.4 %,
  LAF 11.9 %; s < 0.9 10.5 % and 7.8 %), so the current chain (29–32 %) is further from the data
  than stated; the data's Δt̅ᶜ_d 95 % is 1.02, so the Weibull marginal (1.03–1.08 in the chain) is not
  short in the tail (idea 7b says it is, from the same false pairs); the share of resolved pairs is
  96.5 % rather than 96.7 %; and the data's Gₘₐₓ, with every GEE of an event in its envelope (as
  `gee_metrics` and the `_rp1` fits compute it), reaches 1.457, not 1.212. Which reference the DHG
  comparisons should use (the CWEs' envelopes, all GEEs, or what the fenced model was fitted on)
  is open; the counts "above 1.212" of the DHG sets in this section use the kept GEEs.
- *The marginal of s. Decided (the author, 2026-12-17): s − 1/√2 ~ Gamma, fitted on the intervals of
  kept GEE pairs within 1/√2 ≤ s ≤ q₃ + 1.5·IQR.* The lower bound is the floor ERGEEs imposes: two
  equal groups merge for s ≤ 1/√2 (idea 7b), 7 of the 2391 values lie below it, and the IQR lower
  fence (0.583) removes nothing; the upper fence (1.620) removes 98 values (4.1 %), all real wide gaps
  now. 2286 values fitted; α 5.010, θ 0.0788. The author's reason: a shifted Gamma, its shift the
  physical floor, is the more physical description of the variable, against a GEV that follows the
  whole sample. Fits on the fenced sample (quantiles 1 / 5 / 50 / 95 / 99 %; KS p on the fenced
  sample; > 1.5 the fitted share):

  | Family, shift | ΔBIC | KS p | Quantiles | > 1.5 |
  |---|---|---|---|---|
  | Data, fenced / all | – | – | 0.815 / 0.870 / 1.071 / 1.452 / 1.577 ; 0.801 / 0.868 / 1.079 / 1.579 / 2.000 | – ; 7.3 % |
  | **Gamma, 1/√2** | 0 | 0.585 | 0.808 / 0.863 / 1.076 / 1.430 / 1.623 | 2.8 % |
  | InverseGaussian, 0.562 (profiled) | 4.5 | 0.406 | 0.808 / 0.865 / 1.075 / 1.433 / 1.639 | 3.0 % |
  | Gamma, 0.692 (profiled) | 5.2 | 0.374 | 0.805 / 0.862 / 1.077 / 1.426 / 1.615 | 2.7 % |
  | LogNormal, 0.573 (profiled) | 10.0 | 0.310 | 0.807 / 0.865 / 1.075 / 1.434 / 1.650 | 3.1 % |
  | GEV (ξ −0.027) | 12.9 | 0.167 | 0.802 / 0.865 / 1.075 / 1.428 / 1.638 | 2.9 % |
  | Weibull, 0.717 (profiled) / 1/√2 | 84.3 / 87.7 | 0.000 | 0.778 / 0.840 / 1.089 / 1.413 / 1.553 | 1.9 % |

  The Weibull (the author's first guess) needs a shape of about 2.4 above the floor, nearly
  symmetric, while the data rise sharply from it and fall slowly. Not adopted: the GEV on all the
  values, unfenced (μ 1.027, σ 0.163, ξ 0.066; KS p 0.211 on all 2391, 6.8 % above 1.5, 99 % 1.90;
  per case KS p 0.245, 0.127, 0.905, 0.242, 0.439, 0.016, 0.000 for LAE, LAF, LCF, LCG, LCH, LEG, LEH,
  against 0.003, 0.000, 0.436, 0.000, 0.547, 0.128, 0.000 of the Gamma on each case's values), the
  only fit of the whole sample with the tail; the empirical quantiles (a schema change); the
  shifted LogNormal on all the values (shift 0.528, KS p 0.004). Before the correction of the
  pairing no family fitted (the false pairs' tail).
- *Chain check with the fitted s* (scratch, 5000 DHGs per row; the fixed point, the test of `:all`,
  the record rejection; data from the intervals of kept GEE pairs, Gₘₐₓ with every GEE). LEH (LAF
  within about 0.01 unless given):

  | | Data | Gamma, 1/√2 (adopted) | GEV, all values |
  |---|---|---|---|
  | Δt̅ᶜ_d 5 / 50 / 95 % | 0.324 / 0.562 / 1.024 | 0.355 / 0.570 / 0.918 | 0.356 / 0.580 / 0.970 |
  | ρ(Δt̅ᶜ_d, T̅ₐ + T̅_b) / ρ(s, T̅ₐ + T̅_b) | +0.85 / +0.17 | +0.85 / −0.00 | +0.80 / −0.02 |
  | s 10 / 50 / 90 % | 0.903 / 1.079 / 1.425 | 0.915 / 1.085 / 1.345 | 0.912 / 1.102 / 1.437 |
  | s < 0.9 / > 1.5 | 9.6 / 7.3 % | 7.6 / 2.9 % (LAF 3.1) | 8.1 / 7.4 % (7.1) |
  | s median, midpoint in (−0.5, 0] | 1.011 | 1.054 | 1.062 |
  | T̅_d 10 / 50 / 90 %; median within 0.5 T₀ₚ of t = 0 | 0.154 / 0.251 / 0.412; 0.257 | 0.158 / 0.251 / 0.398; 0.245 | 0.157 / 0.250 / 0.397; 0.246 |
  | Gₘₐₓ 50 / 99 % | 0.900 / 1.215 | 0.891 / 1.183 | 0.889 / 1.182 |
  | Pairs with two maxima | 96.5 % | 100 % | 100 % |
  | Redraws per placed GEE; candidates rejected at the record | – | 0.06; 0 % (LAF 0.1 %) | 0.06; 0 % (LAF 0.5 %) |

  With the Gamma the chain reproduces the tie of the interval to the widths exactly, the widths, the
  envelope peaks and the resolution floor, with almost no redraws; the wide gaps are about 40 % of
  the data's (the fenced tail) and the intervals reach 0.92 at 95 % against 1.02. The record hardly
  binds once the false pairs are gone (the 4–8 % at LAF above came from their tail). Neither fit
  reproduces the tighter spacing just before the peak (1.05 against 1.01): s | location, open.
- *Open.* Whether s | location is worth modelling (a bump about t = 0): *not pursued (the author,
  2026-12-17, after the LAF set below): much complexity for little gain.* The widths near the peak
  (T̅_d | A̅ narrower than the data there: 0.245 against 0.257). The Gₘₐₓ reference of the DHG
  comparisons (above; it barely acts on the LAF set below).
- *Implemented (2026-12-17; decisions.md).* `StatsERGEEs` fits s (`pair_s`: the pairs of GEEs
  adjacent in time in the kept events, both kept, from all the GEE rows), `FitDHGModel` copies it
  into `marginals` of `DHGModel.db` (shift 1/√2, Gamma(5.01, 0.079), rounded as every
  `distributions` row: no schema change), `gee_place` draws A̅, T̅_d and s by quantiles held fixed
  and iterates the position (`s_Fit`; tolerance 1e-4 T₀ₚ), `DHGenerator` rejects a DHG cut by the
  record (`interval_model = :s`, `resolve_pairs = :all`). Per case the fit of s (P1) ranges over
  α 4.1–6.8, θ 0.051–0.100 (LEH and LAF 6.77/0.051 and 4.80/0.089), the pool 5.01/0.079. Dry runs
  of the generator with the model from scratch copies (200 DHGs, nothing written):

  | | Δt̅ᶜ_d 5/50/95 % | s 5/50/95 % | < 0.9 / > 1.5 | T̅_d 5/50/95 % | Gₘₐₓ 50/99 % | resolved | failed attempts / GEE | cut by the record |
  | --- | --- | --- | --- | --- | --- | --- | --- | --- |
  | LEH | 0.366/0.574/0.924 | 0.872/1.084/1.407 | 8.5 / 2.7 % | 0.140/0.253/0.449 | 0.903/1.262 | 100 % | 0.06 | 0 of 219 |
  | LAF | 0.339/0.552/0.913 | 0.870/1.092/1.439 | 9.0 / 3.3 % | 0.133/0.243/0.445 | 0.893/1.146 | 100 % | 0.07 | 0 of 236 |

  as the chain check above (on the kept DHGs; the energy condition rejects 19 and 34
  candidates). The pass-2 fits of s (not used by the generator) lie far higher (pool 1/√2 +
  Gamma(5.33, 0.507), fence 6.40): the 2nd-pass GEEs are not the generator's.
- *Result: LAF with s and `:all` (200 DHGs through OpenFAST, 2026-12-17; the pooled model, the
  library `DHGModel.db` of 2026-12-17; `sandbox/compare_dhg_sets.jl LAF`).* Against the GEE data
  (the intervals of kept GEE pairs, Gₘₐₓ with every GEE of an event) and the two Weibull sets of
  this section (`bench/`, `--all`, `--central`). Wave inputs:

  | | s 5 / 50 / 95 % | s < 0.9 / > 1.5 | Gₘₐₓ 50 / 95 / 99 %, max | Pairs resolved (DHGs all resolved) |
  |---|---|---|---|---|
  | Data, pooled | 0.868 / 1.079 / 1.579 | 9.6 / 7.3 % | 0.900 / 1.100 / 1.215, 1.457 | 96.5 % (events 83.0 %) |
  | Data, LAF | 0.875 / 1.103 / 1.679 | 7.8 / 11.9 % | 0.875 / 0.993 / 1.275, 1.457 | 98.3 % (86.4 %) |
  | Weibull, `:all` | 0.795 / 1.225 / 2.307 | 14.8 / 29.4 % | 0.915 / 1.055 / 1.112, 1.143 | 100 % (100 %) |
  | Weibull, `:central` | 0.631 / 1.142 / 2.396 | 27.4 / 26.8 % | 0.951 / 1.164 / 1.259, 1.406 | 85.8 % (31.5 %) |
  | **s, `:all`** | **0.881 / 1.082 / 1.443** | **7.2 / 3.0 %** | **0.906 / 1.097 / 1.170, 1.261** | **100 % (100 %)** |

  The spacing and the envelope peaks of the DHGs now lie on the pooled data; 2 DHGs have Gₘₐₓ
  above 1.212, none above 1.457. The wide gaps are fewer than in the data, as the chain check
  predicted.[^s-tail] Response Fi (min / 5 / 25 / 50 / 75 / 95 / 99 % / max; below 0.87, the
  smallest CWE):

  | | Fi | < 0.87 |
  |---|---|---|
  | CWEs (long runs) | 0.870 / 0.883 / 0.935 / 1.036 / 1.238 / 1.596 / 1.699 / 1.888 | 0 / 105 |
  | ReFoGWs_P1 | 0.274 / 0.557 / 0.742 / 0.925 / 1.074 / 1.433 / 1.538 / 1.755 | 46 / 105 (44 %) |
  | Weibull, `:all` | 0.346 / 0.556 / 0.702 / 0.893 / 1.149 / 1.878 / 2.224 / 2.642 | 96 / 200 |
  | Weibull, `:central` | 0.362 / 0.513 / 0.754 / 0.950 / 1.347 / 2.208 / 2.559 / 2.873 | 77 / 200 |
  | **s, `:all`** | 0.416 / 0.561 / 0.765 / 0.964 / 1.273 / 1.947 / 2.576 / 3.489 | 73 / 200 (37 %) |

  GEV of the set ξ / σ / μ 0.121 / 0.295 / 0.862 (the lightest of the three; Weibull `:all` 0.165,
  `:central` 0.168), median 0.972, 99 % 2.68; 128 of 200 above the long-run 99th of the peaks;
  power law a 0.624, b 1.299, E̅₉₉ₜₕ 1.291; response peak median 128.6 s (IQR 128.0–143.1).
  Hmax/Hₛ up to 2.231, the screen's Hrem/Hₛ; E̅ median 1.43 (ReFoGWs_P1 1.34; the screen E̅ > 1);
  Sₘₐₓ with 2nd order up to 0.66 (> 0.4: 47). Correlations with Fi (Pearson / Spearman; CWEs in
  brackets): E̅ 0.69 / 0.61 (0.25 / 0.23), Gₘₐₓ 0.54 / 0.55 (0.47 / 0.42), s_min −0.07 / −0.05
  (−0.25 / −0.19; the Weibull sets −0.14 / −0.13 and −0.17 / −0.11). The central GEE is the
  largest in 60 % of the DHGs, a neighbour lies closer to t = 0 in 22 (§5.14, unchanged). The
  largest response, #79 (Fi 3.49, 1.85 times the largest CWE): Hmax 2.05 Hₛ, E̅ 2.32, Sₘₐₓ 0.36
  (linear), its peak at 143.5 s, 15.5 s (0.59 T₀ₚ) after the centre, after a resolved close pair (A̅
  1.07 then 0.87 with T̅ 0.156, s ≈ 0.92); a single case (95 DHGs peak after 135 s, median Fi 1.00
  against 0.94).
  - *Reading (the author, 2026-12-17).* The benchmark is the ReFoGWs_P1, as it was from the
    start: the generator is calibrated on the GEEs of the 1st-pass reconstructions, so their
    shortfall against the CWEs carries over to the DHGs by construction, and the question was
    whether the DHGs can match the reconstructions. They do: the DHG quantiles equal or exceed
    those of the ReFoGWs_P1 from 25 % up and lie level below (10 %: 0.616 against 0.622), and 37 %
    of the DHGs lie below the smallest CWE against 44 % of the reconstructions. Without the CWEs,
    the DHGs match, and in some respects exceed, the accuracy of the reconstructions the generator
    was calibrated on. The s interval gives the efficiency of `:central` without its unresolved
    overlap: the gap of the Weibull `:all` set came from its wide spacing (29 % of s above 1.5),
    not from resolving the pairs.
  - *Open: the upper tail of the response.* The 95th percentile of the DHGs (1.95) lies above the
    largest CWE (1.89), the 90th well above the ReFoGWs_P1 (1.67 against 1.31). Whether that is
    right cannot be judged with confidence from 105 CWEs: it needs more CWEs, hence longer
    simulations.
  - *Running (2026-12-17):* the LEH set with s and `:all` (`DHGs/DHG_Hs8_Tp12.db`).

[^s-tail]: s above 1.5 in 3.0 % of the pairs against 7.3 % pooled and 11.9 % at LAF: the
    fitted Gamma is fenced at the upper IQR fence (the chain check above: 2.9–3.1 %). Not an issue
    (the author, 2026-12-17).

**Open (as of 2026-12-17, after the LAF set with s and `:all`).** The upper tail of the DHG
response against the CWEs (more CWEs needed, hence longer simulations); the Gₘₐₓ reference of the
DHG comparisons; the widths near the peak; the dominant definition of §5.14, not enforced; the
steepness limit binding at Tₚ = 8 s. Not pursued (the author): s | location; the thin upper tail
of s; a crest window, a left-heavier placement and the energy screening for efficiency; Ωₙ above
about 1.4 ωₚ. Running: the LEH set with s and `:all`.

*Where the sets are (2026-12-17).* Paths below `library/`; `<label>` the case's (LAF `Hs6_Tp8`,
LEH `Hs8_Tp12`).
- *Current set (s, `:all`):* generated `DHGs/1_OC4Semi/DHGs/DHG_<label>.db` with `<label>/` (its
  `ExtElev/` the inputs of ofpipe); responses `SE/<case>/d100m/0/1_OC4Semi/HyperGroupsResponse/
  HyperGroupsResp_<label>.db`, OpenFAST outputs `MaxFair/DHGs/` there; statistics
  `SE/TotStats/1_OC4Semi/PostOFastCalibration/P1/DHGs_post.db` (LAF).
- *Weibull sets (`:all`, `:central`):* generated `DHGs/1_OC4Semi/bench/DHG_<label>--all.db` and
  `DHG_<label>.db` (`:central`), with `<label>--all/` and `<label>--central/`; responses
  `HyperGroupsResp_<label>--all.db` and `--central.db`, OpenFAST outputs `MaxFair/DHGs/--all/` and
  `--central/`; statistics `PostOFastCalibration/P1/bench/DHGs_post_LAF--all.db` (also the LEH
  `:central` rows), `DHGs_post_LAF--central.db`, `DHGs_post_LEH--central.db`.
- *Comparison:* `sandbox/compare_dhg_sets.jl [case_id]` (git-ignored, read-only) prints the tables
  of this section.

### 5.14 The location of the dominant group: Student-t of the GEE closest to the response peak, within the IQR fences, fitted in `StatsERGEEs` *(2026-12-15; the definition, the cleaning and the fit replaced 2026-12-16, author's decision: see the addition at the end)*

*The decision of 2026-12-15 below (the largest GEE, all events, ν ≈ 1, fitted in `FitDHGModel`)
is superseded.*

**Decision (2026-12-15, superseded).** `FitDHGModel` fits t̅ᶜ_d of the dominant GEE of each event (`n = 1`, the largest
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

**Open (2026-12-15).** The asymmetry about the mode (heavier before the peak) that a symmetric Student-t
does not follow; whether the location should depend on the case (Tₚ) or be conditioned on the
event like the other GEE parameters.

**Addition *(2026-12-16; author's decision)*: the dominant GEE is the one closest to the
response peak; its t̅ᶜ_d within the 1.5·IQR fences (once) ~ Student-t, fitted in `StatsERGEEs`.**

*Decision.* The dominant GEE of an event is the kept GEE whose centre is closest to the response
peak (t = 0), on either side (`StatsERGEEs.dominant_tcd`). Its t̅ᶜ_d over the kept events of the
pool, within the 1.5·IQR fences applied once (`iqr_fences`), is fitted with a location-scale
Student-t, ν ∈ [2, 100] (`student_fit`), by `StatsERGEEs.stats_dataset` for the pool only
(`BatchStatsERGEEs`; `TDist` row `tcd_dom` of `ERGEEsStats.db`, with the values fitted and
given and the fences, `decisions.md`). `FitDHGModel` copies it into `DHGModel.db` as the
marginal `tcd_dom`; `DHGenerator` is unchanged: it draws the centre of the central GEE from it,
truncated to the realisation, |t̅| ≤ t̅ₑ/2 (a guard against a group outside the signal, not a
truncation of the model; with these tails it practically never acts). No further truncation
to the core.

*Why the definition.* ERGEEs numbers the GEEs of a pass by the height of their envelope peak
(`peaks_max_ext(…, sort = true)`): n = 1 is the largest; it defines no dominant group. Taking
n = 1 as the dominant (above, and `read_tcr_dom`, `extract_preceding_intervals`) was a choice of
the later stages. The author's reading: t = 0 is the response peak (§3.3), so the dominant group
is the one at the peak, which need not be the largest. This is also how the generator uses it: it
places the central GEE at the drawn location and draws its amplitude from A̅ | t̅ᶜ_d like the
others, so the central GEE is the largest in only about half of the DHGs (51 % on LEH, §5.15).
Three definitions were compared (pooled P1 kept events):

| Dominant | Events | Same GEE as n = 1 | Shape | IQR once: removed, kept range [T₀ₚ] | Best family after the fences |
|---|---|---|---|---|---|
| Largest A̅ (n = 1) | 451 | – | heavy tails both sides (ν ≈ 1), skew −0.49 | 17 %, (−0.77, 0.38) | skew-t (α −1.0, ν 2.7); Student-t, Normal rejected by KS |
| Last GEE before the peak | 464 (7 with none) | 63 % | one-sided, the lag ≥ 0 | 10 %, lag ≤ 0.54 | Weibull on the lag (k 1.51, λ 0.192; KS p 0.84) |
| **Closest to the peak** | **471** | **60 %** (77 % the last before) | compact, nearly symmetric (skew +0.27 after the fences) | **10 %, (−0.419, 0.229)** | **Normal / Student-t (ν 14); skew-t adds little** |

The closest GEE lies after the peak in 22 % of the events (18 % after the fences). The upper
fence, 0.23 T₀ₚ (6 s), is shorter than a typical GEE width (median T̅ ≈ 0.25 T₀ₚ), so a group
centred just after the peak still overlaps it. Its location varies least between the cases
(median −0.08 to −0.16 T₀ₚ, against −0.11 to −0.25 for the last before the peak).

*Evidence (closest to the peak, pooled P1, 471 events; 423 within the fences).* Quantiles 1, 5,
25, 50, 75, 95, 99 % of the fenced sample: −0.381, −0.281, −0.167, −0.100, −0.029, 0.148, 0.209.

| Fit | Raw: LL / AIC / BIC / KS p | Within the fences: LL / AIC / BIC / KS p |
|---|---|---|
| Normal | −74.7 / 153.5 / 161.8 / 0.000 | 282.6 / −561.3 / −553.2 / 0.022 |
| Student-t | 110.9 / −215.9 / −203.4 / 0.37 (ν 1.62) | 283.3 / −560.5 / −548.4 / 0.11 (μ −0.096, σ 0.115, ν 13.9) |
| skew-t | 112.3 / −216.6 / −200.0 / 0.86 | 285.9 / −563.9 / −547.7 / 0.24 |

Within the fences the three give the same quantiles within about 0.02; the skew-t wins on AIC by
3 and loses on BIC by 5–6, the Normal is just rejected by KS. The Student-t is the family
`StatsERGEEs` already fits and stores, and `DHGModel.db` already carries, so no new type. The
fit of `BatchStatsERGEEs` (2026-12-16) reproduces the exploratory one: μ −0.0963, σ 0.1151,
ν 13.9, 423 of 471 events. (Pass 2 is fitted too, μ −0.027, σ 0.433, ν 71.5, 775 of 811; the
generator uses pass 1.)

*Why the fences once.* The author's choice, as in the old Normal of `DHGen_IO.jl`, which was
fitted after removing outliers twice. Twice on the n = 1 sample removed 27 % of the events (the
second pass cuts into the body of a Cauchy-like sample), so the fences are applied once. The
events left out are those whose closest GEE lies more than 0.42 T₀ₚ before or 0.23 T₀ₚ after the
peak; on LEH the DHGs whose central group lies more than 0.3 T₀ₚ from t = 0 respond less (median
Fi 1.12 and 0.99 against 1.38), and their response peak moves with the group (§5.15).

*Not adopted.* A skew-t (on the n = 1 sample: needed for the skew there; on this sample it adds
little, and it would need its own type in `DHGFunctions.jl`); a Weibull on the lag of the last
GEE before the peak (fits well, but one-sided, and the generator places neighbours on both
sides); a further truncation to the core (the fences already set it).

*Open.* The generator does not enforce the definition: the neighbours of the central GEE should
lie farther from t = 0 than it, which can fail when the drawn location is beyond about 0.14 from
t = 0 towards a neighbour (intervals ≥ 0.287). To count on the next DHG set. Whether the
location should depend on the case (Tₚ). The comparison of the definitions and families was
made with throw-away scripts, not kept; `stats_dataset` reproduces the adopted fit.

### 5.13 The generator screens a DHG on the JONSWAP scale: E̅ > 1, Sₘₐₓ ≤ 0.5 absolute, Hmax ≤ Hrem, and optionally E̅ ≥ E̅₉₉ₜₕ *(2026-12-15; author's decision; the limit 0.4 of 2026-12-16 raised back to 0.5 the same day, and E̅ > 1 and Hmax ≤ Hrem added 2026-12-16, see the additions below)*

**Decision.** `DHGenerator` normalises each generated DHG by the equivalent JONSWAP of the case
(`spectral_parameters`, as `PostOFastCalibration` and `Events` do, §5.3): E̅ = H₁/₃²/Hₛ², Hₛ the
reference Hm0 of the long runs (now read from `CalibrationData.db`, with Tp and γ; before, the
20-run medians and γ = 3.3). A DHG is kept if

- its maximum local envelope steepness, absolute, is Sₘₐₓ ≤ `Sₘₐₓˡⁱᵐ` = 0.5 (the limit of the
  `qualified` and `PB_Smax` counts of `HyperGroupsResponse.set_stats`), in place of S̅ ≤ 1, the
  steepness of the NewWave of the expected maximum height (0.4 for part of 2026-12-16, below);
- with `fscreen` (the `DHGs_E99` set), E̅ ≥ E̅₉₉ₜₕ, the threshold of the power law F̅ᵢ = aE̅₁ᵇ of
  the set `e99_source` (`refogws_p1`, the 1st-pass reconstructions, until the unscreened DHG
  set has its own). Without `fscreen` there is no energy condition (the `DHGs` set).

**Problem.** The screening compared E/Eᴺᵂ with `case_E̅₉₉ₜₕ` of `DHGen_IO.jl`, from the
NewWave-normalised power law of the old DHGs, while the responses are normalised by the JONSWAP
since 2026-12-14 (§5.3): the generator and the post-processing were on different scales. On the
JONSWAP scale S̅ = Sₘₐₓ/(κₚHₛ/2) of a DHG is 2–3.5, so S̅ ≤ 1 would reject every DHG; a limit on
S̅ would also depend on the case through κₚHₛ.

**Reasoning (author).** A steepness limit is a breaking limit and should not depend on the sea
state: the absolute Sₘₐₓ. *Superseded the same day (addition below):* the limit was set to 0.4,
more conservative than the breaking limit of 0.5, because a DHG is a linear elevation and
OpenFAST adds the 2nd-order waves to it: the margin was there so that the wave OpenFAST applies
does not exceed 0.5. The energy threshold of the reconstructions is a starting point only; the
author may drop the energy screening altogether.

**Evidence (LEG, the direct model, 71 candidates, 2026-12-15).** E̅ 0.63–5.27 (median 1.63);
with E̅₉₉ₜₕ = 1.567 (`refogws_p1`) 40 of 71 kept. Sₘₐₓ 0.14–0.34 (median 0.21): neither 0.5 nor
0.4 binds. Thresholds of `refogws_p1` per case 1.23–1.75, of `refogws` 1.05–1.59
(`CalibrationData.db`).

**Evidence (LEH, the unscreened set `DHGs`, 200 DHGs through OpenFAST, 2026-12-16; §5.15).**
Linear Sₘₐₓ at most 0.37: the limit binds on no DHG. With OpenFAST's 2nd-order waves at most
0.43: 4 of 200 above 0.4, none above 0.5, so the margin of 0.4 against 0.5 held on this case.
The CWEs (linear) reach Sₘₐₓ ≈ 0.54 and ReFoGWs_P1 ≈ 0.52, so 0.4 lies below the steepest real
events. The set's own power law F̅ᵢ = 0.89·E̅^0.945 (r 0.83) gives E̅₉₉ₜₕ = 1.183, against 1.315 of
`refogws_p1` used so far.

**Addition *(2026-12-16; author's decision)*: the limit goes back to 0.5, a rule of thumb.**
`Sₘₐₓˡⁱᵐ` = 0.5 (`DHGen_IO.jl`). To be stated in the paper as a rule of thumb guarding against
breaking, not a guarantee. It is not an upper bound of the response tail: the tail comes from
unresolvable pairs of GEEs (§5.15), and the limit acts on it only through the correlation of
Sₘₐₓ with Hmax (ρ 0.64 in the LEH DHGs). Data ranges of a case (the CWEs, the reconstructions)
are guides, not enforced thresholds: for another FOWT or sea state they do not exist, so the
limit must stand on its definition and a breaking argument alone. Evidence (linear Sₘₐₓ, the 7
calibration cases; §5.15):

- The 0.4 limit would reject trains as steep as many of the reference events: CWEs above 0.4,
  LAE 44/113, LAF 65/105, LCF 20/166, LCG 42/149, LCH 66/146, LEG 3/135, LEH 13/136; above 0.5,
  17, 17, 3, 11, 22, 1, 2; maxima 0.55–0.77. The CWEs are the same kind of input (linear, with
  OpenFAST's 2nd-order waves added), so the margin of 0.4 was already exceeded by the long runs
  the DHGs are compared with.
- The 99th percentile of ReFoGWs_P1 does not support 0.5 by itself: 0.42, 0.46, 0.33, 0.36,
  0.41, 0.36, 0.36 (same order of cases); their maxima 0.49, 0.56, 0.35, 0.37, 0.41, 0.56, 0.53
  reach about 0.5 in 4 of 7 cases. The CWEs above 0.5 in every case, and the Stokes limit
  (H/λ ≈ 0.142, ka ≈ 0.44 with a = H/2; to be checked against the literature before citing),
  are the better grounds for a rule of thumb at 0.5.
- Sₘₐₓ is k·u at the envelope maximum with k from the local 1st-order frequency there, so it
  mixes the height of the group and the local frequency. In the CWEs it follows the local period
  (ρ −0.84; LEH, local period at the peak 7.5–10.6 s against Tₚ 11.9 s) more than the height (ρ
  0.52); in the DHGs the height (0.64) more than the local period (−0.35), since their carriers
  are narrow. A robust breaking guard (steepness of the individual zero-crossing waves against a
  breaking criterion, also on the CWEs) is a future item.

**Open.** Whether the energy screening stays; if it does, the threshold of the unscreened DHG
set (`dhg`, once run through OpenFAST and `PostOFastCalibration`) in place of that of the
reconstructions, whose power law differs (b 0.25–0.86 for ReFoGWs_P1, against ≈ 0.9 for the old
DHGs). The robust breaking guard above.

**Addition *(2026-12-16; author's decision, idea 3 of §5.15)*: every DHG must exceed the
energy of the equivalent JONSWAP, E̅ > 1.** `DHGenerator` keeps a DHG only if E̅ = E/Eᴶ > 1, with
Eᴶ = Hₛ²/16 the spectral energy (m₀) of the equivalent JONSWAP of the case (`spectrum` is
normalised to it), whatever `fscreen`. The condition is fixed in the generator and reads nothing:
E̅ is already normalised by Eᴶ. `CalibrationData.db` stores Eᴶ per case (`E_JS` of `cases`) as
the reference. A set generated with only this condition is still called unscreened (`DHGs`);
`fscreen` adds E̅ ≥ E̅₉₉ₜₕ, a power-law or user-defined threshold (`CustomCase.E̅₉₉ₜₕ`), so the
stricter of the two decides and a threshold ≤ 1 adds nothing. The generator counts the
candidates and those failing each condition and prints the acceptance at the end of a run.

- *Why.* Not circular (no response involved) and the same for every case, FOWT and sea state,
  unlike the power laws, whose coefficients and trends vary across cases and FOWTs in ways
  that cannot be modelled. A critical wave train is expected to carry at least the energy of
  the sea state it comes from.
- *Evidence (§5.15, LEH).* 40 of the 200 unscreened DHGs had E̅ < 1, 34 of them among the 52
  below Fi = 0.86 (the smallest CWE peak is 1.05); 4 of 136 CWEs and 10 of 136 ReFoGWs_P1 have
  E̅ < 1. It acts on the lower tail of the response only; the upper tail comes from the
  unresolvable pairs of GEEs (§5.15, idea 7). Dry run (LEH, the direct model, 2026-12-16): 114
  candidates for 100 DHGs, 14 failing E̅ > 1, none failing Sₘₐₓ ≤ 0.5.
- *Caveat (accepted by the author).* E̅ of a CWE is computed over its event band, that of a DHG
  over the fixed record (256 s), so the two are not on exactly the same window; with
  E = H₁/₃²/16 from the highest third of the zero-crossing waves the window matters much less
  than with an m₀ of the record.
- *Open.* The share removed changes once the number of GEEs per DHG is sampled (`issues.md`):
  fewer GEEs give less energy.

**Addition *(2026-12-16; author's decision)*: the largest wave of a DHG is bounded by the Rayleigh
most probable maximum of the waves of the long runs, Hmax ≤ Hrem = Hₛ·√(ln N_w/2).**
`DHGenerator` keeps a DHG only if its largest zero down-crossing wave (`max_wave_height`, the
definition of `Decomp_<case>.db` and `HyperGroupsResponse`) does not exceed Hrem, with Hₛ the
reference Hm0 and N_w the number of zero down-crossing waves of the linear elevation of the long
runs of the case, counted by `BatchDecomposition` (the sum of `Nw` of the `lin` rows of
`comp_pars` over the 20 runs; `Nw` and `Hrem` of `cases` in `CalibrationData.db`). For a custom
case N_w is given (`CustomCase.Nw`). No further margin.

- *Why.* §5.15: 11 of the 200 LEH DHGs had Hmax > 2.35 Hₛ, up to 2.93 Hₛ, waves the sea state
  produces with a probability of order 10⁻² to 10⁻⁶ in all 20 runs; they drove the heavy upper
  tail of the set's GEV. The cause is the overlap of unresolvable GEE pairs (§5.15, idea 7), which
  is left for later; the bound acts on the waves it produces, without any response, and applies to
  any FOWT and sea state (it needs only Hₛ and N_w).
- *Why Rayleigh, without a margin (the author).* The Rayleigh distribution of the wave heights
  holds for a narrow-band sea; in a sea of finite bandwidth it overestimates the heights, so its
  most probable maximum lies above the largest wave of the runs and carries a margin of its own.
  Evidence (the 7 calibration cases, linear elevation, 20 runs each):

  | Case | N_w | Hrem / Hm0 | Largest wave / Hm0 | P(Rayleigh max > largest) | P_Forristall(max > Hrem) |
  |---|---|---|---|---|---|
  | LAE | 21,730 | 2.234 | 2.062 | 0.99 | 0.077 |
  | LAF | 21,119 | 2.231 | 1.951 | 1.00 | 0.078 |
  | LCF | 18,059 | 2.214 | 2.143 | 0.84 | 0.082 |
  | LCG | 17,849 | 2.212 | 2.045 | 0.98 | 0.082 |
  | LCH | 17,565 | 2.211 | 2.026 | 0.99 | 0.083 |
  | LEG | 15,505 | 2.197 | 2.145 | 0.79 | 0.086 |
  | LEH | 15,275 | 2.195 | 1.936 | 1.00 | 0.087 |

  The distribution of Forristall (1978) for finite-bandwidth seas,
  P(H > h) = exp(−(h/√m₀)^2.126/8.42), describes the largest waves of the runs (P(max > largest)
  0.15–0.83 across the cases, as a correct model gives); under it Hrem is the height the largest
  of the N_w waves exceeds with probability 0.077–0.087, nearly the same in every case. A margin
  ΔH set by an exceedance probability p (h_p − Hrem) was considered: on LEH Forristall gives
  2.18, 2.24, 2.38 Hₛ for p = 0.10, 0.05, 0.01. The Rayleigh Hrem is simpler and its implied p is
  about constant, so it was preferred (to check against the literature before citing: Forristall
  1978, Longuet-Higgins 1980).
- *Counted waves rather than a spectral Tz.* N_w counts the waves the FOWT saw (the linear
  elevation, the OpenFAST input). The count spans the decomposed record (7851.75 s per run),
  slightly longer than the `Lr` = 7723.75 s of the responses (the OpenFAST transient clipped): 1.6
  % more waves, 0.001 Hₛ in Hrem.
- *Dry run (LEH, the direct model, 100 DHGs, 2026-12-16).* Hrem = 16.88 m = 2.195 Hₛ; 118
  candidates, 10 failing E̅ > 1, 8 failing Hmax ≤ Hrem, none Sₘₐₓ ≤ 0.5.
- *The NewWave.* `HyperGroupsResponse.newwave` scales the NewWave of each case to its own
  Rayleigh maximum, Hₛ√(ln(Nr·Lr/Tz)/2), with Tz now √(m₀/m₂) of the equivalent JONSWAP (moments
  in Hz, f ≤ fcut). It took m₂ ≈ 0.043ωₚ²m₀ until 2026-12-16, which gave Tz ≈ 4.8Tₚ instead of
  ≈ 0.785Tₚ (9.35 s on LEH), N ≈ 6× too few and Hrem ≈ 10 % low (1.99 against 2.20 Hₛ on LEH).
  The spectral Tz is kept there, not the count (the author), since the validation cases have no
  decomposition; on LEH it gives 2.200 Hₛ against 2.195 from the count. The NewWave OpenFAST runs
  and the `newwave` rows were redone on the new profile by the author (checked 2026-12-17: every
  `outD_NewWave` newer than its `NewWave.Elev`, a response in each row; Tz = 0.785–0.81 Tₚ, Hrem
  2.20–2.25 Hₛ over the 7 cases).
- *Check on the wave heights of the long runs (2026-12-16; `wave_height_stats` of
  `wave_theory.jl`).* The zero down-crossing heights of the linear elevation, 20 runs per case
  (15,275–21,730 waves), against the Rayleigh with the reference Hm0, Naess (1985) with ρ the first
  minimum of the autocorrelation of the elevation, Forristall (1978), and a Rayleigh (H_rms) and a
  2-parameter Weibull fitted to the heights by maximum likelihood. H in units of the reference Hm0:

  | Case | H₁/₃ | H_rms | ρ | Weibull k | 99.9 %: data / Rayleigh / Naess / Weibull / Forristall | largest | most probable largest: Rayleigh / Naess / Weibull / Forristall |
  |---|---|---|---|---|---|---|---|
  | LAE | 0.987 | 0.700 | −0.81 | 2.05 | 1.80 / 1.86 / 1.77 / 1.80 / 1.69 | 2.06 | 2.24 / 2.13 / 2.16 / 2.02 |
  | LAF | 0.990 | 0.702 | −0.83 | 2.07 | 1.71 / 1.86 / 1.78 / 1.80 / 1.69 | 1.95 | 2.24 / 2.14 / 2.15 / 2.01 |
  | LCF | 0.978 | 0.697 | −0.77 | 2.10 | 1.77 / 1.86 / 1.75 / 1.77 / 1.69 | 2.14 | 2.22 / 2.09 / 2.10 / 2.00 |
  | LCG | 0.979 | 0.698 | −0.79 | 2.08 | 1.79 / 1.86 / 1.76 / 1.78 / 1.69 | 2.04 | 2.22 / 2.10 / 2.11 / 2.00 |
  | LCH | 0.983 | 0.700 | −0.80 | 2.09 | 1.71 / 1.86 / 1.77 / 1.78 / 1.69 | 2.03 | 2.22 / 2.11 / 2.11 / 2.00 |
  | LEG | 0.970 | 0.692 | −0.75 | 2.09 | 1.77 / 1.86 / 1.74 / 1.76 / 1.69 | 2.15 | 2.20 / 2.06 / 2.07 / 1.98 |
  | LEH | 0.973 | 0.696 | −0.76 | 2.12 | 1.77 / 1.86 / 1.74 / 1.75 / 1.69 | 1.94 | 2.20 / 2.07 / 2.05 / 1.98 |

  (The most probable largest of N waves from the exact distribution (1 − S)^N; the Rayleigh's
  2.201 on LEH against the asymptotic 2.195 of Hrem.)
  - The body of the distribution is close to a Rayleigh (Weibull k 2.05–2.12, H_rms 0.69–0.70 Hm0
    against 0.707); the narrow-band Rayleigh with Hm0 lies above the data from the 90 % quantile
    on, in every case: at its own 99.9 % quantile 0.014–0.061 % of the waves exceed it instead of
    0.1 %.
  - Naess and the Weibull fit follow the data to the 99.9 % quantile (0.04–0.14 % above it);
    Forristall falls below it (0.12–0.21 %), although it places the largest wave best: P(largest
    of N > observed) 0.15–0.83 across the cases (Naess 0.34–0.99, Weibull 0.37–1.00, Rayleigh
    0.79–1.00).
  - Several cases (LAF, LCH, LEH) have an upper tail that steepens beyond about P = 10⁻³, lighter
    than every model; with 15–20 waves there it may be sampling, or a limit of the linear component
    of a nonlinear OW3D field (e.g. its breaking filter); not tested.
  - For the bound: the Rayleigh's most probable largest lies 0.10–0.14 Hm0 (5–7 %) above those of
    Naess and of the Weibull fitted to the data, and above the largest wave of every case: Hrem is
    an upper bound with a margin of that size, as intended. A case-specific estimate would be
    Naess, which needs only m₀ and ρ (both from the spectrum, so also for a sea state that has not
    been simulated). The bound is unchanged.
  Figure (not kept): exceedance of H/Hm0 against (H/Hm0)², a Rayleigh a straight line. Script:
  a scratch script calling `wave_height_stats` on the `lin` records of `Decomp_<case>.db`.
- *Open.* The share of DHGs removed changes with the number of GEEs per DHG and the resolution
  test (§5.15, ideas 6–7), which should remove most of the cause.

**Addition *(2026-12-21; author's decision, implemented the same day)*: the Hrem of a validation
pair refers to 20 long runs, as in the calibration cases.** The validation pairs have 5 long runs
(3081–4489 waves), so Hrem = Hm0·√(ln Nw/2) with their own wave count is ≈ 2.0 Hm0 (2.004–2.051),
against ≈ 2.2 Hm0 for the 20 runs of the calibration cases. On LIL d200m it fell below the largest
wave of the 5 runs (23.49 m against 24.71 m). `ValidationData.jl` therefore scales the count by
`Nr_ref`/Nr = 20/5 before Hrem is computed, so the bound means the same thing as in calibration.
The stored `Nw` is the scaled count, and `Nr` stays 5, the runs simulated. Result (Hrem [m],
Hrem/Hm0): FOWT 1 LEF 12.854 (2.205), LGJ 21.059 (2.183), LIL 25.790 (2.170); d200m (FOWTs 3 and 4)
LCF 12.752 (2.213), LEF 12.868 (2.203), LGJ 21.481 (2.182), LIL 25.432 (2.170). Every Hrem is now
above the largest wave of its long runs (LIL d200m 25.43 against 24.71 m).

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

**Addition *(2026-12-19)*: how the direct variant depends on the binned one (question by the
author: can `binned` become the old modelling approach — A̅ | t̅ᶜ_d by Gauss + 4 Fourier terms
and the old chain for the rest — keeping the refinements, equal-count bins etc.?).** The direct
variant does not need the binned variant's run or its `DHGModel.db`: each variant writes its own
folder (`FitDHGModel/P<fgee>/<variant>/`) and the generator reads the one `model_variant` names.
It does call the binned fit of A̅ | t̅ᶜ_d internally (`fit_conditional_gf_ml` →
`fit_conditional_gf`, `cond_model.jl`), for the starting values and the Fourier frequencies,
the bins (figures, checks), the window of μ₂ (`spacing_window` places it from that fit's main
peak) and the default `T₂_min`. `fit_models` passes one set of A̅ | t̅ᶜ_d settings (`nf`,
`asym`, `bump`) to both variants, so setting the binned one to the old form would change the
direct one with it: the binned variant needs its own settings first. T̅_d | A̅ is the same fit
in both variants; the refinements (equal-count bins, `nmin`) apply to both. *Open:* what the
old chain for the rest was (now Ωₙ | T̅_d in `binned`, Ωₙ | (T̅_d, t̅ᶜ_d) in `direct`); if its
conditionals or their order differ, `DHGenerator` must follow them too.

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
figure of `jpd_figures`. `SetsSummary.generator_check` drew the erf until 2026-12-16; it now draws
the model's mean and 10–90 % band against the distance from the crest, as sanity check 4 of
`DHGenerator` does.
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
paper. *Changed 2026-12-19 (the author's decision):* the isolated-CWE test (the exact CWE run from
rest on the record of its reconstruction) is part of the current paper, as the benchmark that
separates the reconstruction from the start at rest (§5.16, last addition). *Result (2026-12-19,
§5.16):* of the median shortfall F_P1/F_cwe = 0.920, the start at rest accounts for ≈ 2.3 % (more at
Tₚ = 8 s, nothing at 12 s) and the reconstruction for ≈ 4.7 % (most at Tₚ = 10 s).

**Addition *(2026-12-28; question by the author, numbers by Claude)*: every reconstruction metric
against the peak tension.** Cause 2 above used the NMSEs only, and only the ratio to the CWE's
long-run peak. The table adds CCR and CS (of the elevation, ₜ, and of its amplitude spectrum, ₛ),
the tension of the reconstruction itself (F_rec, standardised within each case) and the ratio to
the exact CWE run from rest (F_iso, §5.16), which leaves the start at rest out of the comparison.
Spearman ρ over the 950 events, pooled (lowest to highest of the 7 cases):

| Set | Metric | F_rec | F_rec/F_cwe | F_rec/F_iso | \|F_rec/F_iso − 1\| |
|---|---|---|---|---|---|
| ReFoGWs_P1 | NMSEᵤ | −0.15 (−0.30 to −0.08) | −0.12 (−0.23 to −0.01) | −0.07 (−0.21 to −0.02) | +0.12 (+0.08 to +0.37) |
| ReFoGWs_P1 | NMSEₜ | −0.16 (−0.24 to −0.12) | −0.19 (−0.31 to −0.08) | −0.16 (−0.37 to −0.01) | +0.19 (+0.10 to +0.43) |
| ReFoGWs_P1 | CCRₜ | +0.15 (+0.11 to +0.23) | +0.19 (+0.08 to +0.31) | +0.16 (+0.01 to +0.37) | −0.18 (−0.42 to −0.10) |
| ReFoGWs_P1 | CSₜ | +0.16 (+0.12 to +0.24) | +0.19 (+0.08 to +0.31) | +0.17 (+0.01 to +0.38) | −0.18 (−0.42 to −0.10) |
| ReFoGWs_P1 | NMSEₛ | −0.15 (−0.26 to −0.05) | −0.16 (−0.32 to −0.02) | −0.15 (−0.31 to −0.07) | +0.17 (+0.11 to +0.43) |
| ReFoGWs_P1 | CCRₛ | +0.14 (+0.05 to +0.25) | +0.15 (+0.01 to +0.31) | +0.14 (+0.08 to +0.30) | −0.15 (−0.42 to −0.10) |
| ReFoGWs_P1 | CSₛ | +0.13 (+0.04 to +0.25) | +0.15 (+0.00 to +0.30) | +0.14 (+0.07 to +0.31) | −0.15 (−0.42 to −0.10) |
| ReFoGWs | NMSEᵤ | −0.09 (−0.15 to −0.02) | −0.01 (−0.08 to +0.10) | +0.07 (−0.05 to +0.14) | +0.05 (−0.06 to +0.25) |
| ReFoGWs | NMSEₜ | −0.13 (−0.26 to +0.00) | −0.13 (−0.24 to +0.02) | −0.07 (−0.20 to +0.13) | +0.12 (−0.02 to +0.40) |
| ReFoGWs | CCRₜ | +0.13 (−0.01 to +0.26) | +0.13 (−0.00 to +0.24) | +0.08 (−0.11 to +0.21) | −0.12 (−0.40 to +0.02) |
| ReFoGWs | CSₜ | +0.13 (+0.01 to +0.26) | +0.14 (−0.00 to +0.24) | +0.08 (−0.11 to +0.21) | −0.12 (−0.40 to +0.02) |
| ReFoGWs | NMSEₛ | −0.14 (−0.25 to −0.04) | −0.13 (−0.22 to +0.06) | −0.09 (−0.23 to +0.10) | +0.12 (+0.03 to +0.36) |
| ReFoGWs | CCRₛ | +0.14 (+0.06 to +0.24) | +0.14 (−0.04 to +0.23) | +0.10 (−0.07 to +0.27) | −0.12 (−0.36 to −0.04) |
| ReFoGWs | CSₛ | +0.14 (+0.06 to +0.24) | +0.14 (−0.05 to +0.23) | +0.10 (−0.08 to +0.27) | −0.12 (−0.36 to −0.04) |

- All are weak: at most 0.19 in size pooled, 0.43 in a single case (LAF, ReFoGWs_P1, the size of
  the mismatch). The signs are the expected ones, a closer reconstruction responding slightly more
  strongly, except for NMSEᵤ of the ReFoGWs against F_rec/F_iso (about zero).
- CCR and CS add nothing to the NMSE: within time and within the spectrum the three give nearly the
  same ρ, with the sign turned.
- Against F_iso the correlations are no stronger than against the long run, so the scatter of the
  start at rest is not what hides a dependence on the reconstruction error.

So the metrics measure how faithful the elevation is, not how well the reconstruction reproduces
the peak tension; the reading of cause 2 stands. This does not contradict the ≈ 4.7 % that the
reconstruction costs in the median (§5.16): that is a bias of the whole set, these are the
differences between events. `PostSetsCalibration` (`freccorr`, `SetsSummary.recon_correlations`)
writes the table, with the Pearson r and every case, to `recon_correlations.csv`.

**Addition *(2026-12-28; question by the author, reasoning and numbers by Claude)*: why the metrics
correlate so weakly with the peak tension.** *The question.* The 2nd-order waves are bound to the
linear ones, so they should add little error of their own, and at least NMSEᵤ and CSₜ were expected
to correlate better. *The reasoning.* The metrics measure the size of the error averaged over the
event; the peak tension depends on its sign, its place and its timing.
1. *No sign.* A group 5 % too high and one 5 % too low give similar NMSEs and push the tension in
   opposite directions, so even a strong physical link leaves ρ near zero.
2. *The whole band, against a local peak.* The peak comes from a few waves and the surge state at
   that moment. An error in a trailing group counts in full in the metric and hardly in the peak.
3. *CSₜ repeats NMSEₜ, over a narrow range.* For nearly equal energies NMSEₜ ≈ 2(1 − CSₜ); the
   medians agree (2(1 − 0.972) = 0.056, the median NMSEₜ). CSₜ is 0.946–0.984 (10–90th).
4. *NMSEᵤ weights all times equally.* The slow-drift force goes with u² through a lightly damped
   surge oscillator (§4.1), so what counts is the signed error of u², weighted by its timing.

The 2nd-order components are indeed fixed by the linear elevation and add no independent error, but
the difference-frequency force is quadratic in the envelope: a relative amplitude error roughly
doubles in it, and it acts near the surge resonance.

*Check (950 events, ReFoGWs_P1 against `cwe_iso`, both from rest).* Spearman ρ with F_P1/F_iso,
pooled (lowest to highest of the 7 cases); the ratios are reconstruction over event:

| Measure | Signed | ρ |
|---|---|---|
| NMSEᵤ | no | −0.07 (−0.21 to −0.02) |
| NMSEₜ | no | −0.16 (−0.37 to −0.01) |
| CSₜ | no | +0.17 (+0.01 to +0.38) |
| NMSE of the elevation near the peak | no | −0.24 (−0.38 to −0.03) |
| Largest envelope near the peak, ratio | yes | +0.13 (+0.07 to +0.25) |
| Highest crest near the peak, ratio | yes | +0.26 (+0.16 to +0.36) |
| Crest-to-trough range near the peak, ratio | yes | +0.29 (+0.15 to +0.40) |
| Energy of the whole record, ratio | yes | +0.34 (+0.25 to +0.46) |
| Surge oscillator driven by u², difference at the peak | yes | +0.34 (+0.22 to +0.45) |
| Energy near the peak, ratio | yes | +0.36 (+0.20 to +0.40) |

"Near the peak" is from 2Tₚ before to ½Tₚ after the tension peak of the `cwe_iso` run. The oscillator
has T₀ˢ = 102.388 s and ζ = 2 % and starts from rest; its difference is taken at that peak, over the
largest displacement of the event's.

- Most signed measures do about twice as well as the global metrics (the largest envelope does not).
  Making the error local helps less than giving it a sign.
- They still explain little: a linear fit on the ranks gives R² 0.03 for NMSEₜ, CSₜ and NMSEᵤ
  together and 0.22 for five signed ones (range, envelope and energy near the peak, oscillator, energy
  of the record).
- The reconstructions hold a median 0.92 of the energy of the event's record (10–90th 0.81–0.99).
  This is consistent with their bias (F_P1/F_iso 0.953); that it causes it is not shown.

*Limits.* Exploratory: the window and ζ were not varied, the R² are of the fitted sample, and the
measures use the whole record, `recon_stats` the band. Computed with a scratch script, not part of
the chain. *Not tested*, possible sources of the rest: the timing of the wave-frequency peak on the
slow surge, the nonlinear mooring stiffness, and the narrow spread of F_P1/F_iso (0.83–1.04, 10–90th).

*For the paper (proposal, not decided).* NMSE and CS as measures of the fidelity of the waves; a
signed energy ratio if a metric linked to the response is wanted.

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

**Addition *(2026-12-18; author's decision "replace the GEVs with GPD", implemented the same
day)*: the long-run reference is a generalised Pareto distribution over F̅ⁱ₉₉ₜₕ, not a GEV.** The
CWEs are peaks over a threshold (F̅ⁱ₉₉ₜₕ = `threshold`/Fᵢʳᵉᶠ − 1 of `ext_resp_stats` of the long
runs), so their density is largest at the threshold. That shape is a GPD's. A GEV fitted to all
CWEs bends to follow the pile-up and inflates ξ and the upper tail. This was a problem after the
2026-12-15 change above (LAF 99th percentile 2.23 to 3.31). The kept subset hid it, since the
event condition drops mostly near-threshold CWEs. The case-by-case archive (V02) also held
different and fewer CWEs (LAE 46 to LEH 180) and fitted with a low NMSE. Pass 1, all CWEs
(`sandbox/gev_fi_check.jl`):

| Case | u = F̅ⁱ₉₉ₜₕ | n | GEV NMSE | GPD ξ | GPD 99 % | GPD NMSE |
|---|---|---|---|---|---|---|
| LAE | 0.659 | 113 | 0.072 | −0.182 | 1.151 | 0.009 |
| LAF | 0.869 | 105 | 0.642 | −0.092 | 1.855 | 0.015 |
| LCF | 0.569 | 166 | 0.107 | 0.076 | 1.185 | 0.036 |
| LCG | 0.778 | 149 | 0.030 | −0.125 | 1.582 | 0.017 |
| LCH | 1.019 | 146 | 0.171 | −0.055 | 2.015 | 0.008 |
| LEG | 0.811 | 135 | 0.726 | 0.187 | 1.793 | 0.013 |
| LEH | 1.043 | 136 | 0.146 | −0.120 | 1.993 | 0.010 |

*(ξ and the 99 % corrected 2026-12-24 to the values stored in `GPD_Distros`; the first version came
from the check script's own fit and differed by up to 0.003 in ξ and 0.004 in the 99 %, LEG 0.190
and 1.797.)*

The GPD is fitted with the threshold fixed at u, and only σ and ξ are estimated (maximum
likelihood, `GPD_fit` in `func/stat_process.jl`). How it is wired in:

- `BatchStatsERGEEs` writes the GPD per case to the new table `GPD_Distros`. The quantiles of
  `Fmoor_quants` are the GPD's. The `GEV_Distros` row of F̅ⁱ is still written, unchanged. The
  pooled database gets no GPD, because the cases have different thresholds.
- `PostOFastCalibration` uses the GPD of the case as the long-run reference (`GPD_long_Fi_norm`).
  It also fits a GPD to the set's trains above the same threshold, with no fences
  (`GPD_DHGs_F99_Fi_norm`).
- Δμ of the GEV locations is replaced by Δσ = (σ_set − σ_long)/σ_long and Δξ = ξ_set − ξ_long
  (a difference, since ξ is near 0). The threshold is the same, so σ and ξ compare directly.
  Given that a train exceeds u, they ask whether its peak is distributed like a CWE peak. How
  many trains exceed u is the efficiency (EL₀, ELₜ).
- ΔQ₂ and ΔF_NW use empirical medians, so they depend on no fitted model (author's choice):
  - the median of all the set's trains (`<set>_lin_resp`);
  - the median of all the CWE peaks (`Fmoor` of the clean-data database).

  A fitted median would mix the GEV of the set with the GPD of the long runs. ΔQ₂ compares all
  the trains with the CWEs, which all lie above u, so it carries efficiency as well as the
  response. The set summary keeps the fitted medians as separate columns (`Q2_gev`,
  `Q2_gpd_long`).
- The GEV of all the trains of a set (`GEV_DHGs_Fi_norm`) stays. A set is not a
  peaks-over-threshold sample.
- The comparison figures of `PostOFastCalibration` pair each family with itself:
  - `<case>_cmpr_*`: the set's GEV of all its trains against the long runs' GEV;
  - `<case>_cmpr_gpd_*`: the set's GPD of its trains ≥ u against the long runs' GPD, both
    conditional on exceeding u.

  Each family has `hist`, `pdfs`, `quants`, `exceed` and `multi` figures. Until this change the
  long-run curve was a GEV fitted to the CWEs. On LAF it misses the tail of the CWEs; the
  quantile plot shows it.

The library databases written before this change hold no GPD tables until `BatchStatsERGEEs`
and `PostOFastCalibration` (fstats) are rerun.

**Addition *(2026-12-21; author's decision; implemented the same day, `long_cwe_peaks`,
decisions.md)*: the validation pairs get the
same long-run reference, fitted in `PostOFastValidation`.** The validation pairs (FOWT 1 on LEF,
LGJ, LIL at d100m; FOWTs 3 and 4 on LCF, LEF, LGJ, LIL at d200m) had no CWEs, so there was no
long-run reference to compare their DHG sets with. `Events` is now run on them as well. The CWE
wave metrics are wanted anyway. The GPD over F̅ⁱ₉₉ₜₕ is fitted by `PostOFastValidation` itself.
The validation chain has no `CleanDatasets` or `StatsERGEEs`, so the fit is not read from
`ERGEEsStats_<case>.db` as it is in calibration. The sample is the calibration one: the CWE peaks
of `resp_extremes` (`OFastResp_<case>.db`), normalised by Fᵢʳᵉᶠ of the FOWT. The events that
`Events` skips as incomplete (table `skipped` of `CWEs_<case>.db`, §3.4) are excluded, with
`skipped.local_id` matched to `resp_extremes.cwe_id`. Checked on the 7 calibration cases
(2026-12-21): this reproduces `Fmoor` of `CleanDsets_<case>.db` exactly, in count and mean
(e.g. LCF 171 peaks, 5 skipped, 166 kept, mean F̅ⁱ 0.6901). Without the exclusion the sample would
have 0–5 more peaks per case than the calibration one (0–3 %). The fit is the same: threshold fixed at
F̅ⁱ₉₉ₜₕ, σ and ξ by maximum likelihood (`GPD_fit`).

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

**Addition *(2026-12-16; author's decision; the GEE part superseded 2026-12-17, see the next
addition)*: the GEE fences move from `CleanDatasets` to the marginal fits of `StatsERGEEs`, one
variable at a time.**

*Decision.* `CleanDatasets` keeps the event condition and the interval floor only: every GEE and
interval of a kept event is kept. Before its marginal fits, `StatsERGEEs.stats_dataset` cleans
each variable of its own outliers, the 1.5·IQR fences applied once to the sample of the dataset
(a case, or the pool, fenced on its own values), and fits every family of the variable on the same
values (the GEV and the Weibull of A̅; the mixture, the Weibull, Gamma and LogNormal of Δt̅ᶜ_d).
All variables are fenced, the event variables (Ω, ϕ̃, ΔT̅ₑᵥ, N̅, max A̅) and A̅, T̅, t̅ᶜ, the intervals
included, which were fitted unfenced before; not F̅ⁱ, whose GEV is the long-run reference of the
tail (§5.3). The fences and the counts are stored (`fences` of `ERGEEsStats*.db`, `decisions.md`).
`FitDHGModel` fits the conditional models and the joint histograms on all the GEEs of the kept
events.

*Why (the author).* The marginals are fitted on clean individual samples and so are more
accurate, while the empirical joint PDFs that `FitDHGModel` sees keep more points: a GEE that is
an outlier in one variable no longer leaves the samples of the others. Before, the per-case
fences on T̅_d, t̅ᶜ_d and Ωₙ removed a GEE from every dataset, and the other variables went
unfenced.

*Evidence (pooled P1, 473 kept events, 2026-12-16).* The kept events are unchanged; the GEEs of
the conditional models rise from 2982 to 3385 (all those of the kept events), the intervals stay
2912 (the floor removes none). Within the fences of the pool, kept of given:

| A̅ | T̅ | T̅_d | t̅ᶜ | t̅ᶜ_d | Ωₙ | ϕₙ | Ω | ϕ̃ | ΔT̅ₑᵥ | N̅ | max A̅ | Δt̅ᶜ | Δt̅ᶜ_d | t̅ᶜ_d,dom |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 3384 | 3265 | 3253 | 3164 | 3203 | 3227 | 3385 | 456 | 446 | 452 | 467 | 470 | 2820 | 2837 | 437 |

(of 3385 GEEs, 473 events, 2912 intervals). The fitted marginals the generator uses: Δt̅ᶜ_d
0.287 + Weibull(1.464, 0.355) (was (1.374, 0.375)); `tcd_dom` Student-t μ −0.0904, σ 0.117,
ν 28.4, 437 of 473 events (was −0.0963, 0.115, 13.9, 423 of 471: the dominant is now taken from
all the GEEs of an event); N̅ Normal(6.051, 1.307) (6.069, 1.374); ΔT̅ₑᵥ Gamma(5.72, 4.74) (4.31,
6.81). The Student-t of t̅ᶜ_d becomes nearly Normal (σ 1.94, ν 74.7, was 1.78, 6.6): the fences
(±5.1) cut the heavy tails the Student-t was chosen for; the generator uses it only in its sanity
checks, and A̅ | t̅ᶜ_d sees every GEE. The F̅ⁱ GEV is unchanged. The Δt̅ᶜ_d mixture: n 2837, w₁
0.608, means 0.483, 0.806 (was 2912, 0.683, 0.515, 0.878).

*The conditional models on all the GEEs (direct variant, the checks of §5.11).* A̅ | t̅ᶜ_d and
T̅_d | A̅ fit as before (PIT AD p 0.056 and 0.041, against 0.048 and 0.041; coverages within
0.02). **Ωₙ | (T̅_d, t̅ᶜ_d) fits worse**: PIT AD p < 10⁻⁴ (was 0.18), 10 % coverage 0.069 (0.093),
the largest bin deviation 0.160 (0.112), ρ(PIT, T̅_d) −0.050 (p 0.004): the 158 GEEs outside the Ωₙ
fences (0.782–1.360), formerly removed, are carriers the Gamma does not hold. The chain also
falls short on A̅–Ωₙ (distance correlation 0.107 against 0.223 in the data) and T̅_d–Ωₙ (Spearman
−0.14 against −0.24). The fitted range of T̅_d | A̅ and Ωₙ | T̅_d reaches T̅_d 0.65–1.0, beyond its
fence (0.56). (The log-likelihood per GEE falls, 0.98 to 0.78 for Ωₙ, 0.97 to 0.83 for T̅_d, but
on a different sample, so it does not compare.)

*Most probable values (§5.15, the author's choice).* N̅ = 6.051, the median of its Normal (was
the fullest cell of P(ΔT̅ₑᵥ, N̅), 4.83); ΔT̅ₑᵥ = 29.31, the fullest cell in the N̅ row (was 19.94; the
mean of its Gamma is 27.1, its mode 22.3). The other MPVs (used with `mpv = true` only): t̅ᶜ_d
−0.063 (−0.262), A̅ 0.753 (0.880), T̅_d 0.280 (0.183), the fullest cells, still noisy (`issues.md`).
In `DHGenerator` (the record W = max(nextpow2(ΔT̅ₑᵥ·ϵₛₛ·T₀ₛ), 128 s) sets the count) the duration
ΔT̅ₑᵥ·ϵₛₛ·T₀ₛ becomes 138, 154, 109, 125, 141, 92, 104 s (LAE, LAF, LCF, LCG, LCH, LEG, LEH; was
63–105 s): above 128 s in LAE, LAF and LCH, where W doubles to 256 s, the DHG has **15 GEEs** and
a record of 512 s (7 GEEs and 256 s in the others, as before). The data have 7.1, 10.2 and 7.6
GEEs per event in these cases.

*Open.* (1) Ωₙ: fit the conditional models on the GEEs within the fences of the variables each
model uses (the stored ones), or accept the outliers. *Resolved 2026-12-17 (next addition).* (2)
The step of the power of 2 in the count of GEEs (§5.15). *Resolved 2026-12-17 (§5.15, the number
of GEEs per DHG): the count no longer follows the power of 2.* (3) The Student-t of t̅ᶜ_d after the
fences. *Moot since 2026-12-17: t̅ᶜ_d is no longer fenced twice.* (4) A fallback added to
`fit_conditional_gf_ml` for a cross-validation fold of `fit_checks` (`issues.md`,
`fit_gauss_fourier`).

**Addition *(2026-12-17; author's decision)*: the fences of T̅_d, t̅ᶜ_d and Ωₙ go back to
`CleanDatasets`; `StatsERGEEs` fences only the other variables.**

*Decision.* `CleanDatasets` again fences the GEEs of the kept events per case, as from 2026-12-14
to 2026-12-16: the 1.5·IQR fences of T̅_d, t̅ᶜ_d and Ωₙ, each computed on its own, and a GEE
outside any of them dropped as a whole (all its parameters; `iqr_k` in `conditioning`).
`FitDHGModel` fits the conditional models and the joint histograms on these GEEs.
`StatsERGEEs` keeps the per-variable fences of 2026-12-16 for every other variable (A̅, T̅, t̅ᶜ,
ϕₙ, the event variables, the intervals, t̅ᶜ_d,dom) and does not fence T̅_d, t̅ᶜ_d and Ωₙ again
(`prefenced`), so each variable is fenced once and the marginals of the three are fitted on the
same GEEs as the conditional models. The dominant GEE of an event (§5.14) is the closest to the
response peak among the fenced GEEs, as before 2026-12-16.

*Problem.* Without the fences Ωₙ | (T̅_d, t̅ᶜ_d) no longer described the data (the addition
above: PIT AD p < 10⁻⁴, 10 % coverage 0.069): its Gamma does not hold the 158 carriers outside
the Ωₙ fences, and the 16 Dec rerun also widened the fitted range of T̅_d to 1.0, past its fence.
Simply fencing in both places would fence these three variables twice. The pooled P1 marginals
would lose 35 (T̅_d), 112 (t̅ᶜ_d) and 51 (Ωₙ) more GEEs. The fences of the per-case-fenced sample
are tighter (t̅ᶜ_d ±4.7 against ±5.1, Ωₙ 0.799–1.329 against 0.782–1.360), and each per-case
dataset would be the same sample fenced twice, which §5.14 found to cut into the body.

*What remains of 2026-12-16.* The other variables are still fenced one at a time, so an outlier
in A̅, T̅ or t̅ᶜ (or an interval) no longer leaves the other samples; the intervals are fenced
(Δt̅ᶜ_d 0.287 + Weibull(1.464, 0.355), 2837 of 2912); N̅ is still the median of its Normal and
ΔT̅ₑᵥ the fullest cell in its row (29.31), so the 15 GEEs and 512 s of LAE, LAF and LCH remain
(open (2) above; resolved the same day, §5.15). What reverts: the GEEs of the conditional models (2982, was 3385), the
Student-t of t̅ᶜ_d (μ −0.005, σ 1.78, ν 6.6, on the 2982 per-case-fenced GEEs), `tcd_dom`
(μ −0.0963, σ 0.1151, ν 13.9, 423 of 471 events; was −0.0904, 0.117, 28.4, 437 of 473) and the
other MPVs (t̅ᶜ_d −0.262, A̅ 0.880, T̅_d 0.183; used only with `mpv`).

*Evidence (pooled P1, the rerun of 2026-12-17: `BatchCleanDatasets` to `FitDHGModel`, both
variants).* 2982 of 3385 GEEs of the 473 kept events within the per-case fences (LAE 347, LAF
547, LCF 327, LCG 518, LCH 412, LEG 444, LEH 387). Both variants reproduce the checks of §5.11 and
§5.12 exactly; Ωₙ | (T̅_d, t̅ᶜ_d) (direct): PIT AD p 0.179 (16 Dec < 10⁻⁴), ρ(PIT, t̅ᶜ_d) −0.003,
coverage 0.093 / 0.513 / 0.897 (0.069 at 10 % on 16 Dec), largest bin deviation 0.112 (0.160),
held-out log-likelihood 0.981 per GEE; the chain's t̅ᶜ_d–Ωₙ dependence within the data's
intervals (Spearman −0.150 against −0.162 [−0.204, −0.121]). The shortfalls of the chain on
A̅–Ωₙ and T̅_d–Ωₙ are those of §5.12 (distance correlation 0.076 against 0.169; Spearman −0.154
against −0.207), not the larger ones of 16 Dec.

*Open.* The 158 Ωₙ outliers are carriers the model now never generates; whether they are
regression artefacts or real groups (e.g. a second carrier in the band) is not checked.
*Checked 2026-12-17 (below).*

*The GEEs outside the Ωₙ fences (2026-12-17; analysis; read-only scratch script, not kept).* With
the per-case fences 160 GEEs of the kept events lie outside the Ωₙ fences (the 158 above were
counted against the pooled fences of 2026-12-16), 144 of them outside no other fence, in 126 of
the 473 kept events. The fences recomputed from `CleanDsets.db` reproduce the stored `kept` flags of
all 3385 GEEs. For each GEE the spectrum of η·exp(−((t − tᶜ)/T)²) (the linear elevation of
`time_histories`, the window of ERGEEs) was recomputed: its interpolated peak reproduces Ωₙ in all
but 2 GEEs. Two other carrier estimates came from the same window: the energy centroid of the
spectrum, and the mean period of the zero down-crossings within tᶜ ± T. The ratio of the second
spectral maximum to the first tests for a second carrier.

| | Kept (2982) | Ωₙ high (146) | Ωₙ low (14) |
|---|---|---|---|
| Ωₙ 10 / 50 / 90 % | 0.95 / 1.06 / 1.21 | 1.35 / 1.46 / 1.66 | 0.26 / 0.76 / 0.80 |
| A̅ median | 0.51 | 0.28 | 0.24 |
| T̅_d median | 0.25 | 0.19 | 0.17 |
| \|t̅ᶜ_d\| median | 1.18 | 1.92 | 2.20 |
| Rank n median | 4 | 7 | 7 |
| Ω of the spectral centroid, median | 1.10 | 1.50 | 0.92 |
| Ω of the zero crossings, median | 1.09 | 1.52 | 0.74 |
| Second spectral maximum > ½ of the first | 1 % | 3 % | 14 % |

Per case (low / high): LAE 5 / 14, LAF 2 / 18, LCF 0 / 14, LCG 3 / 19, LCH 0 / 22, LEG 3 / 28,
LEH 1 / 31 (of 352–602 GEEs); the upper fences 1.28–1.41.

- *The high outliers are real short-period groups, not a second carrier.* The spectral peak, the
  centroid and the zero crossings agree at about 1.5 ωₚ, and their windows hold a single spectral
  peak. They are small (one with A̅ > 0.75), narrow, low in rank and far from the dominant group.
- *They lie mostly before the dominant group* (73 %, against 54 % of the kept GEEs). Their share
  of the GEEs is 9 % for t̅ᶜ_d < −2, 11 % in [−2, −1), 3 % in [−1, −0.3), none in [−0.3, 0.3), 1 %
  in [0.3, 1), 3 % in [1, 2) and 5 % beyond 2. The median Ωₙ of the kept GEEs follows the same
  pattern: 1.07, 1.11, 1.09, 1.04, 1.01, 1.05, 1.06 over the same bins. This is the
  high-before, low-after carrier of g(t̅ᶜ_d) (§5.12) and of Ω₋ > Ω₊ (§5.10), in its tail. Shorter
  waves arriving ahead of the focus is what linear dispersion gives for a focusing group at a
  point before its focus (t − t_f = (x − x_f)/c_g(ω)); a reading, not tested.
- Their number grows with Tₚ (14–18 per case at Tₚ = 8 s, 28–31 at 12 s).
- *The low outliers look like estimation artefacts:* weak groups far from the crest (median rank
  7), whose three carrier estimates disagree (centroid inside the fences in 13 of 14, the zero
  crossings in none, the peak down to 0.26).

*Reading.* The fences remove a real tail of the carrier distribution, the short groups before the
crest, together with a few artefacts. Leaving them out keeps the Gamma of Ωₙ | (T̅_d, t̅ᶜ_d) valid
(above); the generator then never places a group of Ωₙ ≳ 1.4, mostly ahead of the crest. Since
these groups are small, the effect on the response is expected to be small; not tested.
*Not pursued (the author, 2026-12-17):* the groups are small and not expected to matter for the
response; the gain in accuracy does not justify reworking the Ωₙ model (a heavier upper tail
before the crest, in g or h of §5.12 or a mixture). The fences stay, and the limitation is
stated: the generator does not produce carriers above about 1.4 ωₚ.

### 5.1 The DHG parameter model of `DHGenerator.jl` replaces the design-wave model of `DWGenerator.jl` *(2026-12-10; from `decisions.md`)*

`DWGenerator.jl` was deleted: nothing included it and its helper functions were older copies of
those in `DHGFunctions.jl`. Its only unique content was the earlier model (input case
Hₛ = 7 m, Tₚ = 12 s): intervals Δtᶜᵣ ~ LogNormal(−0.666, 0.414), Ω ~ LogNormal(0.078, 0.088),
phase rate β̇ ~ Normal(−50.005, 9.945), A̅ given t̅ᶜᵣ Weibull with hard-coded interpolants, and T̅ᵣ
given A̅ LogNormal with μ and σ cubic in A̅ (current model: Weibull, Gamma, InverseGaussian; see
`DHGen_IO.jl`). The full file is in commit `0553b1c`: `git show 0553b1c:src/DWGenerator.jl`.
