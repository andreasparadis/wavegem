# Fixed issues

Entries moved from `issues.md` once fixed, with the date and how. Read only when asked.

- **`src/BatchPostOFast.jl:343-350` — removal of duplicate CWEs** · Peaks of the same CWE are
  recognised by a common lower bound of the band, computed (`instant_freq`, `cwe_bounds`) from
  OpenFAST's `Wave1Elev1`, with its ω_𝓗 and ω̄; `Events.jl:118-134` computes the bounds of the
  CWEs from η₁ of the decomposition. The two can group the peaks differently. Tested
  2026-12-24 on all 140 records of the 7 calibration cases: η₁ gives the same 961 events, so no
  effect there. The inconsistency remains for new cases. *(2026-12-24)*
  **Fixed 2026-12-26:** the grouping uses η₁ of the decomposition, as `Events`; the same events on
  the 7 calibration cases and the 11 validation pairs (`methodology.md` §3.2).
- **`src/BatchPostOFast.jl:370-372` — `Lᵣ`, `r₀`** · Lᵣ leaves out the 128 s transient
  (`nextpow(2,T₀ₛ)`), but the peaks counted in Nₚᵗʰʳ come from the whole record, the transient
  clipped to mean ± 3 std included (L167-169). Effect: r₀ is up to 1.7 % too high
  (7851.75/7723.75 s), the same bound for every case; r_cwe is affected only by CWEs peaking in
  the transient, if any (not checked). The Part II paper gives L_R = 7851.625 s, the rates use
  7723.75 s. Count the peaks after the transient, or use the whole length. *(2026-12-24)*
  **Fixed 2026-12-26:** the transient is left out of the peaks behind r₀ too, and r_cwe is stored from
  the counts with 6 decimals (`cwe_rates`, `func/cet.jl`; `methodology.md` §1.8).
- **`src/func/event_proc.jl:193-219` — `instant_freq`** · (1) `maximum(x)` is recomputed for every
  in-band sample (L216): about 1.1 s per record of 62815 samples, 0.06 s with it computed once
  before the loop (same outputs on η₁ of the 140 calibration records). (2) ωᴴ stays 0 at the first
  and last sample, where it is not computed, and `in_freq_band` counts 0 as in band. Effect: speed
  only; no caller uses the two end values as a band (`cwe_bounds`, `idᵤₚ` and `evsep` stop one sample
  inside), but a new one that tests the whole vector must leave them out, as
  `PaperFigsPartII.case_bands` does. `ExtremeWaveStats.jl:106-108` has the same loop.
  *(2026-12-26)*
  **Fixed 2026-12-26:** the maximum is taken once; the end samples stay 0, with a comment and a test
  (`test_decomposition.jl`). `ExtremeWaveStats.jl` stays in `issues.md`.
