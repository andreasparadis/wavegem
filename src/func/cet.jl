# cet.jl
# Critical event types (CETs): the one registry used by every script with a setting `CET`
# (WAVEGEM.CET). 1 = MaxFair (fairlead tension), 2 = MaxPitch, 3 = MaxHeave.
# Also the normalisation of the response peaks (mean removed for pitch and heave only).

"""
    CETS

Critical event types, indexed by the `CET` setting:

| `CET` | `label`    | response                                  |
|:-----:|:-----------|:------------------------------------------|
| 1     | `MaxFair`  | fairlead tension (`FAIRTEN2`; `FAIRTEN1` for FOWT 4) |
| 2     | `MaxPitch` | pitch                                     |
| 3     | `MaxHeave` | heave                                     |

Fields:
- `label`: name used for the `CWEs/<label>/` folders and the `CET` column of the OFastResp
  tables;
- `name`: readable name, for messages;
- `var`: LaTeX symbol of the rms-normalised response, for plot labels;
- `peak_fit`: the distribution fitted to the normalised peaks over the rms threshold
  (stored as a `thres_peaks_dist` source next to `"Empirical"`): `"Weibull"` (2 parameters on
  y ≥ 0) for fairlead tension; `"Rayleigh"`, the Rayleigh exceedance (`RayleighExceedance`,
  func/peak_dist.jl), for pitch and heave, whose peaks fit it better (LAE pilot, 2026-12-13);
- `thr_source`: the `thres_peaks_dist` source whose 99th percentile selects the extremes:
  `"Empirical"` or the `peak_fit` of the CET;
- `demean`: whether the case mean μ of the response is removed before the threshold
  statistics (rms, peaks, normalisation; see [`resp_reference`](@ref)). `false` for fairlead
  tension, whose mean is the load level; `true` for pitch and heave, so that a static offset
  or a wave-induced mean does not enter the rms.
- `T0_ev`, `T0_grp`: the natural mode whose period normalises the event-level (ΔT̅ₑᵥ, N̅) and
  the group-level (T̅_d, t̅ᶜ_d, Δt̅ᶜ_d) ERGEEs parameters: `:surge`, `:heave` or `:pitch`
  (see [`cet_periods`](@ref)). MaxFair: surge and pitch, as in the paper (fairlead tension
  follows surge, which is coupled with pitch); MaxPitch: pitch; MaxHeave: heave.

Use [`cet_info`](@ref) to look one up, so an invalid `CET` stops with a clear message.
"""
const CETS = (
    (label = "MaxFair",  name = "Fairlead tension", var = raw"\overline{F}^{rms}",      peak_fit = "Weibull",  thr_source = "Empirical",  demean = false,
     T0_ev = :surge, T0_grp = :pitch),
    (label = "MaxPitch", name = "Pitch",            var = raw"\overline{\theta}^{rms}", peak_fit = "Rayleigh", thr_source = "Empirical", demean = true,
     T0_ev = :pitch, T0_grp = :pitch),
    (label = "MaxHeave", name = "Heave",            var = raw"\overline{\zeta}^{rms}",  peak_fit = "Rayleigh", thr_source = "Empirical", demean = true,
     T0_ev = :heave, T0_grp = :heave),
)

"""
    cet_info(CET)

Return the entry of [`CETS`](@ref) for critical event type `CET` (1, 2 or 3). Throws an
`ArgumentError` for any other value.
"""
function cet_info(CET::Integer)
    1 ≤ CET ≤ length(CETS) || throw(ArgumentError(
        "CET = $(CET): valid values are " *
        join(("$(i) ($(c.label))" for (i, c) in enumerate(CETS)), ", ")))
    return CETS[CET]
end

"""
    cet_periods(CET, periods)

Return `(T₀ᵉᵛ, T₀ᵍ)`, the natural periods [s] that normalise the event-level and group-level
ERGEEs parameters of critical event type `CET` (fields `T0_ev`, `T0_grp` of [`CETS`](@ref)),
taken from `periods = (T₀ₛ, T₀ₕ, T₀ₚ)` (surge, heave, pitch: `WAVEGEM.FOWT`).
"""
function cet_periods(CET::Integer, periods)
    length(periods) == 3 || throw(ArgumentError("periods must be (T₀ₛ, T₀ₕ, T₀ₚ)"))
    c = cet_info(CET)
    mode = (surge = 1, heave = 2, pitch = 3)
    return periods[mode[c.T0_ev]], periods[mode[c.T0_grp]]
end

"""
    cet_response(CET, whichFOWT; FAIRTEN1, FAIRTEN2, Pitch, Heave)

Return the response signal of critical event type `CET` from the OpenFAST output channels:
`FAIRTEN2` for `MaxFair` (`FAIRTEN1` for FOWT 4, as before),
`Pitch` for `MaxPitch`, `Heave` for `MaxHeave`. The signal is returned, not copied.
"""
function cet_response(CET::Integer, whichFOWT::Integer; FAIRTEN1, FAIRTEN2, Pitch, Heave)
    label = cet_info(CET).label
    label == "MaxFair"  && return whichFOWT == 4 ? FAIRTEN1 : FAIRTEN2
    label == "MaxPitch" && return Pitch
    return Heave
end

"""
    resp_reference(x, demean)

Return `(μ, ref)`: the mean μ of the response `x` (0 when `demean` is false) and the
reference value `ref` = rms(x − μ) that normalises its peaks. With `demean = false`, `ref` is
the plain rms of `x`.
"""
function resp_reference(x::AbstractVector{<:Real}, demean::Bool)
    μ = demean ? sum(x) / length(x) : 0.0
    return μ, sqrt(sum(v -> abs2(v - μ), x) / length(x))
end

"""
    resp_normalise(x, μ, ref)

Normalised response x̅ = (x − μ)/ref − 1, with μ and ref from [`resp_reference`](@ref):
x̅ = 0 at μ + ref (the peak threshold). Inverse: [`resp_absolute`](@ref).
"""
resp_normalise(x, μ, ref) = @. (x - μ) / ref - 1

"""
    resp_absolute(x̅, μ, ref)

Response value, in the response's units, of the normalised value x̅ = (x − μ)/ref − 1:
x = μ + (x̅ + 1)·ref. Inverse of [`resp_normalise`](@ref).
"""
resp_absolute(x̅, μ, ref) = @. μ + (x̅ + 1) * ref

"""
    count_after_transient(ids, nₜ, iₜᵣ)

Number of the peaks at the sample indices `ids` of joined runs of `nₜ` samples each that lie
after the first `iₜᵣ` samples (the start-up transient) of their run.
"""
count_after_transient(ids, nₜ::Integer, iₜᵣ::Integer) = count(i -> mod1(i, nₜ) > iₜᵣ, ids)

"""
    cwe_rates(Nr, Lr, Np_thr, Np_99th, Ncwe)

Arrival rates of a case from its counts over `Nr` runs of `Lr` seconds each, the start-up
transient left out of `Lr` and of `Np_thr`, the peaks over the rms (docs/methodology.md §1.8):
`r0` = Np_thr/(Nr·Lr) [1/s] (4 decimals), `P99th` = Np_99th/Np_thr, `Ccwe` = Ncwe/Np_99th (4
decimals) and `rcwe` = Ncwe/(Nr·Lr) [1/s] (6 decimals), from the counts and not from the
rounded factors. Returns them as a named tuple, as stored in `ext_resp_stats`.
"""
function cwe_rates(Nr, Lr, Np_thr, Np_99th, Ncwe)
    return (r0 = round(Np_thr/(Nr*Lr), digits = 4), P99th = round(Np_99th/Np_thr, digits = 4),
            Ccwe = round(Ncwe/Np_99th, digits = 4), rcwe = round(Ncwe/(Nr*Lr), digits = 6))
end
