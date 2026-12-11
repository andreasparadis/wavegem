# cet.jl
# Critical event types (CETs): the one registry used by every script with a setting `CET`
# (WAVEGEM.CET). 1 = MaxFair (fairlead tension), 2 = MaxPitch, 3 = MaxHeave.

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
- `thr_source`: the `thres_peaks_dist` source whose 99th percentile selects the extremes
  (`"Weibull"` or `"Empirical"`).

Use [`cet_info`](@ref) to look one up, so an invalid `CET` stops with a clear message.
"""
const CETS = (
    (label = "MaxFair",  name = "Fairlead tension", var = raw"\overline{F}^{rms}",      thr_source = "Weibull"),
    (label = "MaxPitch", name = "Pitch",            var = raw"\overline{\theta}^{rms}", thr_source = "Weibull"),
    (label = "MaxHeave", name = "Heave",            var = raw"\overline{\zeta}^{rms}",  thr_source = "Weibull"),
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
