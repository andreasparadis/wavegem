module CleanDatasets
# Conditioning of the datasets of one case (events, GEEs, intervals) before the statistics
# (StatsERGEEs.jl). Load once with `include("CleanDatasets.jl")` and call
# `CleanDatasets.clean_case` per case and pass; the batch driver is BatchCleanDatasets.jl and
# the pooled plots are in AggregateCleanDBs.jl. The module reads no globals, files or
# databases: the caller passes the datasets, the tension peaks and the settings.
#
# (docs/methodology.md §5.2):
# 1. Event condition (`fcond = true`): an event is kept if the OpenFAST run of its
#    reconstruction from the 1st-pass GEEs (ReFoGWs_P1) reaches the threshold of the
#    extremes, F_rec ≥ (1 − margin)·threshold. Its GEEs and intervals go with it.
# 2. On the intervals of the kept events, the floor Δt̅ᶜ ≥ dt_floor (4·Tcut/Tₚ: GEEs closer than
#    MinPeakDist cannot come from separate peaks).
# The outliers of each variable are removed before its marginal fit, in StatsERGEEs.jl; the
# conditional models of FitDHGModel.jl see every GEE of the kept events. Until 2026-12-16 the
# GEEs of the kept events were also fenced here (1.5·IQR on T̅_d, t̅ᶜ_d, Ωₙ, per case); until
# 2026-12-14 the events were cleaned with the IQR fences on ΔT̅ₑᵥ and N̅ instead, and the GEEs
# and intervals independently of the events.

using DataFrames
using Statistics: mean, std, median
using StatsBase: skewness, kurtosis

export clean_case, sample_table

"""
    sample_table(X)

Summary statistics of each column of `X` (or of a vector): a matrix with one row per column,
`[mean std median IQR skewness kurtosis]`, IQR from the medians of the lower and upper halves
(as `sample_stats_multi` of stat_process.jl). Rows of `NaN` for an empty column.
"""
function sample_table(X::AbstractVecOrMat{<:Real})
    M = reshape(Float64.(X), size(X, 1), :)
    S = fill(NaN, size(M, 2), 6)
    size(M, 1) < 2 && return S
    for (j, c) ∈ enumerate(eachcol(M))
        s = sort(c)
        n = length(s)
        lo, hi = s[1:n÷2], s[(n - n÷2 + 1):end]
        S[j, :] = [mean(c), std(c), median(c), median(hi) - median(lo), skewness(c), kurtosis(c)]
    end
    return S
end

"""
    clean_case(ds, F_cwe, F_rec; threshold, margin = 0.0, fcond = false, dt_floor)

Conditioning of the datasets of one case and pass.
- `ds`: the datasets of `read_ergees_datasets` (`keys`, `GEE`, `GEE_keys`, `Dt`, `Dt_keys`);
- `F_cwe`: the peak tension of each event of `ds.keys` [kN] (`resp_extremes`);
- `F_rec`: the peak tension of the OpenFAST run of each event's reconstruction [kN], `missing`
  where there is none;
- `threshold`: the threshold of the extremes of the case [kN] (`ext_resp_stats`); `margin`:
  the fraction of it an event's reconstruction may fall short by;
- `fcond`: apply the event condition (otherwise every event is kept, and `F_rec`,
  `threshold` and `margin` are not used);
- `dt_floor`: the lowest interval Δt̅ᶜ kept.

The GEEs of the kept events are all kept; GEEs and intervals of events missing from `ds.keys`
(no 1st-pass GEE) are dropped.

Returns a named tuple: `flags`, a `DataFrame` with `run_id, local_id, F_cwe, F_rec, ratio
(F_rec/F_cwe), kept, reason` per event (`reason`: `unconditioned`, `above_threshold`,
`below_threshold` or `no_response`); `ev`, `gee`, `dt`, the `kept` vectors of the events,
GEEs and intervals.
"""
function clean_case(ds, F_cwe::AbstractVector, F_rec::AbstractVector;
                    threshold::Real, margin::Real = 0.0, fcond::Bool = false, dt_floor::Real)
    Nev = nrow(ds.keys)
    length(F_cwe) == length(F_rec) == Nev || error("F_cwe, F_rec and ds.keys differ in length")
    0 ≤ margin < 1 || throw(ArgumentError("margin = $margin: choose 0 ≤ margin < 1"))

    # 1. Events
    F_c = Float64.(F_cwe)
    F_r = Union{Missing, Float64}[ismissing(f) ? missing : Float64(f) for f ∈ F_rec]
    ratio = F_r ./ F_c
    if fcond
        lim = (1 - margin) * threshold
        reason = [ismissing(f) ? "no_response" : f ≥ lim ? "above_threshold" : "below_threshold" for f ∈ F_r]
    else
        reason = fill("unconditioned", Nev)
    end
    ev = reason .∈ Ref(("unconditioned", "above_threshold"))
    flags = DataFrame(run_id = ds.keys.run_id, local_id = ds.keys.local_id, F_cwe = F_c,
                      F_rec = F_r, ratio = ratio, kept = ev, reason = reason)

    # GEEs and intervals of the kept events
    kept_ev = Set((r.run_id, r.local_id) for r ∈ eachrow(flags) if r.kept)
    in_ev(K) = [(k.run_id, k.local_id) ∈ kept_ev for k ∈ eachrow(K)]
    gee = in_ev(ds.GEE_keys)
    dt = in_ev(ds.Dt_keys)

    # 2. Floor on the intervals
    dt .&= ds.Dt[:, 1] .≥ dt_floor

    return (flags = flags, ev = ev, gee = gee, dt = dt)
end

end # module
