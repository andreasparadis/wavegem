# snapshots.jl
# State of the FOWT (surge, heave, pitch and their rates, raw) at given instants of an OpenFAST
# run (StateSnapshots.jl). Needs func/signal_processing.jl (derivatives) and DelimitedFiles.

# OpenFAST channels of the state and the columns they give, in this order: surge, heave [m],
# pitch [deg], their rates [m/s, deg/s]
const SNAPSHOT_CHANNELS = ("PtfmSurge", "PtfmHeave", "PtfmPitch")
const SNAPSHOT_COLS = ("surge", "heave", "pitch", "surge_vel", "heave_vel", "pitch_rate")

"""
    outd_channels(hdr_path)

The channel names of an OpenFAST output from its `dataHdr` (written by ofpipe beside the
`outD_` files): column 1 of `outD_` is time, column k + 1 is channel k. Returns a vector of
`String`s.
"""
function outd_channels(hdr_path::AbstractString)
    heads = readdlm(hdr_path)
    # dataHdr ends with a tab, read as ""; the first name is the time column
    return String.(filter(!isempty, strip.(string.(vec(heads[1, 2:end])))))
end

"""
    state_rates(x, t)

The rate of `x` over the uniform time vector `t`: central differences (`derivatives`), the
last point by a backward difference (`derivatives` leaves it at 0, `issues.md`). Returns a
vector.
"""
function state_rates(x::AbstractVector, t::AbstractVector)
    ẋ = derivatives(x, t)[1]
    ẋ[end] = (x[end] - x[end-1]) / (t[end] - t[end-1])
    return ẋ
end

"""
    interp_at(t, y, τ)

`y` at the instant `τ`, linearly interpolated over the uniform time vector `t`; `missing` if
`τ` lies outside [t[1], t[end]] (beyond a tolerance of 10⁻⁹ of a time step).
"""
function interp_at(t::AbstractVector, y::AbstractVector, τ::Real)
    dt = t[2] - t[1]
    s = (τ - t[1]) / dt
    (s < -1e-9 || s > length(t) - 1 + 1e-9) && return missing
    i = clamp(floor(Int, s) + 1, 1, length(t) - 1)
    w = clamp(s - (i - 1), 0.0, 1.0)
    return (1 - w) * y[i] + w * y[i+1]
end

"""
    record_states(cont, channels)

The state of the FOWT over an OpenFAST output: `cont` the matrix of `outD_` (column 1 time),
`channels` its channel names (`outd_channels`). Throws an error if a channel of
`SNAPSHOT_CHANNELS` is missing. Returns `(t, X)`, `X` with the columns `SNAPSHOT_COLS`.
"""
function record_states(cont::AbstractMatrix, channels::AbstractVector)
    length(channels) == size(cont, 2) - 1 ||
        error("$(length(channels)) channel names for $(size(cont, 2) - 1) columns")
    idx = [findfirst(==(c), channels) for c ∈ SNAPSHOT_CHANNELS]
    any(isnothing, idx) && error("channels $(SNAPSHOT_CHANNELS[isnothing.(idx)]) not in the output")
    t = Float64.(cont[:, 1])
    D = [Float64.(cont[:, i+1]) for i ∈ idx]
    return t, reduce(hcat, [D; [state_rates(d, t) for d ∈ D]])
end

"""
    snapshot(t, X, τ)

The state at the instant `τ` (`record_states`): a `NamedTuple` with the fields `SNAPSHOT_COLS`,
each `missing` if `τ` lies outside the record.
"""
snapshot(t::AbstractVector, X::AbstractMatrix, τ::Real) =
    NamedTuple{Symbol.(SNAPSHOT_COLS)}(Tuple(interp_at(t, view(X, :, j), τ) for j ∈ axes(X, 2)))

"""
    record_peak(cont, channels, resp_ch)

Time of the largest value of the channel `resp_ch` (e.g. "FAIRTEN2") over the whole OpenFAST
output, as `HyperGroupsResponse.train_response` takes the peak of a train (`t_Fmax`). Returns the
time [s].
"""
function record_peak(cont::AbstractMatrix, channels::AbstractVector, resp_ch::AbstractString)
    i = findfirst(==(resp_ch), channels)
    i === nothing && error("channel $(resp_ch) not in the output")
    return Float64(cont[argmax(view(cont, :, i + 1)), 1])
end

"""
    snapshot_row(key, instant, τ, t_peak, s)

One row of `state_snapshots` as a `NamedTuple`: `key = (run_id, local_id, dhg_id)`, the
instant (`"start"` or `"peak"`), its time `τ` on the record's axis, `t_to_peak` = τ − `t_peak`,
and the state `s` (`snapshot`).
"""
snapshot_row(key, instant, τ, t_peak, s) =
    merge((run_id = key[1], local_id = key[2], dhg_id = key[3], instant = instant,
           t = Float64(τ), t_to_peak = Float64(τ - t_peak)), s)
