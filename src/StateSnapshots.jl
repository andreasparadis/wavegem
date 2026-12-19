# StateSnapshots.jl: the state of the FOWT (surge, heave, pitch and their rates, raw) at the
# start of each OpenFAST run of an input wave train and at its response peak, and at the same
# instants in the long runs (methodology.md §5.16; plan.md item I). One case at a time; run after
# the OpenFAST runs of the sets (no other step needed: the peaks are taken from the outputs).
#
# Sources (`sources`; the `source` column of state_snapshots):
#   "long"                    the CWEs in their long runs: `peak` at the CWE's peak
#                             (resp_extremes.t), `start` at the instant at which the runs of its
#                             window start from rest: t_peak + the first time of record_grid of
#                             the window (the grid ReEvent.reevent_event writes event.Elev and the
#                             reconstructions on). The alignment is exact, independent of where
#                             the isolated runs peak.
#   "cwe_iso", "refogws_p1", "refogws"   the exact CWEs and their reconstructions, from rest
#   "dhg", "dhg_e99"          the DHGs, from rest
# For the sets, `start` is t = 0 of the record (rest: a check) and `peak` their own peak (largest
# fairlead tension of the run, as t_Fmax of PostOFastCalibration). A set without OpenFAST
# outputs is skipped with a warning.
#
# Inputs, per case, under library/SE/<case>/d100m/:
#   0/<FOWT>/OFastResp_<case>.db       resp_extremes (peak times of the CWEs in the long runs)
#   0/<FOWT>/CWEs/CWEs_<case>.db       time_histories (the windows of the CWEs)
#   <run>/0/postOFAST/<FOWT>/outD_, dataHdr        the long runs (ofpipe full)
#   0/<FOWT>/HyperGroupsResponse/MaxFair/<set folder>/outD_*, dataHdr   the sets (ofpipe)
# Output: table state_snapshots of HyperGroupsResponse/HyperGroupsResp_<case>.db, the rows of
# each source replaced.
# Settings from WAVEGEM.jl (FOWT, fₛ, CET, cases) and WAVEGEM.case (paths).
using SQLite, DataFrames, DelimitedFiles, Statistics, Plots, LaTeXStrings, FFTW, DSP

include("WAVEGEM.jl");               import .WAVEGEM          # settings
include("HyperGroupsResponse.jl");   using .HyperGroupsResponse: SET_INFO, set_files, set_keys, parse_fxw
include("func/SQLiteQueries.jl")
include("func/cet.jl")
include("func/signal_processing.jl")   # derivatives, record_grid
include("func/snapshots.jl")

#############################################################################################
# INPUT
cases = WAVEGEM.cases          # all calibration cases
# cases = ([8.0 12.0],)
sources = ("long", "cwe_iso", "refogws_p1", "refogws", "dhg")   # "long" and any set of SET_INFO

CET = cet_info(WAVEGEM.CET).label
CET == "MaxFair" || error("The peaks are those of the fairlead tension: set WAVEGEM.CET = 1 (MaxFair)")
fowt = WAVEGEM.FOWT_mdl
resp_ch = WAVEGEM.whichFOWT == 4 ? "FAIRTEN1" : "FAIRTEN2"   # as resp_col of PostOFastCalibration

#############################################################################################
"""
    long_snapshots(case, fowt, CET; fₛ)

The rows of the source `long` of one case: per CWE of `time_histories`, the state at its peak
and at the start of the runs of its window, from the `outD_` of its long run.
"""
function long_snapshots(case, fowt, CET; fₛ)
    cs = WAVEGEM.case(case[1], case[2])
    fowt_dir = joinpath(cs.summ_dir, fowt)
    ofast_db = joinpath(fowt_dir, "OFastResp_$(cs.case_label).db")
    cwes_db = joinpath(fowt_dir, "CWEs", "CWEs_$(cs.case_label).db")
    W, _ = query_table(cwes_db, "time_histories"; cols = ["run_id", "local_id", "time"],
                       cond = "CET = ?", params = (CET,), order = "run_id, local_id")
    rows = NamedTuple[]
    for run ∈ unique(W.run_id)
        ext = read_extremes(ofast_db, CET, run)
        tpk = Dict(ext.cwe_id .=> Float64.(ext.t))
        post = WAVEGEM.case(case[1], case[2]; run_id = run).paths[12]   # <run>/0/postOFAST/<FOWT>
        cont = parse_fxw(joinpath(post, "outD_"), 5)
        t, X = record_states(cont, outd_channels(joinpath(post, "dataHdr")))
        for w ∈ eachrow(W[W.run_id .== run, :])
            haskey(tpk, w.local_id) || error("$(cs.case_id) run $(run): CWE $(w.local_id) not in resp_extremes")
            tᵢ = reinterpret(Float64, w.time)          # window, relative to the peak
            t_pk = tpk[w.local_id]
            t_st = t_pk + record_grid(tᵢ[1], tᵢ[end], fₛ)[1]
            key = (run, w.local_id, 0)
            s_st = snapshot(t, X, t_st)
            ismissing(s_st.surge) && @warn "$(cs.case_id) EV_$(run)_$(w.local_id): start at t = $(t_st) s lies outside the run"
            push!(rows, snapshot_row(key, "start", t_st, t_pk, s_st))
            push!(rows, snapshot_row(key, "peak", t_pk, t_pk, snapshot(t, X, t_pk)))
        end
    end
    return rows
end

"""
    set_snapshots(dir, set, resp_ch)

The rows of one set: per OpenFAST output in `dir`, the state at t = 0 (start, from rest) and at
the peak of the channel `resp_ch`.
"""
function set_snapshots(dir, set, resp_ch)
    files = set_files(dir, set)
    channels = outd_channels(joinpath(dir, "dataHdr"))
    keys = set_keys(files, set)
    rows = NamedTuple[]
    for (f, k) ∈ zip(files, keys)
        cont = redirect_stdout(devnull) do
            parse_fxw(f, 5)
        end
        t, X = record_states(cont, channels)
        t_pk = record_peak(cont, channels, resp_ch)
        key = SET_INFO[set].keyed === :generated ? (0, 0, k[1]) : (k[1], k[2], 0)
        push!(rows, snapshot_row(key, "start", t[1], t_pk, snapshot(t, X, t[1])))
        push!(rows, snapshot_row(key, "peak", t_pk, t_pk, snapshot(t, X, t_pk)))
    end
    return rows
end

#############################################################################################
for case ∈ cases
    cs = WAVEGEM.case(case[1], case[2])
    db_path = WAVEGEM.hgresp_db_file(cs, fowt)
    mkpath(dirname(db_path))
    init_hypergroupsresp_db(db_path)
    for src ∈ sources
        if src == "long"
            rows = long_snapshots(case, fowt, CET; fₛ = WAVEGEM.fₛ)
        else
            dir = joinpath(dirname(db_path), CET, SET_INFO[src].folder)
            if !isdir(dir) || !any(f -> occursin(SET_INFO[src].pattern, f), readdir(dir))
                @warn "$(cs.case_id) $(src): no OpenFAST outputs in $(dir), skipped"
                continue
            end
            rows = set_snapshots(dir, src, resp_ch)
        end
        add_state_snapshots(db_path, src, rows)
        println("$(cs.case_id) $(src): $(length(rows) ÷ 2) records written to $(basename(db_path))")
    end
end
