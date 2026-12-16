# BatchCleanDatasets.jl: conditions the datasets of the selected cases, one case and pass at a
# time (src/CleanDatasets.jl), and writes them with their keys and `kept` flags.
# Inputs, per case, under library/SE/<case>/d<depth>m/0/<FOWT>/:
#   OFastResp_<case>.db                       peak tension of each event (resp_extremes), the
#                                             threshold of the extremes (ext_resp_stats)
#   CWEs/<CET label>/ERGEEs_<case>.db         event, GEE and interval datasets (BatchERGEEs.jl)
#   CWEs/<CET label>/ReEvent_<case>.db        reconstruction errors (BatchReEvent.jl)
#   HyperGroupsResponse/HyperGroupsResp_<case>.db
#                                             peak tension of the OpenFAST runs of the
#                                             reconstructions (PostOFastCalibration.jl,
#                                             set refogws_p1); only with fcond = true
# Output:
#   CleanDatasets/P<fgee>/CleanDsets_<case>.db   (init_clean_db; deleted and rewritten)
# The pooled database and the plots: AggregateCleanDBs.jl. Settings from WAVEGEM.jl (FOWT, CET,
# reference tension) and WAVEGEM.case (fcut, paths).
using SQLite, DataFrames

include("WAVEGEM.jl");        import .WAVEGEM          # settings
include("CleanDatasets.jl");  import .CleanDatasets    # loaded once
include("func/SQLiteQueries.jl")
include("func/cet.jl")

#############################################################################################
# INPUT
cases = WAVEGEM.cases        # all calibration cases
# cases = ([8.0 12.0],)
fgees = (1, 2)    # Passes: 1st-pass GEEs (1) and 2nd-pass GEEs (2) are conditioned apart
fcond = true     # Event condition on the ReFoGWs_P1 response (pass 1 only; needs the
                  # OpenFAST runs of the reconstructions in HyperGroupsResp_<case>.db)
margin = 0.0      # Fraction of the threshold a reconstruction may fall short by
iqr_k = 1.5       # IQR factor of the fences on T̅_d, t̅ᶜ_d, Ωₙ (per case; StatsERGEEs does not
                  # fence them again)
recon_set = "refogws_p1_nln_resp"   # Table of the reconstruction responses

case_str = cet_info(WAVEGEM.CET).label
case_str == "MaxFair" || error("CleanDatasets normalises by the initial fairlead tension: set WAVEGEM.CET = 1 (MaxFair)")
RefVar = WAVEGEM.Fᵢʳᵉᶠ[WAVEGEM.whichFOWT]   # Initial fairlead tension [kN]

# Sample statistics: row headers, in the order of the stacked datasets
rhead = ["Fi_norm"; "Om"; "phi_tld"; "DTev"; "N"; "max_A"; "A"; "T"; "Td"; "tc"; "tcd"; "Om_n"; "phi_n";
         "Dtc"; "Dtcd"; "u_NMSE"; "t_NMSE"; "t_CCR"; "t_CS"; "s_NMSE"; "s_CS"]

"""
    read_recon_peaks(db_path, tab, keys)

Peak tension [kN] of the OpenFAST run of each event's reconstruction, `(Fi_nrm + 1)·Fi_ref`
from `tab` of `HyperGroupsResp_<case>.db`, in the order of `keys` (`run_id, local_id`);
`missing` for an event without a run.
"""
function read_recon_peaks(db_path, tab, keys)
    isfile(db_path) || error("$db_path not found: run PostOFastCalibration.jl (set refogws_p1) or set fcond = false")
    r, _ = query_table(db_path, tab; cols = ["run_id", "local_id", "Fi_nrm", "Fi_ref"])
    r.F_rec = (r.Fi_nrm .+ 1) .* r.Fi_ref
    j = leftjoin(keys, r[:, [:run_id, :local_id, :F_rec]], on = [:run_id, :local_id], order = :left)
    return j.F_rec
end

tally = DataFrame(case_id = String[], pass = Int[], fcond = Bool[], events = Int[], kept_ev = Int[],
                    gees = Int[], kept_gee = Int[], dts = Int[], kept_dt = Int[])

for case ∈ cases, fgee ∈ fgees
    cs = WAVEGEM.case(case[1], case[2])
    case_id, case_label = cs.case_id, cs.case_label
    FOWT_dir = joinpath(cs.summ_dir, WAVEGEM.FOWT_mdl)
    CET_dir = joinpath(FOWT_dir, "CWEs", case_str)
    ofast_db_path = joinpath(FOWT_dir, "OFastResp_$(case_label).db")
    cond = fcond && fgee == 1
    fcond && fgee == 2 && @info "$(case_id), pass 2: no event condition (the reconstructions are of the 1st pass)"

    # Datasets of the pass, keyed (read_ergees_datasets)
    ds = read_ergees_datasets(joinpath(CET_dir, "ERGEEs_$(case_label).db"),
                              joinpath(CET_dir, "ReEvent_$(case_label).db"); pass = fgee)

    # Peak tension of each event and the threshold of the extremes [kN]
    ext, _ = query_table(ofast_db_path, "resp_extremes"; cols = ["run_id", "cwe_id", "value"],
                         cond = "CET = ?", params = (case_str,))
    ext = leftjoin(ds.keys, rename(ext, :cwe_id => :local_id), on = [:run_id, :local_id], order = :left)
    any(ismissing, ext.value) && error("Events without a response peak in resp_extremes of $(ofast_db_path)")
    F_cwe = Vector{Float64}(ext.value)
    thr, _ = query_table(ofast_db_path, "ext_resp_stats"; cols = ["threshold"], cond = "CET = ?",
                         params = (case_str,))
    nrow(thr) == 1 || error("No unique $(case_str) row in ext_resp_stats of $(ofast_db_path)")
    threshold = Float64(thr.threshold[1])

    F_rec = cond ? read_recon_peaks(WAVEGEM.hgresp_db_file(cs, WAVEGEM.FOWT_mdl), recon_set, ds.keys) :
                   fill(missing, nrow(ds.keys))

    # Reference sea state of the case: the interval floor 4·Tcut in units of Tₚ
    _, Tₚᴿ, _ = read_sea_state(ofast_db_path, "Wave1Elev1")
    dt_floor = 4 / cs.fcut / Tₚᴿ

    res = CleanDatasets.clean_case(ds, F_cwe, F_rec; threshold, margin, fcond = cond, dt_floor, iqr_k)
    F̅ₘₒₒᵣ = F_cwe ./ RefVar .- 1    # Normalised peak tension

    # Write: delete the previous database of the case and pass
    db_path = WAVEGEM.clean_db_file(cs, WAVEGEM.FOWT_mdl, fgee)
    mkpath(dirname(db_path))
    isfile(db_path) && rm(db_path)
    init_clean_db(db_path)

    ## Statistics of every event, GEE and interval, before conditioning
    S = CleanDatasets.sample_table
    samp = round.(1000 .* [S(F̅ₘₒₒᵣ); S(ds.CWE); S(ds.GEE); S(ds.Dt); S(ds.recon)]) ./ 1000
    add_samples(db_path, (rhead, samp))

    add_conditioning(db_path, (pass = fgee, fcond = cond, recon_set = cond ? recon_set : missing,
                               threshold = threshold, margin = cond ? margin : missing,
                               dt_floor = dt_floor, iqr_k = iqr_k))
    add_event_flags(db_path, res.flags)
    add_clean_rows(db_path, :CWE, ds.keys, ds.CWE, res.ev)
    add_clean_rows(db_path, :Fmoor, ds.keys, F̅ₘₒₒᵣ, res.ev)
    add_clean_rows(db_path, :recon, ds.keys, ds.recon, res.ev)
    add_clean_rows(db_path, :GEE, ds.GEE_keys, ds.GEE, res.gee)
    add_clean_rows(db_path, :Dt, ds.Dt_keys, ds.Dt, res.dt)

    push!(tally, (case_id, fgee, cond, length(res.ev), count(res.ev), length(res.gee), count(res.gee),
                    length(res.dt), count(res.dt)))
    println("$(case_id), pass $(fgee): events $(count(res.ev))/$(length(res.ev)), ",
            "GEEs $(count(res.gee))/$(length(res.gee)), intervals $(count(res.dt))/$(length(res.dt)) kept -> $(db_path)")
end

show(tally, allrows = true)
println()
