# BatchReEvent.jl: rebuilds every stored critical wave event of the selected cases, for the
# critical event type WAVEGEM.CET, as hyper-groups of focused wave groups from its ERGEEs GEEs
# (src/ReEvent.jl): with all GEEs (ReFoGWs) and with the 1st-pass GEEs only (ReFoGWs_P1).
# Inputs, per case, under library/SE/<case>/d<depth>m/0/<FOWT>/CWEs/:
#   CWEs_<case>.db                  events, their 1st-order elevation and band (Events.jl)
#   <CET label>/ERGEEs_<case>.db    GEEs in physical units, gee_pars_dim (BatchERGEEs.jl)
# Outputs:
#   <CET label>/ReEvent_<case>.db   time histories and reconstruction errors (init_reevent_db;
#                                   this script is its only writer)
#   <CET label>/EV_<run_id>_<local_id>/ReEvent/   .fronts spectra and figures
#   <OpenFAST>/ExtElev/<case>/<d>/<run_id>/<FOWT>/<CET label>/EV<local_id>/
#       event.Elev, ReFoGWs.Elev, ReFoGWs_P1.Elev   (OpenFAST input, read by ofpipe)
# Settings come from WAVEGEM.jl (fₛ, FOWT, CET) and WAVEGEM.case (fcut, paths).
using SQLite, DataFrames, DelimitedFiles

include("WAVEGEM.jl");   import .WAVEGEM         # settings
include("ReEvent.jl");   import .ReEvent         # loaded once
include("func/SQLiteQueries.jl")
include("func/cet.jl")

Nruns = 20   # Runs per case

cases = WAVEGEM.cases   # all calibration cases
# cases = ([5.0 8.0],)

# Flags
fsave = true   # Save the figures of each event
fdisp = false   # Display the figures
felev = true    # Write the .Elev files for OpenFAST and the .fronts files

CET = WAVEGEM.CET
case_str = cet_info(CET).label   # func/cet.jl
# FOWT folder name under ExtElev/<case>/<d>/<run>/: the model name without its number
FOWT_elev = split(WAVEGEM.FOWT_mdl, "_"; limit = 2)[2]

"""
    write_fronts(path, f, mag, ϕ)

One-sided spectrum as a `.fronts` file: three header rows (name; f a angle phase; units),
then one row per frequency with a zero `angle` (unidirectional).
"""
function write_fronts(path, f, mag, ϕ)
    head = [basename(path) "" "" ""; "f" "a" "angle" "phase"; "Hz" "m" "rad" "rad"]
    writedlm(path, [head; f mag zeros(length(f)) ϕ], '\t')
end

EvCnt = 0

for case ∈ cases
    cs = WAVEGEM.case(case[1], case[2])   # case-dependent settings (func/case_setup.jl)
    case_id, case_label, dstr = cs.case_id, cs.case_label, cs.dstr
    CWE_dir = joinpath(cs.summ_dir, WAVEGEM.FOWT_mdl, "CWEs")
    CET_dir = joinpath(CWE_dir, case_str)

    # Events, their elevation and band (CWEs DB), GEEs (ERGEEs DB of the CET)
    cwe_db = SQLite.DB(joinpath(CWE_dir, "CWEs_$(case_label).db"))
    lin_stmt = SQLite.Stmt(cwe_db, "SELECT time, lin AS elev FROM time_histories WHERE CET = ? AND run_id = ? AND local_id = ?")
    band_stmt = SQLite.Stmt(cwe_db, "SELECT t_lb, t_ub FROM time_histories WHERE CET = ? AND run_id = ? AND local_id = ?")
    ergees_path = joinpath(CET_dir, "ERGEEs_$(case_label).db")
    isfile(ergees_path) || error("$(ergees_path) not found: run BatchERGEEs.jl first")
    ergees_db = SQLite.DB(ergees_path)
    gees_stmt = gees_dim_stmt(ergees_db)

    # The case's ReEvent database of this CET (results of this script)
    reevent_path = joinpath(CET_dir, "ReEvent_$(case_label).db")
    init_reevent_db(reevent_path)
    reevent_db = SQLite.DB(reevent_path)
    reevent_st = reevent_stmts(reevent_db)

    try
        for run_id ∈ 1:Nruns
            # Events of the run with an ERGEEs regression
            evs, _ = query_table(ergees_db, "cwe_pars"; cols="local_id", cond="run_id = ?",
                                 params=(run_id,), order="local_id")
            println("$(case_id), run $(run_id): $(nrow(evs)) events")

            for local_id ∈ evs.local_id
                tᵢ, ηᵢ = read_lin_elev(lin_stmt, case_str, run_id, local_id)
                band = read_cwe_band(band_stmt, case_str, run_id, local_id)
                gees = read_gees_dim(gees_stmt, run_id, local_id)
                out_dir = joinpath(CET_dir, "EV_$(run_id)_$(local_id)", "ReEvent")

                res = ReEvent.reevent_event(tᵢ, ηᵢ, band, gees; fₛ = WAVEGEM.fₛ, fcut = cs.fcut,
                                            out_dir, fsave, fdisp)
                add_reevent_event!(reevent_db, reevent_st, run_id, local_id, res)

                if felev
                    # .fronts spectra of the whole record
                    mkpath(out_dir)
                    write_fronts(joinpath(out_dir, "resamp_FR.fronts"), res.fr, res.mag_η, res.ϕ_η)
                    write_fronts(joinpath(out_dir, "ReFoGWs_FR.fronts"), res.fr, res.mag, res.ϕ)
                    write_fronts(joinpath(out_dir, "ReFoGWs_P1_FR.fronts"), res.fr, res.mag₁ₚ, res.ϕ₁ₚ)

                    # OpenFAST elevation input files, time from 0
                    # (ExtElev/<case>/<d>/[<group>/]<run>/<WT>/…, docs/plan.md 4f)
                    OFElev = joinpath(WAVEGEM.extelev_run_dir(cs, run_id), FOWT_elev,
                                      case_str, "EV$(local_id)")
                    mkpath(OFElev)
                    tₒ = res.t .- res.t[1]
                    writedlm(joinpath(OFElev, "event.Elev"), [tₒ res.η], '\t')
                    writedlm(joinpath(OFElev, "ReFoGWs.Elev"), [tₒ res.ηᵣ], '\t')
                    writedlm(joinpath(OFElev, "ReFoGWs_P1.Elev"), [tₒ res.η₁ₚ], '\t')
                end

                global EvCnt += 1
            end
        end
    finally
        close(cwe_db)
        close(ergees_db)
        close(reevent_db)
    end
end

println("Events reconstructed: $(EvCnt)")
