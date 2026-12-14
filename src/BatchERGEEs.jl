# BatchERGEEs.jl: runs ERGEEs (src/ERGEEs.jl) on every stored critical wave event of the
# selected cases, for the critical event type WAVEGEM.CET. Events, their 1st-order elevation
# and the CWE limits (the frequency band) come from CWEs_<case>.db (Events.jl); skipped events
# are not in `time_histories` and are left out. Results go to
#   library/SE/<case>/d<depth>m/0/<FOWT>/CWEs/<CET label>/ERGEEs_<case>.db   (init_ergees_db)
# (normalised event and GEE parameters, ERGEEs.ergees_norm, and the GEE parameters in physical
# units; this script is its only writer) and the figures to
#   .../CWEs/<CET label>/EV_<run_id>_<local_id>/ERGEEs/
# Settings are taken from WAVEGEM.jl (ERGEEs section; FOWT, depth, CET) and the ERGEEs
# settings that depend on the case from WAVEGEM.case / ergees_inp. Normalisation: Hₛ and Tₚ
# of the case's reference sea state, Hm0 and Tp of the 1st-order elevation of the 20 runs
# (`Wave1Elev1` row of `inp_sea_state` in OFastResp_<case>.db, from BatchPostOFast.jl), the
# same reference that Events.jl uses for the CWE parameters; the FOWT's natural periods
# chosen by the CET (cet_periods, func/cet.jl); the CWE duration ΔTₑᵥ = t_ub − t_lb.
using SQLite, DataFrames

include("WAVEGEM.jl");  import .WAVEGEM         # settings
include("ERGEEs.jl");   import .ERGEEs          # loaded once
include("func/SQLiteQueries.jl")
include("func/cet.jl")

Nruns = 20   # Runs per case

# cases = WAVEGEM.cases   # all calibration cases
cases = ([5.0 8.0],)

# Flags
fsave = true    # Save the quick-look figures of each event (GR, .svg)
fdisp = false   # Display the figures (with both false no figure is built: fastest)

# Critical event type, as in Events.jl (folder name of the events)
CET = WAVEGEM.CET
case_str = cet_info(CET).label   # func/cet.jl

Nτ = WAVEGEM.RK_Nτ   # Runge-Kutta iteration limit
T₀ᵉᵛ, T₀ᵍ = cet_periods(CET, WAVEGEM.FOWT)   # natural periods normalising event and GEEs [s]

ConvCnt = 0
SumIter = 0
EvCnt = 0

for case ∈ cases
    cs = WAVEGEM.case(case[1], case[2])   # case-dependent settings (func/case_setup.jl)
    case_id, case_label = cs.case_id, cs.case_label
    SummPath = joinpath(cs.summ_dir, WAVEGEM.FOWT_mdl)   # case summary folder of the FOWT
    CWE_dir = joinpath(SummPath, "CWEs")

    # ERGEEs settings of the case (WAVEGEM.jl, ERGEEs section)
    ergees_kw = (inp = WAVEGEM.ergees_inp(cs), fcut = cs.fcut, fsave = fsave, fdisp = fdisp)

    # Reference sea state of the case (normalisation of the GEE parameters)
    Hₛ, Tₚ, _ = read_sea_state(joinpath(SummPath, "OFastResp_$(case_label).db"), "Wave1Elev1")

    # Open the case's CWEs database once; prepared statements for all events
    cwe_db = SQLite.DB(joinpath(CWE_dir, "CWEs_$(case_label).db"))
    lin_stmt = SQLite.Stmt(cwe_db, "SELECT time, lin AS elev FROM time_histories WHERE CET = ? AND run_id = ? AND local_id = ?")
    band_stmt = SQLite.Stmt(cwe_db, "SELECT t_lb, t_ub FROM time_histories WHERE CET = ? AND run_id = ? AND local_id = ?")

    # The case's ERGEEs database of this CET (results of this script)
    mkpath(joinpath(CWE_dir, case_str))
    ergees_db_path = joinpath(CWE_dir, case_str, "ERGEEs_$(case_label).db")
    init_ergees_db(ergees_db_path)
    ergees_db = SQLite.DB(ergees_db_path)
    ergees_st = ergees_stmts(ergees_db)

    try
        for run_id ∈ 1:Nruns
            # Stored events of the run (skipped events are not in time_histories)
            evs, _ = query_table(cwe_db, "time_histories"; cols="local_id", cond="CET = ? AND run_id = ?",
                                 params=(case_str, run_id), order="local_id")
            println("$(case_id), run $(run_id): $(nrow(evs)) events")

            for local_id ∈ evs.local_id
                tᵢ, ηᵢ = read_lin_elev(lin_stmt, case_str, run_id, local_id)
                t_lb, t_ub = read_cwe_band(band_stmt, case_str, run_id, local_id)
                out_dir = joinpath(CWE_dir, case_str, "EV_$(run_id)_$(local_id)", "ERGEEs")

                res = ERGEEs.ergees_event(tᵢ, ηᵢ, Tₚ, out_dir; band = (t_lb, t_ub), ergees_kw...)

                # Normalised parameters (ΔTₑᵥ: the CWE duration, the band) and storage
                nrm = ERGEEs.ergees_norm(res; Hₛ, Tₚ, g = WAVEGEM.g, T₀ᵉᵛ, T₀ᵍ, ΔTₑᵥ = t_ub - t_lb)
                add_ergees_event!(ergees_db, ergees_st, run_id, local_id, res, nrm)

                global EvCnt += 1
                global SumIter += res.Lᵢₜₑᵣ
                if res.Lᵢₜₑᵣ ≥ Nτ
                    println("EV_$(run_id)_$(local_id): the optimisation solver has reached the iteration limit.")
                    global ConvCnt += 1
                end
            end
        end
    finally
        close(cwe_db)
        close(ergees_db)
    end
end

AveNoIter = SumIter/EvCnt
println("Events processed: $(EvCnt)")
println("Events with maximum number of iterations: $(ConvCnt)")
println("Average number of iterations: $(AveNoIter)")
