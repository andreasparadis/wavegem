# BatchERGEEs.jl: runs ERGEEs (src/ERGEEs.jl) on every stored critical wave event of the
# selected cases. Events and their 1st-order elevation come from CWEs_<case>.db (Events.jl);
# skipped events are not in `time_histories` and are left out. Results go to
#   library/SE/<case>/d<depth>m/0/<FOWT>/CWEs/<case_str>/EV_<run_id>_<local_id>/ERGEEs/
# Settings are taken from WAVEGEM.jl (ERGEEs section; FOWT, depth, flags) and the ERGEEs
# settings that depend on the case from WAVEGEM.case / ergees_inp. Hₛ and Tₚ for the normalisation
# are the case's reference sea state: Hm0 and Tp of the 1st-order elevation of the 20 runs
# (`Wave1Elev1` row of `inp_sea_state` in OFastResp_<case>.db, from BatchPostOFast.jl), the same
# reference that Events.jl uses for the CWE parameters.
using DelimitedFiles, SQLite, DataFrames

include("WAVEGEM.jl");  import .WAVEGEM         # settings
include("ERGEEs.jl");   import .ERGEEs          # loaded once
include("func/SQLiteQueries.jl")
include("func/cet.jl")

Nruns = 20   # Runs per case

# cases = WAVEGEM.cases   # all calibration cases
cases = ([8.0 12.0],)

# Flags
fsave = true    # Save the figures of each event (PGFPlotsX PDFs are the slow part)
fdisp = false   # Display the figures

# Critical event type, as in Events.jl (folder name of the events)
CET = WAVEGEM.CET
case_str = cet_info(CET).label   # func/cet.jl

Nτ = WAVEGEM.RK_Nτ   # Runge-Kutta iteration limit

ConvCnt = 0
SumIter = 0
EvCnt = 0

for case ∈ cases
    cs = WAVEGEM.case(case[1], case[2])   # case-dependent settings (func/case_setup.jl)
    case_id, case_label = cs.case_id, cs.case_label
    SummPath = joinpath(cs.summ_dir, WAVEGEM.FOWT_mdl)   # case summary folder of the FOWT
    CWE_dir = joinpath(SummPath, "CWEs")

    # ERGEEs settings of the case (WAVEGEM.jl, ERGEEs section)
    ergees_kw = (inp = WAVEGEM.ergees_inp(cs), fcut = cs.fcut, frec = WAVEGEM.ERGEEflags,
                 fsave = fsave, fdisp = fdisp)

    # Reference sea state of the case (normalisation of the GEE parameters)
    Hₛ, Tₚ, _ = read_sea_state(joinpath(SummPath, "OFastResp_$(case_label).db"), "Wave1Elev1")

    # Open the case's CWEs database once; one prepared statement for all events
    cwe_db = SQLite.DB(joinpath(CWE_dir, "CWEs_$(case_label).db"))
    lin_stmt = SQLite.Stmt(cwe_db, "SELECT time, lin AS elev FROM time_histories WHERE run_id = ? AND local_id = ?")

    try
        for run_id ∈ 1:Nruns
            # Stored events of the run (skipped events are not in time_histories)
            evs, _ = query_table(cwe_db, "time_histories"; cols="local_id", cond="run_id = ?",
                                 params=(run_id,), order="local_id")
            println("$(case_id), run $(run_id): $(nrow(evs)) events")

            for local_id ∈ evs.local_id
                tᵢ, ηᵢ = read_lin_elev(lin_stmt, run_id, local_id)
                out_dir = joinpath(CWE_dir, case_str, "EV_$(run_id)_$(local_id)", "ERGEEs")

                res = ERGEEs.ergees_event(tᵢ, ηᵢ, Hₛ, Tₚ, out_dir; ergees_kw...)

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
    end
end

AveNoIter = SumIter/EvCnt
println("Events processed: $(EvCnt)")
println("Events with maximum number of iterations: $(ConvCnt)")
println("Average number of iterations: $(AveNoIter)")
