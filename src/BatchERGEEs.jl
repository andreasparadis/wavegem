# BatchERGEEs.jl: runs ERGEEs (src/ERGEEs.jl) on every stored critical wave event of the
# selected cases. Events and their 1st-order elevation come from CWEs_<case>.db (Events.jl);
# skipped events are not in `time_histories` and are left out. Results go to
#   library/SE/<case>/d<depth>m/0/<FOWT>/CWEs/<case_str>/EV_<run_id>_<local_id>/ERGEEs/
# ERGEEs settings are taken from WAVEGEM.jl (ERGEEs section). Hₛ and Tₚ for the normalisation
# are the case's reference sea state: Hm0 and Tp of the 1st-order elevation of the 20 runs
# (`Wave1Elev1` row of `inp_sea_state` in OFastResp_<case>.db, from BatchPostOFast.jl), the same
# reference that Events.jl uses for the CWE parameters.
using DelimitedFiles, SQLite, DataFrames

include("WAVEGEM.jl");  import .WAVEGEM         # ERGEEs settings
include("ERGEEs.jl");   import .ERGEEs          # loaded once
include("func/directories.jl")
include("func/SQLiteQueries.jl")

const pdir::String = "SE" # Parent directory in library folder
const γ::Float64 = 3.3  # JONSWAP peakedness
const d::Float64 = 100.0    # [m] Water depth
flong = true # Long simulation? Set true or false
Nruns = 20   # Runs per case

whichFOWT::Int8 = 1   # 1: OC4 semi-sub, 2: Mikes, 3: NREL OC4 semi-sub, 4: IEA Semi-sub
FOWTs = ("1_OC4Semi","2_Mikes","3_OC4Semi_OG","4_IEA_UMaineSemi")

# cases = [5.0 8.0; 6.0 8.0; 6.0 10.0; 7.0 10.0; 8.0 10.0; 7.0 12.0; 8.0 12.0]
cases = [8.0 12.0]

# Flags
fsave = true    # Save the figures of each event (PGFPlotsX PDFs are the slow part)
fdisp = false   # Display the figures

# Critical event type, as in Events.jl (folder name of the events)
CET = WAVEGEM.CET
if CET == 1        # Fairlead tension critical event
    case_str = "MaxFair"
elseif CET == 2    # Pitch critical event
    case_str = "MaxPitch"
elseif CET == 3    # CoM extreme displacement event
    case_str = "MaxCoM"
else                # Response to extreme wave event
    case_str = "MaxWave"
end

# ERGEEs settings from WAVEGEM.jl
ergees_kw = (inp = WAVEGEM.ERGEEsInp, fcut = WAVEGEM.fcut, frec = WAVEGEM.ERGEEflags,
             fsave = fsave, fdisp = fdisp)
Nτ = WAVEGEM.ERGEEsInp[5]   # Runge-Kutta iteration limit

libpath::String = joinpath(pwd(),"library")
dstr = "d" * string(Int(d)) * "m"

ConvCnt = 0
SumIter = 0
EvCnt = 0

for i ∈ axes(cases, 1)
    Hₛⱼ, Tₚⱼ = cases[i,1], cases[i,2]
    case_id = js_case(Hₛⱼ, Tₚⱼ, γ, flong) # Case of JONSWAP realisation
    case_label = "Hs$(Int(Hₛⱼ))_Tp$(Int(Tₚⱼ))"
    SummPath = joinpath(libpath, pdir, case_id, dstr, "0", FOWTs[whichFOWT])   # case summary folder
    CWE_dir = joinpath(SummPath, "CWEs")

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
