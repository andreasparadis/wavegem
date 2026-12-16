# CalibrationData.jl
# Gathers what DHGenerator.jl needs of the calibration cases into one database, so that the
# generator (DHGenerator, DHGen_IO, DHGFunctions) travels with it and DHGModel.db alone, without
# the databases of the calibration chain (decisions.md, 2026-12-15). Until then these values
# were hard-coded in DHGen_IO.jl (the 20-run medians of Hₛ, Tₚ, γ = 3.3, the old thresholds and
# the NewWave-scale energy thresholds).
#
# Reads, per calibration case of WAVEGEM.cases:
#   <case>/d<depth>m/0/<FOWT>/OFastResp_<case>.db   the reference sea state (Hm0, Tp, γ of the
#                                                   JONSWAP fitted to Wave1Elev1; its spectral
#                                                   energy E_JS = Hm0²/16), the threshold
#                                                   of the CET and the long runs (read_long_ref)
#   <case>/d<depth>m/0/Decomp_<case>.db             the zero down-crossing waves of the linear
#                                                   elevation of the runs (read_wave_count), and
#                                                   with Hm0 their Rayleigh most probable maximum
#                                                   Hrem = Hm0·√(ln Nw/2), the bound of the wave
#                                                   height of a DHG
#   TotStats/<FOWT>/PostOFastCalibration/P<fgee>/<Set>_post.db
#                                                   E1_power_law of each set of `sets` that exists
# and the FOWT of WAVEGEM.jl (depth, natural periods, Fᵢʳᵉᶠ).
# Writes (deleted and rewritten on every run):
#   library/SE/TotStats/<FOWT>/CalibrationData/P<fgee>/CalibrationData.db   (init_calibdata_db)
#
# Run from the repository root after PostOFastCalibration (fstats) of the sets in `sets`:
#   julia --project=. -e 'include("src/CalibrationData.jl")'

using SQLite, DataFrames

include("WAVEGEM.jl");    import .WAVEGEM          # settings
include("func/SQLiteQueries.jl")
include("func/cet.jl")

#############################################################################################
# INPUT
cases = WAVEGEM.cases                    # all calibration cases
fgee = 1                                 # Pass of the DHG model (P<fgee> of PostOFastCalibration)
# Sets whose power law F̅ᵢ = aE̅₁ᵇ gives an energy threshold E̅₉₉ₜₕ (those without a <Set>_post.db
# are skipped): the 1st-pass reconstructions until the DHG sets exist
sets = ("refogws_p1" => "ReFoGWs_P1", "refogws" => "ReFoGWs", "dhg" => "DHGs")

#############################################################################################
cet = cet_info(WAVEGEM.CET).label
cet == "MaxFair" || error("The thresholds are of the fairlead tension: set WAVEGEM.CET = 1 (MaxFair)")
fowt = WAVEGEM.FOWT_mdl
Fref = WAVEGEM.Fᵢʳᵉᶠ[WAVEGEM.whichFOWT]      # Initial fairlead tension [kN]
T₀ₛ, T₀ₕ, T₀ₚ = WAVEGEM.FOWT

out_dir = WAVEGEM.totstats_dir(WAVEGEM.stats_path, fowt, "CalibrationData"; fgee)
mkpath(out_dir)
db_path = joinpath(out_dir, "CalibrationData.db")
isfile(db_path) && rm(db_path)
init_calibdata_db(db_path)

add_calib_fowt(db_path, (fowt = fowt, depth = WAVEGEM.d, T0s = T₀ₛ, T0h = T₀ₕ, T0p = T₀ₚ, Fi_ref = Fref, CET = cet))

for (case_no, case) ∈ enumerate(cases)
    cs = WAVEGEM.case(case[1], case[2])
    ref = read_long_ref(joinpath(cs.summ_dir, fowt, "OFastResp_$(cs.case_label).db"); CET = cet)
    # The waves of the linear elevation of the long runs (the input of OpenFAST), counted by
    # BatchDecomposition, and their Rayleigh most probable maximum height: the upper bound of the
    # wave height of a DHG (methodology.md §5.13)
    wc = read_wave_count(joinpath(cs.summ_dir, "Decomp_$(cs.case_label).db"); component = "lin")
    wc.nruns == ref.Nr || error("$(cs.case_id): $(wc.nruns) decomposed runs against $(ref.Nr) long runs")
    Hrem = round(ref.Hs * sqrt(log(wc.Nw)/2), digits = 3)
    add_calib_case(db_path, (case_id = cs.case_id, case_no = case_no, case_label = cs.case_label,
                             Hs_nom = cs.Hₛ, Tp_nom = cs.Tₚ, Hs = ref.Hs, Tp = ref.Tp, gamma = ref.gamma,
                             E_JS = ref.Hs^2/16,      # m₀ of the JONSWAP (spectrum is normalised to it)
                             fcut = cs.fcut, Te = WAVEGEM.Tₑ, Fthr = ref.threshold,
                             Fi_norm_99th = round(ref.threshold/Fref - 1, digits = 3),
                             Nr = ref.Nr, Lr = ref.Lr, Nw = wc.Nw, Hrem = Hrem))
    println("$(cs.case_id) ($(cs.case_label)): Hm0 = $(ref.Hs) m, Tp = $(ref.Tp) s, γ = $(ref.gamma), ",
            "threshold = $(ref.threshold) kN, Nw = $(wc.Nw), Hrem = $Hrem m ($(round(Hrem/ref.Hs, digits = 3)) Hm0; ",
            "largest wave $(wc.Hmax) m)")
end

post_dir = WAVEGEM.totstats_dir(WAVEGEM.stats_path, fowt, "PostOFastCalibration"; fgee)
for (set, post) ∈ sets
    f = joinpath(post_dir, "$(post)_post.db")
    if !isfile(f)
        println("No $(post)_post.db: no energy thresholds from $set")
        continue
    end
    P, _ = query_table(f, "E1_power_law"; order = "case_no")
    add_energy_thresholds(db_path, set, P)
    println("Energy thresholds from $set: ", join(("$(r.case_id) $(r.E1_norm_99th)" for r ∈ eachrow(P)), ", "))
end
println("Written: $db_path")
