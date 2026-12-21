# ValidationData.jl
# Gathers what DHGenerator.jl needs of the validation pairs of a FOWT into one database, of the
# schema of CalibrationData.db (init_calibdata_db), so that the generator reads a validation
# case as it reads a calibration case (DHGen_IO.data_role = :validation; decisions.md,
# 2026-12-21). Until then a validation case was typed by hand into DHGen_IO.CustomCase.
#
# Reads, per validation pair of the FOWT of WAVEGEM.jl (`validation_pairs` below):
#   <case>/d<depth>m/0/<FOWT>/OFastResp_<case>.db   the reference sea state (Hm0, Tp, γ of the
#                                                   JONSWAP fitted to Wave1Elev1; its spectral
#                                                   energy E_JS = Hm0²/16), the threshold
#                                                   of the CET and the long runs (read_long_ref);
#                                                   the ids of the long runs (resp_stats)
#   <case>/d<depth>m/0/Decomp_<case>.db             the cut-off and γ the runs were decomposed with
#                                                   (provenance), and the zero down-crossing waves
#                                                   of the linear elevation of the long runs only
#                                                   (read_wave_count; a case may have more
#                                                   decomposed runs than OpenFAST runs, e.g. LEF
#                                                   d200m 10 against 5), with Hm0 their Rayleigh
#                                                   most probable maximum Hrem = Hm0·√(ln Nw/2)
# and the FOWT of WAVEGEM.jl (depth, natural periods, Fᵢʳᵉᶠ).
# The cut-off is that of the decomposition (provenance), not of the flags of WAVEGEM.jl, so the
# script runs with any fcoff, fgamma. No energy thresholds: the validation pairs have no
# reconstructions, and their DHG sets are not post-processed yet (to add with PostOFastValidation,
# plan.md R3, validation chain, step 3).
# Writes (deleted and rewritten on every run):
#   library/SE/TotStats/<FOWT>/ValidationData/ValidationData.db   (init_calibdata_db)
#
# Run from the repository root after BatchPostOFast on the validation pairs of the FOWT, with
# whichFOWT of WAVEGEM.jl set to it:
#   julia --project=. -e 'include("src/ValidationData.jl")'

using SQLite, DataFrames

include("WAVEGEM.jl");    import .WAVEGEM          # settings
include("func/SQLiteQueries.jl")
include("func/cet.jl")

#############################################################################################
# INPUT
# The validation pairs (Hₛ [m], Tₚ [s]) of each FOWT (plan.md R3, the validation chain). FOWT 1 on
# the 7 calibration cases is not a validation pair (it overlaps the calibration set).
validation_pairs = Dict(1 => ([6.0 12.0], [10.0 14.0], [12.0 16.0]),                # d100m: LEF, LGJ, LIL
                        3 => ([6.0 10.0], [6.0 12.0], [10.0 14.0], [12.0 16.0]),    # d200m: LCF, LEF, LGJ, LIL
                        4 => ([6.0 10.0], [6.0 12.0], [10.0 14.0], [12.0 16.0]))    # d200m: LCF, LEF, LGJ, LIL
# The number of long runs the bound Hrem refers to: Nw, counted over the Nr long runs of the pair
# (5), is scaled by Nr_ref/Nr, so that Hrem = Hm0·√(ln Nw/2) is that of the 20 runs of the
# calibration cases (≈ 2.2 Hm0; with 5 runs ≈ 2.0 Hm0, below the largest wave of LIL d200m). The
# stored Nw is the scaled one; Nr stays the runs simulated (methodology.md §5.13, 2026-12-21).
Nr_ref = 20

#############################################################################################
cet = cet_info(WAVEGEM.CET).label
cet == "MaxFair" || error("The thresholds are of the fairlead tension: set WAVEGEM.CET = 1 (MaxFair)")
fowt = WAVEGEM.FOWT_mdl
haskey(validation_pairs, WAVEGEM.whichFOWT) || error("FOWT $(WAVEGEM.whichFOWT) ($fowt) has no validation pairs")
cases = validation_pairs[WAVEGEM.whichFOWT]
Fref = WAVEGEM.Fᵢʳᵉᶠ[WAVEGEM.whichFOWT]      # Initial fairlead tension [kN]
T₀ₛ, T₀ₕ, T₀ₚ = WAVEGEM.FOWT

out_dir = WAVEGEM.totstats_dir(WAVEGEM.stats_path, fowt, "ValidationData")
mkpath(out_dir)
db_path = joinpath(out_dir, "ValidationData.db")
isfile(db_path) && rm(db_path)
init_calibdata_db(db_path)

add_calib_fowt(db_path, (fowt = fowt, depth = WAVEGEM.d, T0s = T₀ₛ, T0h = T₀ₕ, T0p = T₀ₚ, Fi_ref = Fref, CET = cet))

for (case_no, case) ∈ enumerate(cases)
    cs = WAVEGEM.case(case[1], case[2])           # names and paths (the depth of the FOWT)
    ofast_db = joinpath(cs.summ_dir, fowt, "OFastResp_$(cs.case_label).db")
    dec_db = joinpath(cs.summ_dir, "Decomp_$(cs.case_label).db")
    ref = read_long_ref(ofast_db; CET = cet)
    # The long runs (those BatchPostOFast processed) and the settings they were decomposed with
    runs, _ = query_table(ofast_db, "resp_stats"; cols = "run_id", order = "run_id")
    run_ids = Int.(unique(runs.run_id))
    length(run_ids) == ref.Nr || error("$(cs.case_id): $(length(run_ids)) runs in resp_stats against Nr = $(ref.Nr)")
    prov = let db = SQLite.DB(dec_db)
        try read_decomp_provenance(db) finally close(db) end
    end
    prov = prov[in.(prov.run_id, Ref(run_ids)), :]
    nrow(prov) == length(run_ids) || error("$(cs.case_id): runs $(setdiff(run_ids, prov.run_id)) not decomposed in $dec_db")
    fcut = only(unique(prov.fcut))                # one cut-off over the runs, or an error
    # The waves of the linear elevation of the long runs (the input of OpenFAST) and their
    # Rayleigh most probable maximum height: the upper bound of the wave height of a DHG
    # (methodology.md §5.13)
    wc = read_wave_count(dec_db; component = "lin", runs = run_ids)
    wc.nruns == ref.Nr || error("$(cs.case_id): $(wc.nruns) decomposed runs against $(ref.Nr) long runs")
    Nw = round(Int, wc.Nw * Nr_ref / ref.Nr)      # the waves of Nr_ref runs
    Hrem = round(ref.Hs * sqrt(log(Nw)/2), digits = 3)
    add_calib_case(db_path, (case_id = cs.case_id, case_no = case_no, case_label = cs.case_label,
                             Hs_nom = cs.Hₛ, Tp_nom = cs.Tₚ, Hs = ref.Hs, Tp = ref.Tp, gamma = ref.gamma,
                             E_JS = ref.Hs^2/16,      # m₀ of the JONSWAP (spectrum is normalised to it)
                             fcut = fcut, Te = WAVEGEM.Tₑ, Fthr = ref.threshold,
                             Fi_norm_99th = round(ref.threshold/Fref - 1, digits = 3),
                             Nr = ref.Nr, Lr = ref.Lr, Nw = Nw, Hrem = Hrem))
    println("$(cs.case_id) ($(cs.case_label), $(cs.dstr)): Hm0 = $(ref.Hs) m, Tp = $(ref.Tp) s, γ = $(ref.gamma), ",
            "fcut = $(round(fcut, digits = 4)) Hz, threshold = $(ref.threshold) kN, runs $(run_ids), ",
            "Nw = $(wc.Nw) × $Nr_ref/$(ref.Nr) = $Nw, ",
            "Hrem = $Hrem m ($(round(Hrem/ref.Hs, digits = 3)) Hm0; largest wave $(wc.Hmax) m)")
end
println("Written: $db_path")
