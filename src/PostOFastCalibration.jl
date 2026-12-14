# PostOFastCalibration.jl: post-processing of the OpenFAST responses to sets of input wave
# trains on the calibration cases (FOWT 1), one case and set at a time; the computation is in
# src/HyperGroupsResponse.jl (shared with PostOFastValidation.jl), the file and database steps
# in func/hgresp_io.jl.
#
# Sets (`sets`, the table prefixes of HyperGroupsResp_<case>.db; HyperGroupsResponse.SET_INFO):
#   "refogws_p1", "refogws"  reconstructions of the CWEs from the 1st-pass and from all GEEs
#   "dhg"                    DHGs generated without screening
#   "dhg_e99"                DHGs generated with the a-priori energy screening (E̅₁ ≥ E̅₉₉ₜₕ of
#                            the "dhg" power law)
# The post-hoc screening (only the trains with F̅ᵢ ≥ F̅ⁱ₉₉ₜₕ of the long runs) is a second GEV
# fit of every set, not a set of its own.
#
# Two steps, run separately where the pipeline needs it:
#   fresp  : read the OpenFAST outputs, write the responses to HyperGroupsResp_<case>.db. For
#            "refogws_p1" this comes before BatchCleanDatasets (the event condition).
#   fstats : statistics of each set from the stored responses, compared with the GEV of the
#            CWE peaks of the long runs (per case, from StatsERGEEs); written to
#            TotStats/PostOFastCalibration/P<fgee>/<Set>_post.db. Needs StatsERGEEs (per
#            case); without it the comparison is skipped with a warning.
#
# Inputs, per case, under library/SE/<case>/d100m/0/<FOWT>/:
#   OFastResp_<case>.db           reference sea state (inp_sea_state, Wave1Elev1), threshold of
#                                 the extremes, number and length of the runs (ext_resp_stats)
#   HyperGroupsResponse/MaxFair/  outD_NewWave; <set folder>/ with the OpenFAST outputs
#                                 (DHGs/, DHGs_E99/: outD_HG<n>; ReFoGWs/, ReFoGWs_P1/:
#                                 outD_EV<n>_<suffix> and EVmap.txt, from gather_outD)
#   StatsERGEEs/P<fgee>/ERGEEsStats_<case>.db, CleanDatasets/P<fgee>/CleanDsets_<case>.db
#                                 the long-run GEV and the CWE peaks it was fitted to (fstats)
# Outputs:
#   HyperGroupsResponse/HyperGroupsResp_<case>.db  table pair per set, newwave
#   HyperGroupsResponse/MaxFair/NewWave.Elev       input of the NewWave run
#   HyperGroupsResponse/MaxFair/<set folder>/figures/   quick-look figures (fsave)
#   library/SE/TotStats/PostOFastCalibration/P<fgee>/<Set>_post.db
# Settings from WAVEGEM.jl (FOWT, reference tension, fₛ, Tₑ, CET) and WAVEGEM.case (fcut, paths).
using SQLite, DataFrames, DelimitedFiles, Statistics, Plots

include("WAVEGEM.jl");               import .WAVEGEM          # settings
include("HyperGroupsResponse.jl");   using .HyperGroupsResponse
include("func/SQLiteQueries.jl")
include("func/cet.jl")
include("func/hgresp_io.jl")

#############################################################################################
# INPUT
cases = WAVEGEM.cases          # all calibration cases
# cases = ([8.0 12.0],)
sets = ("refogws_p1",)         # any of "refogws_p1", "refogws", "dhg", "dhg_e99"
fresp = true       # Process the OpenFAST outputs into HyperGroupsResp_<case>.db
fstats = false     # Statistics of the sets (needs StatsERGEEs per case for the comparison)
fnewwave = true    # NewWave of each case: NewWave.Elev and the response of outD_NewWave
fgee = 1           # Pass of the long-run statistics compared with (CleanDsets, StatsERGEEs)
fsave = true       # Save the quick-look figures
iskip = 0          # Samples skipped at the start of each run before searching the peak tension

case_str = cet_info(WAVEGEM.CET).label
case_str == "MaxFair" || error("The responses are normalised by the initial fairlead tension: set WAVEGEM.CET = 1 (MaxFair)")
fowt = WAVEGEM.FOWT_mdl
Fref = WAVEGEM.Fᵢʳᵉᶠ[WAVEGEM.whichFOWT]       # Initial fairlead tension [kN]
resp_col = WAVEGEM.whichFOWT == 4 ? 7 : 8     # FAIRTEN2 (FAIRTEN1 for FOWT 4)
post_dir = WAVEGEM.totstats_dir(WAVEGEM.stats_path, "PostOFastCalibration"; fgee)

#############################################################################################
for (case_no, case) ∈ enumerate(cases)
    cs = WAVEGEM.case(case[1], case[2])
    case_id = cs.case_id
    fowt_dir = joinpath(cs.summ_dir, fowt)
    ref = read_long_ref(joinpath(fowt_dir, "OFastResp_$(cs.case_label).db"); CET = case_str)
    JP = (ref.Hs, ref.Tp, ref.gamma, 1/cs.fcut, WAVEGEM.Tₑ, WAVEGEM.d, WAVEGEM.g)   # equivalent JONSWAP
    Fthr = ref.threshold/Fref - 1                 # F̅ⁱ₉₉ₜₕ of the long runs
    db_path = WAVEGEM.hgresp_db_file(cs, fowt)
    resp_dir = joinpath(dirname(db_path), case_str)
    mkpath(resp_dir)
    init_hypergroupsresp_db(db_path)

    nw = fnewwave ? case_newwave(db_path, resp_dir, case_id, JP, ref; Fref, fₛ = WAVEGEM.fₛ, resp_col) :
                    (r = read_newwave(db_path, case_id); r === nothing ? nothing : r[1, :])

    # Long-run GEV of the case (StatsERGEEs) and the CWE peaks it was fitted to
    long = nothing
    if fstats
        gev_row = read_gev_distr(joinpath(WAVEGEM.stage_dir(cs, fowt, "StatsERGEEs"; fgee), "ERGEEsStats_$(cs.case_label).db"), "Fi_moor")
        clean_db = WAVEGEM.clean_db_file(cs, fowt, fgee)
        if gev_row === nothing || !isfile(clean_db)
            @warn "$(case_id): no per-case GEV of StatsERGEEs (P$(fgee)) or CleanDsets: the sets are not compared with the long runs"
        else
            long = long_gev(gev_row, read_clean_dbs(clean_db)[4])
        end
    end

    for set ∈ sets
        info = SET_INFO[set]
        dir = joinpath(resp_dir, info.folder)
        fig_dir = joinpath(dir, "figures")
        nln = lin = nothing
        if fresp
            if !isdir(dir)
                @warn "$(case_id) $(set): $(dir) not found, skipped"
                continue
            end
            nln, lin, files = case_set_responses(db_path, dir, set, case_id, JP; Fref, resp_col, iskip)
            println("$(case_id) $(set): $(length(files)) responses written to $(basename(db_path))")
            if fsave   # figures of the trains with an outlying peak tension
                for i ∈ outlier_trains(lin.F_max)
                    save_figures(["Wave_Fair_$(i)" => train_figure(HyperGroupsResponse.parse_fxw(files[i], 5), JP;
                                                                    Fref, fcut = cs.fcut, resp_col)], fig_dir)
                end
            end
        end
        if fstats
            if nln === nothing
                nln, lin = read_hgresp(db_path, "$(set)_nln_resp"), read_hgresp(db_path, "$(set)_lin_resp")
                nrow(lin) == 0 && (@warn "$(case_id) $(set): no stored responses, skipped"; continue)
            end
            st = set_stats(lin; Fthr)
            print_set_summary(case_id, set, st)
            mkpath(post_dir)
            write_set_stats(joinpath(post_dir, "$(info.post)_post.db"), (case_no, case_id), st, ref; Fref, long)
            fsave && save_figures(set_figures(nln, lin, st; case_id, nw, long), fig_dir)
        end
    end
end
