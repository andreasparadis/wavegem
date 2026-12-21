# PostOFastValidation.jl: post-processing of the OpenFAST responses to the DHGs on the
# validation cases (other FOWTs, depths and sea states), one FOWT, case and set at a time. Same
# computation as the calibration chain (src/HyperGroupsResponse.jl, func/hgresp_io.jl); the
# differences: the sets are the DHGs only ("dhg", "dhg_e99"; no reconstructions), every FOWT
# has its own reference tension and depth, the cases use fcut = 5/Tₚ (`fcoff = false`), and
# there is no long-run GEV to compare with (the validation cases have 5 long runs, only to set
# the threshold of the extremes).
#
# Inputs, per FOWT and case, under library/SE/<case>/d<depth>m/0/<FOWT>/:
#   OFastResp_<case>.db           reference sea state (inp_sea_state, Wave1Elev1), threshold of
#                                 the extremes, number and length of the runs (ext_resp_stats;
#                                 BatchPostOFast with the empirical threshold)
#   HyperGroupsResponse/MaxFair/  outD_NewWave; DHGs/, DHGs_E99/ with outD_DHG<n>
#                                 (were in V02/postOFAST/MaxFair/ until 2026-12-14)
# Outputs:
#   HyperGroupsResponse/HyperGroupsResp_<case>.db  dhg_*, dhg_e99_*, newwave
#   HyperGroupsResponse/MaxFair/NewWave.Elev, <set folder>/figures/
#   library/SE/TotStats/<FOWT>/PostOFastValidation/<Set>_post.db (DHGs_post.db, DHGs_E99_post.db)
using SQLite, DataFrames, DelimitedFiles, Statistics, Plots

include("WAVEGEM.jl");               import .WAVEGEM          # settings
include("HyperGroupsResponse.jl");   using .HyperGroupsResponse
include("func/SQLiteQueries.jl")
include("func/cet.jl")
include("func/hgresp_io.jl")

#############################################################################################
# INPUT
fowts = (WAVEGEM.whichFOWT,)   # FOWTs (WAVEGEM.FOWTs): 1, 3, 4 (2 has no reference tension)
# Validation cases (Hₛ [m], Tₚ [s]) by depth; case_no is the index in the list
cases_d100m = ([5.0 8.0], [6.0 8.0], [6.0 10.0], [7.0 10.0], [8.0 10.0], [7.0 12.0], [8.0 12.0], [6.0 12.0], [10.0 14.0], [12.0 16.0])
cases_d200m = ([6.0 10.0], [6.0 12.0], [10.0 14.0], [12.0 16.0])
case_sel = nothing             # indices of the cases to process (nothing: all of the depth)
sets = ("dhg", "dhg_e99")
fresp = true       # Process the OpenFAST outputs into HyperGroupsResp_<case>.db
fstats = true      # Statistics of the sets
fnewwave = true    # NewWave of each case: NewWave.Elev and the response of outD_NewWave
fsave = true       # Save the quick-look figures
                   # (as before; the calibration chain uses 0)

case_str = cet_info(WAVEGEM.CET).label
case_str == "MaxFair" || error("The responses are normalised by the initial fairlead tension: set WAVEGEM.CET = 1 (MaxFair)")

#############################################################################################
for k ∈ fowts
    fowt = WAVEGEM.FOWTs[k]
    Fref = WAVEGEM.Fᵢʳᵉᶠ[k]
    isnan(Fref) && (@warn "FOWT $(fowt) has no reference tension: skipped"; continue)
    # The validation run group (docs/plan.md 4f): <case>/<d>/validation/0/<FOWT>/, so FOWT 1 on
    # a calibration sea state reads only its own validation runs (none: skipped below)
    S = merge(WAVEGEM.SETTINGS, (fcoff = false, fgamma = true, whichFOWT = k, d = WAVEGEM.FOWT_depths[k],
                                 group = "validation"))
    resp_col = k == 4 ? 7 : 8                 # FAIRTEN2 (FAIRTEN1 for FOWT 4)
    cases = S.d == 100 ? cases_d100m : cases_d200m
    post_dir = WAVEGEM.totstats_dir(WAVEGEM.stats_path, fowt, "PostOFastValidation")

    for case_no ∈ (case_sel === nothing ? eachindex(cases) : case_sel)
        cs = WAVEGEM.case_setup(cases[case_no][1], cases[case_no][2], S)
        case_id = cs.case_id
        fowt_dir = joinpath(cs.summ_dir, fowt)
        ofast_db = joinpath(fowt_dir, "OFastResp_$(cs.case_label).db")
        isfile(ofast_db) || (@warn "$(fowt) $(case_id): $(ofast_db) not found, skipped"; continue)
        ref = read_long_ref(ofast_db; CET = case_str)
        JP = (ref.Hs, ref.Tp, ref.gamma, 1/cs.fcut, WAVEGEM.Tₑ, S.d, WAVEGEM.g)   # equivalent JONSWAP
        Fthr = ref.threshold/Fref - 1             # F̅ⁱ₉₉ₜₕ of the long runs
        db_path = WAVEGEM.hgresp_db_file(cs, fowt)
        resp_dir = joinpath(dirname(db_path), case_str)
        mkpath(resp_dir)
        init_hypergroupsresp_db(db_path)

        nw = fnewwave ? case_newwave(db_path, resp_dir, case_id, JP, ref; Fref, fₛ = WAVEGEM.fₛ, resp_col) :
                        (r = read_newwave(db_path, case_id); r === nothing ? nothing : r[1, :])

        for set ∈ sets
            info = SET_INFO[set]
            dir = joinpath(resp_dir, info.folder)
            fig_dir = joinpath(dir, "figures")
            nln = lin = nothing
            if fresp
                if !isdir(dir)
                    @warn "$(fowt) $(case_id) $(set): $(dir) not found, skipped"
                    continue
                end
                nln, lin, files = case_set_responses(db_path, dir, set, case_id, JP; Fref, resp_col)
                println("$(fowt) $(case_id) $(set): $(length(files)) responses written to $(basename(db_path))")
                if fsave
                    for i ∈ outlier_trains(lin.F_max)
                        save_figures(["Wave_Fair_$(i)" => train_figure(HyperGroupsResponse.parse_fxw(files[i], 5), JP;
                                                                        Fref, fcut = cs.fcut, resp_col)], fig_dir)
                    end
                end
            end
            if fstats
                if nln === nothing
                    nln, lin = read_hgresp(db_path, "$(set)_nln_resp"), read_hgresp(db_path, "$(set)_lin_resp")
                    nrow(lin) == 0 && (@warn "$(fowt) $(case_id) $(set): no stored responses, skipped"; continue)
                end
                st = set_stats(lin; Fthr)
                print_set_summary(case_id, set, st)
                mkpath(post_dir)
                write_set_stats(joinpath(post_dir, "$(info.post)_post.db"), (case_no, case_id), st, ref; Fref)
                fsave && save_figures(set_figures(nln, lin, st; case_id, nw), fig_dir)
            end
        end
    end
end
