# PostOFastCalibration.jl: post-processing of the OpenFAST responses to sets of input wave
# trains on the calibration cases (FOWT 1), one case and set at a time; the computation is in
# src/HyperGroupsResponse.jl (shared with PostOFastValidation.jl), the file and database steps
# in func/hgresp_io.jl.
#
# Sets (`sets`, the table prefixes of HyperGroupsResp_<case>.db; HyperGroupsResponse.SET_INFO):
#   "refogws_p1", "refogws"  reconstructions of the CWEs from the 1st-pass and from all GEEs
#   "cwe_iso"                the exact CWEs (1st-order elevation), run from rest on the record of
#                            their reconstructions: the benchmark of the reconstructions
#                            (methodology.md §5.4, §5.16)
#   "dhg"                  DHGs generated without screening
#   "dhg_e99"                DHGs generated with the a-priori energy screening (E̅₁ ≥ E̅₉₉ₜₕ of
#                            the "dhg" power law)
# The post-hoc screening (only the trains with F̅ᵢ ≥ F̅ⁱ₉₉ₜₕ of the long runs) is a second fit of
# every set, not a set of its own: a GEV (IQR outliers removed) and, since 2026-12-18, a
# generalised Pareto over F̅ⁱ₉₉ₜₕ, whose σ and ξ compare with the long runs' GPD.
#
# Two steps, run separately where the pipeline needs it:
#   fresp  : read the OpenFAST outputs, write the responses to HyperGroupsResp_<case>.db. For
#            "refogws_p1" this comes before BatchCleanDatasets (the event condition).
#   fstats : statistics of each set from the stored responses, compared with the generalised
#            Pareto of the CWE peaks of the long runs over F̅ⁱ₉₉ₜₕ (per case, GPD_Distros of
#            StatsERGEEs; the GEV until 2026-12-18, still written; methodology.md §5.3); written to
#            TotStats/<FOWT>/PostOFastCalibration/P<fgee>/<Set>_post.db. Needs StatsERGEEs (per
#            case); without it the comparison is skipped with a warning.
#
# Inputs, per case, under library/SE/<case>/d100m/0/<FOWT>/:
#   OFastResp_<case>.db           reference sea state (inp_sea_state, Wave1Elev1), threshold of
#                                 the extremes, number and length of the runs (ext_resp_stats)
#   HyperGroupsResponse/MaxFair/  outD_NewWave; <set folder>/ with the OpenFAST outputs, written
#                                 there by ofpipe (DHGs/, DHGs_E99/: outD_DHG<n>; ReFoGWs/,
#                                 ReFoGWs_P1/, cwe_iso/: outD_EV<run_id>_<local_id>_<suffix>)
#   StatsERGEEs/P<fgee>/ERGEEsStats_<case>.db, CleanDatasets/P<fgee>/CleanDsets_<case>.db
#                                 the long-run GPD (and GEV) and the CWE peaks they were fitted to (fstats)
#   CWEs/CWEs_<case>.db, CWEs/<CET>/ERGEEs_<case>.db, library/DHGs/<FOWT>/<set>/DHG_<case>.db
#                                 wave metrics and GEEs of the CWEs, reconstructions and DHGs
#                                 (fcorr: the table resp_correlations)
# Outputs:
#   HyperGroupsResponse/HyperGroupsResp_<case>.db  table pair per set, newwave
#   ~/OpenFAST_Simulations/ExtElev/<case>/d100m/<FOWT ext_name>/NewWave.Elev   input of the NewWave run
#                                 (extelev_fowt_dir; in HyperGroupsResponse/MaxFair/ until 2026-12-21)
#   HyperGroupsResponse/MaxFair/<set folder>/figures/   quick-look figures (fsave)
#   library/SE/TotStats/<FOWT>/PostOFastCalibration/P<fgee>/<Set>_post.db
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
sets = ("cwe_iso",)         # any of "refogws_p1", "refogws", "cwe_iso", "dhg", "dhg_e99"
fresp = true       # Process the OpenFAST outputs into HyperGroupsResp_<case>.db
fstats = true     # Statistics of the sets (needs StatsERGEEs per case for the comparison)
fnewwave = false    # NewWave of each case: NewWave.Elev and the response of outD_NewWave
fgee = 1           # Pass of the long-run statistics compared with (CleanDsets, StatsERGEEs)
fcorr = true       # With fstats: correlations of the wave metrics with the response (resp_correlations)
fsave = true       # Save the quick-look figures
dhg_dir = joinpath(pwd(), "library", "DHGs", WAVEGEM.FOWT_mdl)   # <set>/DHG_<case>.db of DHGenerator (GEEs of the DHGs, fcorr)

case_str = cet_info(WAVEGEM.CET).label
case_str == "MaxFair" || error("The responses are normalised by the initial fairlead tension: set WAVEGEM.CET = 1 (MaxFair)")
fowt = WAVEGEM.FOWT_mdl
Fref = WAVEGEM.Fᵢʳᵉᶠ[WAVEGEM.whichFOWT]       # Initial fairlead tension [kN]
resp_col = WAVEGEM.whichFOWT == 4 ? 7 : 8     # FAIRTEN2 (FAIRTEN1 for FOWT 4)
post_dir = WAVEGEM.totstats_dir(WAVEGEM.stats_path, fowt, "PostOFastCalibration"; fgee)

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

    nw = fnewwave ? case_newwave(db_path, resp_dir, case_id, JP, ref; elev_dir = WAVEGEM.extelev_fowt_dir(cs, fowt),
                                 Fref, fₛ = WAVEGEM.fₛ, resp_col) :
                    (r = read_newwave(db_path, case_id); r === nothing ? nothing : r[1, :])

    # Long-run GPD of the case (StatsERGEEs; the reference since 2026-12-18, methodology.md §5.3),
    # its GEV (kept), and the CWE peaks they were fitted to
    long = long_gv = nothing
    if fstats
        stats_db = joinpath(WAVEGEM.stage_dir(cs, fowt, "StatsERGEEs"; fgee), "ERGEEsStats_$(cs.case_label).db")
        gpd_row, gev_row = read_gpd_distr(stats_db, "Fi_moor"), read_gev_distr(stats_db, "Fi_moor")
        clean_db = WAVEGEM.clean_db_file(cs, fowt, fgee)
        if !isfile(clean_db)
            @warn "$(case_id): no CleanDsets (P$(fgee)): the sets are not compared with the long runs"
        else
            Fi_cwes = read_cwe_peaks(clean_db)   # all CWEs (methodology.md §5.3)
            gpd_row === nothing ? @warn("$(case_id): no per-case GPD of StatsERGEEs (P$(fgee); rerun BatchStatsERGEEs.jl): ",
                                        "the sets are not compared with the long runs") :
                                  (long = long_gpd(gpd_row, Fi_cwes))
            gev_row === nothing || (long_gv = long_gev(gev_row, Fi_cwes))
        end
    end

    # Wave metrics of all CWEs of the case against their peaks: the reference of the correlations
    ergees_db = joinpath(fowt_dir, "CWEs", case_str, "ERGEEs_$(cs.case_label).db")
    cwe = nothing
    if fstats && fcorr
        cwes_db = joinpath(fowt_dir, "CWEs", "CWEs_$(cs.case_label).db")
        if isfile(cwes_db) && isfile(ergees_db)
            _, Fi_cwe, M_cwe = cwe_metrics(cwes_db, ergees_db, joinpath(fowt_dir, "OFastResp_$(cs.case_label).db");
                                           CET = case_str, Fref)
            cwe = (Fi = Fi_cwe, M = M_cwe)
        else
            @warn "$(case_id): no CWEs or ERGEEs database: no CWE reference of the correlations"
        end
    end

    for set ∈ sets
        info = SET_INFO[set]
        dhg_db = joinpath(dhg_dir, info.folder, "DHG_$(cs.case_label).db")   # a DHG set: its own folder
        dir = joinpath(resp_dir, info.folder)
        fig_dir = joinpath(dir, "figures")
        nln = lin = nothing
        if fresp
            if !isdir(dir)
                @warn "$(case_id) $(set): $(dir) not found, skipped"
                continue
            end
            nln, lin, files = case_set_responses(db_path, dir, set, case_id, JP; Fref, resp_col)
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
            post_db = joinpath(post_dir, "$(info.post)_post.db")
            write_set_stats(post_db, (case_no, case_id), st, ref; Fref, long, long_gev = long_gv)
            if fcorr
                M = wave_metrics(lin; gees = set_gees(set, lin; ergees_db, dhg_db))
                rows = write_correlations(post_db, (case_no, case_id), "set", lin.Fi_nrm, M)
                cwe === nothing || write_correlations(post_db, (case_no, case_id), "cwe", cwe.Fi, cwe.M)
                println("$(case_id) $(set): r(F̅ᵢ, ·) ", join(("$(r.metric) $(r.pearson)" for r ∈ eachrow(rows)), ", "))
            end
            fsave && save_figures(set_figures(nln, lin, st; case_id, nw, long, long_gev = long_gv), fig_dir)
        end
    end
end
