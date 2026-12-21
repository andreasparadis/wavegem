# PostOFastValidation.jl: post-processing of the OpenFAST responses to the DHGs on the
# validation pairs (WAVEGEM.validation_pairs: FOWT 1 on LEF, LGJ, LIL at d100m; FOWTs 3 and 4 on
# LCF, LEF, LGJ, LIL at d200m), one FOWT, pair and set at a time. Same computation as the
# calibration chain (src/HyperGroupsResponse.jl, func/hgresp_io.jl); the differences:
#   - the sets are the DHGs only ("dhg"; "dhg_e99" once a pair has a screened set), no
#     reconstructions;
#   - every FOWT has its own reference tension, depth and fairlead column;
#   - the pairs are in the run group "validation" (<case>/<d>/validation/0/<FOWT>/, plan.md 4f),
#     decomposed with fcut = 5/Tₚ and the DNV γ (fcoff = false, fgamma = true), set here;
#   - there is no CleanDatasets or StatsERGEEs: the long-run reference, the generalised Pareto of
#     the CWE peaks over F̅ⁱ₉₉ₜₕ, is fitted here, on the sample of the calibration chain (the peaks
#     of resp_extremes without the events Events skipped; long_cwe_peaks, methodology.md §5.3,
#     addition of 2026-12-21);
#   - there is no ERGEEs: the CWE reference of the correlations has no Gmax, s_min.
#
# Two steps, run separately where needed:
#   fresp  : read the OpenFAST outputs, write the responses to HyperGroupsResp_<case>.db
#   fstats : statistics of each set from the stored responses, compared with the long-run GPD;
#            with fcorr, the correlations of the wave metrics with the response (resp_correlations)
#
# Inputs, per FOWT and pair, under library/SE/<case>/d<depth>m/validation/0/<FOWT>/:
#   OFastResp_<case>.db           reference sea state (inp_sea_state, Wave1Elev1), threshold of
#                                 the extremes, number and length of the runs (ext_resp_stats),
#                                 the CWE peaks (resp_extremes; BatchPostOFast, empirical threshold)
#   CWEs/CWEs_<case>.db           the skipped events (fstats) and the CWE wave parameters
#                                 (params_lin, fcorr) (Events)
#   HyperGroupsResponse/MaxFair/  outD_NewWave; DHGs/ (DHGs_E99/) with outD_DHG<n> (ofpipe)
#   library/DHGs/<FOWT>/<set>/DHG_<case>.db   the GEEs of the DHGs (fcorr; DHGenerator)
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
fowts = (WAVEGEM.whichFOWT,)   # FOWTs with validation pairs (WAVEGEM.validation_pairs): 1, 3, 4
case_sel = 3             # indices into the FOWT's validation pairs (nothing: all of them)
sets = ("dhg",)                # "dhg"; "dhg_e99" once a pair has a screened set
fresp = true       # Process the OpenFAST outputs into HyperGroupsResp_<case>.db
fstats = true      # Statistics of the sets, compared with the long-run GPD
fnewwave = true    # NewWave of each pair: NewWave.Elev and the response of outD_NewWave
fcorr = true       # With fstats: correlations of the wave metrics with the response (resp_correlations)
fsave = true       # Save the quick-look figures

case_str = cet_info(WAVEGEM.CET).label
case_str == "MaxFair" || error("The responses are normalised by the initial fairlead tension: set WAVEGEM.CET = 1 (MaxFair)")

#############################################################################################
for k ∈ fowts
    fowt = WAVEGEM.FOWTs[k]
    haskey(WAVEGEM.validation_pairs, k) || (@warn "FOWT $(fowt) has no validation pairs: skipped"; continue)
    Fref = WAVEGEM.Fᵢʳᵉᶠ[k]
    # The validation run group (docs/plan.md 4f) and the settings the pairs were decomposed with
    S = merge(WAVEGEM.SETTINGS, (fcoff = false, fgamma = true, whichFOWT = k, d = WAVEGEM.FOWT_depths[k],
                                 Ldom = WAVEGEM.domain_lengths[WAVEGEM.FOWT_depths[k]], group = "validation"))
    resp_col = k == 4 ? 7 : 8                 # FAIRTEN2 (FAIRTEN1 for FOWT 4)
    cases = WAVEGEM.validation_pairs[k]
    post_dir = WAVEGEM.totstats_dir(WAVEGEM.stats_path, fowt, "PostOFastValidation")
    dhg_dir = joinpath(pwd(), "library", "DHGs", fowt)   # <set>/DHG_<case>.db of DHGenerator (GEEs of the DHGs, fcorr)

    for case_no ∈ (case_sel === nothing ? eachindex(cases) : case_sel)
        cs = WAVEGEM.case_setup(cases[case_no][1], cases[case_no][2], S)
        case_id = cs.case_id
        fowt_dir = joinpath(cs.summ_dir, fowt)
        ofast_db = joinpath(fowt_dir, "OFastResp_$(cs.case_label).db")
        cwes_db = joinpath(fowt_dir, "CWEs", "CWEs_$(cs.case_label).db")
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

        # Long-run GPD over F̅ⁱ₉₉ₜₕ of the CWE peaks (the sample of the calibration chain) and the
        # CWE reference of the correlations (no ERGEEs: without Gmax, s_min)
        long = cwe = nothing
        if fstats
            if isfile(cwes_db)
                _, Fi_long = long_cwe_peaks(ofast_db, cwes_db; CET = case_str, Fref)
                long = gpd_summary(Fi_long, Fthr)
                println("$(fowt) $(case_id): long-run GPD of $(long.n) CWE peaks over F̅ⁱ₉₉ₜₕ = $(round(Fthr, digits = 3)): ",
                        "ξ = $(round(long.pars[1], digits = 3)), σ = $(round(long.pars[2], digits = 3))")
                if fcorr
                    _, Fi_cwe, M_cwe = cwe_metrics(cwes_db, nothing, ofast_db; CET = case_str, Fref)
                    cwe = (Fi = Fi_cwe, M = M_cwe)
                end
            else
                @warn "$(fowt) $(case_id): no $(cwes_db) (run Events.jl): no long-run GPD, no CWE reference of the correlations"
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
                    @warn "$(fowt) $(case_id) $(set): $(dir) not found, skipped"
                    continue
                end
                nln, lin, files = case_set_responses(db_path, dir, set, case_id, JP; Fref, resp_col)
                println("$(fowt) $(case_id) $(set): $(length(files)) responses written to $(basename(db_path))")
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
                    nrow(lin) == 0 && (@warn "$(fowt) $(case_id) $(set): no stored responses, skipped"; continue)
                end
                st = set_stats(lin; Fthr)
                print_set_summary(case_id, set, st)
                mkpath(post_dir)
                post_db = joinpath(post_dir, "$(info.post)_post.db")
                write_set_stats(post_db, (case_no, case_id), st, ref; Fref, long)
                if fcorr
                    M = wave_metrics(lin; gees = set_gees(set, lin; dhg_db))
                    rows = write_correlations(post_db, (case_no, case_id), "set", lin.Fi_nrm, M)
                    cwe === nothing || write_correlations(post_db, (case_no, case_id), "cwe", cwe.Fi, cwe.M)
                    println("$(fowt) $(case_id) $(set): r(F̅ᵢ, ·) ", join(("$(r.metric) $(r.pearson)" for r ∈ eachrow(rows)), ", "))
                end
                fsave && save_figures(set_figures(nln, lin, st; case_id, nw, long), fig_dir)
            end
        end
    end
end
