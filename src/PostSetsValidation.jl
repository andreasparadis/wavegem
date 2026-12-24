# PostSetsValidation.jl: summary of the responses to the DHG sets over the validation pairs of
# each FOWT (WAVEGEM.validation_pairs: FOWT 1 on LEF, LGJ, LIL at d100m; FOWTs 3 and 4 on LCF,
# LEF, LGJ, LIL at d200m). The counterpart of PostSetsCalibration.jl (computation and figures in
# src/SetsSummary.jl); replaces PostDHGsValidation.jl (2026-12-21). The differences:
#   - one FOWT at a time, each with its own depth, T₀ₚ and reference tension, on the pairs of the
#     run group "validation" (<case>/<d>/validation/0/<FOWT>/, plan.md 4f; fcoff = false,
#     fgamma = true, set here);
#   - the sets are the DHGs only ("dhg"; "dhg_e99" once the pairs have a screened set): no
#     reconstructions, so no paired comparison; no generator check (the DHGs of the validation
#     pairs come from the model fitted on the calibration cases, which PostSetsCalibration checks);
#   - there is no CleanDatasets: the median of the long runs is that of the CWE peaks the
#     long-run GPD of PostOFastValidation was fitted to (long_cwe_peaks: resp_extremes without
#     the events Events skipped; methodology.md §5.3, addition of 2026-12-21), the same sample
#     as the calibration chain's Fmoor.
# A set without its <Set>_post.db (PostOFastValidation, step fstats) is skipped with a warning;
# a pair missing from it is left out (only the pairs that have it are summarised).
#
# Parts (SetsSummary), per FOWT:
#   once                the critical-event rates of the long runs (λ₀, C_cwe, P₉₉, λ_cwe)
#   every set           box plots per pair with the NewWave and F̅ⁱ₉₉ₜₕ; the set against the long runs:
#                       ΔQ₂, ΔF_NW on the empirical medians, Δσ, Δξ of the GPDs over F̅ⁱ₉₉ₜₕ;
#                       efficiency EL₀, ELₜ; the per-pair power-law coefficients a, b (no fits over the pairs)
#   all sets            side by side (with more than one set)
# and over the FOWTs, per set (fowts_figure, with two FOWTs or more): Q₂, ΔQ₂, ΔF_NW, Δσ, Δξ, EL₀, b
# and r(F̅ᵢ, E̅) of the set and of the CWEs (resp_correlations) against Tₚ/T₀ₕ, the sea state's
# distance from heave resonance (methodology.md §5.17).
#
# Inputs, per FOWT and pair, under library/SE/<case>/d<depth>m/validation/0/<FOWT>/:
#   OFastResp_<case>.db                             ext_resp_stats (CET row), resp_extremes
#   CWEs/CWEs_<case>.db                             skipped (the events left out of the CWE sample)
#   HyperGroupsResponse/HyperGroupsResp_<case>.db   <set>_lin_resp, newwave
# and library/SE/TotStats/<FOWT>/PostOFastValidation/<Set>_post.db.
# Outputs: library/SE/TotStats/<FOWT>/PostSetsValidation/
#   figures/<Set>/           per set (box_set1, box_set2, Dmed_ess, efficiency, pl_coeffs)
#   figures/                 CWE_stats, compare_sets
#   <Set>_summary.csv        the per-pair table of each set (SetsSummary.set_table with Tp_T0h,
#                            r_set, r_cwe; comma-separated)
# and library/SE/TotStats/AllFOWTs/PostSetsValidation/: figures/FOWTs_<Set>.svg and
#   FOWTs_<Set>_summary.csv (the FOWTs side by side)
# Figures: GR .svg. Settings from WAVEGEM.jl (FOWTs, periods, reference tensions, CET).
using SQLite, DataFrames, DelimitedFiles, Statistics, Plots

include("WAVEGEM.jl");       import .WAVEGEM          # settings
include("SetsSummary.jl");   using .SetsSummary
include("func/SQLiteQueries.jl")
include("func/cet.jl")
include("func/hgresp_io.jl")   # long_cwe_peaks

#############################################################################################
# INPUT
fowts = (1, 3, 4 )  # FOWTs with validation pairs (WAVEGEM.validation_pairs)
sets = ("dhg",)    # "dhg"; "dhg_e99" once the pairs have a screened set
fsave = true       # Save the figures and tables
fdisp = true      # Display the figures

case_str = cet_info(WAVEGEM.CET).label
case_str == "MaxFair" || error("The responses are normalised by the initial fairlead tension: set WAVEGEM.CET = 1 (MaxFair)")

function output(figs, dir)
    fsave && mkpath(dir)
    for (nm, p) ∈ figs
        fdisp && display(p)
        fsave && savefig(p, joinpath(dir, "$(nm).svg"))
    end
end
function write_csv(dir, name, df)
    fsave || return
    mkpath(dir)
    writedlm(joinpath(dir, name), [permutedims(names(df)); Matrix{Any}(coalesce.(df, ""))], ',')
end

#############################################################################################
cross = Dict{String,Vector{Pair{String,DataFrame}}}()   # set => [FOWT => its table], for the FOWTs side by side
for k ∈ fowts
    fowt = WAVEGEM.FOWTs[k]
    haskey(WAVEGEM.validation_pairs, k) || (@warn "FOWT $(fowt) has no validation pairs: skipped"; continue)
    println("\n", "="^90, "\n", fowt)
    Fref = WAVEGEM.Fᵢʳᵉᶠ[k]
    T₀ₕ, T₀ₚ = WAVEGEM.FOWT_periods[k][2:3]   # Heave and pitch natural periods [s]
    # The validation run group (docs/plan.md 4f) and the settings the pairs were decomposed with
    S0 = merge(WAVEGEM.SETTINGS, (fcoff = false, fgamma = true, whichFOWT = k, d = WAVEGEM.FOWT_depths[k],
                                  Ldom = WAVEGEM.domain_lengths[WAVEGEM.FOWT_depths[k]], group = "validation"))
    post_dir = WAVEGEM.totstats_dir(WAVEGEM.stats_path, fowt, "PostOFastValidation")
    out_dir = WAVEGEM.totstats_dir(WAVEGEM.stats_path, fowt, "PostSetsValidation")
    fig_dir = WAVEGEM.fig_dir(out_dir)

    pairs = [WAVEGEM.case_setup(c[1], c[2], S0) for c ∈ WAVEGEM.validation_pairs[k]]
    css = Dict(cs.case_id => cs for cs ∈ pairs)
    ofast_db(c) = joinpath(css[c].summ_dir, fowt, "OFastResp_$(css[c].case_label).db")
    cwes_db(c) = joinpath(css[c].summ_dir, fowt, "CWEs", "CWEs_$(css[c].case_label).db")
    hgresp(c) = WAVEGEM.hgresp_db_file(css[c], fowt)

    # Critical-event rates of the long runs (once per FOWT)
    ids = [cs.case_id for cs ∈ pairs if isfile(ofast_db(cs.case_id))]
    length(ids) < length(pairs) && @warn "$(fowt): no OFastResp database for $(setdiff([cs.case_id for cs ∈ pairs], ids))"
    isempty(ids) && continue
    ext = reduce(vcat, [query_table(ofast_db(c), "ext_resp_stats"; cond = "CET = ?", params = (case_str,))[1] for c ∈ ids])
    C = cwe_table(ext, ids)
    show(C, allcols = true); println()
    output(["CWE_stats" => cwe_figure(C)], fig_dir)

    # NewWave of each pair (missing where it has no response)
    function newwave_table(sid)
        nw = DataFrame(Fi_nrm = Union{Missing,Float64}[], Hmax_nrm = Union{Missing,Float64}[],
                       H13_nrm = Union{Missing,Float64}[], Smax = Union{Missing,Float64}[])
        for c ∈ sid
            r = isfile(hgresp(c)) ? read_newwave(hgresp(c), c) : nothing
            push!(nw, r === nothing ? (missing, missing, missing, missing) : (r.Fi_nrm[1], r.Hmax_nrm[1], r.H13_nrm[1], r.Smax[1]))
        end
        return nw
    end

    # Empirical median of the CWE peaks of a pair (the sample of the long-run GPD), missing
    # without its CWEs database
    cwe_median(c) = isfile(cwes_db(c)) ? median(last(long_cwe_peaks(ofast_db(c), cwes_db(c); CET = case_str, Fref))) :
                    (@warn "$(fowt) $(c): $(cwes_db(c)) not found (run Events.jl): no median of the CWEs"; missing)

    # Every set
    tabs = Pair{String,DataFrame}[]
    for set ∈ sets
        info = SETS[set]
        post_db = joinpath(post_dir, "$(info.post)_post.db")
        isfile(post_db) || (@warn "$(fowt) $(set): $(post_db) not found (PostOFastValidation, fstats); skipped"; continue)
        q(t) = query_table(post_db, t; order = "case_no")[1]
        post = (gev = q("GEV_DHGs_Fi_norm"), long = q("GPD_long_Fi_norm"), f99 = q("GPD_DHGs_F99_Fi_norm"),
                power = q("E1_power_law"), long_stats = q("long_stats"))
        nrow(post.long) == 0 && @warn "$(fowt) $(set): no GPD of the long runs in $(post_db) (rerun PostOFastValidation, fstats)"
        sid = String.(post.long_stats.case_id)
        all(haskey(css, c) for c ∈ sid) || error("$(fowt) $(set): $(post_db) holds pairs that are not validation pairs of the FOWT")
        missing_pairs = setdiff(keys(css), sid)
        isempty(missing_pairs) || @warn "$(fowt) $(set): no statistics yet for $(sort(collect(missing_pairs))) (PostOFastValidation, fstats)"
        lin = [read_hgresp(hgresp(c), "$(set)_lin_resp") for c ∈ sid]
        nw = newwave_table(sid)
        S = set_table(post, nrow.(lin), nw.Fi_nrm; T₀ₚ, Q2_set = [median(l.Fi_nrm) for l ∈ lin],
                      Q2_cwe = [cwe_median(c) for c ∈ sid])
        # For the FOWTs side by side: Tₚ/T₀ₕ and r(F̅ᵢ, E̅) of the set and of the CWEs
        # (resp_correlations of PostOFastValidation, fcorr; missing where not written)
        S.Tp_T0h = S.Tp ./ T₀ₕ
        R = query_table(post_db, "resp_correlations"; cond = "metric = ?", params = ("E_nrm",))[1]
        rE = Dict((String(r.case_id), String(r.source)) => Float64(r.pearson) for r ∈ eachrow(R))
        S.r_set = [get(rE, (c, "set"), missing) for c ∈ S.case_id]
        S.r_cwe = [get(rE, (c, "cwe"), missing) for c ∈ S.case_id]
        println("\n$(fowt), $(info.label): ", nrow(S), " pairs, ", sum(S.N), " trains")
        show(select(S, :case_id, :N, :Q2, :Q2_long, :dQ2, :dNW, :sigma_long, :sigma_f99, :dsigma, :xi_long, :xi_f99, :dxi,
                    :EL0, :ELt, :a, :b), allrows = true); println()
        # No fits of the power-law coefficients over the pairs (power_law_fits; the author,
        # 2026-12-21): 3–4 pairs of nearly the same steepness do not determine them. The per-pair
        # a, b stay (pl_coeffs).
        output(vcat(box_figures(lin, S; nw), set_figures(S)), joinpath(fig_dir, info.label))
        write_csv(out_dir, "$(info.label)_summary.csv", S)
        push!(tabs, info.label => S)
        push!(get!(cross, set, Pair{String,DataFrame}[]), fowt => S)
    end

    # The sets side by side (over the pairs they share, in the same order)
    if length(tabs) > 1
        common = intersect((last(t).case_id for t ∈ tabs)...)
        output(["compare_sets" => compare_figure([l => filter(:case_id => ∈(common), S) for (l, S) ∈ tabs])], fig_dir)
    end
end

# The FOWTs side by side, per set: every quantity against Tₚ/T₀ₕ (methodology.md §5.17, heave
# resonance), with the table of all of them
cross_dir = WAVEGEM.totstats_dir(WAVEGEM.stats_path, "AllFOWTs", "PostSetsValidation")
for set ∈ sets
    Fs = get(cross, set, Pair{String,DataFrame}[])
    length(Fs) < 2 && (@info "$(set): $(length(Fs)) FOWT(s) with statistics, no FOWTs side by side"; continue)
    label = SETS[set].label
    println("\n$(label), FOWTs side by side:")
    T = reduce(vcat, [insertcols(select(S, :case_id, :Hs, :Tp, :Tp_T0h, :Q2, :Q2_long, :dQ2, :dNW, :dsigma, :dxi,
                                        :EL0, :b, :r_set, :r_cwe), 1, :fowt => f) for (f, S) ∈ Fs])
    show(T, allrows = true, allcols = true); println()
    output(["FOWTs_$(label)" => fowts_figure(Fs)], WAVEGEM.fig_dir(cross_dir))
    write_csv(cross_dir, "FOWTs_$(label)_summary.csv", T)
end
