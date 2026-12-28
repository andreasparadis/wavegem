# PostSetsCalibration.jl: summary of the responses to the sets of input wave trains over the
# calibration cases (replaces PostDHGsCalibration.jl, 2026-12-15). The computation and figures
# are in src/SetsSummary.jl; this script reads the databases and loops over the sets.
#
# Sets (`sets`, the table prefixes of HyperGroupsResp_<case>.db; SetsSummary.SETS): "refogws_p1",
# "refogws" (reconstructions of the CWEs), "cwe_iso" (the exact CWEs from rest, their benchmark),
# "dhg", "dhg_e99" (DHGs). A set without its
# <Set>_post.db (PostOFastCalibration, step fstats) is skipped with a warning.
#
# Parts (SetsSummary):
#   every set           box plots per case with the NewWave and F̅ⁱ₉₉ₜₕ; the set against the long runs:
#                       ΔQ₂, ΔF_NW on the empirical medians (all trains of the set, all CWEs), and Δσ,
#                       Δξ of the GPDs over F̅ⁱ₉₉ₜₕ (since 2026-12-18; Δμ and the medians of the GEVs
#                       until then); efficiency EL₀, ELₜ; power-law coefficients
#   once                the critical-event rates of the long runs (λ₀, C_cwe, P₉₉, λ_cwe)
#   all sets            side by side
#   fpaired             both reconstructions: F_P1 against F_all and F_cwe, event by event
#   freccorr            both reconstructions: their metrics (NMSE, CCR, CS of the elevation and its
#                       spectrum, NMSE_u) against the peak tension, alone and over that of the CWE
#                       (long run) and of the exact CWE from rest (methodology.md §5.4); it reads the
#                       databases itself, whatever `sets` holds
#   fgen                each DHG set: the generated GEE parameters against the clean GEEs (the method
#                       of PostDHGsCalibration.jl), their phases against the phase model
#
# Inputs, per case, under library/SE/<case>/d100m/0/<FOWT>/:
#   OFastResp_<case>.db                         ext_resp_stats (CET row)
#   HyperGroupsResponse/HyperGroupsResp_<case>.db   <set>_lin_resp, newwave
#   CleanDatasets/P<fgee>/CleanDsets_<case>.db  Fmoor (all CWE peaks: the median of the long runs);
#                                               event_flags (F_cwe, kept; fpaired, freccorr, P1)
#   CWEs/<CET>/ReEvent_<case>.db, ERGEEs_<case>.db  recon_stats; NMSE_u, NMSE_u_1p of cwe_pars (freccorr)
# and library/SE/TotStats/<FOWT>/PostOFastCalibration/P<fgee>/<Set>_post.db,
# TotStats/<FOWT>/AggregateCleanDBs/P<fgee>/CleanDsets.db, library/DHGs/<FOWT>/<Set>/DHG_<case>.db
# and TotStats/<FOWT>/FitDHGModel/P<fgee>/<model_variant>/DHGModel.db (phase model, crest lag) (fgen).
# Outputs: library/SE/TotStats/<FOWT>/PostSetsCalibration/P<fgee>/
#   figures/<Set>/           per set (box_set1, box_set2, Dmed_ess, efficiency, pl_coeffs, power_law)
#   figures/                 CWE_stats, compare_sets, paired_*; figures/generator/<Set>/ (fgen)
#   <Set>_summary.csv        the per-case table of each set (SetsSummary.set_table; comma-separated)
#   paired_recon.csv, paired_summary.csv   (fpaired)
#   recon_correlations.csv   (freccorr; long format: recon, response, metric, case_id, n, pearson, spearman)
# Figures: GR .svg. Settings from WAVEGEM.jl (FOWT, T₀ₚ, CET, cases) and WAVEGEM.case (paths).
using SQLite, DataFrames, DelimitedFiles, Statistics, Plots

include("WAVEGEM.jl");       import .WAVEGEM          # settings
include("SetsSummary.jl");   using .SetsSummary
include("func/SQLiteQueries.jl")
include("func/cet.jl")

#############################################################################################
# INPUT
cases = WAVEGEM.cases          # all calibration cases
sets = ("cwe_iso", )  # any of "refogws_p1", "refogws", "cwe_iso", "dhg", "dhg_e99"
fgee = 1           # Pass of the long-run statistics the sets were compared with (PostOFastCalibration)
fpaired = false     # Both reconstructions, event by event
freccorr = true     # Reconstruction metrics against the peak tension
fgen = false        # Generator check (a DHG set and the DHG databases needed)
model_variant = "direct"   # The DHG model the DHGs were generated with (DHGen_IO.model_variant; fgen)
fsave = true       # Save the figures and tables
fdisp = false      # Display the figures
# Events to show in the paired comparison (case_id => (run_id, local_id)): those whose
# 1st-pass surge forcing differed most from the envelope's (methodology.md §4.1)
watch = Dict("LEH" => [(16, 2), (11, 3), (7, 4), (17, 1)])

case_str = cet_info(WAVEGEM.CET).label
case_str == "MaxFair" || error("The responses are normalised by the initial fairlead tension: set WAVEGEM.CET = 1 (MaxFair)")
fowt = WAVEGEM.FOWT_mdl
T₀ₚ = WAVEGEM.FOWT[3]          # Pitch natural period [s]
post_dir = WAVEGEM.totstats_dir(WAVEGEM.stats_path, fowt, "PostOFastCalibration"; fgee)
out_dir = WAVEGEM.totstats_dir(WAVEGEM.stats_path, fowt, "PostSetsCalibration"; fgee)
fig_dir = WAVEGEM.fig_dir(out_dir)

function output(figs, dir)
    fsave && mkpath(dir)
    for (nm, p) ∈ figs
        fdisp && display(p)
        fsave && savefig(p, joinpath(dir, "$(nm).svg"))
    end
end
function write_csv(name, df)
    fsave || return
    mkpath(out_dir)
    writedlm(joinpath(out_dir, name), [permutedims(names(df)); Matrix{Any}(coalesce.(df, ""))], ',')
end

#############################################################################################
css = Dict(cs.case_id => cs for cs ∈ (WAVEGEM.case(c[1], c[2]) for c ∈ cases))
hgresp(cs) = WAVEGEM.hgresp_db_file(cs, fowt)

# Critical-event rates of the long runs (once)
ids = [cs.case_id for cs ∈ (WAVEGEM.case(c[1], c[2]) for c ∈ cases)]
ext = reduce(vcat, [query_table(joinpath(css[c].summ_dir, fowt, "OFastResp_$(css[c].case_label).db"), "ext_resp_stats";
                                cond = "CET = ?", params = (case_str,))[1] for c ∈ ids])
C = cwe_table(ext, ids)
show(C, allcols = true); println()
output(["CWE_stats" => cwe_figure(C)], fig_dir)

# NewWave of each case (missing where it has no response)
function newwave_table(ids)
    nw = DataFrame(Fi_nrm = Union{Missing,Float64}[], Hmax_nrm = Union{Missing,Float64}[],
                   H13_nrm = Union{Missing,Float64}[], Smax = Union{Missing,Float64}[])
    for c ∈ ids
        r = isfile(hgresp(css[c])) ? read_newwave(hgresp(css[c]), c) : nothing
        push!(nw, r === nothing ? (missing, missing, missing, missing) : (r.Fi_nrm[1], r.Hmax_nrm[1], r.H13_nrm[1], r.Smax[1]))
    end
    return nw
end

# Empirical median of all the CWE peaks of a case (the long runs; methodology.md §5.3), missing
# without its clean-data database
cwe_medians = Dict{String,Union{Missing,Float64}}()
cwe_median(c) = get!(cwe_medians, c) do
    f = WAVEGEM.clean_db_file(css[c], fowt, fgee)
    isfile(f) ? median(read_cwe_peaks(f)) : (@warn "$(c): $(f) not found: no median of the CWEs"; missing)
end

# Every set
tabs = Pair{String,DataFrame}[]
lins = Dict{String,Vector{DataFrame}}()
for set ∈ sets
    info = SETS[set]
    post_db = joinpath(post_dir, "$(info.post)_post.db")
    isfile(post_db) || (@warn "$(set): $(post_db) not found (PostOFastCalibration, fstats); skipped"; continue)
    q(t) = query_table(post_db, t; order = "case_no")[1]
    # The GPD tables (since 2026-12-18) are empty in a <Set>_post.db written before: rerun
    # PostOFastCalibration.jl (fstats) for the comparison with the long runs
    function qgpd(t)
        db = SQLite.DB(post_db)
        has = try !isempty(DataFrame(DBInterface.execute(db, "PRAGMA table_info($t)"))) finally close(db) end
        has ? q(t) : DataFrame(case_id = String[], Q2 = Float64[], sigma = Float64[], xi = Float64[], n = Int[])
    end
    post = (gev = q("GEV_DHGs_Fi_norm"), long = qgpd("GPD_long_Fi_norm"), f99 = qgpd("GPD_DHGs_F99_Fi_norm"),
            power = q("E1_power_law"), long_stats = q("long_stats"))
    nrow(post.long) == 0 && @warn "$(set): no GPD of the long runs in $(post_db) (rerun PostOFastCalibration.jl, fstats)" 
    sid = String.(post.long_stats.case_id)
    all(haskey(css, c) for c ∈ sid) || error("$(set): $(post_db) holds cases that are not in `cases`")
    lin = [read_hgresp(hgresp(css[c]), "$(set)_lin_resp") for c ∈ sid]
    nw = newwave_table(sid)
    S = set_table(post, nrow.(lin), nw.Fi_nrm; T₀ₚ, Q2_set = [median(l.Fi_nrm) for l ∈ lin],
                  Q2_cwe = [cwe_median(c) for c ∈ sid])
    fits = power_law_fits(S)
    println("\n$(info.label): ", nrow(S), " cases, ", sum(S.N), " trains")
    show(select(S, :case_id, :N, :Q2, :Q2_long, :dQ2, :dNW, :sigma_long, :sigma_f99, :dsigma, :xi_long, :xi_f99, :dxi,
                :EL0, :ELt, :a, :b), allrows = true); println()
    println("a = $(round(fits.λ, digits=3))·W·F̅ⁱ₉₉ₜₕ + $(round(fits.β, digits=3)); ",
            "b = $(round(fits.b2, digits=3))ϵₛₛ² + $(round(fits.b1, digits=3))ϵₛₛ + $(round(fits.b0, digits=3))")
    output(vcat(box_figures(lin, S; nw), set_figures(S, fits)), joinpath(fig_dir, info.label))
    write_csv("$(info.label)_summary.csv", S)
    push!(tabs, info.label => S)
    lins[set] = [hasproperty(l, :case_id) ? l : insertcols(l, 1, :case_id => c) for (l, c) ∈ zip(lin, sid)]
end

# The sets side by side (over the cases they share in the same order)
if length(tabs) > 1
    common = intersect((last(t).case_id for t ∈ tabs)...)
    output(["compare_sets" => compare_figure([l => filter(:case_id => ∈(common), S) for (l, S) ∈ tabs])], fig_dir)
end

# Both reconstructions, event by event
if fpaired && haskey(lins, "refogws_p1") && haskey(lins, "refogws")
    flags = reduce(vcat, [insertcols(query_table(WAVEGEM.clean_db_file(css[c], fowt, 1), "event_flags")[1], 1, :case_id => c)
                          for c ∈ unique(vcat(lins["refogws_p1"]...).case_id) if isfile(WAVEGEM.clean_db_file(css[c], fowt, 1))])
    P = paired_recon(vcat(lins["refogws_p1"]...), vcat(lins["refogws"]...), flags)
    PS = paired_summary(P)
    println("\nReFoGWs_P1 against ReFoGWs and the CWE, per case:")
    show(PS, allrows = true, allcols = true); println()
    for (c, evs) ∈ watch
        W = filter(r -> r.case_id == c && (r.run_id, r.local_id) ∈ evs, P)
        nrow(W) > 0 && (println("Watched events of $c:"); show(W, allcols = true); println())
    end
    println("Largest |F_P1/F_all − 1|:")
    show(first(sort(P, order(:r_p1_all, by = r -> abs(r - 1), rev = true)), 10), allcols = true); println()
    output(paired_figures(P), fig_dir)
    write_csv("paired_recon.csv", P)
    write_csv("paired_summary.csv", PS)
elseif fpaired
    @info "fpaired: both reconstruction sets are needed; skipped"
end

# Reconstruction metrics against the peak tension
# One row per event and reconstruction of a case, for `recon_correlations`
function recon_table(c)
    cs, k = css[c], [:run_id, :local_id]
    cet_dir = joinpath(cs.summ_dir, fowt, "CWEs", case_str)
    stats, _ = query_table(joinpath(cet_dir, "ReEvent_$(cs.case_label).db"), "recon_stats")
    pars, _ = query_table(joinpath(cet_dir, "ERGEEs_$(cs.case_label).db"), "cwe_pars"; cols = ["run_id", "local_id", "NMSE_u", "NMSE_u_1p"])
    flags, _ = query_table(WAVEGEM.clean_db_file(cs, fowt, 1), "event_flags"; cols = ["run_id", "local_id", "F_cwe"])
    F(set, nm) = select(read_hgresp(hgresp(cs), "$(set)_lin_resp"), k..., :F_max => nm)
    iso = F("cwe_iso", :F_iso)
    return reduce(vcat, map((("ReFoGWs_P1", "refogws_p1", :NMSE_u_1p), ("ReFoGWs", "refogws", :NMSE_u))) do (recon, set, u)
        D = innerjoin(filter(:recon => ==(recon), stats), select(pars, k..., u => :NMSE_u), F(set, :F_rec), on = k)
        D = leftjoin(leftjoin(D, flags, on = k), iso, on = k)
        insertcols!(D, 1, :case_id => c)
    end)
end
if freccorr
    RC = recon_correlations(reduce(vcat, recon_table.(ids)))
    println("\nReconstruction metrics against the peak tension, all cases (Spearman):")
    show(unstack(filter(:case_id => ==("All"), RC), [:recon, :metric], :response, :spearman), allrows = true, allcols = true); println()
    write_csv("recon_correlations.csv", RC)
end

# Generator check: the DHG parameters against the clean GEEs of the long runs
# (each DHG set from its own folder, library/DHGs/<FOWT>/<Set>/, since 2026-12-16)
dhg_sets = [s for s ∈ sets if SETS[s].kind === :dhg && haskey(lins, s)]
if fgen && !isempty(dhg_sets)
    # The phase model and the crest lag tₗ (in T₀ₚ) the DHGs were sampled with (methodology.md §5.9–5.10)
    model_db = joinpath(WAVEGEM.totstats_dir(WAVEGEM.stats_path, fowt, "FitDHGModel"; fgee), model_variant, "DHGModel.db")
    Φ, _ = query_table(model_db, "phase_model")
    m_ϕ = SetsSummary.phase_from_rows([(String(r.param), Float64(r.value)) for r ∈ eachrow(Φ)])
    tlag = only(query_table(model_db, "mpv"; cond = "variable = ?", params = ("tlag",))[1].value)
    emp, _ = read_combined_clean_db(joinpath(WAVEGEM.totstats_dir(WAVEGEM.stats_path, fowt, "AggregateCleanDBs"; fgee), "CleanDsets.db"))
    Tp = Dict(c => S.Tp[i] for (_, S) ∈ tabs for (i, c) ∈ enumerate(S.case_id))   # reference Tₚ of the long runs
    for set ∈ dhg_sets
        files = [(c, joinpath(pwd(), "library", "DHGs", fowt, SETS[set].post, "DHG_$(css[c].case_label).db")) for c ∈ ids]
        files = filter(f -> isfile(f[2]), files)
        if isempty(files)
            @warn "fgen: no DHG_<case>.db in library/DHGs/$(fowt)/$(SETS[set].post)/; $set skipped"
            continue
        end
        pars = [(c, read_dhg_pars(f)) for (c, f) ∈ files]
        catp(f) = reduce(vcat, [getfield(p, f) for (_, p) ∈ pars])
        dhg = (tcr = catp(:tcr), A = catp(:A), Tr = catp(:Tr), Omn = catp(:Omn), phin = catp(:phin), Dtcr = catp(:Dtcr))
        u = reduce(vcat, [(p.tcr .- tlag) .* T₀ₚ ./ Tp[c] for (c, p) ∈ pars])   # from the crest [Tₚ]
        println("\nGenerator check, $(SETS[set].label) ($(join(first.(files), ", "))):")
        figs, M = generator_check(dhg, emp, u; phase = m_ϕ)
        output(figs, joinpath(fig_dir, "generator", SETS[set].label))
    end
end
