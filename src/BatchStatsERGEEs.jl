# BatchStatsERGEEs.jl: fits the marginal distributions of the clean datasets
# (src/StatsERGEEs.jl), per calibration case and for their pool, one pass at a time.
# Inputs:
#   <case>/d<depth>m/0/<FOWT>/CleanDatasets/P<fgee>/CleanDsets_<case>.db   (BatchCleanDatasets.jl)
#   TotStats/<FOWT>/AggregateCleanDBs/P<fgee>/CleanDsets.db               (AggregateCleanDBs.jl)
# Outputs (each database deleted and rewritten; init_ergees_stats_db):
#   <case>/d<depth>m/0/<FOWT>/StatsERGEEs/P<fgee>/ERGEEsStats_<case>.db   (its F̅ⁱ GPD, GPD_Distros, is
#                                         the long-run reference of PostOFastCalibration.jl), figures/ if fplot_case
# F̅ⁱ is fitted on all CWEs (read_cwe_peaks), the GEE, event and interval statistics on the kept
# rows (read_clean_dbs); before 2026-12-15 F̅ⁱ used the kept CWEs too. Per case F̅ⁱ is fitted with a
# generalised Pareto over its threshold F̅ⁱ₉₉ₜₕ (since 2026-12-18; methodology.md §5.3: the CWEs
# are peaks over the threshold, which the GEV, still written to GEV_Distros, fits badly), the
# threshold from ext_resp_stats of
#   <case>/d<depth>m/0/<FOWT>/OFastResp_<case>.db   (BatchPostOFast.jl; threshold/Fᵢʳᵉᶠ − 1)
# and the pool gets no GPD (its cases have different thresholds). Each variable
# but F̅ⁱ is fitted within its 1.5·IQR fences (iqr_k), applied once to the sample of the case or of
# the pool (table fences; methodology.md §5.2), except T̅_d, t̅ᶜ_d, Ωₙ (prefenced), which
# CleanDatasets fences per case (iqr_k of its conditioning table; the run stops without it).
#   TotStats/<FOWT>/StatsERGEEs/P<fgee>/ERGEEsStats.db   (read by FitDHGModel.jl), figures/ if fplot_pool;
#                                         also the location of the dominant group (TDist tcd_dom)
# Pass 1 with frp1 (since 2026-12-17; methodology.md §5.15, idea 1): also the wave metrics of the
# 1st-pass reconstructions (ReFoGWs_P1) of the kept events, per case and pooled, unfenced, as the
# `<metric>_rp1` rows (StatsERGEEs.RP1_FITS: E̅ in GEV_Distros, the others in distributions), from
#   <case>/d<depth>m/0/<FOWT>/HyperGroupsResponse/HyperGroupsResp_<case>.db   refogws_p1_lin_resp
#                                         (PostOFastCalibration.jl, fresp, set refogws_p1)
#   <case>/d<depth>m/0/<FOWT>/CWEs/<CET>/ERGEEs_<case>.db     pass-1 GEEs (Gₘₐₓ)
# and the kept flags of the pass-1 CleanDsets_<case>.db; the run stops if one is missing.
# With fs (since 2026-12-17; methodology.md §5.15, the interval through s): also the scale of the
# intervals s = Δt̅ᶜ_d/(T̅_d,i + T̅_d,i+1), per case and pooled, of the pairs of GEEs adjacent in time
# in the kept events, both kept (the GEE rows of the clean database with their kept flags), Gamma
# above 1/√2 within the upper fence: the row `s` of distributions (FitDHGModel.jl copies it).
# Figures: GR quick-looks (.svg); for the pool also PGFPlotsX .tex (ftex), not compiled.
# Settings from WAVEGEM.jl (FOWT, CET, ERGEEs MinPeakDist) and WAVEGEM.case (paths, Tᵢ).
using SQLite, DataFrames, Random, DelimitedFiles, Statistics
using Plots, PGFPlotsX

include("WAVEGEM.jl");      import .WAVEGEM          # settings
include("StatsERGEEs.jl");  import .StatsERGEEs      # loaded once
include("HyperGroupsResponse.jl");   using .HyperGroupsResponse   # wave_metrics (frp1)
include("func/SQLiteQueries.jl")
include("func/cet.jl")
include("func/hgresp_io.jl")   # recon_p1_metrics (frp1)
# Load the PGFPlotsX backend code at top level: its first call inside a function (save_figures)
# defines methods that function cannot see yet (world age), and the plots get no PGFPlotsX object
pgfplotsx(); gr()

#############################################################################################
# INPUT
cases = WAVEGEM.cases        # all calibration cases
# cases = ([8.0 12.0],)
fgees = (1, 2)       # Passes: the statistics treat the 1st- and 2nd-pass GEEs apart
fcases = true        # Fits per case
fpool = true         # Fits of the pool (all cases in the pooled CleanDsets.db)
fplot_case = true   # Figures per case (.svg)
fplot_pool = true    # Figures of the pool (.svg)
ftex = true          # and their PGFPlotsX .tex versions
seed = 1             # Random seed before each dataset (k-means start of the Gaussian mixture)
iqr_k = 1.5          # IQR factor of the fences of each variable before its fits (nothing: none)
prefenced = ("Td", "tcd", "Om_n")   # fenced per case in CleanDatasets: not fenced again
frp1 = true          # Pass 1: also the wave metrics of the ReFoGWs_P1 of the kept events
fs = true            # The scale s of the intervals (the generator's interval, methodology.md §5.15)

case_str = cet_info(WAVEGEM.CET).label
case_str == "MaxFair" || error("StatsERGEEs normalises by the initial fairlead tension: set WAVEGEM.CET = 1 (MaxFair)")
T₀ₚ = WAVEGEM.FOWT[3]   # Pitch natural period [s]: Δt̅ᶜ_d = Δtᶜ/T₀ₚ

# Interval floors: Δt̅ᶜ from the conditioning (CleanDatasets: MinPeakDist/Tₚ of each case; the
# smallest for the pool), Δt̅ᶜ_d = MinPeakDist/T₀ₚ (the smallest over the cases for the pool)
dtc_floor(db_path) = minimum(query_table(db_path, "conditioning"; cols = ["dt_floor"])[1].dt_floor)
dtcd_floor(cs) = WAVEGEM.ergees_inp(cs)[3] / T₀ₚ

# The threshold of the CWE peaks of a case, F̅ⁱ₉₉ₜₕ = threshold/Fᵢʳᵉᶠ − 1 (the normalisation of
# Fmoor, as PostOFastCalibration.jl and CalibrationData.jl compute it): the threshold of its GPD
Fref = WAVEGEM.Fᵢʳᵉᶠ[WAVEGEM.whichFOWT]   # Initial fairlead tension [kN]
Fthr(cs) = read_long_ref(joinpath(cs.summ_dir, WAVEGEM.FOWT_mdl, "OFastResp_$(cs.case_label).db");
                         CET = case_str).threshold / Fref - 1

# The GEEs of a clean database must have been fenced by CleanDatasets (iqr_k in conditioning) if
# their fences are skipped here
function check_prefenced(db_path)
    isempty(prefenced) && return nothing
    k = query_table(db_path, "conditioning"; cols = ["iqr_k"])[1].iqr_k
    any(ismissing, k) && error("$db_path: no GEE fences in conditioning (iqr_k); rerun BatchCleanDatasets.jl ",
                               "or set prefenced = ()")
    return nothing
end

# s of the pairs of GEEs adjacent in time in the kept events, both kept (StatsERGEEs.pair_s): all
# the GEEs of those events are read, the fenced ones among them, so that a kept pair with a
# fenced GEE between them is not taken as adjacent. The pooled database keys its rows by case_id too
function s_pairs(db_path; pooled::Bool = false)
    k = pooled ? ["case_id", "run_id", "local_id"] : ["run_id", "local_id"]
    E, _ = query_table(db_path, "event_flags"; cols = k, cond = "kept = 1")
    G, _ = query_table(db_path, "GEE"; cols = [k; "tcd"; "Td"; "kept"])
    G = semijoin(G, E; on = Symbol.(k))
    return StatsERGEEs.pair_s(collect(zip((G[!, c] for c ∈ k)...)), G.tcd, G.Td, G.kept)
end

# The wave metrics of the ReFoGWs_P1 of the kept events of a case (pass 1), read once per case
rp1_cache = Dict{String, DataFrame}()
function rp1_metrics(cs)
    get!(rp1_cache, cs.case_id) do
        fowt_dir = joinpath(cs.summ_dir, WAVEGEM.FOWT_mdl)
        last(recon_p1_metrics(WAVEGEM.hgresp_db_file(cs, WAVEGEM.FOWT_mdl),
                              joinpath(fowt_dir, "CWEs", case_str, "ERGEEs_$(cs.case_label).db"),
                              WAVEGEM.clean_db_file(cs, WAVEGEM.FOWT_mdl, 1)))
    end
end

function write_stats(db_path, res)
    mkpath(dirname(db_path))
    isfile(db_path) && rm(db_path)
    init_ergees_stats_db(db_path)
    D = res.distributions
    add_distributions(db_path, (D.variable, D.distribution, D.stats); shift = D.shift)
    foreach(r -> add_gev_distr(db_path, r), res.gev)
    foreach(r -> add_gpd_distr(db_path, r), res.gpd)
    foreach(((r, s),) -> add_TDist(db_path, r; s...), zip(res.tdist, res.tdist_sample))
    foreach(r -> add_mixture(db_path, r), res.mixtures)
    add_fences(db_path, res.fences)
    add_gev_quantiles(db_path, map(v -> Vector{Float64}(v), res.quantiles))
    return nothing
end

function save_figures(out_dir, res; tex = false)
    dir = WAVEGEM.fig_dir(out_dir)
    mkpath(dir)
    gr()
    for (name, p) ∈ StatsERGEEs.stats_figures(res)
        savefig(p, joinpath(dir, "$(name).svg"))
    end
    if tex
        pgfplotsx()
        for (name, p) ∈ StatsERGEEs.stats_figures(res)
            savefig(p, joinpath(dir, "$(name).tex"))
        end
        gr()
    end
    return nothing
end

function summary(label, res, gee, dt)
    g = res.gev[1]
    println("$(label): $(size(gee, 1)) GEEs, $(size(dt, 1)) intervals; within the fences: ",
            join(("$(f.variable) $(f.n)/$(f.n_all)" for f ∈ res.fences), ", "))
    for p ∈ res.gpd
        println("  GPD F̅ⁱ over u = $(round(p.u, digits=3)) ($(p.n) CWEs): ξ = $(round(p.xi, digits=3)), ",
                "σ = $(round(p.sigma, digits=3)), 99th = $(round(p.p99th, digits=3)), NMSE = $(round(p.NMSE, digits=3))")
    end
    println("  GEV F̅ⁱ ξ = $(round(g[2], digits=3)), ",
            "99th = $(round(g[5], digits=3)), NMSE = $(round(g[6], digits=3)); Δt̅ᶜ_d AIC: mixture $(round(res.mixtures[1].AIC, digits=1)), ",
            join(("$(v) $(round(res.distributions.stats[i, 10], digits=1))" for (i, v) ∈ enumerate(res.distributions.variable)
                  if v ∈ ("Dtcd", "Dtcd_gamma", "Dtcd_lognormal")), ", "))
    D = res.distributions
    i = findfirst(==("s"), D.variable)
    if i !== nothing
        f = only(f for f ∈ res.fences if f.variable == "s")
        println("  s: $(f.n) of $(f.n_all) pairs within (1/√2, $(round(f.x_ub, digits = 3))]; 1/√2 + ",
                "$(D.distribution[i])($(D.stats[i, 1]), $(D.stats[i, 2]))")
    end
    rp = [f for f ∈ res.fences if endswith(f.variable, "_rp1")]
    isempty(rp) || println("  ReFoGWs_P1 metrics of the kept events: ", join(("$(f.variable) $(f.n)" for f ∈ rp), ", "))
end

case_sets = [WAVEGEM.case(c[1], c[2]) for c ∈ cases]

for fgee ∈ fgees
    if fcases
        for cs ∈ case_sets
            clean = WAVEGEM.clean_db_file(cs, WAVEGEM.FOWT_mdl, fgee)
            if !isfile(clean)
                @warn "$(cs.case_id), pass $(fgee): $clean not found (run BatchCleanDatasets.jl); skipped"
                continue
            end
            check_prefenced(clean)
            gee, cwe, dt, _ = read_clean_dbs(clean)
            Fi = read_cwe_peaks(clean)    # F̅ⁱ of all CWEs, kept or not (methodology.md §5.3)
            Random.seed!(seed)
            rp1 = frp1 && fgee == 1 ? rp1_metrics(cs) : nothing
            sp = fs ? s_pairs(clean) : nothing
            res = StatsERGEEs.stats_dataset(gee, cwe, dt, Fi; dtc_floor = dtc_floor(clean), dtcd_floor = dtcd_floor(cs),
                                            iqr_k, prefenced, rp1, s_pairs = sp, Fthr = Fthr(cs))
            out_dir = WAVEGEM.stage_dir(cs, WAVEGEM.FOWT_mdl, "StatsERGEEs"; fgee)
            db_path = joinpath(out_dir, "ERGEEsStats_$(cs.case_label).db")
            write_stats(db_path, res)
            fplot_case && save_figures(out_dir, res)
            summary("$(cs.case_id), pass $(fgee)", res, gee, dt)
        end
    end

    if fpool
        pooled = joinpath(WAVEGEM.totstats_dir(WAVEGEM.stats_path, WAVEGEM.FOWT_mdl, "AggregateCleanDBs"; fgee), "CleanDsets.db")
        if !isfile(pooled)
            @warn "Pass $(fgee): $pooled not found (run AggregateCleanDBs.jl); pool skipped"
            continue
        end
        check_prefenced(pooled)
        gee, cwe, dt, _ = read_combined_clean_db(pooled)
        Fi = read_cwe_peaks(pooled)
        # The dominant GEE of each kept event: the kept GEE closest to the response peak
        # (methodology.md §5.14), among the GEEs within the fences of CleanDatasets
        G, _ = query_table(pooled, "GEE"; cols = ["case_id", "run_id", "local_id", "tcd"], cond = "kept = 1")
        tdom = StatsERGEEs.dominant_tcd(collect(zip(G.case_id, G.run_id, G.local_id)), G.tcd)
        # The pool of the ReFoGWs_P1 metrics: those of the cases of the pooled database
        rp1 = nothing
        if frp1 && fgee == 1
            pooled_ids = Set(String.(query_table(pooled, "CWE"; cols = ["case_id"])[1].case_id))
            pooled_cs = [cs for cs ∈ case_sets if cs.case_id ∈ pooled_ids]
            length(pooled_cs) == length(pooled_ids) || error("$pooled holds cases that are not in `cases`")
            rp1 = reduce(vcat, rp1_metrics.(pooled_cs))
        end
        Random.seed!(seed)
        res = StatsERGEEs.stats_dataset(gee, cwe, dt, Fi; dtc_floor = dtc_floor(pooled),
                                        dtcd_floor = minimum(dtcd_floor, case_sets), tcd_dom = tdom, iqr_k, prefenced, rp1,
                                        s_pairs = fs ? s_pairs(pooled; pooled = true) : nothing)
        out_dir = WAVEGEM.totstats_dir(WAVEGEM.stats_path, WAVEGEM.FOWT_mdl, "StatsERGEEs"; fgee)
        write_stats(joinpath(out_dir, "ERGEEsStats.db"), res)
        fplot_pool && save_figures(out_dir, res; tex = ftex)
        summary("Pool, pass $(fgee)", res, gee, dt)
        r, s = res.tdist[end], res.tdist_sample[end]
        println("  dominant t̅ᶜ_d: $(s.n) of $(s.n_all) events within ($(round(s.x_lb, digits=3)), $(round(s.x_ub, digits=3))); ",
                "Student-t μ $(round(r[2], digits=4)), σ $(round(r[3], digits=4)), ν $(round(r[4], digits=2))")
    end
end
