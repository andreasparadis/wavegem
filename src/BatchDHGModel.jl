# BatchDHGModel.jl: fits the DHG parameter model (src/DHGModel.jl) to the pooled clean GEEs of
# the calibration cases and writes it for DHGenerator.jl.
# Inputs:
#   TotStats/<FOWT>/AggregateCleanDBs/P<fgee>/CleanDsets.db   (AggregateCleanDBs.jl)
#   TotStats/<FOWT>/StatsERGEEs/P<fgee>/ERGEEsStats.db        (BatchStatsERGEEs.jl): the marginals
#                                         of t̅ᶜ_d (Student-t) and Δt̅ᶜ_d (Weibull above its shift)
#   per case: CWEs/CWEs_<case>.db (params_lin dt_crest), OFastResp_<case>.db (Tₚ) and the
#             clean database of pass fgee (event_flags kept): the crest lag tlag (§5.9)
# Outputs (deleted and rewritten on every run):
#   TotStats/<FOWT>/DHGModel/P<fgee>/DHGModel.db   (init_dhgmodel_db; read by DHGenerator.jl):
#                                         the conditional models, the marginals, the MPVs
#                                         (and in table mpv the crest lag tlag, T₀ₚ units)
#   TotStats/<FOWT>/DHGModel/P<fgee>/model.txt     the fitted models in text
#   TotStats/<FOWT>/DHGModel/P<fgee>/figures/       GR figures (.svg)
# Settings from WAVEGEM.jl (FOWT). Until 2026-12-15 DHGModel.jl was itself the script, wrote
# TotStats/<FOWT>/DHGModel/logfile.txt, and the coefficients were copied by hand into DHGen_IO.jl.
using SQLite, DataFrames
using Plots

include("WAVEGEM.jl");   import .WAVEGEM          # settings
include("DHGModel.jl");  import .DHGModel         # loaded once
include("func/SQLiteQueries.jl")

#############################################################################################
# INPUT
fgee = 1             # Pass of the GEEs (1st pass: the GEEs the generator reproduces)
nmin = 100           # GEEs per bin (equal-count bins; methodology.md §5.5)
fplot = true         # Figures (.svg)
fjpd = true          # and the empirical joint PDFs (jpd_figures)

#############################################################################################
clean_db = joinpath(WAVEGEM.totstats_dir(WAVEGEM.stats_path, WAVEGEM.FOWT_mdl, "AggregateCleanDBs"; fgee), "CleanDsets.db")
stats_db = joinpath(WAVEGEM.totstats_dir(WAVEGEM.stats_path, WAVEGEM.FOWT_mdl, "StatsERGEEs"; fgee), "ERGEEsStats.db")
out_dir = WAVEGEM.totstats_dir(WAVEGEM.stats_path, WAVEGEM.FOWT_mdl, "DHGModel"; fgee)
isfile(clean_db) || error("$clean_db not found (run AggregateCleanDBs.jl)")
isfile(stats_db) || error("$stats_db not found (run BatchStatsERGEEs.jl)")
mkpath(out_dir)

gee, cwe, _, _ = read_combined_clean_db(clean_db)
models = DHGModel.fit_models(gee; nmin)
mpvs = DHGModel.most_probable(gee, cwe)

# Lag of the elevation crest behind the response peak (methodology.md §5.9), from the events of
# each case kept in pass fgee: dt_crest of params_lin (CWEs_<case>.db), Tₚ of Wave1Elev1
dt, Tp = Float64[], Float64[]
for c in WAVEGEM.cases
    cs = WAVEGEM.case(c[1], c[2])
    summ = joinpath(cs.summ_dir, WAVEGEM.FOWT_mdl)
    _, Tpᵢ, _ = read_sea_state(joinpath(summ, "OFastResp_$(cs.case_label).db"), "Wave1Elev1")
    P, _ = query_table(joinpath(summ, "CWEs", "CWEs_$(cs.case_label).db"), "params_lin";
                       cols = ["run_id", "local_id", "dt_crest"], cond = "CET = 'MaxFair'")
    F, _ = query_table(WAVEGEM.clean_db_file(cs, WAVEGEM.FOWT_mdl, fgee), "event_flags";
                       cols = ["run_id", "local_id", "kept"])
    K = innerjoin(P, F[F.kept .== 1, :], on = [:run_id, :local_id])
    append!(dt, K.dt_crest);  append!(Tp, fill(Tpᵢ, nrow(K)))
end
lag = DHGModel.crest_lag(dt, Tp, WAVEGEM.FOWT[3])
push!(mpvs, "tlag" => lag.mode)

# Marginals the generator draws from: t̅ᶜ_d (Student-t) and Δt̅ᶜ_d (shift + Weibull)
td = read_TDist(stats_db)["tcd"]
dt = read_distributions(stats_db)["Dtcd"]
fₜ = DHGModel.LocationScale(td[1], td[2], DHGModel.TDist(td[3]))

# Database
db_path = joinpath(out_dir, "DHGModel.db")
isfile(db_path) && rm(db_path)
init_dhgmodel_db(db_path)
for s in DHGModel.MODELS
    add_cond_model(db_path, s.name, DHGModel.model_record(models[Symbol(s.name)]);
                   x1 = s.x1, x2 = s.x2, n = size(gee, 1), nmin, fgee)
end
add_dhgmodel_marginal(db_path, "tcd", "TDist", td)
add_dhgmodel_marginal(db_path, "Dtcd", dt.distribution, (dt.par1, dt.par2); shift = dt.shift)
add_mpv(db_path, mpvs)

# Text summary
summary = DHGModel.model_summary(models) *
          "Marginals: t̅ᶜ_d Student-t μ $(td[1]), σ $(td[2]), ν $(td[3]); Δt̅ᶜ_d $(dt.shift) + $(dt.distribution)($(dt.par1), $(dt.par2))\n" *
          "Most probable values: " * join(("$(k) $(round(v, digits = 4))" for (k, v) in mpvs), ", ") * "\n" *
          "Crest lag (tlag, T₀ₚ units): mode $(round(lag.mode, digits = 4)), median $(round(lag.median, digits = 4)) " *
          "($(round(lag.mode * WAVEGEM.FOWT[3], digits = 2)) s, $(round(lag.median * WAVEGEM.FOWT[3], digits = 2)) s); " *
          "in Tₚ units mode $(round(lag.mode_Tp, digits = 4)), median $(round(lag.median_Tp, digits = 4)); $(lag.n) events\n" *
          "$(size(gee, 1)) GEEs, $(size(cwe, 1)) events; pass $(fgee); $(clean_db)\n"
write(joinpath(out_dir, "model.txt"), summary)
print(summary)

# Figures
if fplot
    dir = WAVEGEM.fig_dir(out_dir)
    mkpath(dir)
    figs = Pair{String, Any}[]
    for s in DHGModel.MODELS
        append!(figs, DHGModel.model_figures(s.name, models[Symbol(s.name)], gee[:, s.c1], gee[:, s.c2];
                                             marginal = s.name == "A_tcd" ? fₜ : nothing))
    end
    fjpd && append!(figs, DHGModel.jpd_figures(gee, cwe; lag = lag.mode_Tp))
    for (name, p) in figs
        savefig(p, joinpath(dir, "$(name).svg"))
    end
    println("$(length(figs)) figures in $(dir)")
end
println("DHG model written to $(db_path)")
