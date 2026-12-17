# FitDHGModel.jl: fits the DHG parameter model (src/DHGModel.jl) to the pooled clean GEEs of
# the calibration cases and writes it for DHGenerator.jl.
# Inputs:
#   TotStats/<FOWT>/AggregateCleanDBs/P<fgee>/CleanDsets.db   (AggregateCleanDBs.jl)
#   TotStats/<FOWT>/StatsERGEEs/P<fgee>/ERGEEsStats.db        (BatchStatsERGEEs.jl): the marginals
#                                         of t̅ᶜ_d (Student-t), Δt̅ᶜ_d (Weibull above its shift),
#                                         the location of the dominant group (tcd_dom, Student-t;
#                                         fitted here to the largest GEE until 2026-12-16; §5.14)
#                                         N̅ (Normal: its median is the MPV of N̅, §5.15) and s,
#                                         the scale of the intervals (1/√2 + Gamma; the generator's
#                                         interval s·(T̅_d,i + T̅_d,i+1), §5.15, since 2026-12-17)
#   per case: CWEs/CWEs_<case>.db (params_lin dt_crest), OFastResp_<case>.db (Tₚ) and the
#             clean database of pass fgee (event_flags kept; the kept GEEs): the crest lag
#             tlag (§5.9) and the distance u of each GEE from the crest for the phase model (§5.10)
# Outputs (deleted and rewritten on every run), in the folder of the variant (binned, direct):
#   TotStats/<FOWT>/FitDHGModel/P<fgee>/<variant>/DHGModel.db  (init_dhgmodel_db; read by DHGenerator.jl):
#                                            the conditional models, the marginals (with
#                                            tcd_dom, the location of the dominant group), the MPVs
#                                            (and in table mpv the crest lag tlag, T₀ₚ units),
#                                            the phase model; with fchecks the dependence
#                                            statistics and the fit metrics (§5.11)
#   TotStats/<FOWT>/FitDHGModel/P<fgee>/<variant>/model.txt    the fitted models in text
#   TotStats/<FOWT>/FitDHGModel/P<fgee>/<variant>/figures/     GR figures (.svg)
# Settings from WAVEGEM.jl (FOWT). Until 2026-12-15 DHGModel.jl was itself the script, wrote
# TotStats/<FOWT>/DHGModel/logfile.txt, and the coefficients were copied by hand into DHGen_IO.jl.
using SQLite, DataFrames, Random
using Plots
using Statistics: median

include("WAVEGEM.jl");   import .WAVEGEM          # settings
include("DHGModel.jl");  import .DHGModel         # loaded once
include("func/SQLiteQueries.jl")

#############################################################################################
# INPUT
fgee = 1             # Pass of the GEEs (1st pass: the GEEs the generator reproduces)
nmin = 100           # GEEs per bin (equal-count bins; methodology.md §5.5)
variant = :direct    # :binned (the curves through the bin fits; Ωₙ | T̅_d) or :direct (by maximum
                     # likelihood on all GEEs; Ωₙ | (T̅_d, t̅ᶜ_d)); methodology.md §5.12
qΔ = (0.1, 0.9)      # direct A̅ | t̅ᶜ_d: the window of the second Gaussian (the GEEs before the
                     # dominant group) from one short to two long spacings Δt̅ᶜ_d (these quantiles)
                     # before the main peak (DHGModel.spacing_window; methodology.md §5.12)
δw = 0.2             # with fchecks: the refits with each edge of the window moved by ±δw
fplot = true         # Figures (.svg)
fjpd = true          # and the empirical joint PDFs (jpd_figures)
fchecks = true       # Dependence statistics and fit metrics (dependence_table, fit_checks; a few minutes)
nboot, nrep = 200, 200   # half-samples of the data, draws of the chain (dependence)
seed = 1             # Random seed of the checks (half-samples, draws, folds, permutations; each
                     # check has its own generator, so either can be rerun alone)

#############################################################################################
clean_db = joinpath(WAVEGEM.totstats_dir(WAVEGEM.stats_path, WAVEGEM.FOWT_mdl, "AggregateCleanDBs"; fgee), "CleanDsets.db")
stats_db = joinpath(WAVEGEM.totstats_dir(WAVEGEM.stats_path, WAVEGEM.FOWT_mdl, "StatsERGEEs"; fgee), "ERGEEsStats.db")
out_dir = joinpath(WAVEGEM.totstats_dir(WAVEGEM.stats_path, WAVEGEM.FOWT_mdl, "FitDHGModel"; fgee), String(variant))
isfile(clean_db) || error("$clean_db not found (run AggregateCleanDBs.jl)")
isfile(stats_db) || error("$stats_db not found (run BatchStatsERGEEs.jl)")
mkpath(out_dir)

gee, cwe, _, _ = read_combined_clean_db(clean_db)
# Marginals the generator draws from: t̅ᶜ_d (Student-t) and Δt̅ᶜ_d (shift + Weibull); the
# spacing also sets the window of the direct A̅ | t̅ᶜ_d
tds = read_TDist(stats_db)
haskey(tds, "tcd_dom") || error("$stats_db has no tcd_dom (the location of the dominant group): rerun BatchStatsERGEEs.jl")
td, tdom = tds["tcd"], tds["tcd_dom"]
dt = read_distributions(stats_db)["Dtcd"]
# s: the interval of the generator over the sum of the widths of the pair (§5.15)
dists = read_distributions(stats_db)
haskey(dists, "s") || error("$stats_db has no s (the scale of the intervals): rerun BatchStatsERGEEs.jl with fs")
ds = dists["s"]
fₜ = DHGModel.LocationScale(td[1], td[2], DHGModel.TDist(td[3]))
fΔ = DHGModel.LocationScale(dt.shift, 1.0, DHGModel.family_type(dt.distribution)(dt.par1, dt.par2))
direct = (μ₂_window = DHGModel.spacing_window(fΔ; q = qΔ),
          T₂_min = nothing,          # least width of the second Gaussian (nothing: the median spacing of the bin centres)
          shared_bump = true)        # one second Gaussian (μ₂, T₂) for κ and λ
models = DHGModel.fit_models(gee; variant, nmin, direct)
# N̅: the median of its marginal; ΔT̅ₑᵥ: the fullest cell of P(ΔT̅ₑᵥ, N̅) in the row of N̅ (§5.15)
dN = read_distributions(stats_db)["N"]
N̅ = dN.shift + median(DHGModel.family_type(dN.distribution)(dN.par1, dN.par2))
mpvs = DHGModel.most_probable(gee, cwe; N̅)

# Lag of the elevation crest behind the response peak (methodology.md §5.9), from the events of
# each case kept in pass fgee: dt_crest of params_lin (CWEs_<case>.db), Tₚ of Wave1Elev1; and
# the kept GEEs of each case for the phase model: t̅ᶜ = tᶜ/Tₚ, ϕₙ, Tₚ
dtc, Tp = Float64[], Float64[]
tcg, ϕg, Tpg = Float64[], Float64[], Float64[]
for c in WAVEGEM.cases
    cs = WAVEGEM.case(c[1], c[2])
    summ = joinpath(cs.summ_dir, WAVEGEM.FOWT_mdl)
    _, Tpᵢ, _ = read_sea_state(joinpath(summ, "OFastResp_$(cs.case_label).db"), "Wave1Elev1")
    P, _ = query_table(joinpath(summ, "CWEs", "CWEs_$(cs.case_label).db"), "params_lin";
                       cols = ["run_id", "local_id", "dt_crest"], cond = "CET = 'MaxFair'")
    F, _ = query_table(WAVEGEM.clean_db_file(cs, WAVEGEM.FOWT_mdl, fgee), "event_flags";
                       cols = ["run_id", "local_id", "kept"])
    K = innerjoin(P, F[F.kept .== 1, :], on = [:run_id, :local_id])
    append!(dtc, K.dt_crest);  append!(Tp, fill(Tpᵢ, nrow(K)))
    gᵢ, _, _, _ = read_clean_dbs(WAVEGEM.clean_db_file(cs, WAVEGEM.FOWT_mdl, fgee))
    append!(tcg, gᵢ[:, 4]);  append!(ϕg, gᵢ[:, 7]);  append!(Tpg, fill(Tpᵢ, size(gᵢ, 1)))
end
length(tcg) == size(gee, 1) || error("$(length(tcg)) GEEs in the per-case databases, $(size(gee, 1)) in the pool")
lag = DHGModel.crest_lag(dtc, Tp, WAVEGEM.FOWT[3])
push!(mpvs, "tlag" => lag.mode)

# Phase model (methodology.md §5.10): ϕₙ against u = (tᶜ − tₗ)/Tₚ, the distance from the crest
u = tcg .- lag.mode .* WAVEGEM.FOWT[3] ./ Tpg
phase = DHGModel.fit_phase_model(u, ϕg)
bands = DHGModel.phase_coherence(phase, u, ϕg)

# Database
db_path = joinpath(out_dir, "DHGModel.db")
isfile(db_path) && rm(db_path)
init_dhgmodel_db(db_path)
for s in DHGModel.MODELS
    m = models[Symbol(s.name)]
    add_cond_model(db_path, s.name, DHGModel.model_record(m); x1 = s.x1, x2 = s.x2,
                   x3 = DHGModel.uses_x3(m) ? s.x3 : nothing, n = size(gee, 1), nmin, fgee)
end
add_dhgmodel_marginal(db_path, "tcd", "TDist", td)
add_dhgmodel_marginal(db_path, "Dtcd", dt.distribution, (dt.par1, dt.par2); shift = dt.shift)
add_dhgmodel_marginal(db_path, "tcd_dom", "TDist", tdom)
add_dhgmodel_marginal(db_path, "s", ds.distribution, (ds.par1, ds.par2); shift = ds.shift)
add_mpv(db_path, mpvs)
add_phase_model(db_path, DHGModel.phase_rows(phase))
add_phase_bands(db_path, bands)
kϕ = DHGModel.nparams(phase)
add_fit_metrics(db_path, [("phi_u", "loglik_mean", phase.loglik / phase.n, missing, missing, phase.n),
                          ("phi_u", "aic", 2kϕ - 2phase.loglik, missing, missing, phase.n),
                          ("phi_u", "bic", kϕ * log(phase.n) - 2phase.loglik, missing, missing, phase.n)])

# Checks of the models against the data (methodology.md §5.11)
checks = ""
if fchecks
    t0 = time()
    Random.seed!(seed)     # cond_samp draws from the global generator
    dep = DHGModel.dependence_table(gee, models; nboot, nrep, rng = MersenneTwister(seed))
    add_dependence(db_path, dep)
    Random.seed!(seed)
    met = DHGModel.fit_checks(gee, models; nmin, fit_kw = (; variant, direct), rng = MersenneTwister(seed))
    if variant == :direct
        append!(met, DHGModel.window_sensitivity(gee, models.A_tcd; direct, nmin, δ = δw))
    end
    add_fit_metrics(db_path, met)
    io = IOBuffer()
    println(io, "Dependence (stat: data [95 % by half-sampling] | chain of the models [2.5–97.5 %]):")
    for r in dep
        r[4] == "empirical" || continue
        mr = only(x for x in dep if x[1:3] == r[1:3] && x[4] == "model")
        println(io, "  $(r[1])–$(r[2]) $(r[3]): $(round(r[5], digits = 3)) [$(round(r[6], digits = 3)), $(round(r[7], digits = 3))] | ",
                "$(round(mr[5], digits = 3)) [$(round(mr[6], digits = 3)), $(round(mr[7], digits = 3))]")
    end
    println(io, "Fit metrics (value, se, p):")
    for r in met
        println(io, "  $(r[1]) $(r[2]): $(round(r[3], sigdigits = 4))", ismissing(r[4]) ? "" : ", se $(round(r[4], sigdigits = 3))",
                ismissing(r[5]) ? "" : ", p $(round(r[5], sigdigits = 3))")
    end
    println(io, "Checks: $(round(time() - t0, digits = 1)) s, seed $(seed)")
    checks = String(take!(io))
end

# Text summary
summary = DHGModel.model_summary(models) *
          "Marginals: t̅ᶜ_d Student-t μ $(td[1]), σ $(td[2]), ν $(td[3]); Δt̅ᶜ_d $(dt.shift) + $(dt.distribution)($(dt.par1), $(dt.par2)); " *
          "dominant t̅ᶜ_d Student-t μ $(tdom[1]), σ $(tdom[2]), ν $(tdom[3]); " *
          "s $(round(ds.shift, digits = 4)) + $(ds.distribution)($(ds.par1), $(ds.par2))\n" *
          "Most probable values: " * join(("$(k) $(round(v, digits = 4))" for (k, v) in mpvs), ", ") * "\n" *
          "Crest lag (tlag, T₀ₚ units): mode $(round(lag.mode, digits = 4)), median $(round(lag.median, digits = 4)) " *
          "($(round(lag.mode * WAVEGEM.FOWT[3], digits = 2)) s, $(round(lag.median * WAVEGEM.FOWT[3], digits = 2)) s); " *
          "in Tₚ units mode $(round(lag.mode_Tp, digits = 4)), median $(round(lag.median_Tp, digits = 4)); $(lag.n) events\n" *
          DHGModel.phase_summary(phase) * checks *
          "$(size(gee, 1)) GEEs, $(size(cwe, 1)) events; pass $(fgee); variant $(variant); $(clean_db)\n"
write(joinpath(out_dir, "model.txt"), summary)
print(summary)

# Figures
if fplot
    dir = WAVEGEM.fig_dir(out_dir)
    mkpath(dir)
    figs = Pair{String, Any}[]
    for s in DHGModel.MODELS
        m = models[Symbol(s.name)]
        append!(figs, DHGModel.model_figures(s.name, m, gee[:, s.c1], gee[:, s.c2];
                                             marginal = s.name == "A_tcd" ? fₜ : nothing,
                                             x₃ = DHGModel.x3_data(s, m, gee)))
    end
    fjpd && append!(figs, DHGModel.jpd_figures(gee, cwe))
    append!(figs, DHGModel.phase_figures(phase, u, ϕg; lag = lag.mode_Tp))
    for (name, p) in figs
        savefig(p, joinpath(dir, "$(name).svg"))
    end
    println("$(length(figs)) figures in $(dir)")
end
println("DHG model written to $(db_path)")
