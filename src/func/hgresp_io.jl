# hgresp_io.jl
# File and database steps of the post-processing of the OpenFAST responses to sets of input
# wave trains, shared by PostOFastCalibration.jl and PostOFastValidation.jl. The computation is
# in the module HyperGroupsResponse (src/HyperGroupsResponse.jl); include this file after it,
# after func/SQLiteQueries.jl, and with DataFrames, DelimitedFiles, Plots and Statistics loaded.

"""
    case_newwave(db_path, resp_dir, case_id, JP, ref; elev_dir, Fref, fₛ, resp_col = 8)

The NewWave of a case (`HyperGroupsResponse.newwave`, from `ref = read_long_ref(…)`): writes
`<elev_dir>/NewWave.Elev` (the input of its OpenFAST run: time shifted to start at 0, elevation;
`elev_dir` the FOWT's ExtElev folder, `extelev_fowt_dir`, since 2026-12-21: was `resp_dir`),
reads the response from `<resp_dir>/outD_NewWave` if that run is newer than the `.Elev` file,
and writes the row of `newwave` in `db_path`. The `.Elev` file is rewritten only
when its profile changes (it changed on 2026-12-14 with the JONSWAP reference and Nwaves from
the long runs): an older `outD_NewWave` is then not used (response stored as NULL) until
OpenFAST is run again. Returns the row as `read_newwave` gives it.
"""
function case_newwave(db_path, resp_dir, case_id, JP, ref; elev_dir, Fref, fₛ, resp_col = 8)
    nw = newwave(JP; Nr = ref.Nr, Lr = ref.Lr, fₛ = fₛ)
    elev = [nw.t .+ nw.t[end] nw.η]
    elev_path = joinpath(elev_dir, "NewWave.Elev")
    if !isfile(elev_path) || (E = readdlm(elev_path); size(E) != size(elev) || maximum(abs.(E .- elev)) > 1e-9)
        isfile(elev_path) && @warn "$(case_id): $(elev_path) rewritten (new NewWave); run OpenFAST on it again"
        mkpath(elev_dir)
        writedlm(elev_path, elev, '\t')
    end
    out = joinpath(resp_dir, "outD_NewWave")
    resp = (t_Fmax = missing, F_max = missing, Fi_nrm = missing)
    if isfile(out) && mtime(out) > mtime(elev_path)
        cont = HyperGroupsResponse.parse_fxw(out, 5)
        F, k = findmax(cont[:, resp_col])
        resp = (t_Fmax = cont[k, 1], F_max = F, Fi_nrm = F/Fref - 1)
    else
        @warn "$(case_id): no OpenFAST run of the current NewWave.Elev in $(resp_dir) (outD_NewWave)"
    end
    add_newwave(db_path, case_id, merge(nw, resp, (Fi_ref = Fref,)))
    return read_newwave(db_path, case_id)[1, :]
end

"""
    case_set_responses(db_path, dir, set, case_id, JP; Fref, resp_col = 8)

Reads the OpenFAST outputs of `set` in `dir` (`set_files`), computes their responses
(`set_responses`) and writes them to the table pair of the set in `db_path`, replacing the
earlier rows. The generated sets are keyed by `(case_id, dhg_id)` with `dhg_id` the file number;
the reconstructions by their event `(run_id, local_id)`, read from the file names
(`outD_EV<run_id>_<local_id>_<variant>`, `set_keys`). Returns `(nln, lin, files)`.
"""
function case_set_responses(db_path, dir, set, case_id, JP; Fref, resp_col = 8)
    files = set_files(dir, set)
    N = length(files)
    nln, lin = set_responses(files, JP; Fref = Fref, resp_col = resp_col)
    k = set_keys(files, set)
    keys = SET_INFO[set].keyed === :generated ?
        DataFrame(case_id = fill(String(case_id), N), dhg_id = first.(k)) :
        DataFrame(run_id = first.(k), local_id = last.(k))
    nln, lin = hcat(keys, nln), hcat(keys, lin)
    add_hgresp(db_path, "$(set)_nln_resp", nln; clear = true)
    add_hgresp(db_path, "$(set)_lin_resp", lin; clear = true)
    return nln, lin, files
end

"""
    write_set_stats(post_db, case_info, st, ref; Fref, long = nothing, long_gev = nothing, g = 9.81)

Writes the statistics of one set and case (`st` from `set_stats`) to the summary database
`post_db` (`init_dhgs_post_db`): the GEV of the set and of its post-hoc screened part, and the
GPD of the trains over the threshold (`gpd_f99`; each row deleted if there are too few trains
above the threshold), the GPD of the long runs (`long` from `long_gpd`, the reference since
2026-12-18, calibration only) and their GEV (`long_gev` from `long_gev`, kept), the power law,
the breaking counts and the reference sea state of the long runs. `case_info = (case_no,
case_id)`. Values rounded to 3 decimals.
"""
function write_set_stats(post_db, case_info, st, ref; Fref, long = nothing, long_gev = nothing, g = 9.81)
    init_dhgs_post_db(post_db)
    r3(x) = round.(x, digits = 3)
    gevrow(G) = (r3(G.pars), r3(G.quants), r3(G.metrics))
    add_GEV_pars(post_db, "GEV_DHGs_Fi_norm", case_info, gevrow(st.gev))
    if st.gev_f99 === nothing
        db = SQLite.DB(post_db)
        DBInterface.execute(db, "DELETE FROM GEV_DHGs_F99_Fi_norm WHERE case_id = ?", (case_info[2],))
        close(db)
    else
        add_GEV_pars(post_db, "GEV_DHGs_F99_Fi_norm", case_info, gevrow(st.gev_f99))
    end
    gpdrow(G) = (r3(G.pars), r3(G.quants), r3(G.metrics), G.n)
    if st.gpd_f99 === nothing
        db = SQLite.DB(post_db)
        DBInterface.execute(db, "DELETE FROM GPD_DHGs_F99_Fi_norm WHERE case_id = ?", (case_info[2],))
        close(db)
    else
        add_GPD_pars(post_db, "GPD_DHGs_F99_Fi_norm", case_info, gpdrow(st.gpd_f99))
    end
    long === nothing || add_GPD_pars(post_db, "GPD_long_Fi_norm", case_info, gpdrow(long))
    long_gev === nothing || add_GEV_pars(post_db, "GEV_long_Fi_norm", case_info, gevrow(long_gev))
    c, b = st.counts, st.breaking
    add_E1_power_law(post_db, case_info, r3(st.a), r3(st.b), r3(st.Ethr), r3(st.Fthr),
                     c.gt_E1_99th, c.false_pos, c.false_neg, c.gt_F99th)
    add_breaking(post_db, case_info, b.SB_Smax, b.PB_Smax, b.SB_wdot, b.PB_wdot)
    add_long_stats(post_db, case_info, Float64(ref.Hs), Float64(ref.Tp),
                   r3(ref.Hs/ref.Tp^2 * 2π/g), r3(st.Fthr), Float64(Fref))
    return nothing
end

#############################################################################################
# Wave metrics against the response (resp_correlations of <Set>_post.db)
"""
    ergees_gees(db_path; passes = (1,))

The GEEs of every event in `gee_pars` of an `ERGEEs_<case>.db`, of the regression `passes`:
a `Dict` from `(run_id, local_id)` to `(A, T, tᶜ)` = (A̅, T̅_d, t̅ᶜ_d), the units of `gee_metrics`.
"""
function ergees_gees(db_path::AbstractString; passes = (1,))
    isfile(db_path) || throw(ArgumentError("$db_path not found"))
    df, _ = query_table(db_path, "gee_pars"; cols = ["run_id", "local_id", "pass", "A", "T_d", "t_c_d"],
                        order = "run_id, local_id, pass, n")
    df = df[in.(df.pass, Ref(passes)), :]
    return Dict((k.run_id, k.local_id) => (Float64.(g.A), Float64.(g.T_d), Float64.(g.t_c_d))
                for (k, g) ∈ pairs(groupby(df, [:run_id, :local_id])))
end

"""
    dhg_gees(db_path)

The GEEs of every DHG in table `gees` of a `DHG_<case>.db` (`DHGenerator`): a `Dict` from the
DHG number (`run_id`, the n of `DHG_<n>.Elev` and of `dhg_id`) to `(A, T, tᶜ)` = (A̅, T̅_d, t̅ᶜ_d).
"""
function dhg_gees(db_path::AbstractString)
    isfile(db_path) || throw(ArgumentError("$db_path not found"))
    df, _ = query_table(db_path, "gees"; cols = ["run_id", "A", "Tr", "tcr"], order = "run_id, n")
    return Dict(k.run_id => (Float64.(g.A), Float64.(g.Tr), Float64.(g.tcr))
                for (k, g) ∈ pairs(groupby(df, :run_id)))
end

"""
    set_gees(set, lin; ergees_db = nothing, dhg_db = nothing)

The GEEs of each train of `set`, in the order of the rows of `lin` (`wave_metrics(lin; gees)`):
for the DHG sets from `dhg_db` (`dhg_gees`, by `dhg_id`), for `refogws_p1` the 1st-pass GEEs and
for `refogws` those of both passes of the event in `ergees_db` (`ergees_gees`); for `cwe_iso` (the
exact CWEs) the 1st-pass GEEs, as for the CWEs of the long runs (`cwe_metrics`). Returns `nothing`
with a warning if the database is not given or missing, or if a DHG database does not hold
exactly the DHGs of the set (each set has its own `library/DHGs/<FOWT>/<set>/DHG_<case>.db`
since 2026-12-16; before, one database took the DHGs of both sets); a train without GEEs gets
`nothing`.
"""
function set_gees(set::AbstractString, lin::AbstractDataFrame; ergees_db = nothing, dhg_db = nothing)
    if SET_INFO[set].keyed === :generated
        (dhg_db === nothing || !isfile(dhg_db)) && (@warn "$(set): no DHG database $(something(dhg_db, "")): no Gmax, s_min"; return nothing)
        G = dhg_gees(dhg_db)
        if sort(collect(keys(G))) != sort(Int.(lin.dhg_id))
            @warn "$(set): $(basename(dhg_db)) holds $(length(G)) DHGs for $(nrow(lin)) trains (not the same set): no Gmax, s_min"
            return nothing
        end
        return [G[Int(i)] for i ∈ lin.dhg_id]
    end
    (ergees_db === nothing || !isfile(ergees_db)) && (@warn "$(set): no ERGEEs database $(something(ergees_db, "")): no Gmax, s_min"; return nothing)
    G = ergees_gees(ergees_db; passes = set ∈ ("refogws_p1", "cwe_iso") ? (1,) : (1, 2))
    return [get(G, (Int(r), Int(l)), nothing) for (r, l) ∈ zip(lin.run_id, lin.local_id)]
end

"""
    cwe_metrics(cwes_db, ergees_db, ofastresp_db; CET, Fref)

The reference of the correlations: all CWEs of the case with their peak response. The wave
parameters of the 1st-order elevation from `params_lin` of `CWEs_<case>.db`, the peaks from
`resp_extremes` of `OFastResp_<case>.db` (joined by `run_id` and `local_id` = `cwe_id`; skipped
events have no `params_lin` row), the GEEs of pass 1 from `ERGEEs_<case>.db`. With
`ergees_db = nothing` (the validation pairs, which have no ERGEEs) the metrics are those of the
elevation only, without the `Gmax` and `s_min` columns. Returns `(keys, Fi, M)`: the
`(run_id, local_id)` of each CWE, F̅ᵢ = peak/`Fref` − 1 and its `wave_metrics`.
"""
function cwe_metrics(cwes_db, ergees_db, ofastresp_db; CET::AbstractString, Fref::Real)
    p, _ = query_table(cwes_db, "params_lin"; cols = ["run_id", "local_id", "Hmax", "H13", "GF_siweh",
                       "E_nrm", "Smax_nrm", "Smax_JS", "Hs_ref"], cond = "CET = ?", params = (CET,))
    r, _ = query_table(ofastresp_db, "resp_extremes"; cols = ["run_id", "cwe_id", "value"],
                       cond = "CET = ?", params = (CET,))
    df = sort(innerjoin(p, rename(r, :cwe_id => :local_id); on = [:run_id, :local_id]), [:run_id, :local_id])
    df.Hmax_nrm = df.Hmax ./ df.Hs_ref
    df.H13_nrm = df.H13 ./ df.Hs_ref
    if ergees_db === nothing
        M = wave_metrics(df)
    else
        G = ergees_gees(ergees_db; passes = (1,))
        M = wave_metrics(df; gees = [get(G, (k.run_id, k.local_id), nothing) for k ∈ eachrow(df)])
    end
    return collect(zip(df.run_id, df.local_id)), df.value ./ Fref .- 1, M
end

"""
    long_cwe_peaks(ofastresp_db, cwes_db; CET, Fref)

The CWE peaks of the long runs as the calibration chain samples them, for the validation pairs,
which have no `CleanDsets_<case>.db` (methodology.md §5.3, addition of 2026-12-21): the peaks of
`resp_extremes` of `OFastResp_<case>.db` (`CET`), without the events `Events` skipped as
incomplete (table `skipped` of `CWEs_<case>.db`, `local_id` = `cwe_id`). On the calibration cases
this is `Fmoor` of `CleanDsets_<case>.db`. Returns `(keys, Fi)`: the `(run_id, cwe_id)` of each
peak, in key order, and F̅ᵢ = peak/`Fref` − 1. Stops if a database is missing.
"""
function long_cwe_peaks(ofastresp_db, cwes_db; CET::AbstractString, Fref::Real)
    for f ∈ (ofastresp_db, cwes_db)
        isfile(f) || error("long_cwe_peaks: $f not found")
    end
    r, _ = query_table(ofastresp_db, "resp_extremes"; cols = ["run_id", "cwe_id", "value"],
                       cond = "CET = ?", params = (CET,), order = "run_id, cwe_id")
    s, _ = query_table(cwes_db, "skipped"; cols = ["run_id", "local_id"], cond = "CET = ?", params = (CET,))
    skip = Set(zip(Int.(s.run_id), Int.(s.local_id)))
    keep = [(Int(a), Int(b)) ∉ skip for (a, b) ∈ zip(r.run_id, r.cwe_id)]
    return collect(zip(Int.(r.run_id[keep]), Int.(r.cwe_id[keep]))), Float64.(r.value[keep]) ./ Fref .- 1
end

"""
    recon_p1_metrics(resp_db, ergees_db, clean_db)

The wave metrics (`wave_metrics`) of the 1st-pass reconstructions (ReFoGWs_P1) of the events
kept by the event condition of `CleanDatasets` (`kept` of `event_flags` in `clean_db`, the
pass-1 `CleanDsets_<case>.db`): the 1st-order response table `refogws_p1_lin_resp` of
`resp_db` (`HyperGroupsResp_<case>.db`), and Gₘₐₓ, s_min from the pass-1 GEEs of `ergees_db`
(`set_gees`). Fitted by `StatsERGEEs` (`rp1`) as the target of the wave inputs of the DHGs
(methodology.md §5.15, idea 1). Stops if a file is missing or a kept event has no response.
Returns `(keys, M)`: the `(run_id, local_id)` of each kept event, in key order, and its metrics.
"""
function recon_p1_metrics(resp_db::AbstractString, ergees_db::AbstractString, clean_db::AbstractString)
    for f ∈ (resp_db, ergees_db, clean_db)
        isfile(f) || error("recon_p1_metrics: $f not found")
    end
    flags, _ = query_table(clean_db, "event_flags"; cols = ["run_id", "local_id", "kept"], cond = "kept = 1")
    kept = Set(zip(flags.run_id, flags.local_id))
    lin = read_hgresp(resp_db, "refogws_p1_lin_resp")     # ordered by run_id, local_id
    lin = lin[[k ∈ kept for k ∈ zip(lin.run_id, lin.local_id)], :]
    nrow(lin) == length(kept) ||
        error("recon_p1_metrics: $(length(kept)) kept events in $(basename(clean_db)), $(nrow(lin)) with a ReFoGWs_P1 response")
    M = wave_metrics(lin; gees = set_gees("refogws_p1", lin; ergees_db))
    return collect(zip(lin.run_id, lin.local_id)), M
end

"""
    write_correlations(post_db, case_info, source, Fi, M)

`metric_correlations(Fi, M)` rounded to 3 decimals, written to `resp_correlations` of `post_db`
under `source` (`"set"` or `"cwe"`; `add_resp_correlations`). Returns the rows.
"""
function write_correlations(post_db, case_info, source, Fi, M)
    rows = metric_correlations(Fi, M)
    rows.pearson, rows.spearman = round.(rows.pearson, digits = 3), round.(rows.spearman, digits = 3)
    init_dhgs_post_db(post_db)
    add_resp_correlations(post_db, case_info, source, rows)
    return rows
end

"""
    save_figures(figs, dir)

Saves the figures `figs` (`name => figure`) as `<dir>/<name>.svg` (GR quick looks).
"""
function save_figures(figs, dir)
    mkpath(dir)
    for (nm, p) ∈ figs
        savefig(p, joinpath(dir, "$(nm).svg"))
    end
    return nothing
end

"""
    outlier_trains(F)

Indices of the values of `F` outside the 1.5·IQR fences (the trains whose figure is saved).
"""
function outlier_trains(F)
    q1, q3 = quantile(F, 0.25), quantile(F, 0.75)
    return findall(x -> x < q1 - 1.5(q3 - q1) || x > q3 + 1.5(q3 - q1), F)
end

"""
    print_set_summary(case_id, set, st)

One summary of a set in the REPL: counts against the threshold, power law, GEV quantiles and
the GPD over the threshold.
"""
function print_set_summary(case_id, set, st)
    c = st.counts
    println("$(case_id) $(set): $(st.N) trains; F̅ⁱ₉₉ₜₕ = $(round(st.Fthr, digits=3)): ",
            "$(c.gt_F99th) above; F̅ⁱ = $(round(st.a, digits=3))·E̅₁^$(round(st.b, digits=3)), ",
            "E̅₉₉ₜₕ = $(round(st.Ethr, digits=3)): $(c.gt_E1_99th) above, $(c.false_pos) false pos., ",
            "$(c.false_neg) false neg., $(c.qualified) also Sₘₐₓ ≤ 0.5; GEV Q₂ = $(round(st.gev.quants[1], digits=3))",
            st.gpd_f99 === nothing ? "" :
            "; GPD over F̅ⁱ₉₉ₜₕ ξ = $(round(st.gpd_f99.pars[1], digits=3)), σ = $(round(st.gpd_f99.pars[2], digits=3))")
end
