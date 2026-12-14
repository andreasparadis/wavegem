# hgresp_io.jl
# File and database steps of the post-processing of the OpenFAST responses to sets of input
# wave trains, shared by PostOFastCalibration.jl and PostOFastValidation.jl. The computation is
# in the module HyperGroupsResponse (src/HyperGroupsResponse.jl); include this file after it,
# after func/SQLiteQueries.jl, and with DataFrames, DelimitedFiles, Plots and Statistics loaded.

"""
    case_newwave(db_path, resp_dir, case_id, JP, ref; Fref, fₛ, resp_col = 8)

The NewWave of a case (`HyperGroupsResponse.newwave`, from `ref = read_long_ref(…)`): writes
`<resp_dir>/NewWave.Elev` (the input of its OpenFAST run, as before: time shifted to start at
0, elevation), reads the response from `<resp_dir>/outD_NewWave` if that run is newer than the
`.Elev` file, and writes the row of `newwave` in `db_path`. The `.Elev` file is rewritten only
when its profile changes (it changed on 2026-12-14 with the JONSWAP reference and Nwaves from
the long runs): an older `outD_NewWave` is then not used (response stored as NULL) until
OpenFAST is run again. Returns the row as `read_newwave` gives it.
"""
function case_newwave(db_path, resp_dir, case_id, JP, ref; Fref, fₛ, resp_col = 8)
    nw = newwave(JP; Nr = ref.Nr, Lr = ref.Lr, fₛ = fₛ)
    elev = [nw.t .+ nw.t[end] nw.η]
    elev_path = joinpath(resp_dir, "NewWave.Elev")
    if !isfile(elev_path) || (E = readdlm(elev_path); size(E) != size(elev) || maximum(abs.(E .- elev)) > 1e-9)
        isfile(elev_path) && @warn "$(case_id): NewWave.Elev rewritten (new NewWave); run OpenFAST on it again"
        mkpath(resp_dir)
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
    case_set_responses(db_path, dir, set, case_id, JP; Fref, resp_col = 8, iskip = 0)

Reads the OpenFAST outputs of `set` in `dir` (`set_files`), computes their responses
(`set_responses`) and writes them to the table pair of the set in `db_path`, replacing the
earlier rows. The generated sets are keyed by `(case_id, dhg_id)` with `dhg_id` the file number;
the reconstructions by their event, through `<dir>/EVmap.txt` (`gather_outD`), whose global ids
must be the file numbers. Returns `(nln, lin, files)`.
"""
function case_set_responses(db_path, dir, set, case_id, JP; Fref, resp_col = 8, iskip = 0)
    files = set_files(dir, set)
    N = length(files)
    nln, lin = set_responses(files, JP; Fref = Fref, resp_col = resp_col, iskip = iskip)
    if SET_INFO[set].keyed === :generated
        keys = DataFrame(case_id = fill(String(case_id), N), dhg_id = 1:N)
    else
        ev = DataFrame(WAVEGEM.read_evmap(joinpath(dir, "EVmap.txt")))
        nrow(ev) == N && ev.global_id == 1:N ||
            error("EVmap.txt of $(dir) does not list the $(N) output files in order")
        keys = ev[:, [:run_id, :local_id]]
    end
    nln, lin = hcat(keys, nln), hcat(keys, lin)
    add_hgresp(db_path, "$(set)_nln_resp", nln; clear = true)
    add_hgresp(db_path, "$(set)_lin_resp", lin; clear = true)
    return nln, lin, files
end

"""
    write_set_stats(post_db, case_info, st, ref; Fref, long = nothing, g = 9.81)

Writes the statistics of one set and case (`st` from `set_stats`) to the summary database
`post_db` (`init_dhgs_post_db`): the GEV of the set and of its post-hoc screened part (the row
is deleted if there are too few trains above the threshold), the GEV of the long runs (`long`
from `long_gev`, calibration only), the power law, the breaking counts and the reference sea
state of the long runs. `case_info = (case_no, case_id)`. Values rounded to 3 decimals.
"""
function write_set_stats(post_db, case_info, st, ref; Fref, long = nothing, g = 9.81)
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
    long === nothing || add_GEV_pars(post_db, "GEV_long_Fi_norm", case_info, gevrow(long))
    c, b = st.counts, st.breaking
    add_E1_power_law(post_db, case_info, r3(st.a), r3(st.b), r3(st.Ethr), r3(st.Fthr),
                     c.gt_E1_99th, c.false_pos, c.false_neg, c.gt_F99th)
    add_breaking(post_db, case_info, b.SB_Smax, b.PB_Smax, b.SB_wdot, b.PB_wdot)
    add_long_stats(post_db, case_info, Float64(ref.Hs), Float64(ref.Tp),
                   r3(ref.Hs/ref.Tp^2 * 2π/g), r3(st.Fthr), Float64(Fref))
    return nothing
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

One summary of a set in the REPL: counts against the threshold, power law, GEV quantiles.
"""
function print_set_summary(case_id, set, st)
    c = st.counts
    println("$(case_id) $(set): $(st.N) trains; F̅ⁱ₉₉ₜₕ = $(round(st.Fthr, digits=3)): ",
            "$(c.gt_F99th) above; F̅ⁱ = $(round(st.a, digits=3))·E̅₁^$(round(st.b, digits=3)), ",
            "E̅₉₉ₜₕ = $(round(st.Ethr, digits=3)): $(c.gt_E1_99th) above, $(c.false_pos) false pos., ",
            "$(c.false_neg) false neg., $(c.qualified) also Sₘₐₓ ≤ 0.5; GEV Q₂ = $(round(st.gev.quants[1], digits=3))")
end
