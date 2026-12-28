# paper_figs.jl
# Shared by the paper-figure scripts (PaperFigsPartI.jl, PaperFigsPartII.jl): the cases and paths,
# the output of a figure (.tex, .pdf, source.txt), and the per-case panels and boxplots drawn
# alike in both papers. Include it in the module of the script, after its packages and
# func/SQLiteQueries.jl. The script defines, before calling anything here:
#   SCRIPT           its path from the repo root, for the provenance
#   STAGE            the staging folder of its figures
#   PAPER_PGF_SETUP  the paper's pgf_setup.tex (read only; copied into STAGE for the builds)
#   COLOURS          name = (R, G, B): the colours pf<name> of its figures
#   TP_TINTS         the three colours of the Tₚ-group shading (8, 10, 12 s)

#############################################################################################
# Cases, paths and sizes
const ROOT = pwd()
const LIB = joinpath(ROOT, "library", "SE")

const FOWT_MDL = "1_OC4Semi"
const DEPTH = "d100m"
const CET_LABEL = "MaxFair"
# Paper case number => code and label (figures.md: cases 1–7)
const CASES = Dict(1 => ("LAE", "Hs5_Tp8"), 2 => ("LAF", "Hs6_Tp8"), 3 => ("LCF", "Hs6_Tp10"),
                   4 => ("LCG", "Hs7_Tp10"), 5 => ("LCH", "Hs8_Tp10"), 6 => ("LEG", "Hs7_Tp12"),
                   7 => ("LEH", "Hs8_Tp12"))

const COLW = 360.0       # [pt] \columnwidth = \textwidth of elsarticle preprint 11pt
const AXW = 318.0        # [pt] axis width of full-width figures (y labels and ticks take ≈ 42 pt)
const TP_OPACITY = 0.13
const BOX_FILL = 45   # [%] colour of a box in its fill (the rest white); its lines are of the full colour
const SHADE = "black!7"   # outside [t_lb, t_ub]

#############################################################################################
# Paths and provenance
case_dir(c) = joinpath(LIB, CASES[c][1], DEPTH, "0")
fowt_dir(c) = joinpath(case_dir(c), FOWT_MDL)

function git_info()
    commit = readchomp(Cmd(`git rev-parse --short HEAD`; dir = ROOT))
    st = readchomp(Cmd(`git status --porcelain --untracked-files=no`; dir = ROOT))
    return (commit = commit, dirty = isempty(st) ? String[] : split(st, '\n'))
end

"""
    write_source(dir, name; figure, inputs, subject, notes, files)

`source.txt` of a staged figure: the figure, the script, the case/event, the inputs read and
the WAVEGEM commit (with any uncommitted tracked files), for a line in the paper's changelog.
`files`: the files of the figure (a table has no `.pdf`).
"""
function write_source(dir, name; figure, inputs, subject, notes = String[], files = "$(name).pdf, $(name).tex")
    g = git_info()
    open(joinpath(dir, "source.txt"), "w") do io
        println(io, "Figure:  $(figure)")
        println(io, "Files:   $(files) (staging: $(relpath(dir, ROOT)))")
        println(io, "Script:  $(SCRIPT) ($(name))")
        println(io, "Subject: $(subject)")
        println(io, "WAVEGEM: $(g.commit)", isempty(g.dirty) ? "" : " (uncommitted tracked changes, below)")
        println(io, "Made:    $(Dates.format(now(), "yyyy-mm-dd HH:MM"))")
        println(io, "Inputs:")
        foreach(p -> println(io, "  ", relpath(p, ROOT)), unique(inputs))
        isempty(notes) || (println(io, "Notes:"); foreach(n -> println(io, "  ", n), notes))
        isempty(g.dirty) || (println(io, "Uncommitted tracked files:"); foreach(l -> println(io, "  ", l), g.dirty))
    end
end

#############################################################################################
# PGFPlots output
rgb(c) = "{RGB}{$(c[1]),$(c[2]),$(c[3])}"
# Each definition line ends with % so that no space enters the paragraph before the tikzpicture
# (a space per line would widen the figure)
colour_defs() = join(("\\definecolor{pf$(k)}$(rgb(v))%" for (k, v) ∈ pairs(COLOURS)), "\n")

"""
    build(dir, name, tp; defs = "")

Write `<name>.tex` (colour definitions, `defs` and the tikzpicture, to `\\input` in the paper)
and compile `<name>.pdf` with the paper's preamble in a standalone wrapper (lualatex).
"""
function build(dir, name, tp; defs = "")
    mkpath(dir)
    setup = joinpath(STAGE, "pgf_setup.tex")
    isfile(setup) || cp(PAPER_PGF_SETUP, setup)
    open(joinpath(dir, "$(name).tex"), "w") do io
        println(io, "% $(name): $(SCRIPT) (WAVEGEM $(git_info().commit))")
        println(io, colour_defs())
        isempty(defs) || println(io, defs)
        PGFPlotsX.print_tex(io, tp)
    end
    wrap = "_build_$(name)"
    open(joinpath(dir, "$(wrap).tex"), "w") do io
        print(io, """
        \\documentclass[11pt]{standalone}
        \\usepackage[T1]{fontenc}
        \\usepackage{amssymb}
        \\usepackage{amsmath}
        \\usepackage{pgfplots}
        \\pgfplotsset{compat=newest}
        \\input{../pgf_setup.tex}
        \\begin{document}
        \\input{$(name).tex}
        \\end{document}
        """)
    end
    run(pipeline(Cmd(`lualatex -interaction=nonstopmode -halt-on-error $(wrap).tex`; dir = dir),
                 stdout = devnull))
    mv(joinpath(dir, "$(wrap).pdf"), joinpath(dir, "$(name).pdf"); force = true)
    for ext ∈ (".tex", ".aux", ".log")
        rm(joinpath(dir, wrap * ext); force = true)
    end
    println("Written $(joinpath(dir, name)).{tex,pdf}")
end

# Vertical line and label helpers (axis coordinates; drawn as plots so the order is kept)
vline(x, y0, y1, style) = "\\addplot[$(style), forget plot] coordinates {($(x),$(y0)) ($(x),$(y1))};"
shade(x0, x1, y0, y1) = "\\addplot[fill=$(SHADE), draw=none, forget plot] coordinates " *
                        "{($(x0),$(y0)) ($(x1),$(y0)) ($(x1),$(y1)) ($(x0),$(y1))} -- cycle;"

# Options shared by the stacked panels of a full-width figure
panel_opts(h) = @pgf { width = "$(AXW)pt", height = "$(h)pt", scale_only_axis, axis_on_top,
                       tick_label_style = { font = raw"\small" } }
const LEGEND_STYLE = @pgf { font = raw"\small", draw = "none", fill = "white", fill_opacity = 0.8, text_opacity = 1 }

# Rows of an SQL query as a DataFrame
function sql(path, query, pars = ())
    db = SQLite.DB(path)
    df = DBInterface.execute(db, query, pars) |> DataFrame
    close(db)
    return df
end

#############################################################################################
# Per-case panels (Figs 5, 6 and the boxplots): cases 1–7 on the x axis, the groups of the same
# nominal Tₚ shaded
const TP_GROUPS = ((8, 1:2), (10, 3:5), (12, 6:7))   # nominal Tₚ [s] => cases
const POOLED_DB = joinpath(LIB, "TotStats", FOWT_MDL, "AggregateCleanDBs", "P1", "CleanDsets.db")
const N_EVENTS = 950   # events of the datasets (before conditioning), 7 cases

# Tints of the Tₚ groups (red, gold, blue); "All" stays white
function group_shade!(ax, y0, y1)
    for (k, col) ∈ enumerate(TP_TINTS)
        r = TP_GROUPS[k][2]
        push!(ax, "\\addplot[fill=$(col), fill opacity=$(TP_OPACITY), draw=none, forget plot] coordinates " *
                  "{($(first(r) - 0.5),$(y0)) ($(last(r) + 0.5),$(y0)) ($(last(r) + 0.5),$(y1)) ($(first(r) - 0.5),$(y1))} -- cycle;")
    end
end

"""
    box_stats(x)

Median, quartiles, whiskers (the furthest data within 1.5 IQR of the quartiles) and outliers of `x`.
"""
function box_stats(x)
    q1, q2, q3 = quantile(x, (0.25, 0.5, 0.75))
    lo, hi = q1 - 1.5*(q3 - q1), q3 + 1.5*(q3 - q1)
    in_ = filter(v -> lo ≤ v ≤ hi, x)
    return (; q1, q2, q3, w1 = minimum(in_), w2 = maximum(in_), out = filter(v -> v < lo || v > hi, x), n = length(x))
end

# One box at x₀ of half-width hw (lines `colour`, box filled with `fill`), outliers as small dots
function box!(ax, b, x₀; hw = 0.3, colour = "pfbox", fill = "pfbox!$(BOX_FILL)")
    seg(x1, y1, x2, y2, w) = "\\addplot[$(colour), $(w), forget plot] coordinates {($(x1),$(y1)) ($(x2),$(y2))};"
    l, r = x₀ - hw, x₀ + hw
    push!(ax, seg(x₀, b.w1, x₀, b.q1, "semithick"), seg(x₀, b.q3, x₀, b.w2, "semithick"),
              seg(x₀ - hw/2, b.w1, x₀ + hw/2, b.w1, "semithick"), seg(x₀ - hw/2, b.w2, x₀ + hw/2, b.w2, "semithick"),
              "\\addplot[draw=$(colour), fill=$(fill), semithick, forget plot] coordinates {($(l),$(b.q1)) ($(r),$(b.q1)) ($(r),$(b.q3)) ($(l),$(b.q3))} -- cycle;",
              seg(l, b.q2, r, b.q2, "very thick"))
    isempty(b.out) || push!(ax, "\\addplot[only marks, mark=*, mark size=0.6pt, $(colour), forget plot] coordinates {$(join(("($(x₀),$(v))" for v ∈ b.out), " "))};")
end
const BOX_TICKS = @pgf { xmin = 0.5, xmax = 8.5, xtick = "{1,2,...,8}", xticklabels = "{1,2,3,4,5,6,7,All}", xlabel = "Case" }
# The same without "All"
const CASE_TICKS = @pgf { xmin = 0.5, xmax = 7.5, xtick = "{1,2,...,7}", xlabel = "Case" }

const PAIR_H = 135.0   # [pt] axis height of the pairs
"""
    pair_axis(name, w, y0, y1, ylab; at = nothing, gap = 0, ticks = BOX_TICKS)

Axis `name` of a boxplot pair (cases 1–7 and All, or cases 1–7 with `ticks = CASE_TICKS`; Tₚ groups
shaded), `w` [pt] wide; to the right of axis `at` by `gap` [pt] if given.
"""
function pair_axis(name, w, y0, y1, ylab; at = nothing, gap = 0, ticks = BOX_TICKS)
    ax = @pgf Axis(merge(ticks, { name = name, width = "$(w)pt", height = "$(PAIR_H)pt", scale_only_axis, axis_on_top,
                     tick_label_style = { font = raw"\footnotesize" }, label_style = { font = raw"\small" },
                     ymin = y0, ymax = y1, ylabel = ylab }))
    isnothing(at) || (ax["at"] = "{($(at).south east)}"; ax["anchor"] = "south west"; ax["xshift"] = "$(gap)pt")
    group_shade!(ax, y0, y1)
    return ax
end

#############################################################################################
# Threshold and CWE peaks of a case
"""
    case_tensions(c)

Threshold and CWE peaks of case `c` in F̅ⁱ = F/Fᵢʳᵉᶠ − 1: `u` from `ext_resp_stats` of
`OFastResp_<case>.db`, ϵ_ss of the JONSWAP fitted to `Wave1Elev1` (`eps_ss` of `inp_sea_state`),
and `x`, the peaks of the events of the pooled datasets (`Fmoor` of `CleanDsets.db`, every row).
Checked: each peak against `resp_extremes` by run and event, `u` and the number of events
against `GPD_Distros` of `ERGEEsStats_<case>.db`, the detected CWEs against `Ncwe`.
"""
function case_tensions(c)
    code, label = CASES[c]
    ofr_path = joinpath(fowt_dir(c), "OFastResp_$(label).db")
    st_path = joinpath(fowt_dir(c), "StatsERGEEs", "P1", "ERGEEsStats_$(label).db")
    function q(path, sql, pars = ())
        db = SQLite.DB(path)
        df = DBInterface.execute(db, sql, pars) |> DataFrame
        close(db)
        return df
    end
    e = only(eachrow(q(ofr_path, "SELECT threshold, Ncwe FROM ext_resp_stats WHERE CET = ?", (CET_LABEL,))))
    F_ref = only(q(ofr_path, "SELECT DISTINCT init_ref FROM thres_peaks_dist WHERE CET = ?", (CET_LABEL,)).init_ref)
    ϵ = only(q(ofr_path, "SELECT eps_ss FROM inp_sea_state WHERE source = 'Wave1Elev1'").eps_ss)
    ext = q(ofr_path, "SELECT run_id, cwe_id AS local_id, value FROM resp_extremes WHERE CET = ?", (CET_LABEL,))
    ds = q(POOLED_DB, "SELECT run_id, local_id, Fi_norm FROM Fmoor WHERE case_id = ?", (code,))
    g = only(eachrow(q(st_path, "SELECT u, n FROM GPD_Distros WHERE variable = 'Fi_moor'")))

    u = e.threshold/F_ref - 1
    j = innerjoin(ds, ext, on = [:run_id, :local_id])
    (nrow(j) == nrow(ds) == g.n && nrow(ext) == e.Ncwe && isapprox(u, g.u; atol = 1e-9) &&
     maximum(abs.(j.Fi_norm .- (j.value ./ F_ref .- 1))) < 1e-9 && minimum(j.Fi_norm) ≥ u - 1e-9) ||
        error("Case $(c) ($(code)): the CWE peaks or the threshold differ between CleanDsets, OFastResp and GPD_Distros")
    return (; u, ϵ, x = Float64.(ds.Fi_norm), Ncwe = e.Ncwe, F_thr = e.threshold, F_ref, inputs = [ofr_path, st_path, POOLED_DB])
end

#############################################################################################
# Fits of the peak tensions: long runs and sets of trains
"""
    cwe_gpd(c, F_ref)

The CWE peaks of case `c` in F̅ⁱ = F/Fᵢʳᵉᶠ − 1 (`resp_extremes` of `OFastResp_<case>.db`, all
runs, the events of the pooled datasets `CleanDsets.db`: the long-run reference; 950 of the 961 detected) and their GPD over u = F̅ⁱ₉₉ₜₕ as stored (`GPD_Distros` of
`StatsERGEEs/P1/ERGEEsStats_<case>.db`: σ, ξ by maximum likelihood, u fixed; `BatchStatsERGEEs`).
Checked: n and u against the stored row, every peak ≥ u, the stored 99 % quantile.
"""
function cwe_gpd(c, F_ref)
    code, label = CASES[c]
    ofr_path = joinpath(fowt_dir(c), "OFastResp_$(label).db")
    st_path = joinpath(fowt_dir(c), "StatsERGEEs", "P1", "ERGEEsStats_$(label).db")
    db = SQLite.DB(ofr_path)
    ext = DBInterface.execute(db, "SELECT run_id, cwe_id, value FROM resp_extremes WHERE CET = ?", (CET_LABEL,)) |> DataFrame
    thr = only((DBInterface.execute(db, "SELECT threshold FROM ext_resp_stats WHERE CET = ?", (CET_LABEL,)) |> DataFrame).threshold)
    close(db)
    sdb = SQLite.DB(st_path)
    g = DBInterface.execute(sdb, "SELECT u, xi, sigma, p99th, NMSE, n FROM GPD_Distros WHERE variable = 'Fi_moor'") |> DataFrame
    close(sdb)
    kept = Set(zip(eachcol(sql(POOLED_DB, "SELECT run_id, local_id FROM Fmoor WHERE case_id = ?", (code,)))...))
    x = ext.value[[(e.run_id, e.cwe_id) ∈ kept for e ∈ eachrow(ext)]] ./ F_ref .- 1
    u = thr/F_ref - 1
    d = GeneralizedPareto(only(g.u), only(g.sigma), only(g.xi))
    (length(x) == length(kept) == only(g.n) && isapprox(u, only(g.u); atol = 1e-9) && minimum(x) ≥ u - 1e-9 &&
     isapprox(quantile(d, 0.99), only(g.p99th); rtol = 1e-9)) || error("CWE peaks of $(code) do not match GPD_Distros")
    return (; x, u, d, ξ = only(g.xi), σ = only(g.sigma), p99 = only(g.p99th), NMSE = only(g.NMSE), inputs = [ofr_path, st_path, POOLED_DB])
end

const POST_DIR = joinpath(LIB, "TotStats", FOWT_MDL, "PostOFastCalibration", "P1")
# Set => its table in HyperGroupsResp_<case>.db and its fits by PostOFastCalibration.jl
const SET_FITS = (p1 = ("refogws_p1_lin_resp", joinpath(POST_DIR, "ReFoGWs_P1_post.db")),
                  dhg = ("dhg_lin_resp", joinpath(POST_DIR, "DHGs_post.db")))

"""
    set_fits(c, set)

The peak tensions F̅ⁱ of the `set` (`:p1`, first-pass reconstructions; `:dhg`, DHGs) of case `c`
(`Fi_nrm` of its table in `HyperGroupsResp_<case>.db`), all trains (`x`) and those at or over
u = F̅ⁱ₉₉ₜₕ (`xu`), with the GEV of `x` and the GPD of `xu` over u, refitted with the functions of
`PostOFastCalibration.jl` (`gev_summary`, `gpd_summary` of `HyperGroupsResponse.jl`, which the script
includes). Checked: every stored value of both fits in the database of the set (3 decimals; tables
`GEV_DHGs_Fi_norm`, `GPD_DHGs_F99_Fi_norm`: "DHGs" in the names is the set of that database), and
`Fi_nrm` against `F_max`. `sv`, `sp`, `sl`: the stored rows of the GEV, the GPD and the long-run GPD
(`GPD_long_Fi_norm`).
"""
function set_fits(c, set)
    code, label = CASES[c]
    table, post = SET_FITS[set]
    hgr = joinpath(fowt_dir(c), "HyperGroupsResponse", "HyperGroupsResp_$(label).db")
    ofr = joinpath(fowt_dir(c), "OFastResp_$(label).db")
    d = sql(hgr, "SELECT F_max, Fi_nrm FROM $(table)")
    F_ref = only(sql(ofr, "SELECT DISTINCT init_ref FROM thres_peaks_dist WHERE CET = ?", (CET_LABEL,)).init_ref)
    u = only(sql(ofr, "SELECT threshold FROM ext_resp_stats WHERE CET = ?", (CET_LABEL,)).threshold)/F_ref - 1
    x = Float64.(d.Fi_nrm)
    maximum(abs.(d.F_max ./ F_ref .- 1 .- x)) < 1e-9 || error("Case $(c) ($(code)): Fi_nrm does not follow from F_max")
    xu = filter(≥(u), x)
    gev, gpd = HyperGroupsResponse.gev_summary(x), HyperGroupsResponse.gpd_summary(xu, u)
    row(t) = only(eachrow(sql(post, "SELECT * FROM $(t) WHERE case_id = ?", (code,))))
    sv, sp, sl = row("GEV_DHGs_Fi_norm"), row("GPD_DHGs_F99_Fi_norm"), row("GPD_long_Fi_norm")
    same(fit, r, third) = all(isapprox.(round.((fit.pars..., fit.quants..., fit.metrics...); digits = 3),
                              (r.xi, r.sigma, third, r.Q2, r.Q1st, r.Q99th, r.NMSE, r.AIC, r.BIC, r.KS_stat); atol = 1e-9))
    (same(gev, sv, sv.mu) && same(gpd, sp, sp.u) && length(xu) == sp.n && sl.u == sp.u) ||
        error("Case $(c) ($(code)): the fits differ from $(basename(post))")
    return (; x, xu, u, F_ref, gev, gpd, sv, sp, sl, inputs = [hgr, ofr, post])
end
