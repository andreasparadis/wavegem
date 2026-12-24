module PaperFigsPartII
# Figures of the Part II paper (WaveGEn), as specified in the paper repo's
# Part_II/claude_context/figures.md. Read-only on the library databases; writes only to the
# staging folder library/paper_figures/Part_II/<fig>/: the figure as an \input-able PGFPlots
# .tex (colour definitions + tikzpicture), its .pdf compiled with the paper's preamble
# (elsarticle preprint 11pt: T1 Computer Modern, pgfplots compat=newest, pgf_setup.tex), and
# source.txt (inputs, event/case, WAVEGEM commit) for the paper's changelog.txt.
#
# Run from the repo root: `julia --project=.`, then `include("src/PaperFigsPartII.jl")`.
# Select the figures with `RUN` below. Data: FOWT 1 (1_OC4Semi), d100m, calibration cases,
# CET MaxFair. Cases are labelled 1–7 in the paper (LAE … LEH).

using SQLite, DBInterface, DataFrames
using DSP, FFTW, Statistics, Printf, Dates, DelimitedFiles
using Distributions
using PGFPlotsX
import Plots: plot     # instant_freq (event_proc.jl) builds a quick-look plot it does not return
using LaTeXStrings
import ColorSchemes

include("func/SQLiteQueries.jl")   # read_lin_elev, read_cwe_band, read_extremes, read_decomp_elev, read_gees_dim
include("func/event_proc.jl")      # instant_freq, cwe_bounds, in_freq_band (as Events.jl)
include("func/cet.jl")             # cet_response, resp_reference, resp_normalise (as BatchPostOFast.jl)
include("func/text_process.jl")    # parse_fxw (outD_, as BatchPostOFast.jl)
include("ReEvent.jl")              # the FWGs and reconstructions as BatchReEvent.jl builds them
import .ReEvent                    # (also peaks_max_ext, as BatchPostOFast.jl uses it)

#############################################################################################
# Settings
const RUN = (:fig04,)   # figures to make, e.g. (:fig02, :fig07, :fig08, :fig04)
const REREAD_RECORDS = false   # Fig. 4a: read the OpenFAST records again instead of the cached peaks

const ROOT = pwd()
isfile(joinpath(ROOT, "src", "PaperFigsPartII.jl")) ||
    error("Run from the WAVEGEM repo root (pwd() = $(ROOT))")
const LIB = joinpath(ROOT, "library", "SE")
const STAGE = joinpath(ROOT, "library", "paper_figures", "Part_II")
# The paper's PGFPlots set-up (read only; copied into STAGE for the builds)
const PAPER_PGF_SETUP = "/run/media/data_storage/ONISILOS/WAVEGEM/DISSEMINATION/Marine_Structures/dhg_papers_git/Part_II/figures/pgf_setup.tex"

const FOWT_MDL = "1_OC4Semi"
const DEPTH = "d100m"
const CET_LABEL = "MaxFair"
# Paper case number => code and label (figures.md: cases 1–7)
const CASES = Dict(1 => ("LAE", "Hs5_Tp8"), 2 => ("LAF", "Hs6_Tp8"), 3 => ("LCF", "Hs6_Tp10"),
                   4 => ("LCG", "Hs7_Tp10"), 5 => ("LCH", "Hs8_Tp10"), 6 => ("LEG", "Hs7_Tp12"),
                   7 => ("LEH", "Hs8_Tp12"))
const EVENT = (case = 6, run = 15, id = 2)   # example event of Figs 2, 7, 8 (EV_15_2, LEG)
const FS = 8.0   # [Hz] sampling frequency of the hyper-group records (WAVEGEM.fₛ, BatchReEvent.jl)

const COLW = 360.0       # [pt] \columnwidth = \textwidth of elsarticle preprint 11pt
const AXW = 318.0        # [pt] axis width of full-width figures (y labels and ticks take ≈ 42 pt)

# Colours (provisional: the author adjusts them here). RGB 0–255.
const COLOURS = (
    eta   = (31, 73, 125),    # η₁
    env   = (192, 80, 77),    # u
    omega = (31, 73, 125),    # ω_𝓗/ω̄
    bound = (0, 140, 70),     # t_lb, t_ub: green dashed
    peak  = (128, 50, 160),   # response peak: purple dash-dot
    band  = (110, 110, 110),  # band limits 0 and 2
    rec   = (221, 132, 32),   # two-pass reconstruction η_r, G (Fig. 8)
    rp1   = (160, 40, 40),    # first-pass reconstruction η_r,P1, G_P1 (Fig. 8, dashed)
)
const PHASE_MASK = 0.05   # Fig. 8 phase spectra: bins below this fraction of the curve's peak magnitude masked
const SHADE = "black!7"   # outside [t_lb, t_ub]
const GEE_CMAP = ColorSchemes.darkrainbow   # one colour per GEE (in time order), none repeated
const GEE_OPACITY = 0.85                    # GEEs of Fig. 7 top, slightly reduced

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
    write_source(dir, name; figure, inputs, subject, notes)

`source.txt` of a staged figure: the figure, the script, the case/event, the inputs read and
the WAVEGEM commit (with any uncommitted tracked files), for a line in the paper's changelog.
"""
function write_source(dir, name; figure, inputs, subject, notes = String[])
    g = git_info()
    open(joinpath(dir, "source.txt"), "w") do io
        println(io, "Figure:  $(figure)")
        println(io, "Files:   $(name).pdf, $(name).tex (staging: $(relpath(dir, ROOT)))")
        println(io, "Script:  src/PaperFigsPartII.jl ($(name))")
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
        println(io, "% $(name): src/PaperFigsPartII.jl (WAVEGEM $(git_info().commit))")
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
const BOUND_STYLE = "pfbound, dashed, thick"
const PEAK_STYLE = "pfpeak, dashdotted, thick"

# The notation of Figs 2, 7, 8, drawn alike: the area outside [t_lb, t_ub] shaded (push before
# the curves), the bounds and the peak (after the curves), their labels above the axis (top
# panel only; the axis needs `clip = false`).
function band_shade!(ax, E, y0, y1)
    push!(ax, shade(E.t[1], E.t_lb, y0, y1), shade(E.t_ub, E.t[end], y0, y1))
end
function event_marks!(ax, E, y0, y1; labels = false)
    push!(ax, vline(E.t_lb, y0, y1, BOUND_STYLE), vline(E.t_ub, y0, y1, BOUND_STYLE), vline(0.0, y0, y1, PEAK_STYLE))
    if labels
        lab(x, s, c) = "\\node[anchor=south, inner sep=2pt, font=\\small, text=$(c)] at (axis cs:$(x),$(y1)) {$(s)};"
        push!(ax, lab(E.t_lb, raw"$t_{lb}$", "pfbound"), lab(E.t_ub, raw"$t_{ub}$", "pfbound"), lab(0.0, "peak", "pfpeak"))
    end
end
# Options shared by the stacked panels of a full-width figure
panel_opts(h) = @pgf { width = "$(AXW)pt", height = "$(h)pt", scale_only_axis, axis_on_top,
                       tick_label_style = { font = raw"\small" } }
const LEGEND_STYLE = @pgf { font = raw"\small", draw = "none", fill = "white", fill_opacity = 0.8, text_opacity = 1 }
event_subject(ev, E) = "case $(ev.case) ($(E.code), $(E.label)), EV_$(ev.run)_$(ev.id), FOWT $(FOWT_MDL), $(DEPTH), CET $(CET_LABEL)"

#############################################################################################
# Example event: the stored window and band (CWEs DB), the response peak (OFastResp DB) and
# the full 1st-order record of the run (decomposition DB), on t = 0 at the response peak.
"""
    example_event(ev)

Data of the example event `ev = (case, run, id)`: the stored window `t`, `η` (η₁) and band
`t_lb`, `t_ub` of `CWEs_<case>.db`; the response peak (`resp_extremes`); and, from the whole
1st-order record of the run (`Decomp_<case>.db`, as `Events.jl`), the envelope `u`, ω_𝓗 and its
record mean `ω̄` on the window, with the band recomputed (`cwe_bounds`) and checked against the
stored one. Also the limit that stops each bound (`:upper` for ω_𝓗 > 2ω̄, `:lower` for ω_𝓗 < 0).
"""
function example_event(ev)
    code, label = CASES[ev.case]
    cwe_path = joinpath(fowt_dir(ev.case), "CWEs", "CWEs_$(label).db")
    ofr_path = joinpath(fowt_dir(ev.case), "OFastResp_$(label).db")
    dec_path = joinpath(case_dir(ev.case), "Decomp_$(label).db")

    db = SQLite.DB(cwe_path)
    t, η = read_lin_elev(SQLite.Stmt(db, "SELECT time, lin AS elev FROM time_histories WHERE CET = ? AND run_id = ? AND local_id = ?"),
                         CET_LABEL, ev.run, ev.id)
    t_lb, t_ub = read_cwe_band(SQLite.Stmt(db, "SELECT t_lb, t_ub FROM time_histories WHERE CET = ? AND run_id = ? AND local_id = ?"),
                               CET_LABEL, ev.run, ev.id)
    close(db)
    ext = read_extremes(ofr_path, CET_LABEL, ev.run)
    k = findfirst(==(ev.id), ext.cwe_id)
    tpk, Fpk = ext.t[k], ext.value[k]

    ddb = SQLite.DB(dec_path)
    dec = read_decomp_elev(ddb, ev.run; cols = ("time", "lin"))
    close(ddb)
    tOG, x = Float64.(dec.time), Float64.(dec.lin)
    dt = tOG[2] - tOG[1]
    uᴴ, _, ωᴴ, _, ω̄ = instant_freq(x, tOG)
    lb, ub = cwe_bounds(ωᴴ, ω̄, Int(tpk/dt + 1))
    isapprox(tOG[lb] - tpk, t_lb; atol = dt/2) && isapprox(tOG[ub] - tpk, t_ub; atol = dt/2) ||
        error("Recomputed band $(tOG[lb]-tpk) … $(tOG[ub]-tpk) s differs from the stored $(t_lb) … $(t_ub) s")
    lim(w) = w/ω̄ < 0 ? :lower : :upper
    # The stored window on the record
    i₁ = round(Int, (t[1] + tpk)/dt) + 1
    iw = i₁:(i₁ + length(t) - 1)
    maximum(abs.(x[iw] .- η)) < 1e-6 || error("Stored window does not match the decomposition record")

    return (; t = collect(Float64, t), η = collect(Float64, η), t_lb, t_ub, tpk, Fpk,
            u = uᴴ[iw], ωᴴ = ωᴴ[iw], ω̄, lim_lb = lim(ωᴴ[lb-1]), lim_ub = lim(ωᴴ[ub+1]),
            code, label, inputs = [cwe_path, ofr_path, dec_path])
end

#############################################################################################
# Fig. 2 (fig:DTev): η₁ with its envelope u (top), ω_𝓗/ω̄ with the band limits 0 and 2 (bottom)
function fig02_DTev(; ev = EVENT)
    E = example_event(ev)
    t0, t1 = E.t[1], E.t[end]
    ymax_η = ceil(maximum(abs.(vcat(E.η, E.u))) * 1.15; digits = 0)
    yω = (-1.0, 3.0)
    h_top, h_bot = 120.0, 95.0   # [pt]

    top = @pgf Axis(merge(panel_opts(h_top), { name = "top", xmin = t0, xmax = t1, ymin = -ymax_η, ymax = ymax_η,
                      xticklabels = "\\empty", ylabel = raw"$\eta$ [m]", clip = false,
                      legend_pos = "north west", legend_columns = 2, legend_style = LEGEND_STYLE }))
    band_shade!(top, E, -ymax_η, ymax_η)
    push!(top, (@pgf Plot({ color = "pfeta", thick }, Coordinates(E.t, E.η))), LegendEntry(raw"$\eta_1(t)$"))
    push!(top, (@pgf Plot({ color = "pfenv", thick }, Coordinates(E.t, E.u))), LegendEntry(raw"$u(t)$"))
    event_marks!(top, E, -ymax_η, ymax_η; labels = true)

    bot = @pgf Axis(merge(panel_opts(h_bot), { at = "{(top.south west)}", anchor = "north west", yshift = "-6pt",
                      xmin = t0, xmax = t1, ymin = yω[1], ymax = yω[2], ytick = "{-1,0,1,2,3}",
                      xlabel = raw"$t$ [s]", ylabel = raw"$\omega_{\mathcal{H}}/\bar{\omega}$" }))
    band_shade!(bot, E, yω...)
    for y ∈ (0.0, 2.0)
        push!(bot, "\\addplot[pfband, densely dotted, forget plot] coordinates {($(t0),$(y)) ($(t1),$(y))};")
    end
    push!(bot, @pgf Plot({ color = "pfomega", thick, restrict_y_to_domain = "-2:4", unbounded_coords = "jump" },
                         Coordinates(E.t, E.ωᴴ ./ E.ω̄)))
    event_marks!(bot, E, yω...)

    tp = TikzPicture(top, bot)
    name = "fig02_DTev"
    dir = joinpath(STAGE, name)
    build(dir, name, tp)
    write_source(dir, name; figure = "Fig. 2 (fig:DTev)", inputs = E.inputs, subject = event_subject(ev, E),
        notes = [@sprintf("Band t_lb = %.3f s (%s limit), t_ub = %.3f s (%s limit), ΔT_ev = %.2f s",
                          E.t_lb, E.lim_lb, E.t_ub, E.lim_ub, E.t_ub - E.t_lb),
                 @sprintf("ω̄ = %.5f rad/s (record mean of ω_H of η₁, run %d); response peak %.1f kN at t = %.3f s of the run",
                          E.ω̄, ev.run, E.Fpk, E.tpk),
                 "u = |Hilbert(η₁)| and ω_H on the whole run, as Events.jl (not the low-passed u′); window = stored CWE window"])
    return E
end

#############################################################################################
# GEEs and FWGs of the example event, built as BatchReEvent.jl builds the reconstructions
"""
    event_gees(ev, E)

The GEEs of the example event (`gee_pars_dim` of `ERGEEs_<case>.db`) and, on the hyper-group
grid of `ReEvent.reevent_event` (`record_grid` of the stored window at `FS`), each GEE gₙ(t)
and its FWG ηₙ(t), built with ReEvent's functions as in `reevent_event`; G, G_P1 and the
reconstructions ηᵣ (all GEEs) and η_P1 (1st pass). Checked against the stored records of
`ReEvent_<case>.db` (`ReFoGWs`, `ReFoGWs_P1`). GEEs ordered by tᶜ.
"""
function event_gees(ev, E)
    erg_path = joinpath(fowt_dir(ev.case), "CWEs", CET_LABEL, "ERGEEs_$(E.label).db")
    rev_path = joinpath(fowt_dir(ev.case), "CWEs", CET_LABEL, "ReEvent_$(E.label).db")
    db = SQLite.DB(erg_path)
    gees = read_gees_dim(gees_dim_stmt(db), ev.run, ev.id)
    close(db)
    sort!(gees, :t_c)

    t = ReEvent.record_grid(E.t[1], E.t[end], FS)
    N = nrow(gees)
    g, ηₙ = zeros(length(t), N), zeros(length(t), N)
    for n ∈ 1:N
        A, tᶜ, T = gees.A[n], gees.t_c[n], gees.T[n]
        g[:, n] = ReEvent.gauss_envelope(t, A, tᶜ, T)
        FR, MAG, _ = ReEvent.one_side_asp(real(g[:, n] .* exp.(-1im * gees.omega_n[n] * t)), t)
        ηₙ[:, n], _ = ReEvent.fcsd_wg(FR, MAG, t, A, tᶜ, gees.phi_n[n])
    end
    p₁ = gees.pass .== 1
    ηᵣ, η₁ₚ = vec(sum(ηₙ; dims = 2)), vec(sum(ηₙ[:, p₁]; dims = 2))

    rdb = SQLite.DB(rev_path)
    st = read_reevent_elev(rdb, ev.run, ev.id)
    close(rdb)
    (length(st.time) == length(t) && maximum(abs.(st.time .- t)) < 1e-9) ||
        error("ReEvent record grid of EV_$(ev.run)_$(ev.id) differs from record_grid")
    tol = 1e-6 * maximum(abs.(st.ReFoGWs))
    (maximum(abs.(st.ReFoGWs .- ηᵣ)) < tol && maximum(abs.(st.ReFoGWs_P1 .- η₁ₚ)) < tol) ||
        error("The FWGs of EV_$(ev.run)_$(ev.id) do not sum to the stored ReFoGWs / ReFoGWs_P1")

    return (; gees, t, g, ηₙ, G = vec(sum(g; dims = 2)), G₁ₚ = vec(sum(g[:, p₁]; dims = 2)),
            ηᵣ, η₁ₚ, η_rs = st.event, inputs = [erg_path, rev_path])
end

# One colour per GEE from GEE_CMAP, in the order given (time order of tᶜ)
function gee_colours(N)
    cs = [get(GEE_CMAP, N == 1 ? 0.5 : (k - 1)/(N - 1)) for k ∈ 1:N]
    defs = join(("\\definecolor{pfgee$(k)}{rgb}{$(round(c.r; digits=4)),$(round(c.g; digits=4)),$(round(c.b; digits=4))}%"
                 for (k, c) ∈ enumerate(cs)), "\n")
    return ["pfgee$(k)" for k ∈ 1:N], defs
end

#############################################################################################
# Fig. 7 (fig:GEEs_FWGs): the GEEs and G(t) (top), the FWGs (bottom); 2nd pass dashed
function fig07_GEEs_FWGs(; ev = EVENT)
    E = example_event(ev)
    R = event_gees(ev, E)
    t0, t1 = E.t[1], E.t[end]
    iw = findall(x -> t0 ≤ x ≤ t1, R.t)   # the window of Fig. 2
    tw = R.t[iw]
    N = nrow(R.gees)
    col, defs = gee_colours(N)
    # Line options of GEE/FWG n: its colour, 1st pass solid, 2nd pass dashed
    sty(n; extra...) = PGFPlotsX.Options("color" => col[n], (R.gees.pass[n] == 1 ? "solid" : "dashed") => nothing,
                                         "thick" => nothing, (string(k) => v for (k, v) ∈ extra)...)
    h_top, h_bot = 110.0, 110.0
    yG = ceil(maximum(R.G[iw]) * 1.12; digits = 0)
    yη = ceil(maximum(abs.(R.ηₙ[iw, :])) * 1.2; digits = 0)

    top = @pgf Axis(merge(panel_opts(h_top), { name = "top", xmin = t0, xmax = t1, ymin = 0, ymax = yG,
                      xticklabels = "\\empty", ylabel = raw"$g_n(t)$, $G(t)$ [m]", clip = false,
                      legend_pos = "north west", legend_columns = 3, legend_style = LEGEND_STYLE }))
    band_shade!(top, E, 0, yG)
    push!(top, (@pgf Plot({ color = "black!45", line_width = "2.4pt" }, Coordinates(tw, R.G[iw]))), LegendEntry(raw"$G(t)$"))
    for n ∈ 1:N
        push!(top, Plot(sty(n; opacity = GEE_OPACITY, var"forget plot" = nothing), Coordinates(tw, R.g[iw, n])))
    end
    push!(top, raw"\addlegendimage{black, thick}", LegendEntry("1st pass"),
               raw"\addlegendimage{black, thick, dashed}", LegendEntry("2nd pass"))
    event_marks!(top, E, 0, yG; labels = true)

    bot = @pgf Axis(merge(panel_opts(h_bot), { at = "{(top.south west)}", anchor = "north west", yshift = "-6pt",
                      xmin = t0, xmax = t1, ymin = -yη, ymax = yη,
                      xlabel = raw"$t$ [s]", ylabel = raw"$\eta_n(t)$ [m]" }))
    band_shade!(bot, E, -yη, yη)
    for n ∈ 1:N
        push!(bot, Plot(sty(n), Coordinates(tw, R.ηₙ[iw, n])))
    end
    event_marks!(bot, E, -yη, yη)

    tp = TikzPicture(top, bot)
    name = "fig07_GEEs_FWGs"
    dir = joinpath(STAGE, name)
    build(dir, name, tp; defs)
    p₁ = R.gees.pass .== 1
    write_source(dir, name; figure = "Fig. 7 (fig:GEEs_FWGs)", inputs = vcat(E.inputs, R.inputs),
        subject = event_subject(ev, E),
        notes = [@sprintf("%d GEEs: %d 1st pass (solid), %d 2nd pass (dashed); colours by tᶜ (darkrainbow)",
                          N, count(p₁), count(.!p₁)),
                 "GEEs from gee_pars_dim; FWGs built with ReEvent.jl's functions on its record grid ($(FS) Hz), cropped to the stored CWE window",
                 "Checked: the FWGs sum to the stored ReFoGWs and ReFoGWs_P1 of ReEvent_$(E.label).db"])
    return R
end

#############################################################################################
# Fig. 8 helpers: u′, spectra over the window, metrics of the example event
"""
    envelope_lp(E, R, ev)

The low-passed envelope u′ of the example event as `ERGEEs.ergees_event` computes it: the
Hilbert envelope of η₁ on the analysed window (first to last up-crossing of the stored
window), low-passed at fcˡᵖ = fcut/2 (`WAVEGEM.ergees_inp`; fcut from the provenance of
`Decomp_<case>.db`). Checked: NMSE_u of G and of G_P1 against u′ over the band reproduce
`NMSE_u` and `NMSE_u_1p` of `cwe_pars` (`ERGEEs_<case>.db`). Returns `(t, u′, fcut, NMSE_u, NMSE_u_1p)`.
"""
function envelope_lp(E, R, ev)
    ddb = SQLite.DB(joinpath(case_dir(ev.case), "Decomp_$(E.label).db"))
    prov = read_decomp_provenance(ddb)
    close(ddb)
    fcut = only(prov.fcut[prov.run_id .== ev.run])
    iD = findall(diff(sign.(E.η)) .== 2)
    ta, ηa = E.t[iD[1]:iD[end]], E.η[iD[1]:iD[end]]
    dt = (ta[end] - ta[1])/(length(ta) - 1)
    uᵢ = ReEvent.inst_freq_extra(ηa, ta)[1]
    fₛ, fcˡᵖ = round(1/dt), 0.5*fcut
    u′ = ReEvent.low_pass_filter(uᵢ, fcˡᵖ, fₛ, nextpow(2, fₛ/fcˡᵖ))

    ib = findfirst(≥(E.t_lb), ta):findlast(≤(E.t_ub), ta)
    g = R.gees; p₁ = g.pass .== 1
    nmse(G) = sum((u′[ib] .- G[ib]).^2) / length(ib) / var(u′[ib])
    N_u, N_u1 = nmse(ReEvent.gauss_fun(ta, g.A, g.t_c, g.T)), nmse(ReEvent.gauss_fun(ta, g.A[p₁], g.t_c[p₁], g.T[p₁]))
    db = SQLite.DB(R.inputs[1])
    cp = DBInterface.execute(db, "SELECT NMSE_u, NMSE_u_1p FROM cwe_pars WHERE run_id = ? AND local_id = ?",
                             (ev.run, ev.id)) |> DataFrame
    close(db)
    (isapprox(N_u, cp.NMSE_u[1]; rtol = 1e-6) && isapprox(N_u1, cp.NMSE_u_1p[1]; rtol = 1e-6)) ||
        error("u′ does not reproduce NMSE_u of cwe_pars: $(N_u), $(N_u1) vs $(cp.NMSE_u[1]), $(cp.NMSE_u_1p[1])")
    return (; t = ta, u′, fcut, NMSE_u = N_u, NMSE_u_1p = N_u1)
end

"""
    window_spectrum(x, t; pad = 8)

One-sided amplitude and phase spectra of `x` over its samples `t` (uniform), zero-padded to
`pad·nextpow(2, L)` points (a finer frequency grid, no added content). Amplitude 2|X|/L as
`one_side_asp` (`norm = :signal`); phase with the time origin at t = 0, not at t[1]:
angle(X) − 2πf·t[1] (X = Σ xₙ e^{−i2πf tₙ}). Returns `(f, a, ϕ)`.
"""
function window_spectrum(x, t; pad = 8)
    L = length(x)
    dt = (t[end] - t[1])/(L - 1)
    N = pad * nextpow(2, L)
    H = fft(vcat(x, zeros(N - L)))
    K = N ÷ 2
    f = collect(0:K-1) ./ (N*dt)
    a = abs.(H[1:K]) ./ L
    a[2:end] .*= 2
    return f, a, angle.(H[1:K]) .- 2π .* f .* t[1]
end

# Unwrapped phase over the bins with a ≥ PHASE_MASK·max(a), NaN elsewhere. Each contiguous run of
# kept bins is unwrapped on its own (across a masked gap the 2π count is undetermined) and
# shifted by a multiple of 2π so that its median lies in [−π, π): the same rule for every curve.
function masked_phase(a, ϕ)
    keep = a .≥ PHASE_MASK * maximum(a)
    φ = fill(NaN, length(a))
    i = 1
    while i ≤ length(a)
        if keep[i]
            j = i
            while j < length(a) && keep[j+1]
                j += 1
            end
            s = unwrap(ϕ[i:j])
            s .-= 2π * round(median(s)/(2π))
            φ[i:j] = s
            i = j + 1
        else
            i += 1
        end
    end
    return φ
end

# Peak tensions [kN] of the event: in situ (resp_extremes), isolated CWE, two-pass and
# first-pass reconstructions (OpenFAST runs, HyperGroupsResp_<case>.db)
function event_tensions(ev, E)
    path = joinpath(fowt_dir(ev.case), "HyperGroupsResponse", "HyperGroupsResp_$(E.label).db")
    db = SQLite.DB(path)
    F(tab) = only((DBInterface.execute(db, "SELECT F_max FROM $(tab) WHERE run_id = ? AND local_id = ?",
                                       (ev.run, ev.id)) |> DataFrame).F_max)
    T = (long = E.Fpk, iso = F("cwe_iso_nln_resp"), r = F("refogws_nln_resp"), p1 = F("refogws_p1_nln_resp"))
    close(db)
    return T, path
end

#############################################################################################
# Fig. 8 (fig:recon_demo): 2 × 2. Left (time, shared axis): envelopes u′, G, G_P1 (top); η₁ –
# CWE, η_r, η_r,P1 (bottom). Right (q = ω/ωₚ, shared axis): magnitude (top) and unwrapped phase
# (bottom) spectra over the time window, t = 0 at the tension peak.
function fig08_recon_demo(; ev = EVENT)
    E = example_event(ev)
    R = event_gees(ev, E)
    U = envelope_lp(E, R, ev)
    Fpk, hgr_path = event_tensions(ev, E)
    ofr_path = E.inputs[2]
    _, Tₚ, _ = read_sea_state(ofr_path, "Wave1Elev1")

    t0, t1 = E.t[1], E.t[end]
    iw = findall(x -> t0 ≤ x ≤ t1, R.t)
    tw = R.t[iw]
    p₁ = R.gees.pass .== 1
    G, G₁ₚ = R.G[iw], R.G₁ₚ[iw]
    sig = (cwe = R.η_rs[iw], r = R.ηᵣ[iw], p1 = R.η₁ₚ[iw])   # η₁ resampled on the record grid, reconstructions

    # Spectra over the window, against q = f·Tₚ
    sp = map(x -> window_spectrum(x, tw), sig)
    q = sp.cwe[1] .* Tₚ
    φ = map(s -> masked_phase(s[2], s[3]), sp)
    a_all = vcat(sp.cwe[2], sp.r[2], sp.p1[2])
    # q range: the bins where any curve reaches 10 % of the largest magnitude, padded by 0.2
    ishow = findall(s -> s ≥ 0.10*maximum(a_all), max.(sp.cwe[2], sp.r[2], sp.p1[2]))
    qlo, qhi = max(0.0, floor(q[ishow[1]]*10)/10 - 0.2), ceil(q[ishow[end]]*10)/10 + 0.2

    # Layout: left 60 %, right 40 % of the axes' width
    h = 100.0
    GAP = 46.0                      # [pt] right panels' y labels and ticks
    WL = round(0.6*(COLW - 42 - GAP)); WR = COLW - 42 - GAP - WL
    opts(w) = @pgf { width = "$(w)pt", height = "$(h)pt", scale_only_axis, axis_on_top, tick_label_style = { font = raw"\small" } }
    ST = (cwe = "color=pfeta, thick", r = "color=pfrec, thick", p1 = "color=pfrp1, thick, dashed")

    yU = ceil(maximum(vcat(U.u′, G)) * 1.45; digits = 0)
    tl = @pgf Axis(merge(opts(WL), { name = "tl", xmin = t0, xmax = t1, ymin = 0, ymax = yU,
                    xticklabels = "\\empty", ylabel = raw"$u'$, $G$ [m]", clip = false,
                    legend_pos = "north west", legend_columns = 3, legend_style = LEGEND_STYLE }))
    band_shade!(tl, E, 0, yU)
    push!(tl, "\\addplot[$(ST.cwe)] coordinates {$(join(("($(a),$(b))" for (a, b) ∈ zip(U.t, U.u′)), " "))};", LegendEntry(raw"$u'(t)$"),
              "\\addplot[$(ST.r)] coordinates {$(join(("($(a),$(b))" for (a, b) ∈ zip(tw, G)), " "))};", LegendEntry(raw"$G(t)$"),
              "\\addplot[$(ST.p1)] coordinates {$(join(("($(a),$(b))" for (a, b) ∈ zip(tw, G₁ₚ)), " "))};", LegendEntry(raw"$G_\text{P1}(t)$"))
    event_marks!(tl, E, 0, yU; labels = true)

    yη = ceil(maximum(abs.(vcat(sig...))) * 1.45; digits = 0)
    bl = @pgf Axis(merge(opts(WL), { at = "{(tl.south west)}", anchor = "north west", yshift = "-6pt",
                    xmin = t0, xmax = t1, ymin = -yη, ymax = yη, xlabel = raw"$t$ [s]", ylabel = raw"$\eta$ [m]",
                    legend_pos = "north west", legend_columns = 3, legend_style = LEGEND_STYLE }))
    band_shade!(bl, E, -yη, yη)
    for (k, lab) ∈ zip((:cwe, :r, :p1), (raw"$\eta_1(t)$ -- CWE", raw"$\eta_r(t)$", raw"$\eta_{r,\text{P1}}(t)$"))
        push!(bl, "\\addplot[$(ST[k])] coordinates {$(join(("($(a),$(b))" for (a, b) ∈ zip(tw, sig[k])), " "))};", LegendEntry(lab))
    end
    event_marks!(bl, E, -yη, yη)

    jq = findall(x -> qlo ≤ x ≤ qhi, q)
    coords(y) = join(("($(q[j]),$(isnan(y[j]) ? "nan" : y[j]))" for j ∈ jq), " ")
    ya = ceil(maximum(a_all) * 1.12; digits = 1)
    tr = @pgf Axis(merge(opts(WR), { name = "tr", at = "{(tl.north east)}", anchor = "north west", xshift = "$(GAP)pt",
                    xmin = qlo, xmax = qhi, ymin = 0, ymax = ya, xticklabels = "\\empty", ylabel = raw"$a$ [m]" }))
    for k ∈ (:cwe, :r, :p1)
        push!(tr, "\\addplot[$(ST[k])] coordinates {$(coords(sp[k][2]))};")
    end
    # y range fitted to the phase shown (q in the axis range), ticks at multiples of π
    φmax = maximum(abs.(filter(!isnan, vcat((φ[k][jq] for k ∈ (:cwe, :r, :p1))...))))
    yφ = φmax + 0.4
    kπ = floor(Int, yφ/π)
    br = @pgf Axis(merge(opts(WR), { at = "{(tr.south west)}", anchor = "north west", yshift = "-6pt",
                    xmin = qlo, xmax = qhi, ymin = -yφ, ymax = yφ, unbounded_coords = "jump",
                    ytick = "{" * join((k*π for k ∈ -kπ:kπ), ",") * "}",
                    yticklabels = "{" * join((k == 0 ? "0" : k == 1 ? raw"$\pi$" : k == -1 ? raw"$-\pi$" : "\$$(k)\\pi\$" for k ∈ -kπ:kπ), ",") * "}",
                    xlabel = raw"$q = \omega/\omega_p$", ylabel = raw"$\varphi$ [rad]" }))
    for k ∈ (:cwe, :r, :p1)
        push!(br, "\\addplot[$(ST[k])] coordinates {$(coords(φ[k]))};")
    end

    tp = TikzPicture(tl, bl, tr, br)
    name = "fig08_recon_demo"
    dir = joinpath(STAGE, name)
    build(dir, name, tp)
    rdb = SQLite.DB(R.inputs[2])
    st = DBInterface.execute(rdb, "SELECT recon, t_NMSE, t_CS, s_NMSE, s_CS FROM recon_stats WHERE run_id = ? AND local_id = ?",
                             (ev.run, ev.id)) |> DataFrame
    close(rdb)
    m(r, c) = only(st[st.recon .== r, c])
    write_source(dir, name; figure = "Fig. 8 (fig:recon_demo)", inputs = vcat(E.inputs, R.inputs, [hgr_path]),
        subject = event_subject(ev, E),
        notes = ["Metrics for the caption (over the band [t_lb, t_ub]; recon_stats of ReEvent, cwe_pars of ERGEEs):",
                 @sprintf("  two-pass (ReFoGWs):      NMSE_u = %.3f, NMSE_t = %.3f, CS_t = %.3f, NMSE_s = %.3f, CS_s = %.3f",
                          U.NMSE_u, m("ReFoGWs", :t_NMSE), m("ReFoGWs", :t_CS), m("ReFoGWs", :s_NMSE), m("ReFoGWs", :s_CS)),
                 @sprintf("  first-pass (ReFoGWs_P1): NMSE_u = %.3f, NMSE_t = %.3f, CS_t = %.3f, NMSE_s = %.3f, CS_s = %.3f",
                          U.NMSE_u_1p, m("ReFoGWs_P1", :t_NMSE), m("ReFoGWs_P1", :t_CS), m("ReFoGWs_P1", :s_NMSE), m("ReFoGWs_P1", :s_CS)),
                 @sprintf("Peak tension [kN]: in situ %.1f; isolated CWE %.1f (%+.1f %%); two-pass %.1f (%+.1f %%); first-pass %.1f (%+.1f %%)",
                          Fpk.long, Fpk.iso, 100(Fpk.iso/Fpk.long - 1), Fpk.r, 100(Fpk.r/Fpk.long - 1), Fpk.p1, 100(Fpk.p1/Fpk.long - 1)),
                 @sprintf("GEEs: %d (%d 1st pass, %d 2nd pass). u′: ERGEEs envelope, low-pass at fcut/2 = %.4f Hz; checked against NMSE_u of cwe_pars",
                          nrow(R.gees), count(p₁), count(.!p₁), U.fcut/2),
                 @sprintf("Spectra over the plotted window (%.2f … %.2f s), zero-padded ×8; q = f·Tₚ, Tₚ = %.3f s (Wave1Elev1); phase origin t = 0 at the tension peak",
                          t0, t1, Tₚ),
                 @sprintf("Phase: bins below %.0f %% of each curve's peak magnitude masked; each contiguous run of bins unwrapped on its own and shifted by 2πk so its median lies in [−π, π)",
                          100PHASE_MASK),
                 @sprintf("q axis %.1f … %.1f: the bins where any curve reaches 10 %% of the largest magnitude, ± 0.2", qlo, qhi)])
    return (; E, R, U, sp, φ)
end

#############################################################################################
# Fig. 4 data: a) the tension peaks over rms of the case's long runs, b) the CWE peaks and the GPD
"""
    rms_peaks(c; reread = REREAD_RECORDS)

The peaks over rms of the fairlead tension of case `c`, as `BatchPostOFast.jl` takes them: per
run (the runs of `Decomp_<case>.db`) the response channel of `outD_` (`cet_response`: FAIRTEN2
for FOWT 1), its first nextpow2(T₀ˢ) clipped to mean ± 3 std; the runs joined; every maximum
above the rms (`peaks_max_ext`, `resp_reference` without demeaning) normalised as
y = F/F_rms − 1 (`resp_normalise`). The sample is cached in the figure's staging folder
(`peaks_over_rms_<case>.csv`) and read from there unless `reread`. Checked against
`thres_peaks_dist` of `OFastResp_<case>.db`: the number of peaks (`ext_resp_stats.Np_thr`), F_rms,
the empirical y₉₉ and the Weibull k, λ (all as stored, rounded to 3 decimals). Returns `(y, F_rms,
y99, weib, F_ref, inputs)`, `weib` the Weibull fitted by maximum likelihood (as `dist_fit`).
"""
function rms_peaks(c; reread = REREAD_RECORDS)
    code, label = CASES[c]
    ofr_path = joinpath(fowt_dir(c), "OFastResp_$(label).db")
    db = SQLite.DB(ofr_path)
    tp = DBInterface.execute(db, "SELECT source, Q99th_thr, threshold, init_ref, par1, par2 FROM thres_peaks_dist WHERE CET = ?", (CET_LABEL,)) |> DataFrame
    Np = only((DBInterface.execute(db, "SELECT Np_thr FROM ext_resp_stats WHERE CET = ?", (CET_LABEL,)) |> DataFrame).Np_thr)
    close(db)
    emp, wb = tp[tp.source .== "Empirical", :], tp[tp.source .== "Weibull", :]

    cache = joinpath(STAGE, "fig04_tail_model", "peaks_over_rms_$(code).csv")
    inputs = [ofr_path]
    if reread || !isfile(cache)
        ddb = SQLite.DB(joinpath(case_dir(c), "Decomp_$(label).db"))
        runs = read_decomp_provenance(ddb).run_id
        close(ddb)
        T₀ₛ = 102.388   # [s] surge natural period of FOWT 1 (WAVEGEM.FOWT_periods): the transient range
        F = Float64[]
        dt = 0.0
        for r ∈ runs
            dir = joinpath(LIB, code, DEPTH, string(r), "0", "postOFAST", FOWT_MDL)
            cont = parse_fxw(joinpath(dir, "outD_"), 5)
            heads = readdlm(joinpath(dir, "dataHdr"))
            channels = String.(filter(!isempty, strip.(string.(vec(heads[1, 2:end])))))
            col(ch) = findfirst(==(ch), channels) + 1
            x = cet_response(1, 1; FAIRTEN1 = cont[:, col("FAIRTEN1")], FAIRTEN2 = cont[:, col("FAIRTEN2")],
                             Pitch = Float64[], Heave = Float64[])
            dt = cont[2, 1] - cont[1, 1]
            iₜᵣ = Int(round(nextpow(2, T₀ₛ)/dt))
            sup = clamp.(x[1:iₜᵣ], mean(x) - 3std(x), mean(x) + 3std(x))
            append!(F, [sup; x[iₜᵣ+1:end]])
        end
        push!(inputs, joinpath(LIB, code, DEPTH, "<run 1–$(length(runs))>", "0", "postOFAST", FOWT_MDL, "outD_"))
        t = collect(range(0, step = dt, length = length(F)))
        μ, ref = resp_reference(F, false)
        Fpk, _, _ = ReEvent.peaks_max_ext(F, t, μ + ref, 0, false)
        y = resp_normalise(Fpk, μ, ref)
        mkpath(dirname(cache))
        open(cache, "w") do io
            println(io, "# Peaks over rms of FAIRTEN2, case $(code) ($(label)), runs $(first(runs))–$(last(runs)), y = F/F_rms - 1; F_rms = $(ref) kN")
            writedlm(io, y)
        end
    else
        y = vec(readdlm(cache; comments = true))
        ref = only(emp.threshold)
        push!(inputs, joinpath(LIB, code, DEPTH, "<runs of Decomp_$(label).db>", "0", "postOFAST", FOWT_MDL, "outD_"),
              cache * " (the peaks of the records above, cached)")
    end
    y99 = quantile(y, 0.99)
    weib = fit(Weibull, y)
    ok = length(y) == Np && round(ref; digits = 3) ≈ only(emp.threshold) &&
         round(y99; digits = 3) ≈ only(emp.Q99th_thr) &&
         round(weib.α; digits = 3) ≈ only(wb.par1) && round(weib.θ; digits = 3) ≈ only(wb.par2)
    ok || error("Peaks over rms of $(code) differ from OFastResp: n = $(length(y)) ($(Np)), F_rms = $(ref) ($(only(emp.threshold))), " *
                "y99 = $(y99) ($(only(emp.Q99th_thr))), k = $(weib.α) ($(only(wb.par1))), λ = $(weib.θ) ($(only(wb.par2)))")
    return (; y, F_rms = ref, y99, weib, F_ref = only(emp.init_ref), inputs)
end

"""
    cwe_gpd(c, F_ref)

The CWE peaks of case `c` in F̅ⁱ = F/Fᵢʳᵉᶠ − 1 (`resp_extremes` of `OFastResp_<case>.db`, all
runs: the long-run reference) and their GPD over u = F̅ⁱ₉₉ₜₕ as stored (`GPD_Distros` of
`StatsERGEEs/P1/ERGEEsStats_<case>.db`: σ, ξ by maximum likelihood, u fixed; `BatchStatsERGEEs`).
Checked: n and u against the stored row, every peak ≥ u, the stored 99 % quantile.
"""
function cwe_gpd(c, F_ref)
    code, label = CASES[c]
    ofr_path = joinpath(fowt_dir(c), "OFastResp_$(label).db")
    st_path = joinpath(fowt_dir(c), "StatsERGEEs", "P1", "ERGEEsStats_$(label).db")
    db = SQLite.DB(ofr_path)
    F = (DBInterface.execute(db, "SELECT value FROM resp_extremes WHERE CET = ?", (CET_LABEL,)) |> DataFrame).value
    thr = only((DBInterface.execute(db, "SELECT threshold FROM ext_resp_stats WHERE CET = ?", (CET_LABEL,)) |> DataFrame).threshold)
    close(db)
    sdb = SQLite.DB(st_path)
    g = DBInterface.execute(sdb, "SELECT u, xi, sigma, p99th, NMSE, n FROM GPD_Distros WHERE variable = 'Fi_moor'") |> DataFrame
    close(sdb)
    x = F ./ F_ref .- 1
    u = thr/F_ref - 1
    d = GeneralizedPareto(only(g.u), only(g.sigma), only(g.xi))
    (length(x) == only(g.n) && isapprox(u, only(g.u); atol = 1e-9) && minimum(x) ≥ u - 1e-9 &&
     isapprox(quantile(d, 0.99), only(g.p99th); rtol = 1e-9)) || error("CWE peaks of $(code) do not match GPD_Distros")
    return (; x, u, d, ξ = only(g.xi), σ = only(g.sigma), p99 = only(g.p99th), NMSE = only(g.NMSE), inputs = [ofr_path, st_path])
end

#############################################################################################
# Fig. 4 (fig:tail_model), case 6: a) peaks over rms with the empirical 99th percentile and the
# Weibull (description only); b) the CWE peaks in F̅ⁱ and their GPD over u. Each row: (i) histogram
# and fitted density, (ii) Q–Q, (iii) exceedance probability (log).
const FIG4_CASE = 6

# Thin a sorted sample for plotting: every point in the upper tail (exceedance ≤ ptail), every
# k-th below it
function thin_idx(n; ptail = 0.02, k = 25)
    i₀ = floor(Int, n * (1 - ptail))
    return unique(vcat(1:k:i₀, i₀:n))
end

function fig04_tail_model(; c = FIG4_CASE)
    A = rms_peaks(c)
    B = cwe_gpd(c, A.F_ref)
    code, label = CASES[c]

    W = 74.0; H = 74.0; GX = 43.0; GY = 64.0   # [pt] sub-panel axis size, horizontal and vertical gaps
    sub(w = W) = @pgf { width = "$(w)pt", height = "$(H)pt", scale_only_axis, axis_on_top,
                        tick_label_style = { font = raw"\footnotesize" }, label_style = { font = raw"\small" } }
    pts(x, y) = join(("($(a),$(b))" for (a, b) ∈ zip(x, y)), " ")
    FIT = "color=pfenv, thick"
    THR = "color=pfbound, dashed, thick"
    DAT = "color=pfeta"

    # Histogram as bars of density; edges from the data range
    function hist_plot!(ax, x, edges)
        h = [count(v -> (edges[i] ≤ v < edges[i+1]) || (i == length(edges) - 1 && v == edges[end]), x) for i ∈ 1:length(edges)-1]
        dens = h ./ (length(x) .* diff(edges))
        push!(ax, "\\addplot[ybar interval, fill=pfeta!25, draw=pfeta!70, forget plot] coordinates {$(pts(edges, vcat(dens, dens[end])))};")
        return maximum(dens)
    end

    # --- a) peaks over rms
    y = sort(A.y); n = length(y)
    ya_max = ceil(maximum(y)*10)/10
    yh_max = ceil(quantile(y, 0.999)*10)/10   # histogram up to the 99.9th percentile (the tail is in (iii))
    ea = range(0, yh_max; length = 31)
    a1 = @pgf Axis(merge(sub(), { name = "a1", xmin = 0, xmax = yh_max, ymin = 0, ylabel = raw"$f(y)$",
                       xlabel = raw"$y = F/F_\mathrm{rms} - 1$" }))
    dmax = hist_plot!(a1, y, collect(ea))
    xr = range(1e-3, ya_max; length = 300)
    push!(a1, "\\addplot[$(FIT)] coordinates {$(pts(xr, pdf.(A.weib, xr)))};")
    yfmax = max(dmax, pdf(A.weib, ea[2]/2)) * 1.08   # the histogram's first bar or the density there
    a1["ymax"] = yfmax
    push!(a1, vline(A.y99, 0, yfmax, THR))

    p = (1:n) ./ (n + 1)
    it = thin_idx(n)
    qW = quantile.(A.weib, p[it])
    a2 = @pgf Axis(merge(sub(), { name = "a2", at = "{(a1.south east)}", anchor = "south west", xshift = "$(GX)pt",
                       xmin = 0, xmax = ya_max, ymin = 0, ymax = ya_max,
                       xlabel = raw"$Q_\mathrm{W}(p)$", ylabel = raw"$\hat{Q}(p)$" }))
    push!(a2, "\\addplot[black!50, densely dashed, forget plot] coordinates {(0,0) ($(ya_max),$(ya_max))};")
    push!(a2, "\\addplot[only marks, mark=*, mark size=0.6pt, $(DAT)] coordinates {$(pts(qW, y[it]))};")
    push!(a2, vline(A.y99, 0, ya_max, THR))

    S = 1 .- p
    a3 = @pgf Axis(merge(sub(), { name = "a3", at = "{(a2.south east)}", anchor = "south west", xshift = "$(GX)pt",
                       ymode = "log", xmin = 0, xmax = ya_max, ymin = 1/(2n), ymax = 1,
                       xlabel = raw"$y$", ylabel = raw"$P_\mathrm{exc}$" }))
    push!(a3, "\\addplot[only marks, mark=*, mark size=0.6pt, $(DAT)] coordinates {$(pts(y[it], S[it]))};")
    push!(a3, "\\addplot[$(FIT)] coordinates {$(pts(xr, ccdf.(A.weib, xr)))};")
    push!(a3, vline(A.y99, 1/(2n), 1, THR))
    push!(a3, "\\addplot[black!50, densely dotted, forget plot] coordinates {(0,0.01) ($(ya_max),0.01)};")
    info_a = @sprintf("Peaks over rms: \$n = %d\$; empirical \$y_{99} = %.3f\$ (dashed); Weibull \$k = %.3f\$, \$\\lambda = %.3f\$, \$y_{99} = %.3f\$",
                      n, A.y99, A.weib.α, A.weib.θ, quantile(A.weib, 0.99))

    # --- b) CWE peaks over u, GPD
    x = sort(B.x); m = length(x)
    xb_max = ceil(max(maximum(x), B.p99)*10)/10 + 0.1
    eb = range(B.u, maximum(x); length = 15)
    b1 = @pgf Axis(merge(sub(), { name = "b1", at = "{(a1.south west)}", anchor = "north west", yshift = "-$(GY)pt",
                       xmin = B.u - 0.05, xmax = xb_max, ymin = 0,
                       ylabel = raw"$f(\overline{F}^i)$", xlabel = raw"$\overline{F}^i$" }))
    dbmax = hist_plot!(b1, x, collect(eb))
    xg = range(B.u, xb_max; length = 300)
    push!(b1, "\\addplot[$(FIT)] coordinates {$(pts(xg, pdf.(B.d, xg)))};")
    ybmax = max(dbmax, pdf(B.d, B.u)) * 1.08
    b1["ymax"] = ybmax
    push!(b1, vline(B.u, 0, ybmax, THR))

    pb = (1:m) ./ (m + 1)
    qG = quantile.(B.d, pb)
    b2 = @pgf Axis(merge(sub(), { name = "b2", at = "{(b1.south east)}", anchor = "south west", xshift = "$(GX)pt",
                       xmin = B.u - 0.05, xmax = xb_max, ymin = B.u - 0.05, ymax = xb_max,
                       xlabel = raw"$Q_\mathrm{GPD}(p)$", ylabel = raw"$\hat{Q}(p)$" }))
    push!(b2, "\\addplot[black!50, densely dashed, forget plot] coordinates {($(B.u - 0.05),$(B.u - 0.05)) ($(xb_max),$(xb_max))};")
    push!(b2, "\\addplot[only marks, mark=*, mark size=0.8pt, $(DAT)] coordinates {$(pts(qG, x))};")

    Sb = 1 .- pb
    b3 = @pgf Axis(merge(sub(), { name = "b3", at = "{(b2.south east)}", anchor = "south west", xshift = "$(GX)pt",
                       ymode = "log", xmin = B.u - 0.05, xmax = xb_max, ymin = 1e-3, ymax = 1,
                       xlabel = raw"$\overline{F}^i$", ylabel = raw"$P_\mathrm{exc}$" }))
    push!(b3, "\\addplot[only marks, mark=*, mark size=0.8pt, $(DAT)] coordinates {$(pts(x, Sb))};")
    push!(b3, "\\addplot[$(FIT)] coordinates {$(pts(xg, ccdf.(B.d, xg)))};")
    push!(b3, vline(B.u, 1e-3, 1, THR))
    push!(b3, vline(B.p99, 1e-3, 1, "color=pfenv, densely dotted, thick"))
    push!(b3, "\\addplot[black!50, densely dotted, forget plot] coordinates {($(B.u - 0.05),0.01) ($(xb_max),0.01)};")
    info_b = @sprintf("CWE peaks: \$n = %d\$ over \$u = \\overline{F}^i_{99^{th}} = %.3f\$ (dashed); GPD \$\\sigma = %.3f\$, \$\\xi = %.3f\$, 99\\,\\%% quantile %.3f (dotted)",
                      m, B.u, B.σ, B.ξ, B.p99)

    # Row labels and the fit summary of each row on one line above it (picture nodes; the axes
    # keep their clipping)
    info(ax, s) = "\\node[anchor=south west, font=\\scriptsize, inner sep=1pt, text width=$(3W + 2GX)pt, align=flush left] at ([yshift=3pt]$(ax).north west) {$(s)};"
    tp = TikzPicture(a1, a2, a3, b1, b2, b3, info("a1", info_a), info("b1", info_b),
                     "\\node[anchor=north east, font=\\small] at ([xshift=-30pt]a1.north west) {a)};",
                     "\\node[anchor=north east, font=\\small] at ([xshift=-30pt]b1.north west) {b)};")
    name = "fig04_tail_model"
    dir = joinpath(STAGE, name)
    build(dir, name, tp)
    write_source(dir, name; figure = "Fig. 4 (fig:tail_model)", inputs = vcat(A.inputs, B.inputs),
        subject = "case $(c) ($(code), $(label)), FOWT $(FOWT_MDL), $(DEPTH), CET $(CET_LABEL), all 20 runs",
        notes = [@sprintf("a) %d peaks over rms of FAIRTEN2, F_rms = %.3f kN, y = F/F_rms − 1; empirical y99 = %.4f (threshold %.1f kN); Weibull (ML) k = %.4f, λ = %.4f, its 99th %.4f (description only)",
                          n, A.F_rms, A.y99, (A.y99 + 1)*A.F_rms, A.weib.α, A.weib.θ, quantile(A.weib, 0.99)),
                 "   Checked against thres_peaks_dist / ext_resp_stats of OFastResp (n, F_rms, y99, k, λ). Peak sample cached as peaks_over_rms_$(code).csv",
                 @sprintf("b) %d CWE peaks, F̅ⁱ = F/Fᵢʳᵉᶠ − 1 (Fᵢʳᵉᶠ = %.3f kN); GPD over u = %.4f (stored, GPD_Distros): σ = %.4f, ξ = %.4f, 99 %% = %.4f, NMSE = %.4f",
                          m, A.F_ref, B.u, B.σ, B.ξ, B.p99, B.NMSE),
                 "   Note: ξ here (stored, also in GPD_long_Fi_norm of the *_post.db) is 0.187; figures.md / MR §8 quote 0.190",
                 "Plotting positions i/(n+1) (as dist_fit); a) points thinned below the top 2 % (every 25th) for the Q–Q and exceedance panels"])
    return (; A, B)
end

#############################################################################################
const FIGS = Dict(:fig02 => fig02_DTev, :fig07 => fig07_GEEs_FWGs, :fig08 => fig08_recon_demo,
                  :fig04 => fig04_tail_model)
for f ∈ RUN
    FIGS[f]()
end

end # module
