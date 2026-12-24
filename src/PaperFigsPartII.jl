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
include("HyperGroupsResponse.jl")  # the GEV and GPD fits of a set as PostOFastCalibration.jl makes them (N3)
import .HyperGroupsResponse

#############################################################################################
# Settings
const RUN = (:fig02, :fig04, :fig05, :fig06, :fig07, :fig08, :fig09, :figA11, :figA12, :figA13, :figAx,
             :figN1, :figN2, :figN3, :figN4)   # figures to make (keys of FIGS, at the end), e.g. (:fig02, :fig07, :fig08)
const REREAD_RECORDS = false   # Figs 4a, N2: read the OpenFAST records again instead of the cached peaks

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

# Colours: ColorSchemes.darkrainbow (its number in brackets) and blacks. RGB 0–255.
const COLOURS = (
    eta   = (65, 88, 142),    # blue (2): η₁, the CWE, the long runs
    env   = (186, 61, 59),    # red (10): u
    omega = (65, 88, 142),    # blue (2): ω_𝓗/ω̄
    bound = (74, 122, 69),    # green (4): t_lb, t_ub (dashed)
    box   = (74, 122, 69),    # green (4): boxes without a role of their own
    peak  = (0, 0, 0),        # black: response peak (dash-dotted)
    band  = (110, 110, 110),  # grey: band limits 0 and 2
    thr   = (186, 61, 59),    # red (10): thresholds
    rec   = (186, 61, 59),    # red (10): two-pass reconstruction η_r, G
    rp1   = (224, 186, 83),   # gold (8): first-pass reconstruction η_r,P1, G_P1 (dashed as a line)
    fit   = (186, 61, 59),    # red (10): fitted distributions (Fig. 4)
    dat   = (224, 186, 83),   # gold (8): the data they are fitted to (Fig. 4)
    rnd   = (207, 132, 77),   # orange (9): the band at a random instant (N4)
    rp1d  = (168, 140, 62),   # gold darkened by 25 %: first-pass where thin lines and dots are on white or a tint
    mark  = (207, 132, 77),   # orange (9): single marks on the boxes (record carrier)
)
const TP_TINTS = ("pfrec", "pfrp1", "pfeta")   # shading of the Tₚ groups 8, 10, 12 s: red, gold, blue
const TP_OPACITY = 0.13
const BOX_FILL = 45   # [%] colour of a box in its fill (the rest white); its lines are of the full colour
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

# Phase spectrum unwrapped over all bins, without masking, and shifted by a multiple of 2π so that it
# lies in [−π, π) at the spectral peak: the same rule for every curve, so they are aligned
# where they have their energy. Where the magnitude nearly vanishes the count of 2π is
# undetermined: beyond such a minimum two curves can lie 2πk apart with the same phase.
function peak_unwrapped(a, ϕ)
    φ = unwrap(ϕ)
    return φ .- 2π*round(φ[argmax(a)]/(2π))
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
    φ = map(s -> peak_unwrapped(s[2], s[3]), sp)
    a_all = vcat(sp.cwe[2], sp.r[2], sp.p1[2])
    # q range: from the first bin where any curve reaches 10 % of the largest magnitude, less 0.2, to
    # q = 3 (the author, 2026-12-24)
    i₀ = findfirst(s -> s ≥ 0.10*maximum(a_all), max.(sp.cwe[2], sp.r[2], sp.p1[2]))
    qlo, qhi = max(0.0, floor(q[i₀]*10)/10 - 0.2), 3.0

    # Layout: left 60 %, right 40 % of the axes' width
    h = 100.0
    GAP = 46.0                      # [pt] right panels' y labels and ticks
    WL = round(0.6*(COLW - 47 - GAP)); WR = COLW - 47 - GAP - WL
    opts(w) = @pgf { width = "$(w)pt", height = "$(h)pt", scale_only_axis, axis_on_top, tick_label_style = { font = raw"\small" } }
    # Legends of the narrow left panels: smaller font, short line samples
    leg = @pgf { legend_columns = 3, "legend image code/.code" = raw"\draw[#1] (0cm,0cm)--(0.42cm,0cm);",
                 legend_style = merge(LEGEND_STYLE, { font = raw"\footnotesize", at = "{(0.01,0.98)}", anchor = "north west",
                                                     "/tikz/every even column/.append style" = "{column sep=2pt}" }) }
    ST = (cwe = "color=pfeta, very thick", r = "color=pfrec, thick", p1 = "color=pfrp1, thick, dotted")

    yU = ceil(maximum(vcat(U.u′, G)) * 1.45; digits = 0)
    tl = @pgf Axis(merge(opts(WL), leg, { name = "tl", xmin = t0, xmax = t1, ymin = 0, ymax = yU,
                    xticklabels = "\\empty", ylabel = raw"$u'$, $G$ [m]", clip = false }))
    band_shade!(tl, E, 0, yU)
    push!(tl, "\\addplot[$(ST.cwe)] coordinates {$(join(("($(a),$(b))" for (a, b) ∈ zip(U.t, U.u′)), " "))};", LegendEntry(raw"$u'(t)$"),
              "\\addplot[$(ST.r)] coordinates {$(join(("($(a),$(b))" for (a, b) ∈ zip(tw, G)), " "))};", LegendEntry(raw"$G(t)$"),
              "\\addplot[$(ST.p1)] coordinates {$(join(("($(a),$(b))" for (a, b) ∈ zip(tw, G₁ₚ)), " "))};", LegendEntry(raw"$G_\text{P1}(t)$"))
    event_marks!(tl, E, 0, yU; labels = true)

    # Room above the crests for the legend
    ηmax = maximum(abs.(vcat(sig...)))
    yη = (-ceil(1.3ηmax), ceil(2*1.8ηmax)/2)
    bl = @pgf Axis(merge(opts(WL), leg, { at = "{(tl.south west)}", anchor = "north west", yshift = "-6pt",
                    xmin = t0, xmax = t1, ymin = yη[1], ymax = yη[2], xlabel = raw"$t$ [s]", ylabel = raw"$\eta$ [m]" }))
    band_shade!(bl, E, yη...)
    for (k, lab) ∈ zip((:cwe, :r, :p1), (raw"$\eta_1(t)$ -- CWE", raw"$\eta_r(t)$", raw"$\eta_{r,\text{P1}}(t)$"))
        push!(bl, "\\addplot[$(ST[k])] coordinates {$(join(("($(a),$(b))" for (a, b) ∈ zip(tw, sig[k])), " "))};", LegendEntry(lab))
    end
    event_marks!(bl, E, yη...)

    jq = findall(x -> qlo ≤ x ≤ qhi, q)
    coords(y) = join(("($(q[j]),$(y[j]))" for j ∈ jq), " ")
    ya = ceil(maximum(a_all) * 1.12; digits = 1)
    tr = @pgf Axis(merge(opts(WR), { name = "tr", at = "{(tl.north east)}", anchor = "north west", xshift = "$(GAP)pt",
                    xmin = qlo, xmax = qhi, ymin = 0, ymax = ya, xticklabels = "\\empty", ylabel = raw"$a$ [m]" }))
    for k ∈ (:cwe, :r, :p1)
        push!(tr, "\\addplot[$(ST[k])] coordinates {$(coords(sp[k][2]))};")
    end
    # y range fitted to the phase shown (q in the axis range), ticks at multiples of π (of 2π if more than 7)
    φmax = maximum(maximum(abs, φ[k][jq]) for k ∈ (:cwe, :r, :p1))
    yφ = φmax + 0.4
    kπ = floor(Int, yφ/π)
    ks = kπ > 3 ? (-2*(kπ÷2):2:kπ) : (-kπ:kπ)
    br = @pgf Axis(merge(opts(WR), { at = "{(tr.south west)}", anchor = "north west", yshift = "-6pt",
                    xmin = qlo, xmax = qhi, ymin = -yφ, ymax = yφ,
                    ytick = "{" * join((k*π for k ∈ ks), ",") * "}",
                    yticklabels = "{" * join((k == 0 ? "0" : k == 1 ? raw"$\pi$" : k == -1 ? raw"$-\pi$" : "\$$(k)\\pi\$" for k ∈ ks), ",") * "}",
                    xlabel = raw"$q = \omega/\omega_p$", ylabel = raw"$\varphi$ [rad]" }))
    for k ∈ (:cwe, :r, :p1)
        push!(br, "\\addplot[$(ST[k])] coordinates {$(coords(φ[k]))};")
    end

    # Phase difference to the CWE modulo 2π, weighted by the CWE's energy, over the q axis
    wq = sp.cwe[2][jq].^2
    Δφ(k) = sum(wq .* abs.(rem2pi.(φ[k][jq] .- φ.cwe[jq], RoundNearest)))/sum(wq)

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
                 "Phase: unwrapped over all bins and shifted by 2πk so that it lies in [−π, π) at the spectral peak of each curve (author, 2026-12-24)",
                 "  Where the magnitude nearly vanishes the count of 2π is undetermined: below q ≈ 0.55 (side lobes of the window) and above q ≈ 1.7 the curves lie apart by multiples of 2π without differing in phase as much",
                 @sprintf("  Phase difference to the CWE modulo 2π, weighted by the CWE's energy, q on the axis: two-pass %.2f rad, first-pass %.2f rad", Δφ(:r), Δφ(:p1)),
                 @sprintf("q axis %.1f … %.1f: from the first bin where any curve reaches 10 %% of the largest magnitude, less 0.2, to q = 3", qlo, qhi)])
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

    W = 74.0; H = 74.0; GX = 43.0; GY = 46.0   # [pt] sub-panel axis size, horizontal and vertical gaps
    sub(w = W) = @pgf { width = "$(w)pt", height = "$(H)pt", scale_only_axis, axis_on_top,
                        tick_label_style = { font = raw"\footnotesize" }, label_style = { font = raw"\small" } }
    pts(x, y) = join(("($(a),$(b))" for (a, b) ∈ zip(x, y)), " ")
    FIT = "color=pffit, thick"
    THR = "color=pfbound, dashed, thick"
    DAT = "color=pfrp1d"

    # Histogram as bars of density; edges from the data range
    function hist_plot!(ax, x, edges)
        h = [count(v -> (edges[i] ≤ v < edges[i+1]) || (i == length(edges) - 1 && v == edges[end]), x) for i ∈ 1:length(edges)-1]
        dens = h ./ (length(x) .* diff(edges))
        push!(ax, "\\addplot[ybar interval, fill=pfdat!$(BOX_FILL), draw=pfrp1d, forget plot] coordinates {$(pts(edges, vcat(dens, dens[end])))};")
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
    push!(b3, vline(B.p99, 1e-3, 1, "color=pffit, densely dotted, thick"))
    push!(b3, "\\addplot[black!50, densely dotted, forget plot] coordinates {($(B.u - 0.05),0.01) ($(xb_max),0.01)};")

    # Row labels (the numbers of the fits are in the caption: author, 2026-12-24)
    tp = TikzPicture(a1, a2, a3, b1, b2, b3,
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
                 "   ξ = 0.187 is the value to quote (author, 2026-12-24); the 0.190 of figures.md / MR §8 is from a preliminary fit",
                 "Plotting positions i/(n+1) (as dist_fit); a) points thinned below the top 2 % (every 25th) for the Q–Q and exceedance panels"])
    return (; A, B)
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

# Boxes of cases 1–7 (`x[c]`) and of their pooled values ("All", at 8, grey); returns the statistics
function case_boxes!(ax, x)
    B = [box_stats(x[c]) for c ∈ 1:7]
    foreach(c -> box!(ax, B[c], c), 1:7)
    all_ = box_stats(reduce(vcat, x))
    box!(ax, all_, 8; colour = "black!65", fill = "black!20")
    return vcat(B, [all_])
end

# Two boxes per case and for All: two-pass (left, red) and first-pass (right, gold), the
# colours of the two reconstructions in Fig. 8; returns the statistics of each
function recon_boxes!(ax, x_r, x_p1)
    map(((x_r, -0.2, "pfrec", "pfrec"), (x_p1, 0.2, "pfrp1d", "pfrp1"))) do (x, δ, col, fil)
        B = box_stats.(vcat(x, [reduce(vcat, x)]))
        foreach(k -> box!(ax, B[k], k + δ; hw = 0.16, colour = col, fill = "$(fil)!$(BOX_FILL)"), 1:8)
        B
    end
end
const BOX_TICKS = @pgf { xmin = 0.5, xmax = 8.5, xtick = "{1,2,...,8}", xticklabels = "{1,2,3,4,5,6,7,All}", xlabel = "Case" }

#############################################################################################
# Fig. 5 (fig:Ftot_GEV): left, the threshold F̅ⁱ₉₉ₜₕ against the fitted steepness ϵ_ss; right,
# the F̅ⁱ of the CWE peaks per case with the threshold of each case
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

function fig05_tension_drivers()
    D = [case_tensions(c) for c ∈ 1:7]
    sum(d -> length(d.x), D) == N_EVENTS || error("$(sum(d -> length(d.x), D)) events in the datasets, not $(N_EVENTS)")
    h = 135.0; GAP = 44.0                      # [pt] axis height; right panel's y label and ticks
    w = (COLW - 47 - GAP)/2
    opts = @pgf { width = "$(w)pt", height = "$(h)pt", scale_only_axis, axis_on_top, tick_label_style = { font = raw"\small" } }

    # Left: ϵ_ss in %
    l = @pgf Axis(merge(opts, { name = "l", xmin = 2.5, xmax = 5.5, ymin = 0.45, ymax = 1.15,
                    xlabel = raw"$\epsilon_{ss}$ [\%]", ylabel = raw"$\overline{F}^i_{99^{th}}$" }))
    for (_, r) ∈ TP_GROUPS
        push!(l, "\\addplot[pfthr, dashed, thick, forget plot] coordinates {$(join(("($(100D[c].ϵ),$(D[c].u))" for c ∈ r), " "))};")
    end
    for c ∈ 1:7
        push!(l, "\\node[circle, draw=pfthr, fill=white, thick, inner sep=1.2pt, font=\\scriptsize] at (axis cs:$(100D[c].ϵ),$(D[c].u)) {$(c)};")
    end
    for (Tp, r) ∈ TP_GROUPS   # the group's nominal Tₚ under its lowest case
        c = first(r)
        push!(l, "\\node[anchor=north, yshift=-6pt, inner sep=1pt, font=\\scriptsize] at (axis cs:$(100D[c].ϵ),$(D[c].u)) {\$T_p = $(Tp)\$ s};")
    end

    # Right: boxplots, the threshold of each case as a short line
    y0, y1 = 0.4, 2.4
    r = @pgf Axis(merge(opts, BOX_TICKS, { at = "{(l.south east)}", anchor = "south west", xshift = "$(GAP)pt",
                    ymin = y0, ymax = y1, ylabel = raw"$\overline{F}^i$" }))
    group_shade!(r, y0, y1)
    B = case_boxes!(r, [d.x for d ∈ D])
    for c ∈ 1:7
        push!(r, "\\addplot[pfthr, very thick, forget plot] coordinates {($(c - 0.42),$(D[c].u)) ($(c + 0.42),$(D[c].u))};")
    end

    name = "fig05_tension_drivers"
    dir = joinpath(STAGE, name)
    build(dir, name, TikzPicture(l, r))
    write_source(dir, name; figure = "Fig. 5 (fig:Ftot_GEV)", inputs = reduce(vcat, [d.inputs for d ∈ D]),
        subject = "cases 1–7, FOWT $(FOWT_MDL), $(DEPTH), CET $(CET_LABEL), all 20 runs per case",
        notes = vcat(["Left: F̅ⁱ₉₉ₜₕ = F₉₉ₜₕ/Fᵢʳᵉᶠ − 1 (Fᵢʳᵉᶠ = $(D[1].F_ref) kN) against ϵ_ss of the JONSWAP fitted to Wave1Elev1 (eps_ss of inp_sea_state); dashed lines join the cases of the same nominal Tₚ",
                      "Right: F̅ⁱ of the $(N_EVENTS) events of the datasets, before conditioning; box = quartiles and median, whiskers at 1.5 IQR, dots = outliers, red line = threshold of the case, All = pooled",
                      "Checked: peaks against resp_extremes (run, event), threshold and count against GPD_Distros; $(sum(d -> d.Ncwe, D)) CWEs detected, $(N_EVENTS) in the datasets",
                      "Case: ϵ_ss, F₉₉ₜₕ [kN], F̅ⁱ₉₉ₜₕ | n, median, Q1, Q3, max of F̅ⁱ, outliers"],
                     [@sprintf("  %d: %.5f, %.1f, %.3f | %d, %.3f, %.3f, %.3f, %.3f, %d", c, D[c].ϵ, D[c].F_thr, D[c].u,
                               B[c].n, B[c].q2, B[c].q1, B[c].q3, maximum(D[c].x), length(B[c].out)) for c ∈ 1:7],
                     [@sprintf("  All: %d, %.3f, %.3f, %.3f, %.3f, %d", B[8].n, B[8].q2, B[8].q1, B[8].q3,
                               maximum(d -> maximum(d.x), D), length(B[8].out))]))
    return (; D, B)
end

#############################################################################################
# Fig. 6 (fig:arr_rate): the CWE arrival rate and its components per case, r₀ | C_cwe | r_cwe
"""
    case_rates(c)

Arrival rates of case `c` as stored in `ext_resp_stats` of `OFastResp_<case>.db` (all detected
CWEs, not only those of the datasets): r₀ and r_cwe per hour, C_cwe. Checked: the stored values
follow from the stored counts with the formulas and rounding of `BatchPostOFast.jl`, and `Ncwe`
is the number of rows of `resp_extremes`. `r_cnt` is r_cwe from the counts, N_cwe/(N_R·L_R), without
the rounding of the stored one (5 decimals in 1/s).
"""
function case_rates(c)
    code, label = CASES[c]
    path = joinpath(fowt_dir(c), "OFastResp_$(label).db")
    db = SQLite.DB(path)
    e = only(eachrow(DBInterface.execute(db, "SELECT * FROM ext_resp_stats WHERE CET = ?", (CET_LABEL,)) |> DataFrame))
    n = only((DBInterface.execute(db, "SELECT COUNT(*) AS n FROM resp_extremes WHERE CET = ?", (CET_LABEL,)) |> DataFrame).n)
    close(db)
    r₀ = round(e.Np_thr/(e.Nr*e.Lr); digits = 4)
    P = round(e.Np_99th/e.Np_thr; digits = 4)
    C = round(e.Ncwe/e.Np_99th; digits = 4)
    r = round(r₀*C*P; digits = 5)
    (n == e.Ncwe && r₀ ≈ e.r0 && P ≈ e.P99th && C ≈ e.Ccwe && r ≈ e.rcwe) ||
        error("Case $(c) ($(code)): the stored rates do not follow from the counts of ext_resp_stats")
    return (; r₀ = 3600e.r0, C = e.Ccwe, r = 3600e.rcwe, r_cnt = 3600e.Ncwe/(e.Nr*e.Lr),
            Ncwe = e.Ncwe, Nr = e.Nr, Lr = e.Lr, input = path)
end

function fig06_arrival_rate()
    D = [case_rates(c) for c ∈ 1:7]
    h = 95.0; GAP = 41.0; w = (COLW - 41 - 2GAP)/3   # [pt] axis height, gaps (y label and ticks), axis width
    panels = ((:r₀, raw"$r_0$ [1/h]", 380.0, 600.0, "{400,450,500,550,600}"),
              (:C, raw"$C_{\textsc{cwe}}$", 0.4, 0.85, "{0.4,0.5,0.6,0.7,0.8}"),
              (:r, raw"$r_{\textsc{cwe}}$ [1/h]", 2.0, 4.25, "{2,2.5,3,3.5,4}"))
    axs = map(enumerate(panels)) do (k, (f, ylab, y0, y1, yt))
        v = [getfield(d, f) for d ∈ D]
        all(y0 .< v .< y1) || error("Fig. 6: $(f) outside its axis")
        ax = @pgf Axis({ width = "$(w)pt", height = "$(h)pt", scale_only_axis, axis_on_top, name = "p$(k)",
                         tick_label_style = { font = raw"\footnotesize" }, label_style = { font = raw"\small" },
                         xmin = 0.5, xmax = 7.5, xtick = "{1,2,...,7}", xlabel = "Case",
                         ymin = y0, ymax = y1, ytick = yt, ylabel = ylab })
        k > 1 && (ax["at"] = "{(p$(k-1).south east)}"; ax["anchor"] = "south west"; ax["xshift"] = "$(GAP)pt")
        group_shade!(ax, y0, y1)
        for (_, r) ∈ TP_GROUPS   # joined within a Tₚ group only
            push!(ax, "\\addplot[pfbox, thin, mark=*, mark size=1.6pt, forget plot] coordinates {$(join(("($(c),$(v[c]))" for c ∈ r), " "))};")
        end
        ax
    end

    name = "fig06_arrival_rate"
    dir = joinpath(STAGE, name)
    build(dir, name, TikzPicture(axs...))
    write_source(dir, name; figure = "Fig. 6 (fig:arr_rate)", inputs = [d.input for d ∈ D],
        subject = "cases 1–7, FOWT $(FOWT_MDL), $(DEPTH), CET $(CET_LABEL), all 20 runs per case",
        notes = vcat(["Values stored in ext_resp_stats, rates × 3600; all $(sum(d -> d.Ncwe, D)) detected CWEs ($(N_EVENTS) in the datasets)",
                      "Shaded: Tₚ groups (cases 1–2, 3–5, 6–7); lines join the cases of a group only",
                      "Checked: the stored rates follow from the stored counts with BatchPostOFast.jl's formulas and rounding",
                      "The stored r_cwe is rounded to 5 decimals in 1/s; last column: N_cwe/(N_R·L_R) without that rounding (N_R = $(D[1].Nr), L_R = $(D[1].Lr) s)",
                      "Case: N_cwe, r₀ [1/h], C_cwe, r_cwe [1/h] | r_cwe from the counts [1/h]"],
                     [@sprintf("  %d: %d, %.1f, %.4f, %.3f | %.3f", c, D[c].Ncwe, D[c].r₀, D[c].C, D[c].r, D[c].r_cnt) for c ∈ 1:7]))
    return D
end

#############################################################################################
# Boxplot pairs (Fig. 9 and the appendix)
const T₀ᵖ = 26.253   # [s] pitch natural period of FOWT 1 (WAVEGEM.FOWT_periods); the divisor of T̅_d, Δt̅ᶜ_d

# Rows of an SQL query as a DataFrame
function sql(path, query, pars = ())
    db = SQLite.DB(path)
    df = DBInterface.execute(db, query, pars) |> DataFrame
    close(db)
    return df
end

const PAIR_H = 135.0   # [pt] axis height of the pairs
"""
    pair_axis(name, w, y0, y1, ylab; at = nothing, gap = 0)

Axis `name` of a boxplot pair (cases 1–7 and All, Tₚ groups shaded), `w` [pt] wide; to the right
of axis `at` by `gap` [pt] if given.
"""
function pair_axis(name, w, y0, y1, ylab; at = nothing, gap = 0)
    ax = @pgf Axis(merge(BOX_TICKS, { name = name, width = "$(w)pt", height = "$(PAIR_H)pt", scale_only_axis, axis_on_top,
                     tick_label_style = { font = raw"\footnotesize" }, label_style = { font = raw"\small" },
                     ymin = y0, ymax = y1, ylabel = ylab }))
    isnothing(at) || (ax["at"] = "{($(at).south east)}"; ax["anchor"] = "south west"; ax["xshift"] = "$(gap)pt")
    group_shade!(ax, y0, y1)
    return ax
end

# Secondary y axis of `ax` (named `name`) on its right: the same range times `k`
function right_axis!(ax, name, w, y0, y1, k, ylab)
    ax["ytick pos"] = "left"
    return @pgf Axis({ at = "{($(name).south west)}", anchor = "south west", width = "$(w)pt", height = "$(PAIR_H)pt",
                       scale_only_axis, xmin = 0.5, xmax = 8.5, ymin = k*y0, ymax = k*y1, axis_x_line = "none",
                       "axis y line*" = "right", ylabel = ylab, "ylabel near ticks",
                       tick_label_style = { font = raw"\footnotesize" }, label_style = { font = raw"\small" } })
end

box_note(B) = [@sprintf("  %s: %d, %.4g, %.4g, %.4g, %d", k == 8 ? "All" : string(k), B[k].n, B[k].q2, B[k].q1, B[k].q3, length(B[k].out)) for k ∈ 1:8]

"""
    case_gees(c)

Widths T and intervals Δtᶜ [s] of the 1st-pass GEEs of every event of case `c`, before
conditioning, from `gee_pars_dim` of `ERGEEs_<case>.db`, and the floor of the intervals
MinPeakDist [s] (`dt_floor`·Tₚ of the conditioning). Checked against the pooled datasets, row
by row: T/T₀ᵖ = `Td` of `GEE`, Δtᶜ/T₀ᵖ = `Dtcd` of `Dt`.
"""
function case_gees(c)
    code, label = CASES[c]
    erg = joinpath(fowt_dir(c), "CWEs", CET_LABEL, "ERGEEs_$(label).db")
    ofr = joinpath(fowt_dir(c), "OFastResp_$(label).db")
    d = sql(erg, "SELECT run_id, local_id, n, t_c, T FROM gee_pars_dim WHERE pass = 1 ORDER BY run_id, local_id, t_c")
    Δ = reduce(vcat, [DataFrame(run_id = g.run_id[1], local_id = g.local_id[1], n = 1:nrow(g)-1, Dt = diff(g.t_c))
                      for g ∈ groupby(d, [:run_id, :local_id])])
    pg = innerjoin(d, sql(POOLED_DB, "SELECT run_id, local_id, n, Td FROM GEE WHERE case_id = ?", (code,)), on = [:run_id, :local_id, :n])
    pd = innerjoin(Δ, sql(POOLED_DB, "SELECT run_id, local_id, n, Dtcd FROM Dt WHERE case_id = ?", (code,)), on = [:run_id, :local_id, :n])
    count_(t) = only(sql(POOLED_DB, "SELECT COUNT(*) AS n FROM $(t) WHERE case_id = ?", (code,)).n)
    (nrow(pg) == nrow(d) == count_("GEE") && nrow(pd) == nrow(Δ) == count_("Dt") &&
     maximum(abs.(pg.T ./ T₀ᵖ .- pg.Td)) < 1e-9 && maximum(abs.(pd.Dt ./ T₀ᵖ .- pd.Dtcd)) < 1e-9) ||
        error("Case $(c) ($(code)): the GEE widths or intervals differ between ERGEEs and CleanDsets")
    _, Tₚ, _ = read_sea_state(ofr, "Wave1Elev1")
    floor_ = only(sql(POOLED_DB, "SELECT dt_floor FROM conditioning WHERE case_id = ?", (code,)).dt_floor)*Tₚ
    minimum(Δ.Dt) ≥ floor_ || error("Case $(c) ($(code)): an interval below MinPeakDist")
    return (; T = d.T, Δt = Δ.Dt, floor_, Nev = nrow(unique(d[:, [:run_id, :local_id]])), inputs = [erg, ofr, POOLED_DB])
end

# Fig. 9 (fig:box_TTd): T [s] (right axis T̅_d) | Δtᶜ [s] (right axis Δt̅ᶜ_d), floor MinPeakDist
function fig09_box_widths()
    D = [case_gees(c) for c ∈ 1:7]
    sum(d -> d.Nev, D) == N_EVENTS || error("$(sum(d -> d.Nev, D)) events, not $(N_EVENTS)")
    fl = D[1].floor_
    all(d -> isapprox(d.floor_, fl; rtol = 1e-6), D) || error("MinPeakDist differs between the cases")
    w = 104.0; GAP = 76.0   # [pt] axis width; right axis of the left panel + left axis of the right one
    yT, yΔ = (0.0, 35.0), (0.0, 55.0)

    l = pair_axis("l", w, yT..., raw"$T$ [s]")
    BT = case_boxes!(l, [d.T for d ∈ D])
    lr = right_axis!(l, "l", w, yT..., 1/T₀ᵖ, raw"$\overline{T}_d$")
    r = pair_axis("r", w, yΔ..., raw"$\Delta t^c$ [s]"; at = "l", gap = GAP)
    BΔ = case_boxes!(r, [d.Δt for d ∈ D])
    push!(r, "\\addplot[pfthr, dashed, thick, forget plot] coordinates {(0.5,$(fl)) (8.5,$(fl))};")
    rr = right_axis!(r, "r", w, yΔ..., 1/T₀ᵖ, raw"$\overline{\Delta t}^c_d$")

    name = "fig09_box_widths"
    dir = joinpath(STAGE, name)
    build(dir, name, TikzPicture(l, lr, r, rr))
    write_source(dir, name; figure = "Fig. 9 (fig:box_TTd)", inputs = reduce(vcat, [d.inputs for d ∈ D]),
        subject = "cases 1–7, FOWT $(FOWT_MDL), $(DEPTH), CET $(CET_LABEL), $(N_EVENTS) events before conditioning, 1st-pass GEEs",
        notes = vcat(["Left T, right Δtᶜ between neighbouring GEEs of an event, in s; right axes divided by T₀ᵖ = $(T₀ᵖ) s",
                      @sprintf("Dashed red line: MinPeakDist = %.4f s = %.4f T₀ᵖ", fl, fl/T₀ᵖ),
                      "Box = quartiles and median, whiskers at 1.5 IQR, dots = outliers, All = pooled",
                      "Checked: T/T₀ᵖ and Δtᶜ/T₀ᵖ equal Td and Dtcd of CleanDsets.db, row by row",
                      "T [s]. Case: n, median, Q1, Q3, outliers"], box_note(BT),
                     ["Δtᶜ [s]. Case: n, median, Q1, Q3, outliers"], box_note(BΔ)))
    return (; D, BT, BΔ)
end

"""
    record_carrier(c)

ω̄/ωₚ of the runs of case `c`: `om_inst` of η₁ (`lin`) in `comp_pars` of `Decomp_<case>.db` (the
record mean of ω_𝓗, one per run, stored to 4 digits), ωₚ = 2π/Tₚ of the fitted JONSWAP
(`Wave1Elev1`), which also normalises Ωₙ and Ω. For the case of `EVENT` the stored value of its
run is checked against ω̄ recomputed from the record (`example_event`).
"""
function record_carrier(c)
    label = CASES[c][2]
    dec = joinpath(case_dir(c), "Decomp_$(label).db")
    d = sql(dec, "SELECT run_id, om_inst FROM comp_pars WHERE component = 'lin' ORDER BY run_id")
    nrow(d) == 20 || error("Case $(c): $(nrow(d)) runs in comp_pars, not 20")
    if c == EVENT.case
        ω̄ = example_event(EVENT).ω̄
        isapprox(only(d.om_inst[d.run_id .== EVENT.run]), ω̄; atol = 1e-4) || error("om_inst of run $(EVENT.run) differs from the recomputed ω̄ = $(ω̄)")
    end
    _, Tₚ, _ = read_sea_state(joinpath(fowt_dir(c), "OFastResp_$(label).db"), "Wave1Elev1")
    q = d.om_inst .* (Tₚ/2π)
    return (; mean = mean(q), lo = minimum(q), hi = maximum(q), input = dec)
end

# Line at 1 (under the boxes) and, over them, the mean ω̄/ωₚ of each case as a marker
line_at_one!(ax) = push!(ax, "\\addplot[black!60, densely dashed, forget plot] coordinates {(0.5,1) (8.5,1)};")
carrier_marks!(ax, W) = push!(ax, "\\addplot[only marks, mark=diamond*, mark size=2.2pt, draw=black, fill=pfmark, forget plot] " *
                                  "coordinates {$(join(("($(c),$(W[c].mean))" for c ∈ 1:7), " "))};")
carrier_note(W) = vcat(["ω̄/ωₚ (diamonds: mean of the 20 runs; ω̄ = om_inst of η₁, comp_pars). Case: mean, min, max over the runs"],
                       [@sprintf("  %d: %.3f, %.3f, %.3f", c, W[c].mean, W[c].lo, W[c].hi) for c ∈ 1:7])

"""
    case_gee_AΩ(c)

A̅ and Ωₙ of the 1st-pass GEEs of every event of case `c`, from the pooled datasets (`GEE`, every
row). Checked row by row against `gee_pars_dim` of `ERGEEs_<case>.db`: A/Hₛ and ωₙ/ωₚ with
Hm0 and Tₚ of `Wave1Elev1`.
"""
function case_gee_AΩ(c)
    code, label = CASES[c]
    erg = joinpath(fowt_dir(c), "CWEs", CET_LABEL, "ERGEEs_$(label).db")
    ofr = joinpath(fowt_dir(c), "OFastResp_$(label).db")
    d = sql(erg, "SELECT run_id, local_id, n, A AS A_dim, omega_n FROM gee_pars_dim WHERE pass = 1")
    p = sql(POOLED_DB, "SELECT run_id, local_id, n, A, Om_n FROM GEE WHERE case_id = ?", (code,))
    j = innerjoin(p, d, on = [:run_id, :local_id, :n])
    Hₛ, Tₚ, _ = read_sea_state(ofr, "Wave1Elev1")
    (nrow(j) == nrow(p) == nrow(d) && maximum(abs.(j.A_dim ./ Hₛ .- j.A)) < 1e-9 &&
     maximum(abs.(j.omega_n .* (Tₚ/2π) .- j.Om_n)) < 1e-9) ||
        error("Case $(c) ($(code)): A̅ or Ωₙ differ between ERGEEs and CleanDsets")
    return (; A = Float64.(p.A), Ω = Float64.(p.Om_n), Nev = nrow(unique(p[:, [:run_id, :local_id]])), inputs = [erg, ofr, POOLED_DB])
end

# Fig. A.11 (fig:box_AOmn): A̅ | Ωₙ, line at 1, ω̄/ωₚ of each case
function figA11_box_AOmn()
    D = [case_gee_AΩ(c) for c ∈ 1:7]
    W = [record_carrier(c) for c ∈ 1:7]
    sum(d -> d.Nev, D) == N_EVENTS || error("$(sum(d -> d.Nev, D)) events, not $(N_EVENTS)")
    w = 138.0; GAP = 44.0
    l = pair_axis("l", w, 0.0, 1.3, raw"$\overline{A}$")
    BA = case_boxes!(l, [d.A for d ∈ D])
    r = pair_axis("r", w, 0.0, 2.2, raw"$\Omega_n$"; at = "l", gap = GAP)
    line_at_one!(r)
    BΩ = case_boxes!(r, [d.Ω for d ∈ D])
    carrier_marks!(r, W)

    name = "figA11_box_AOmn"
    dir = joinpath(STAGE, name)
    build(dir, name, TikzPicture(l, r))
    write_source(dir, name; figure = "Fig. A.11 (fig:box_AOmn)", inputs = vcat(reduce(vcat, [d.inputs for d ∈ D]), [x.input for x ∈ W]),
        subject = "cases 1–7, FOWT $(FOWT_MDL), $(DEPTH), CET $(CET_LABEL), $(N_EVENTS) events before conditioning, 1st-pass GEEs",
        notes = vcat(["Left A̅ = A/Hₛ, right Ωₙ = ωₙ/ωₚ (Hm0, Tₚ of Wave1Elev1); dashed line at 1",
                      "Box = quartiles and median, whiskers at 1.5 IQR, dots = outliers, All = pooled (no carrier marker)",
                      "Checked: A̅ and Ωₙ of CleanDsets.db equal A/Hₛ and ωₙ/ωₚ of gee_pars_dim, row by row; om_inst of run $(EVENT.run), case $(EVENT.case) against ω̄ recomputed"],
                     carrier_note(W), ["A̅. Case: n, median, Q1, Q3, outliers"], box_note(BA),
                     ["Ωₙ. Case: n, median, Q1, Q3, outliers"], box_note(BΩ)))
    return (; D, W, BA, BΩ)
end

const T₀ˢ = 102.388   # [s] surge natural period of FOWT 1 (WAVEGEM.FOWT_periods); the divisor of ΔT̅ₑᵥ and N̅

"""
    case_events(c)

ΔTₑᵥ/ϵ_ss [s] and N/ΔTₑᵥ [1/s] of every event of case `c`, before conditioning: ΔTₑᵥ = t_ub − t_lb
(`time_histories` of `CWEs_<case>.db`), N the 1st-pass GEEs (`gee_pars_dim` of
`ERGEEs_<case>.db`), ϵ_ss = 2πHₛ/(gTₚ²) with Hm0 and Tₚ of `Wave1Elev1`. Checked event by event
against the pooled datasets (`CWE`), by the definitions of Eq. 39 of the paper: ΔTₑᵥ/(ϵ_ss·T₀ˢ) = `DTev`,
N/(ΔTₑᵥ/T₀ˢ) = `N`.
"""
function case_events(c)
    code, label = CASES[c]
    cwe = joinpath(fowt_dir(c), "CWEs", "CWEs_$(label).db")
    erg = joinpath(fowt_dir(c), "CWEs", CET_LABEL, "ERGEEs_$(label).db")
    ofr = joinpath(fowt_dir(c), "OFastResp_$(label).db")
    b = sql(cwe, "SELECT run_id, local_id, t_ub - t_lb AS dT FROM time_histories WHERE CET = ?", (CET_LABEL,))
    n = sql(erg, "SELECT run_id, local_id, COUNT(*) AS Ng FROM gee_pars_dim WHERE pass = 1 GROUP BY run_id, local_id")
    p = sql(POOLED_DB, "SELECT run_id, local_id, DTev, N FROM CWE WHERE case_id = ?", (code,))
    j = innerjoin(p, b, n, on = [:run_id, :local_id])
    Hₛ, Tₚ, _ = read_sea_state(ofr, "Wave1Elev1")
    ϵ = 2π*Hₛ/(9.81*Tₚ^2)
    ΔTϵ, Nr = j.dT ./ ϵ, j.Ng ./ j.dT
    (nrow(j) == nrow(p) == nrow(b) == nrow(n) && maximum(abs.(ΔTϵ ./ T₀ˢ .- j.DTev)) < 1e-9 &&
     maximum(abs.(Nr .* T₀ˢ .- j.N)) < 1e-9) ||
        error("Case $(c) ($(code)): ΔT̅ₑᵥ or N̅ differ between CWEs/ERGEEs and CleanDsets")
    return (; ΔTϵ, Nr, ϵ, dT = Float64.(j.dT), inputs = [cwe, erg, ofr, POOLED_DB])
end

# Fig. A.12 (fig:box_CWE_pars): ΔTₑᵥ/ϵ_ss [10³ s] (right axis ΔT̅ₑᵥ) | N/ΔTₑᵥ [1/s] (right axis N̅)
function figA12_box_CWE_pars()
    D = [case_events(c) for c ∈ 1:7]
    sum(d -> length(d.dT), D) == N_EVENTS || error("$(sum(d -> length(d.dT), D)) events, not $(N_EVENTS)")
    w = 100.0; GAP = 88.0
    yT, yN = (0.0, 12.0), (0.0, 0.12)
    (maximum(d -> maximum(d.ΔTϵ), D) < 1e3yT[2] && maximum(d -> maximum(d.Nr), D) < yN[2]) || error("Fig. A.12: data outside the axes")

    l = pair_axis("l", w, yT..., raw"$\Delta T_{ev}/\epsilon_{ss}$ [$10^3$ s]")
    BT = case_boxes!(l, [d.ΔTϵ ./ 1e3 for d ∈ D])
    lr = right_axis!(l, "l", w, yT..., 1e3/T₀ˢ, raw"$\overline{\Delta T}_{ev}$")
    r = pair_axis("r", w, yN..., raw"$N/\Delta T_{ev}$ [1/s]"; at = "l", gap = GAP)
    BN = case_boxes!(r, [d.Nr for d ∈ D])
    # Plain tick labels (no common factor above the axis)
    r["ytick"] = "{0,0.04,0.08,0.12}"; r["scaled y ticks"] = "false"
    r["yticklabel style"] = "{/pgf/number format/fixed}"
    rr = right_axis!(r, "r", w, yN..., T₀ˢ, raw"$\overline{N}$")

    name = "figA12_box_CWE_pars"
    dir = joinpath(STAGE, name)
    build(dir, name, TikzPicture(l, lr, r, rr))
    write_source(dir, name; figure = "Fig. A.12 (fig:box_CWE_pars)", inputs = reduce(vcat, [d.inputs for d ∈ D]),
        subject = "cases 1–7, FOWT $(FOWT_MDL), $(DEPTH), CET $(CET_LABEL), $(N_EVENTS) events before conditioning, 1st-pass GEEs",
        notes = vcat(["Left ΔTₑᵥ/ϵ_ss, right axis divided by T₀ˢ = $(T₀ˢ) s; right N/ΔTₑᵥ (N = 1st-pass GEEs), right axis times T₀ˢ",
                      "Box = quartiles and median, whiskers at 1.5 IQR, dots = outliers, All = pooled",
                      "Checked: DTev and N of CleanDsets.db follow Eq. 39 (ΔT̅ₑᵥ = ΔTₑᵥ/(ϵ_ss·T₀ˢ), N̅ = N/(ΔTₑᵥ/T₀ˢ)) event by event, with ϵ_ss from Hm0 and Tₚ of Wave1Elev1 (II-67)",
                      "Case: ϵ_ss (Hm0), median ΔTₑᵥ [s]"],
                     [@sprintf("  %d: %.5f, %.1f", c, D[c].ϵ, median(D[c].dT)) for c ∈ 1:7],
                     ["ΔTₑᵥ/ϵ_ss [10³ s]. Case: n, median, Q1, Q3, outliers"], box_note(BT),
                     ["N/ΔTₑᵥ [1/s]. Case: n, median, Q1, Q3, outliers"], box_note(BN)))
    return (; D, BT, BN)
end

"""
    case_carriers(c)

Ω = ω̃/ωₚ and ϕ̃ [rad] of every event of case `c`, before conditioning, from the pooled datasets
(`CWE`). Checked event by event by repeating the fit of `ERGEEs.ergees_event`: the line ω̃t + ϕ̃
through the unwrapped Hilbert angle of η₁ (stored window of `CWEs_<case>.db`, first to last
up-crossing) over the band, ϕ̃ compared modulo 2π (stored in [−π, π), the carrier phase at t = 0,
the response peak).
"""
function case_carriers(c)
    code, label = CASES[c]
    cwe = joinpath(fowt_dir(c), "CWEs", "CWEs_$(label).db")
    ofr = joinpath(fowt_dir(c), "OFastResp_$(label).db")
    p = sql(POOLED_DB, "SELECT run_id, local_id, Om, phi_tld FROM CWE WHERE case_id = ?", (code,))
    _, Tₚ, _ = read_sea_state(ofr, "Wave1Elev1")
    db = SQLite.DB(cwe)
    lin = SQLite.Stmt(db, "SELECT time, lin AS elev FROM time_histories WHERE CET = ? AND run_id = ? AND local_id = ?")
    band = SQLite.Stmt(db, "SELECT t_lb, t_ub FROM time_histories WHERE CET = ? AND run_id = ? AND local_id = ?")
    for e ∈ eachrow(p)
        t, η = read_lin_elev(lin, CET_LABEL, e.run_id, e.local_id)
        t_lb, t_ub = read_cwe_band(band, CET_LABEL, e.run_id, e.local_id)
        iD = findall(diff(sign.(η)) .== 2)
        ta, ηa = t[iD[1]:iD[end]], η[iD[1]:iD[end]]
        ib = findfirst(≥(t_lb), ta):findlast(≤(t_ub), ta)
        tb, θ = ta[ib], unwrap(ReEvent.inst_freq_extra(ηa, ta)[2])[ib]
        ω̃ = cov(tb, θ)/var(tb)
        ϕ̃ = mean(θ) - ω̃*mean(tb)
        (abs(ω̃*Tₚ/2π - e.Om) < 1e-6 && abs(rem2pi(ϕ̃ - e.phi_tld, RoundNearest)) < 1e-6 && -π ≤ e.phi_tld < π) ||
            error("Case $(c) ($(code)), EV_$(e.run_id)_$(e.local_id): Ω, ϕ̃ = $(e.Om), $(e.phi_tld) stored, $(ω̃*Tₚ/2π), $(ϕ̃) recomputed")
    end
    close(db)
    return (; Ω = Float64.(p.Om), ϕ = Float64.(p.phi_tld), inputs = [cwe, ofr, POOLED_DB])
end

# Fig. A.x (new): Ω, line at 1, ω̄/ωₚ of each case | ϕ̃
function figAx_box_carrier()
    D = [case_carriers(c) for c ∈ 1:7]
    W = [record_carrier(c) for c ∈ 1:7]
    sum(d -> length(d.Ω), D) == N_EVENTS || error("$(sum(d -> length(d.Ω), D)) events, not $(N_EVENTS)")
    w = 134.0; GAP = 54.0
    yΩ = (0.8, 1.45)
    all(d -> yΩ[1] < minimum(d.Ω) && maximum(d.Ω) < yΩ[2], D) || error("Fig. A.x: Ω outside its axis")
    l = pair_axis("l", w, yΩ..., raw"$\Omega$")
    line_at_one!(l)
    BΩ = case_boxes!(l, [d.Ω for d ∈ D])
    carrier_marks!(l, W)
    r = pair_axis("r", w, -3.4, 3.4, raw"$\tilde{\phi}$ [rad]"; at = "l", gap = GAP)
    r["ytick"] = "{$(join((k*π/2 for k ∈ -2:2), ","))}"
    r["yticklabels"] = raw"{$-\pi$,$-\pi/2$,$0$,$\pi/2$,$\pi$}"
    Bϕ = case_boxes!(r, [d.ϕ for d ∈ D])

    Ω, ϕ = reduce(vcat, [d.Ω for d ∈ D]), reduce(vcat, [d.ϕ for d ∈ D])
    z = mean(cis.(ϕ))   # circular mean and resultant length: whether a boxplot on the line is valid
    below = [count(<(W[c].mean), D[c].Ω)/length(D[c].Ω) for c ∈ 1:7]
    name = "figAx_box_carrier"
    dir = joinpath(STAGE, name)
    build(dir, name, TikzPicture(l, r))
    write_source(dir, name; figure = "Fig. A.x (new: Ω and ϕ̃)", inputs = vcat(reduce(vcat, [d.inputs for d ∈ D]), [x.input for x ∈ W]),
        subject = "cases 1–7, FOWT $(FOWT_MDL), $(DEPTH), CET $(CET_LABEL), $(N_EVENTS) events before conditioning",
        notes = vcat(["Left Ω = ω̃/ωₚ (Tₚ of Wave1Elev1), dashed line at 1; right ϕ̃, the carrier phase at t = 0 (response peak), in [−π, π)",
                      "Box = quartiles and median, whiskers at 1.5 IQR, dots = outliers, All = pooled (no carrier marker)",
                      "Checked: Ω and ϕ̃ of CleanDsets.db recomputed from η₁ for every event (line through the unwrapped Hilbert angle over the band)",
                      @sprintf("ϕ̃ wrapped: circular mean %.3f rad, resultant length %.3f, |ϕ̃| > 2.6 in %d of %d events; linear mean %.3f, median %.3f",
                               angle(z), abs(z), count(>(2.6), abs.(ϕ)), length(ϕ), mean(ϕ), median(ϕ)),
                      @sprintf("Ω: standard deviation of ω̃/ω̄ (ω̄ the case mean) over all events %.3f, range %.3f … %.3f",
                               std(reduce(vcat, [D[c].Ω ./ W[c].mean for c ∈ 1:7])), extrema(reduce(vcat, [D[c].Ω ./ W[c].mean for c ∈ 1:7]))...),
                      "Share of events with Ω below ω̄/ωₚ, cases 1–7: " * join((@sprintf("%.2f", b) for b ∈ below), ", ")],
                     carrier_note(W), ["Ω. Case: n, median, Q1, Q3, outliers"], box_note(BΩ),
                     ["ϕ̃ [rad]. Case: n, median, Q1, Q3, outliers"], box_note(Bϕ)))
    return (; D, W, BΩ, Bϕ)
end

"""
    case_recon(c)

NMSE_u and CS_t of the two-pass (`r`) and first-pass (`p1`) reconstructions of every event of
case `c`, before conditioning: `NMSE_u`, `NMSE_u_1p` of `cwe_pars` (`ERGEEs_<case>.db`) and `t_CS`
of `recon_stats` (`ReEvent_<case>.db`). Checked event by event by recomputing them: NMSE_u with
`envelope_lp`, CS_t with `ReEvent.recon_stats` on the stored records over the band; and the
first-pass values against `recon` of the pooled datasets. `n₂` counts the events with 2nd-pass GEEs.
"""
function case_recon(c)
    code, label = CASES[c]
    cwe = joinpath(fowt_dir(c), "CWEs", "CWEs_$(label).db")
    erg = joinpath(fowt_dir(c), "CWEs", CET_LABEL, "ERGEEs_$(label).db")
    rev = joinpath(fowt_dir(c), "CWEs", CET_LABEL, "ReEvent_$(label).db")
    e = sql(erg, "SELECT run_id, local_id, NMSE_u, NMSE_u_1p, N_2p FROM cwe_pars ORDER BY run_id, local_id")
    cs(k) = rename(sql(rev, "SELECT run_id, local_id, t_CS FROM recon_stats WHERE recon = ?", (k,)), :t_CS => Symbol("CS_", k))
    j = innerjoin(e, cs("ReFoGWs"), cs("ReFoGWs_P1"),
                  sql(POOLED_DB, "SELECT run_id, local_id, NMSE_u AS NMSE_ds, t_CS AS CS_ds FROM recon WHERE case_id = ?", (code,)),
                  on = [:run_id, :local_id])
    nrow(j) == nrow(e) && j.NMSE_ds == j.NMSE_u_1p && j.CS_ds == j.CS_ReFoGWs_P1 ||
        error("Case $(c) ($(code)): the metrics differ between ERGEEs/ReEvent and CleanDsets")

    db, edb, rdb = SQLite.DB(cwe), SQLite.DB(erg), SQLite.DB(rev)
    lin = SQLite.Stmt(db, "SELECT time, lin AS elev FROM time_histories WHERE CET = ? AND run_id = ? AND local_id = ?")
    band = SQLite.Stmt(db, "SELECT t_lb, t_ub FROM time_histories WHERE CET = ? AND run_id = ? AND local_id = ?")
    gst = gees_dim_stmt(edb)
    for x ∈ eachrow(j)
        t, η = read_lin_elev(lin, CET_LABEL, x.run_id, x.local_id)
        t_lb, t_ub = read_cwe_band(band, CET_LABEL, x.run_id, x.local_id)
        # stops if NMSE_u or NMSE_u_1p is not reproduced
        envelope_lp((; t, η, t_lb, t_ub, label), (gees = read_gees_dim(gst, x.run_id, x.local_id), inputs = [erg]),
                    (case = c, run = x.run_id, id = x.local_id))
        st = read_reevent_elev(rdb, x.run_id, x.local_id)
        ib = findfirst(≥(t_lb), st.time):findlast(≤(t_ub), st.time)
        CS(y) = ReEvent.recon_stats(st.event[ib], y[ib], st.time[ib]).t_CS
        (isapprox(CS(st.ReFoGWs), x.CS_ReFoGWs; atol = 1e-6) && isapprox(CS(st.ReFoGWs_P1), x.CS_ReFoGWs_P1; atol = 1e-6)) ||
            error("Case $(c) ($(code)), EV_$(x.run_id)_$(x.local_id): CS_t stored $(x.CS_ReFoGWs), $(x.CS_ReFoGWs_P1), recomputed $(CS(st.ReFoGWs)), $(CS(st.ReFoGWs_P1))")
    end
    foreach(close, (db, edb, rdb))
    return (; u_r = Float64.(j.NMSE_u), u_p1 = Float64.(j.NMSE_u_1p), cs_r = Float64.(j.CS_ReFoGWs), cs_p1 = Float64.(j.CS_ReFoGWs_P1),
            n₂ = count(>(0), j.N_2p), inputs = [cwe, erg, rev, POOLED_DB])
end

# Fig. A.13 (fig:box_perf_metrics): NMSE_u | CS_t, two-pass (left box) and first-pass (right box),
# in the colours of the two reconstructions in Fig. 8
function figA13_box_perf_metrics()
    D = [case_recon(c) for c ∈ 1:7]
    sum(d -> length(d.u_r), D) == N_EVENTS || error("$(sum(d -> length(d.u_r), D)) events, not $(N_EVENTS)")
    w = 136.0; GAP = 48.0
    yU, yC = (0.0, 1.2), (0.75, 1.0)
    l = pair_axis("l", w, yU..., raw"$\mathrm{NMSE_u}$")
    BU = recon_boxes!(l, [d.u_r for d ∈ D], [d.u_p1 for d ∈ D])
    r = pair_axis("r", w, yC..., raw"$\mathrm{CS_t}$"; at = "l", gap = GAP)
    BC = recon_boxes!(r, [d.cs_r for d ∈ D], [d.cs_p1 for d ∈ D])
    (maximum(d -> maximum(d.u_p1), D) < yU[2] && minimum(d -> minimum(d.cs_p1), D) > yC[1]) || error("Fig. A.13: data outside the axes")

    name = "figA13_box_perf_metrics"
    dir = joinpath(STAGE, name)
    build(dir, name, TikzPicture(l, r))
    n₂ = sum(d -> d.n₂, D)
    write_source(dir, name; figure = "Fig. A.13 (fig:box_perf_metrics)", inputs = reduce(vcat, [d.inputs for d ∈ D]),
        subject = "cases 1–7, FOWT $(FOWT_MDL), $(DEPTH), CET $(CET_LABEL), $(N_EVENTS) events before conditioning",
        notes = vcat(["Two boxes per case: left (red) two-pass, right (gold) first-pass reconstruction, the colours of Fig. 8; metrics over the band [t_lb, t_ub]",
                      "Box = quartiles and median, whiskers at 1.5 IQR, dots = outliers, All = pooled",
                      "Caption: the first-pass NMSE_u is pessimistic, its GEEs come from the joint fit (II-41)",
                      "$(N_EVENTS - n₂) of $(N_EVENTS) events have no 2nd-pass GEEs: both reconstructions are the same there",
                      "Checked: both metrics recomputed for every event (NMSE_u from u′ and the GEEs, CS_t from the stored records); first-pass values equal recon of CleanDsets.db"],
                     ["NMSE_u, two-pass. Case: n, median, Q1, Q3, outliers"], box_note(BU[1]), ["NMSE_u, first-pass"], box_note(BU[2]),
                     ["CS_t, two-pass. Case: n, median, Q1, Q3, outliers"], box_note(BC[1]), ["CS_t, first-pass"], box_note(BC[2])))
    return (; D, BU, BC)
end

#############################################################################################
# New figures (specified with the author, 2026-12-24; plan.md, "Paper figures, Part II")
const SETS_DIR = joinpath(LIB, "TotStats", FOWT_MDL, "PostSetsCalibration", "P1")

"""
    case_isolation(c)

Peak tensions [kN] of every event of case `c`: `long`, the CWE in the long run (`resp_extremes`);
`iso`, the exact CWE from rest; `r` and `p1`, the two-pass and first-pass reconstructions from
rest (`F_max` of the `*_nln_resp` tables of `HyperGroupsResp_<case>.db`). Checked: `long`, `r`, `p1`
against `paired_recon.csv`, event by event; `iso` against its median F̅ⁱ and its number of
events over the threshold in `CWEs_iso_summary.csv`.
"""
function case_isolation(c)
    code, label = CASES[c]
    ofr = joinpath(fowt_dir(c), "OFastResp_$(label).db")
    hgr = joinpath(fowt_dir(c), "HyperGroupsResponse", "HyperGroupsResp_$(label).db")
    F(tab, name) = rename(sql(hgr, "SELECT run_id, local_id, F_max FROM $(tab)"), :F_max => name)
    iso, r, p1 = F("cwe_iso_nln_resp", :iso), F("refogws_nln_resp", :r), F("refogws_p1_nln_resp", :p1)
    long = sql(ofr, "SELECT run_id, cwe_id AS local_id, value AS long FROM resp_extremes WHERE CET = ?", (CET_LABEL,))
    j = innerjoin(iso, r, p1, long, on = [:run_id, :local_id])

    function csv(name)
        m, h = readdlm(joinpath(SETS_DIR, name), ','; header = true)
        d = DataFrame(m, vec(String.(h)))
        return d[d.case_id .== code, :]
    end
    pr = csv("paired_recon.csv")
    k = innerjoin(j, DataFrame(run_id = Int.(pr.run_id), local_id = Int.(pr.local_id), a = Float64.(pr.F_cwe), b = Float64.(pr.F_all), d = Float64.(pr.F_p1)),
                  on = [:run_id, :local_id])
    sm = only(eachrow(csv("CWEs_iso_summary.csv")))
    F_ref = only(sql(ofr, "SELECT DISTINCT init_ref FROM thres_peaks_dist WHERE CET = ?", (CET_LABEL,)).init_ref)
    thr = only(sql(ofr, "SELECT threshold FROM ext_resp_stats WHERE CET = ?", (CET_LABEL,)).threshold)
    (nrow(j) == nrow(iso) == nrow(r) == nrow(p1) == nrow(k) == nrow(pr) == sm.N &&
     maximum(abs.(k.long .- k.a)) < 1e-6 && maximum(abs.(k.r .- k.b)) < 1e-6 && maximum(abs.(k.p1 .- k.d)) < 1e-6 &&
     isapprox(median(j.iso)/F_ref - 1, sm.Q2; atol = 1e-6) && count(>(thr), j.iso) == sm.gt_F99) ||
        error("Case $(c) ($(code)): peak tensions differ from paired_recon.csv or CWEs_iso_summary.csv")
    return (; long = Float64.(j.long), iso = Float64.(j.iso), r = Float64.(j.r), p1 = Float64.(j.p1),
            inputs = [ofr, hgr, joinpath(SETS_DIR, "paired_recon.csv"), joinpath(SETS_DIR, "CWEs_iso_summary.csv")])
end

# N1 (II-53), the isolated-CWE benchmark: F_iso/F_long | F_r/F_iso and F_P1/F_iso, same y axis
function figN1_isolation()
    D = [case_isolation(c) for c ∈ 1:7]
    sum(d -> length(d.iso), D) == N_EVENTS || error("$(sum(d -> length(d.iso), D)) events, not $(N_EVENTS)")
    q_iso, q_r, q_p1 = [d.iso ./ d.long for d ∈ D], [d.r ./ d.iso for d ∈ D], [d.p1 ./ d.iso for d ∈ D]
    lo, hi = extrema(reduce(vcat, vcat(q_iso, q_r, q_p1)))
    y = (floor(10lo - 0.2)/10, ceil(10hi + 0.2)/10)
    w = 136.0; GAP = 48.0
    l = pair_axis("l", w, y..., raw"$F_\mathrm{iso}/F_\mathrm{long}$")
    line_at_one!(l)
    BI = case_boxes!(l, q_iso)
    r = pair_axis("r", w, y..., raw"$F_r/F_\mathrm{iso}$, $F_\text{P1}/F_\mathrm{iso}$"; at = "l", gap = GAP)
    line_at_one!(r)
    BR = recon_boxes!(r, q_r, q_p1)

    long, iso, p1, rr = (reduce(vcat, [getfield(d, f) for d ∈ D]) for f ∈ (:long, :iso, :p1, :r))
    name = "figN1_isolation"
    dir = joinpath(STAGE, name)
    build(dir, name, TikzPicture(l, r))
    write_source(dir, name; figure = "New figure N1 (II-53): the isolated-CWE benchmark", inputs = reduce(vcat, [d.inputs for d ∈ D]),
        subject = "cases 1–7, FOWT $(FOWT_MDL), $(DEPTH), CET $(CET_LABEL), $(N_EVENTS) events before conditioning",
        notes = vcat(["Ratios of peak tensions F [kN] of the same event: F_long in the long run; F_iso the exact 1st-order CWE from rest; F_r, F_P1 the two-pass and first-pass reconstructions from rest",
                      "Left: the cost of the start at rest; right: the cost of the reconstruction, left box (red) two-pass, right box (gold) first-pass (colours of Fig. 8); dashed line at 1",
                      "Box = quartiles and median, whiskers at 1.5 IQR, dots = outliers, All = pooled",
                      "Checked: F_long, F_r, F_P1 against paired_recon.csv event by event; F_iso against the median and the count over the threshold of CWEs_iso_summary.csv",
                      @sprintf("Pooled medians: F_iso/F_long %.3f, F_P1/F_iso %.3f, F_r/F_iso %.3f, F_P1/F_long %.3f, F_r/F_long %.3f; F_iso ≥ F_long in %.0f %% of the events",
                               median(iso ./ long), median(p1 ./ iso), median(rr ./ iso), median(p1 ./ long), median(rr ./ long), 100mean(iso .≥ long)),
                      "F_iso/F_long. Case: n, median, Q1, Q3, outliers"], box_note(BI),
                     ["F_r/F_iso (two-pass)"], box_note(BR[1]), ["F_P1/F_iso (first-pass)"], box_note(BR[2])))
    return (; D, BI, BR)
end

const SPLIT_F = (0.025, 0.05)   # [Hz] slow surge | pitch | wave frequency (surge 0.0098, pitch 0.038, heave 0.058 Hz)
const SPLIT_TCLIP = 128.0       # [s] transient left out of the mean
# Slow-surge share of the summed excess tension, cases 1–7, of the first analysis (SPLIT_CSV). The table
# of methodology.md §3.6 (MR §4) gives two decimals: 0.63, 0.57, 0.30, 0.24, 0.24, 0.12, 0.11, where the
# 0.57 of case 2 is 0.5649 rounded twice (0.565 → 0.57)
const SURGE_SHARE = (0.634, 0.565, 0.304, 0.242, 0.244, 0.117, 0.108)
const SPLIT_CSV = joinpath(ROOT, "sandbox", "lf_share_cases.csv")   # the first analysis (2026-12-14; local only)

"""
    split_record(dir, tpk)

Band split of the fairlead tension (FAIRTEN2 of `outD_` in `dir`) at the times `tpk` [s] of one
run: `Fm`, the mean after the transient, and `LF`, `PB`, `WF` [kN], the parts of F − Fm below, between
and above the frequencies `SPLIT_F` (zero-phase 4th-order Butterworth low-pass filters over the whole
record). Fm + LF + PB + WF is the tension at the peak.
"""
function split_record(dir, tpk)
    cont = parse_fxw(joinpath(dir, "outD_"), 5)
    heads = readdlm(joinpath(dir, "dataHdr"))
    channels = String.(filter(!isempty, strip.(string.(vec(heads[1, 2:end])))))
    t, F = cont[:, 1], cont[:, findfirst(==("FAIRTEN2"), channels) + 1]
    dt = t[2] - t[1]
    Fm = mean(F[t .≥ SPLIT_TCLIP])
    lp(f) = filtfilt(digitalfilter(Lowpass(f; fs = 1/dt), Butterworth(4)), F .- Fm)
    L1, L2 = lp(SPLIT_F[1]), lp(SPLIT_F[2])
    i = [round(Int, x/dt) + 1 for x ∈ tpk]
    return DataFrame(Fm = fill(Fm, length(i)), LF = L1[i], PB = L2[i] .- L1[i], WF = F[i] .- Fm .- L2[i])
end

"""
    tension_split(; reread = REREAD_RECORDS)

The band split (`split_record`) of the tension at every CWE peak detected in the 20 runs of the 7
cases (`resp_extremes` of `OFastResp_<case>.db`), one row per CWE: `case`, `run_id`, `cwe_id`, `Fm`,
`LF`, `PB`, `WF` [kN]. The 140 records are read in parallel on the threads of the session (start
Julia with `-t auto`), as many at a time as the free memory allows (0.4 GB each), and the result is
cached in the figure's staging folder (`tension_split.csv`), read from there unless `reread`.
Checked on every build: the CWEs and their peak tensions (Fm + LF + PB + WF) against
`resp_extremes`; the slow-surge share of each case against `SURGE_SHARE`; the split of every CWE
against `sandbox/lf_share_cases.csv` where that file exists.
"""
function tension_split(; reread = REREAD_RECORDS)
    ofr(c) = joinpath(fowt_dir(c), "OFastResp_$(CASES[c][2]).db")
    ext = reduce(vcat, [insertcols!(sql(ofr(c), "SELECT run_id, cwe_id, t, value FROM resp_extremes WHERE CET = ? ORDER BY run_id, cwe_id", (CET_LABEL,)),
                                    1, :case => c) for c ∈ 1:7])
    rec_dir(c, r) = joinpath(LIB, CASES[c][1], DEPTH, string(r), "0", "postOFAST", FOWT_MDL)
    cache = joinpath(STAGE, "figN2_surge_share", "tension_split.csv")
    if reread || !isfile(cache)
        G = collect(groupby(ext, [:case, :run_id]))
        slots = Base.Semaphore(clamp(floor(Int, Sys.free_memory()/0.4e9), 1, Threads.nthreads()))
        parts = Vector{DataFrame}(undef, length(G))
        Threads.@sync for k ∈ eachindex(G)
            Threads.@spawn Base.acquire(slots) do
                g = G[k]
                parts[k] = hcat(DataFrame(g[:, [:case, :run_id, :cwe_id]]), split_record(rec_dir(g.case[1], g.run_id[1]), g.t))
            end
        end
        S = reduce(vcat, parts)
        mkpath(dirname(cache))
        open(cache, "w") do io
            println(io, "# FAIRTEN2 at the CWE peaks [kN]: record mean (t ≥ $(SPLIT_TCLIP) s) and its parts < $(SPLIT_F[1]), $(SPLIT_F[1])–$(SPLIT_F[2]), > $(SPLIT_F[2]) Hz; cases 1–7, $(FOWT_MDL), $(DEPTH)")
            println(io, "# ", join(names(S), ","))
            writedlm(io, Matrix(S), ',')
        end
    end
    m = readdlm(cache, ','; comments = true)
    S = DataFrame(case = Int.(m[:, 1]), run_id = Int.(m[:, 2]), cwe_id = Int.(m[:, 3]), Fm = m[:, 4], LF = m[:, 5], PB = m[:, 6], WF = m[:, 7])
    S.dT = S.LF .+ S.PB .+ S.WF
    (S.case == ext.case && S.run_id == ext.run_id && S.cwe_id == ext.cwe_id && maximum(abs.(S.Fm .+ S.dT .- ext.value)) < 1e-6) ||
        error("tension_split.csv does not match the CWE peaks of resp_extremes (REREAD_RECORDS = true reads the records again)")
    share = [sum(S.LF[S.case .== c])/sum(S.dT[S.case .== c]) for c ∈ 1:7]
    round.(share; digits = 3) == collect(SURGE_SHARE) || error("Slow-surge shares $(share) differ from those of methodology.md §3.6 $(SURGE_SHARE)")
    old = isfile(SPLIT_CSV)
    if old
        m₀, h = readdlm(SPLIT_CSV, ','; header = true)
        o = DataFrame(m₀, vec(String.(h)))
        o = o[o.cwe .== true, :]
        # same order: cases, runs, cwe_id
        (nrow(o) == nrow(S) && o.case == [CASES[c][1] for c ∈ S.case] && o.run_id == S.run_id &&
         all(k -> maximum(abs.(o[:, k] .- S[:, k])) < 1e-6, (:dT, :LF, :PB, :WF))) ||
            error("The split differs from sandbox/lf_share_cases.csv")
    end
    inputs = vcat([ofr(c) for c ∈ 1:7],
                  [joinpath(LIB, CASES[c][1], DEPTH, "<run 1–20>", "0", "postOFAST", FOWT_MDL, "outD_") for c ∈ 1:7],
                  [cache * " (the split of the records above, cached)"], old ? [SPLIT_CSV * " (check only)"] : String[])
    return (; S, old, inputs)
end

# N2 (II-30), the slow-surge share: shares of slow surge, pitch and wave frequency in the summed
# excess tension at the CWE peaks | slow-surge share of each CWE
function figN2_surge_share()
    T = tension_split()
    S = T.S
    x = [S.LF[S.case .== c] ./ S.dT[S.case .== c] for c ∈ 1:7]
    sh(d) = (sum(d.LF), sum(d.PB), sum(d.WF)) ./ sum(d.dT)
    Q = vcat([sh(S[S.case .== c, :]) for c ∈ 1:7], [sh(S)])
    minimum(minimum, Q) ≥ 0 || error("Fig. N2: a negative share cannot be stacked")
    lo, hi = extrema(reduce(vcat, x))
    y = (min(0.0, floor(10lo - 0.2)/10), max(1.0, ceil(10hi + 0.2)/10))

    w = 136.0; GAP = 48.0
    l = pair_axis("l", w, 0, 1, raw"Share of $\sum \Delta F$")
    PARTS = (("slow surge", "draw=pfbox, fill=pfbox!$(BOX_FILL)"), ("pitch", "draw=pfrp1d, fill=pfrp1"),
             ("wave frequency", "draw=pfrec, fill=pfrec!$(BOX_FILL)"))
    for k ∈ 1:8
        b = cumsum([0.0, Q[k]...])
        for (i, (_, sty)) ∈ enumerate(PARTS)
            push!(l, "\\addplot[$(sty), forget plot] coordinates {($(k-0.3),$(b[i])) ($(k+0.3),$(b[i])) ($(k+0.3),$(b[i+1])) ($(k-0.3),$(b[i+1]))} -- cycle;")
        end
    end
    l["legend style"] = "{font=\\footnotesize, draw=none, fill=none, at={(0.5,1.01)}, anchor=south, legend columns=3, inner sep=1pt, column sep=1.5pt}"
    l["legend image code/.code"] = "{\\draw[#1] (0pt,-2.5pt) rectangle (6pt,3.5pt);}"
    for (lab, sty) ∈ PARTS
        push!(l, "\\addlegendimage{$(sty)}", "\\addlegendentry{$(lab)}")
    end
    r = pair_axis("r", w, y..., raw"$\Delta F_\mathrm{surge}/\Delta F$"; at = "l", gap = GAP)
    r["ytick"] = "{0,0.2,0.4,0.6,0.8,1}"
    y[1] < 0 && push!(r, "\\addplot[black!60, densely dashed, forget plot] coordinates {(0.5,0) (8.5,0)};")
    B = case_boxes!(r, x)

    # The same shares on the events of the datasets, for the notes
    P = sql(POOLED_DB, "SELECT case_id, run_id, local_id AS cwe_id FROM CWE")
    P.case = [findfirst(c -> CASES[c][1] == id, 1:7) for id ∈ P.case_id]
    S₉ = semijoin(S, P, on = [:case, :run_id, :cwe_id])
    nrow(S₉) == N_EVENTS || error("$(nrow(S₉)) of the $(N_EVENTS) events of the datasets are among the detected CWEs")
    q₉ = [sh(S₉[S₉.case .== c, :])[1] for c ∈ 1:7]

    name = "figN2_surge_share"
    dir = joinpath(STAGE, name)
    build(dir, name, TikzPicture(l, r))
    write_source(dir, name; figure = "New figure N2 (II-30): the slow-surge share of the extreme tension", inputs = T.inputs,
        subject = "cases 1–7, FOWT $(FOWT_MDL), $(DEPTH), CET $(CET_LABEL), all $(nrow(S)) CWEs detected in the 20 runs (not the $(N_EVENTS) events of the datasets)",
        notes = vcat(["Excess tension at the CWE peak ΔF = F − mean of the record (t ≥ $(SPLIT_TCLIP) s), FAIRTEN2; split by zero-phase 4th-order Butterworth filters: slow surge < $(SPLIT_F[1]) Hz, pitch $(SPLIT_F[1])–$(SPLIT_F[2]) Hz, wave frequency (with heave) > $(SPLIT_F[2]) Hz",
                      "Left: each part summed over the CWEs of the case, over the summed ΔF (All = pooled sums); right: the slow-surge share of each CWE",
                      "Box = quartiles and median, whiskers at 1.5 IQR, dots = outliers, All = pooled",
                      "$(nrow(S)) CWEs: the table of methodology.md §3.6 (MR §4) counts all detected CWEs; the datasets, and the other figures, hold $(N_EVENTS)",
                      "Checked: peak tensions against resp_extremes, CWE by CWE; slow-surge shares equal those behind the table of methodology.md §3.6 (3 decimals; its 0.57 for case 2 is 0.5649 rounded twice, so 0.56)" *
                      (T.old ? "; the split equals sandbox/lf_share_cases.csv, CWE by CWE" : ""),
                      "Shares. Case: CWEs, slow surge, pitch, wave frequency"],
                     [@sprintf("  %s: %d, %.3f, %.3f, %.3f", k == 8 ? "All" : string(k), k == 8 ? nrow(S) : count(==(k), S.case), Q[k]...) for k ∈ 1:8],
                     ["Slow-surge share on the $(N_EVENTS) events of the datasets, cases 1–7: " * join((@sprintf("%.3f", v) for v ∈ q₉), ", "),
                      @sprintf("CWEs with a negative slow part, cases 1–7: %s", join((count(<(0), v) for v ∈ x), ", ")),
                      "Slow-surge share of each CWE. Case: n, median, Q1, Q3, outliers"], box_note(B)))
    return (; S, Q, B)
end

const P1_POST_DB = joinpath(LIB, "TotStats", FOWT_MDL, "PostOFastCalibration", "P1", "ReFoGWs_P1_post.db")

"""
    recon_fits(c)

The peak tensions F̅ⁱ of the first-pass reconstructions of case `c` (`Fi_nrm` of
`refogws_p1_lin_resp`, `HyperGroupsResp_<case>.db`), all events (`x`) and those at or over
u = F̅ⁱ₉₉ₜₕ (`xu`), with the GEV of `x` and the GPD of `xu` over u, refitted with the functions of
`PostOFastCalibration.jl` (`gev_summary`, `gpd_summary`). Checked: every stored value of both fits in
`ReFoGWs_P1_post.db` (3 decimals; tables `GEV_DHGs_Fi_norm`, `GPD_DHGs_F99_Fi_norm`: "DHGs" in the names
is the set of that database), and `Fi_nrm` against `F_max`. `sv`, `sp`, `sl`: the stored rows of the GEV,
the GPD and the long-run GPD (`GPD_long_Fi_norm`).
"""
function recon_fits(c)
    code, label = CASES[c]
    hgr = joinpath(fowt_dir(c), "HyperGroupsResponse", "HyperGroupsResp_$(label).db")
    ofr = joinpath(fowt_dir(c), "OFastResp_$(label).db")
    d = sql(hgr, "SELECT F_max, Fi_nrm FROM refogws_p1_lin_resp")
    F_ref = only(sql(ofr, "SELECT DISTINCT init_ref FROM thres_peaks_dist WHERE CET = ?", (CET_LABEL,)).init_ref)
    u = only(sql(ofr, "SELECT threshold FROM ext_resp_stats WHERE CET = ?", (CET_LABEL,)).threshold)/F_ref - 1
    x = Float64.(d.Fi_nrm)
    maximum(abs.(d.F_max ./ F_ref .- 1 .- x)) < 1e-9 || error("Case $(c) ($(code)): Fi_nrm does not follow from F_max")
    xu = filter(≥(u), x)
    gev, gpd = HyperGroupsResponse.gev_summary(x), HyperGroupsResponse.gpd_summary(xu, u)
    row(t) = only(eachrow(sql(P1_POST_DB, "SELECT * FROM $(t) WHERE case_id = ?", (code,))))
    sv, sp, sl = row("GEV_DHGs_Fi_norm"), row("GPD_DHGs_F99_Fi_norm"), row("GPD_long_Fi_norm")
    same(fit, r, third) = all(isapprox.(round.((fit.pars..., fit.quants..., fit.metrics...); digits = 3),
                              (r.xi, r.sigma, third, r.Q2, r.Q1st, r.Q99th, r.NMSE, r.AIC, r.BIC, r.KS_stat); atol = 1e-9))
    (same(gev, sv, sv.mu) && same(gpd, sp, sp.u) && length(xu) == sp.n && sl.u == sp.u) ||
        error("Case $(c) ($(code)): the fits differ from ReFoGWs_P1_post.db")
    return (; x, xu, u, F_ref, gev, gpd, sv, sp, sl, inputs = [hgr, ofr, P1_POST_DB])
end

const FIGN3_CASE = 6

# N3 (II-11), GEV against GPD on the first-pass reconstructions of one case: all their peaks with the
# GEV | those over u with their GPD, against the long-run GPD (exceedance probability)
function figN3_GEV_GPD(; c = FIGN3_CASE)
    D = [recon_fits(k) for k ∈ 1:7]
    sum(d -> length(d.x), D) == N_EVENTS || error("$(sum(d -> length(d.x), D)) events, not $(N_EVENTS)")
    R = D[c]
    L = cwe_gpd(c, R.F_ref)   # checked against GPD_Distros
    (round(L.ξ; digits = 3) ≈ R.sl.xi && round(L.σ; digits = 3) ≈ R.sl.sigma && round(L.p99; digits = 3) ≈ R.sl.Q99th && length(L.x) == R.sl.n) ||
        error("Case $(c): the long-run GPD differs between GPD_Distros and ReFoGWs_P1_post.db")
    code, label = CASES[c]
    pts(x, y) = join(("($(a),$(b))" for (a, b) ∈ zip(x, y)), " ")
    axis(name, opts) = @pgf Axis(merge({ name = name, width = "136pt", height = "$(PAIR_H)pt", scale_only_axis, axis_on_top,
                     tick_label_style = { font = raw"\footnotesize" }, label_style = { font = raw"\small" }, xlabel = raw"$\overline{F}^i$" }, opts))
    THR = "color=pfbound, dashed, thick"

    # Left: histograms (0.1 wide) of the CWE peaks of the long runs (behind) and of the set, and its GEV
    x0, x1 = 0.1*floor(10minimum(R.x)) - 0.1, 0.1*ceil(10max(maximum(R.x), maximum(L.x))) + 0.1
    e = collect(range(x0, x1; step = 0.1))
    dens(x) = [count(v -> e[i] ≤ v < e[i+1], x) for i ∈ 1:length(e)-1] ./ (length(x)*0.1)
    h, hl = dens(R.x), dens(L.x)
    (isapprox(sum(h)*0.1, 1) && isapprox(sum(hl)*0.1, 1)) || error("Fig. N3: peaks outside the histogram")
    xg = range(x0, x1; length = 300)
    ymax = 1.08max(maximum(h), maximum(hl), maximum(pdf.(R.gev.dist, xg)))
    l = axis("l", @pgf { xmin = x0, xmax = x1, ymin = 0, ymax = ymax, ylabel = raw"$f(\overline{F}^i)$" })
    push!(l, "\\addplot[ybar interval, fill=pfeta!$(BOX_FILL), draw=pfeta, forget plot] coordinates {$(pts(e, vcat(hl, hl[end])))};",
             "\\addplot[ybar interval, fill=pfrp1, fill opacity=0.45, draw=pfrp1d, forget plot] coordinates {$(pts(e, vcat(h, h[end])))};",
             "\\addplot[color=pfrp1d, thick, forget plot] coordinates {$(pts(xg, pdf.(R.gev.dist, xg)))};", vline(R.u, 0, ymax, THR))

    l["legend style"] = "{font=\\footnotesize, draw=none, fill=none, at={(0.98,0.98)}, anchor=north east}"
    l["legend cell align"] = "left"
    l["legend image code/.code"] = "{\\draw[#1] (0pt,-2.5pt) rectangle (10pt,3.5pt);}"
    push!(l, "\\addlegendimage{fill=pfrp1, fill opacity=0.45, draw=pfrp1d}", "\\addlegendentry{first-pass}",
             "\\addlegendimage{fill=pfeta!$(BOX_FILL), draw=pfeta}", "\\addlegendentry{long runs}")

    # Right: exceedance probability given F̅ⁱ ≥ u
    xs, m = sort(R.xu), length(R.xu)
    xl, nl = sort(L.x), length(L.x)
    xr1 = 0.1*ceil(10max(maximum(xs), maximum(xl), L.p99)) + 0.1
    P0 = 3e-3
    r = axis("r", @pgf { at = "{(l.south east)}", anchor = "south west", xshift = "48pt", ymode = "log",
                         xmin = R.u - 0.05, xmax = xr1, ymin = P0, ymax = 1, ylabel = raw"$P_\mathrm{exc}$",
                         legend_pos = "north east", legend_cell_align = "left",
                         legend_style = { font = raw"\footnotesize", draw = "none", fill = "none" } })
    xf = range(R.u, xr1; length = 300)
    push!(r, "\\addplot[black!50, densely dotted, forget plot] coordinates {($(R.u - 0.05),0.01) ($(xr1),0.01)};",
             "\\addplot[only marks, mark=*, mark size=0.8pt, color=pfeta, forget plot] coordinates {$(pts(xl, 1 .- (1:nl) ./ (nl + 1)))};",
             "\\addplot[only marks, mark=*, mark size=0.8pt, color=pfrp1d, forget plot] coordinates {$(pts(xs, 1 .- (1:m) ./ (m + 1)))};",
             "\\addplot[color=pfrp1d, thick] coordinates {$(pts(xf, max.(ccdf.(R.gpd.dist, xf), 1e-6)))};", "\\addlegendentry{first-pass}",
             "\\addplot[color=pfeta, thick] coordinates {$(pts(xf, ccdf.(L.d, xf)))};", "\\addlegendentry{long runs}",
             vline(R.u, P0, 1, THR))

    # Both families on all events: P(F̅ⁱ ≥ u) and the 99th percentile (GPD: with the observed fraction over u)
    pu = [length(d.xu)/length(d.x) for d ∈ D]
    g99 = [quantile(d.gpd.dist, 1 - 0.01/p) for (d, p) ∈ zip(D, pu)]
    name = "figN3_GEV_GPD"
    dir = joinpath(STAGE, name)
    build(dir, name, TikzPicture(l, r))
    write_source(dir, name; figure = "New figure N3 (II-11): GEV against GPD, first-pass reconstructions", inputs = vcat(reduce(vcat, [d.inputs for d ∈ D]), L.inputs),
        subject = "case $(c) ($(code), $(label)), FOWT $(FOWT_MDL), $(DEPTH), CET $(CET_LABEL), first-pass reconstructions of the $(length(R.x)) events (table: cases 1–7)",
        notes = vcat(["Peak tensions F̅ⁱ = F/Fᵢʳᵉᶠ − 1 (Fᵢʳᵉᶠ = $(R.F_ref) kN) of the first-pass reconstructions run from rest; dashed green line: u = F̅ⁱ₉₉ₜₕ",
                      "Left: all $(length(R.x)) peaks, histogram (gold, bins of 0.1) and GEV, behind it the histogram of the $(length(L.x)) CWE peaks of the long runs (blue), all ≥ u, each of unit area; right: the $(m) peaks ≥ u (gold) and the $(nl) CWE peaks of the long runs (blue), dots at the plotting positions i/(n+1), lines their GPDs; both given F̅ⁱ ≥ u; dotted line: 1 %",
                      "Checked: both fits, refitted with the functions of PostOFastCalibration.jl, equal ReFoGWs_P1_post.db for the 7 cases (parameters, quantiles, metrics; 3 decimals); the long-run GPD of the case equals GPD_Distros",
                      "Stored fits. Case: GEV n, ξ, σ, μ, 99 %, NMSE | set GPD u, n, ξ, σ, 99 %, NMSE | long-run GPD n, ξ, σ, 99 %, NMSE"],
                     [@sprintf("  %d: %d, %.3f, %.3f, %.3f, %.3f, %.3f | %.3f, %d, %.3f, %.3f, %.3f, %.3f | %d, %.3f, %.3f, %.3f, %.3f", k, length(d.x),
                               d.sv.xi, d.sv.sigma, d.sv.mu, d.sv.Q99th, d.sv.NMSE, d.sp.u, d.sp.n, d.sp.xi, d.sp.sigma, d.sp.Q99th, d.sp.NMSE,
                               d.sl.n, d.sl.xi, d.sl.sigma, d.sl.Q99th, d.sl.NMSE) for (k, d) ∈ enumerate(D)],
                     ["Same set, both families over all its events. Case: P(F̅ⁱ ≥ u) observed, GEV | 99th percentile of all events GPD, GEV"],
                     [@sprintf("  %d: %.3f, %.3f | %.3f, %.3f", k, pu[k], ccdf(d.gev.dist, d.u), g99[k], quantile(d.gev.dist, 0.99)) for (k, d) ∈ enumerate(D)]))
    return (; D, L)
end

# Table of methodology.md §3.1, "Correction (2026-12-24": bands of the 20 runs, median CWE band [s], median
# band at a random instant [s], CWEs longer than it [%]; and the medians of lead/duration (MR §3)
const BAND_REF = (n = (3614, 2979, 4042, 3682, 3240, 4240, 3973), cwe = (106.1, 156.8, 77.3, 92.9, 109.6, 77.9, 82.2),
                  rnd = (68.4, 85.1, 58.5, 64.9, 78.8, 56.8, 60.4), longer = (76, 78, 69, 68, 66, 73, 75),
                  lead = (0.56, 0.52, 0.49, 0.50, 0.43, 0.45, 0.46), lead_all = 0.48)

# Quantile of the values `x` with the weights `w`: the smallest value whose cumulative weight reaches p
function wquantile(x, w, p)
    o = sortperm(x)
    W = cumsum(w[o])
    return x[o][searchsortedfirst(W, p*W[end])]
end

# ω_𝓗 and its record mean ω̄ as `instant_freq` computes them (not at the two end samples, left at 0), without
# its event statistics, which take about 1 s per record
function carrier_freq(x, t)
    θ = unwrap(angle.(hilbert(x)))
    ωᴴ = zeros(length(t))
    for i ∈ 2:length(t)-1
        ωᴴ[i] = (θ[i+1] - θ[i-1])/(t[i+1] - t[i-1])
    end
    return ωᴴ, mean(ωᴴ[2:end-1])
end

"""
    case_bands(c)

Durations [s] of the bands of case `c`: `dur`, all bands of the 20 runs, i.e. the runs of samples with
|ω_𝓗/ω̄ − 1| ≤ 1 (`in_freq_band`) on η₁ of the whole record (`Decomp_<case>.db`, `carrier_freq`), from
the first to the last sample, without the two end samples of the record, where ω_𝓗 is not computed; `cwe`, the bands of the CWEs of the datasets, t_ub − t_lb
(`CWEs_<case>.db`), and `lead` = −t_lb/(t_ub − t_lb), the place of the response peak in the band.
Checked: ω_𝓗 against `instant_freq` on the first run; every CWE band is one of the bands of its run (within one sample), and the values of
`BAND_REF`.
"""
function case_bands(c)
    code, label = CASES[c]
    cwe = joinpath(fowt_dir(c), "CWEs", "CWEs_$(label).db")
    ofr = joinpath(fowt_dir(c), "OFastResp_$(label).db")
    dec = joinpath(case_dir(c), "Decomp_$(label).db")
    b = innerjoin(sql(cwe, "SELECT run_id, local_id, t_lb, t_ub FROM time_histories WHERE CET = ?", (CET_LABEL,)),
                  sql(ofr, "SELECT run_id, cwe_id AS local_id, t AS tpk FROM resp_extremes WHERE CET = ?", (CET_LABEL,)),
                  sql(POOLED_DB, "SELECT run_id, local_id FROM CWE WHERE case_id = ?", (code,)), on = [:run_id, :local_id])
    db = SQLite.DB(dec)
    runs = read_decomp_provenance(db).run_id
    dur = Float64[]
    for r ∈ runs
        x = read_decomp_elev(db, r; cols = ("time", "lin"))
        t = Float64.(x.time)
        η = Float64.(x.lin)
        ωᴴ, ω̄ = carrier_freq(η, t)
        if r == first(runs)
            _, _, ω₀, _, ω̄₀ = instant_freq(η, t)
            (ωᴴ ≈ ω₀ && ω̄ ≈ ω̄₀) || error("carrier_freq differs from instant_freq")
        end
        in_ = in_freq_band.(ωᴴ, ω̄, 1.0)
        in_[1] = in_[end] = false
        n = length(in_)
        i₁ = [i for i ∈ 1:n if in_[i] && (i == 1 || !in_[i-1])]
        i₂ = [i for i ∈ 1:n if in_[i] && (i == n || !in_[i+1])]
        append!(dur, t[i₂] .- t[i₁])
        tol = 1.01*(t[2] - t[1])
        for e ∈ eachrow(b[b.run_id .== r, :])
            any(k -> abs(t[i₁[k]] - e.tpk - e.t_lb) ≤ tol && abs(t[i₂[k]] - e.tpk - e.t_ub) ≤ tol, eachindex(i₁)) ||
                error("Case $(c) ($(code)), EV_$(r)_$(e.local_id): its band is not among those of the run")
        end
    end
    close(db)
    d = Float64.(b.t_ub .- b.t_lb)
    lead = -Float64.(b.t_lb) ./ d
    rnd = wquantile(dur, dur, 0.5)
    got = (length(dur), median(d), rnd, 100mean(d .> rnd), median(lead))
    ref = (BAND_REF.n[c], BAND_REF.cwe[c], BAND_REF.rnd[c], BAND_REF.longer[c], BAND_REF.lead[c])
    (got[1] == ref[1] && all(abs.(got[2:3] .- ref[2:3]) .≤ 0.0501) && abs(got[4] - ref[4]) ≤ 0.501 && abs(got[5] - ref[5]) ≤ 0.00501) ||
        error("Case $(c) ($(code)): bands $(got) differ from methodology.md §3.1 $(ref)")
    return (; dur, cwe = d, lead, inputs = [cwe, ofr, dec, POOLED_DB])
end

# N4 (II-27), the CWE durations: CWE bands and the band at a random instant (all bands weighted by their
# duration), right axis ΔTₑᵥ/T₀ˢ | place of the response peak in the band. `whiskers`, the same in all boxes:
# `:iqr`, the furthest value within 1.5 IQR of the quartiles and the values beyond as dots, as the other
# boxplots (at a random instant: weighted quartiles, every band beyond the fences one dot); `:iqr_nodots`, the
# same without the dots (their number and, at a random instant, their share of the time in `source.txt`); `:pct`, the 5th
# and 95th percentiles (weighted at a random instant), nothing drawn beyond
function figN4_CWE_durations(; whiskers = :iqr_nodots)
    whiskers ∈ (:iqr, :iqr_nodots, :pct) || error("whiskers = $(whiskers): :iqr, :iqr_nodots or :pct")
    dots = whiskers == :iqr
    drawn(b) = dots ? b : merge(b, (; out = Float64[]))
    D = [case_bands(c) for c ∈ 1:7]
    sum(d -> length(d.cwe), D) == N_EVENTS || error("$(sum(d -> length(d.cwe), D)) events, not $(N_EVENTS)")
    P = (0.05, 0.25, 0.5, 0.75, 0.95)
    function box(x, q)
        whiskers == :pct && return (w1 = q[1], q1 = q[2], q2 = q[3], q3 = q[4], w2 = q[5], out = Float64[], n = length(x))
        lo, hi = q[2] - 1.5*(q[4] - q[2]), q[4] + 1.5*(q[4] - q[2])
        in_ = filter(v -> lo ≤ v ≤ hi, x)
        return (w1 = minimum(in_), q1 = q[2], q2 = q[3], q3 = q[4], w2 = maximum(in_), out = filter(v -> v < lo || v > hi, x), n = length(x))
    end
    plain(x) = box(x, quantile(x, P))
    timed(x) = box(x, [wquantile(x, x, p) for p ∈ P])
    pool(f) = reduce(vcat, [getfield(d, f) for d ∈ D])
    BC = vcat([plain(d.cwe) for d ∈ D], [plain(pool(:cwe))])
    BR = vcat([timed(d.dur) for d ∈ D], [timed(pool(:dur))])
    BL = vcat([plain(d.lead) for d ∈ D], [plain(pool(:lead))])
    abs(BL[8].q2 - BAND_REF.lead_all) ≤ 0.00501 || error("lead/duration of all cases: $(BL[8].q2), not $(BAND_REF.lead_all)")

    w = 114.0; GAP = 84.0
    y = (0.0, 50.0*ceil(maximum(b -> maximum(drawn(b).out; init = b.w2), vcat(BC, BR))/50 + 0.1))
    l = pair_axis("l", w, y..., raw"$\Delta T_{ev}$ [s]")
    STY = (("CWEs", "pfbox", "pfbox!$(BOX_FILL)", -0.2, BC), ("random instant", "pfrnd", "pfrnd!$(BOX_FILL)", 0.2, BR))
    for (_, col, fil, δ, B) ∈ STY
        foreach(k -> box!(l, drawn(B[k]), k + δ; hw = 0.16, colour = col, fill = fil), 1:8)
    end
    l["legend style"] = "{font=\\footnotesize, draw=none, fill=none, at={(0.5,1.01)}, anchor=south, legend columns=2, inner sep=1pt, column sep=1.5pt}"
    l["legend image code/.code"] = "{\\draw[#1] (0pt,-2.5pt) rectangle (6pt,3.5pt);}"
    for (lab, col, fil, _, _) ∈ STY
        push!(l, "\\addlegendimage{draw=$(col), fill=$(fil)}", "\\addlegendentry{$(lab)}")
    end
    lr = right_axis!(l, "l", w, y..., 1/T₀ˢ, raw"$\Delta T_{ev}/T_0^s$")
    r = pair_axis("r", w, 0, 1, raw"Lead/$\Delta T_{ev}$"; at = "l", gap = GAP)
    push!(r, "\\addplot[black!60, densely dashed, forget plot] coordinates {(0.5,0.5) (8.5,0.5)};")
    foreach(k -> box!(r, drawn(BL[k]), k), 1:8)

    longer = [100mean(D[c].cwe .> BR[c].q2) for c ∈ 1:7]
    nm(k) = k == 8 ? "All" : string(k)
    note(B) = [@sprintf("  %s: %d, %.4g, %.4g, %.4g, %.4g, %.4g, %d", nm(k), B[k].n, B[k].q2, B[k].q1, B[k].q3, B[k].w1, B[k].w2, length(B[k].out)) for k ∈ 1:8]
    name = "figN4_CWE_durations"
    dir = joinpath(STAGE, name)
    build(dir, name, TikzPicture(l, lr, r))
    write_source(dir, name; figure = "New figure N4 (II-27): the durations of the CWEs", inputs = reduce(vcat, [d.inputs for d ∈ D]),
        subject = "cases 1–7, FOWT $(FOWT_MDL), $(DEPTH), CET $(CET_LABEL), $(N_EVENTS) events before conditioning; all bands of the 20 runs per case",
        notes = vcat(["Band: consecutive samples with |ω_𝓗/ω̄ − 1| ≤ 1 on η₁ of the whole record; duration from its first to its last sample",
                      "Left: the bands of the CWEs, and the band at a random instant = all bands (CWE bands included) weighted by their duration; right axis divided by T₀ˢ = $(T₀ˢ) s",
                      "Right: lead/duration = −t_lb/(t_ub − t_lb), the place of the response peak in the CWE band; dashed line at 0.5",
                      whiskers == :iqr_nodots ?
                      @sprintf("Box = quartiles and median (weighted at a random instant), whiskers at 1.5 IQR, All = pooled; the values beyond the whiskers are not drawn: in the 7 cases %d of the %d CWE bands, and %d of the %d bands, which hold %.1f %% of the time in the bands; none in lead/duration", sum(b -> length(b.out), BC[1:7]), N_EVENTS, sum(b -> length(b.out), BR[1:7]), BR[8].n, 100sum(b -> sum(b.out), BR[1:7])/sum(sum(d.dur) for d ∈ D)) :
                      whiskers == :iqr ?
                      "Box = quartiles and median, whiskers at 1.5 IQR, dots = outliers, All = pooled; at a random instant the quartiles are weighted, and each dot is one band, whatever its weight" :
                      "Box = quartiles and median, whiskers at the 5th and 95th percentiles (weighted for the random instant), values beyond them not drawn; unlike the 1.5 IQR of the other boxplots; All = pooled",
                      "Checked: ω_𝓗 against instant_freq (first run of each case); every CWE band is one of the bands of its run; number of bands, medians, share of longer CWEs and lead/duration equal methodology.md §3.1 and MR §3",
                      "CWEs longer than the median band at a random instant, cases 1–7 [%]: " * join((@sprintf("%.0f", v) for v ∈ longer), ", "),
                      "Longest CWE band, cases 1–7 [s]: " * join((@sprintf("%.0f", maximum(d.cwe)) for d ∈ D), ", "),
                      "CWE bands [s]. Case: n, median, Q1, Q3, whiskers, outliers"], note(BC),
                     ["Band at a random instant [s] (n = bands)"], note(BR), ["Lead/duration"], note(BL)))
    return (; D, BC, BR, BL)
end

#############################################################################################
const FIGS = Dict(:fig02 => fig02_DTev, :fig07 => fig07_GEEs_FWGs, :fig08 => fig08_recon_demo,
                  :fig04 => fig04_tail_model, :fig05 => fig05_tension_drivers,
                  :fig06 => fig06_arrival_rate, :fig09 => fig09_box_widths,
                  :figA11 => figA11_box_AOmn, :figA12 => figA12_box_CWE_pars,
                  :figAx => figAx_box_carrier, :figA13 => figA13_box_perf_metrics,
                  :figN1 => figN1_isolation, :figN2 => figN2_surge_share,
                  :figN3 => figN3_GEV_GPD, :figN4 => figN4_CWE_durations)
for f ∈ RUN
    FIGS[f]()
end

end # module
