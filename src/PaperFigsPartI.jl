module PaperFigsPartI
# Figures of the Part I paper (DHGs), as specified in the paper repo's
# Part_I/claude_context/figures.md. Read-only on the library databases; writes only to the
# staging folder library/paper_figures/Part_I/<fig>/: the figure as an \input-able PGFPlots .tex,
# its .pdf and source.txt, as PaperFigsPartII.jl (the shared part is func/paper_figs.jl).
#
# Run from the repo root: `julia --project=.`, then `include("src/PaperFigsPartI.jl")`.
# Select the figures with `RUN` below. Data: FOWT 1 (1_OC4Semi), d100m, calibration cases, CET
# MaxFair, unless a figure says otherwise. Cases are labelled 1–7 in the paper (LAE … LEH).

using SQLite, DBInterface, DataFrames
using Statistics, Random, Printf, Dates, DelimitedFiles
using Distributions
using PGFPlotsX
using LaTeXStrings
import ColorSchemes

include("func/SQLiteQueries.jl")
include("func/paper_figs.jl")      # cases, paths, build, write_source, boxplots (shared with Part II)
include("HyperGroupsResponse.jl")  # the wave metrics and the fits as PostOFastCalibration.jl makes them
import .HyperGroupsResponse
include("StatsERGEEs.jl")          # the samples and fits of the marginals as BatchStatsERGEEs.jl makes them
import .StatsERGEEs
include("DHGModel.jl")             # the joint histograms and the models of the generator (FitDHGModel.jl)
import .DHGModel

#############################################################################################
# Settings
const RUN = (:fig04, :fig05, :fig06, :fig07, :fig08, :fig09, :fig10, :Fbox, :inputsA, :inputsB, :fig14,
             :fig16, :fig17, :fig20)   # figures to make (keys of FIGS, at the end)

isfile(joinpath(ROOT, "src", "PaperFigsPartI.jl")) ||
    error("Run from the WAVEGEM repo root (pwd() = $(ROOT))")
const SCRIPT = "src/PaperFigsPartI.jl"
const STAGE = get(ENV, "WAVEGEM_PAPER_STAGE", joinpath(ROOT, "library", "paper_figures", "Part_I"))
# The paper's PGFPlots set-up (read only; copied into STAGE for the builds)
const PAPER_PGF_SETUP = "/run/media/data_storage/ONISILOS/WAVEGEM/DISSEMINATION/Marine_Structures/dhg_papers_git/Part_I/figures/pgf_setup.tex"

# Colours: ColorSchemes.darkrainbow (its number in brackets) and black; the roles agreed with the
# author, 2026-12-24. The in-situ CWE, the long runs and the first pass keep their Part II colour.
const COLOURS = (
    dhg  = (186, 61, 59),    # red (10): the DHGs and the model they are drawn from
    cwe  = (65, 88, 142),    # blue (2): the in-situ CWE, the long runs (isolated CWE: open marks, dashed)
    rp1  = (224, 186, 83),   # gold (8): first-pass reconstruction, the GEE data (fills)
    rp1d = (168, 140, 62),   # gold darkened by 25 %: its lines and dots
    thr  = (0, 0, 0),        # black: threshold u and the limits of the screens
    wt3  = (224, 186, 83),   # gold (8): FOWT 3 (Fig. 17; FOWT 1 in the red of the DHGs)
    wt4  = (74, 122, 69),    # green (4): FOWT 4 (Fig. 17)
    so   = (74, 122, 69),    # green (4): 2nd-order part of the elevation (Fig. 8)
    # Fig. 10, one colour per case: the hue of its Tₚ group (as the shading), shades of it within
    c1 = (120, 35, 34), c2 = (224, 130, 128), c3 = (123, 102, 46), c4 = (168, 140, 62), c5 = (224, 186, 83),
    c6 = (35, 50, 90), c7 = (130, 155, 215),
)
const TP_TINTS = ("pfdhg", "pfrp1", "pfcwe")   # shading of the Tₚ groups 8, 10, 12 s: red, gold, blue

# The responses to the sets of trains of case `c`
hgr_path(c) = joinpath(fowt_dir(c), "HyperGroupsResponse", "HyperGroupsResp_$(CASES[c][2]).db")
const SETS_DIR = joinpath(LIB, "TotStats", FOWT_MDL, "PostSetsCalibration", "P1")
const DHG_DIR = joinpath(ROOT, "library", "DHGs", FOWT_MDL, "DHGs")   # DHGenerator's databases
const CALIB_DB = joinpath(LIB, "TotStats", FOWT_MDL, "CalibrationData", "P1", "CalibrationData.db")
const N_DHG = 200   # DHGs per case

# Row of case `c` in a summary table of PostSetsCalibration
function summary_row(name, c)
    m, h = readdlm(joinpath(SETS_DIR, name), ','; header = true)
    d = DataFrame(m, vec(String.(h)))
    return only(eachrow(d[d.case_id .== CASES[c][1], :]))
end

#############################################################################################
# F̅ⁱ boxplot (new; with the inputs figures it replaces Figs 12 and 15 of the old paper)
"""
    set_tensions(c)

F̅ⁱ = F/Fᵢʳᵉᶠ − 1 of case `c`: `long`, the in-situ CWE peaks and the threshold `u` (`case_tensions`,
with its checks); `p1`, the first-pass reconstructions; `dhg`, the DHGs (`Fi_nrm` of
`HyperGroupsResp_<case>.db`; the tension is the same in the `nln` and `lin` tables). Checked: the
reconstructions are of the same events as `long`; number, median and count over `u` of both sets
against the summary tables of `PostSetsCalibration`; Fᵢʳᵉᶠ the same everywhere.
"""
function set_tensions(c)
    code = CASES[c][1]
    L = case_tensions(c)
    hgr = hgr_path(c)
    p1 = sql(hgr, "SELECT run_id, local_id, Fi_nrm, Fi_ref FROM refogws_p1_nln_resp")
    dhg = sql(hgr, "SELECT dhg_id, Fi_nrm, Fi_ref FROM dhg_nln_resp WHERE case_id = ?", (code,))
    ev = sql(POOLED_DB, "SELECT run_id, local_id FROM Fmoor WHERE case_id = ?", (code,))
    (nrow(dhg) == N_DHG && nrow(p1) == nrow(ev) == nrow(innerjoin(p1, ev, on = [:run_id, :local_id])) &&
     all(isapprox.(vcat(p1.Fi_ref, dhg.Fi_ref), L.F_ref; atol = 1e-6))) ||
        error("Case $(c) ($(code)): the sets do not hold the events of the datasets, $(N_DHG) DHGs or the same Fᵢʳᵉᶠ")
    files = ("ReFoGWs_P1_summary.csv", "DHGs_summary.csv")
    for (x, f) ∈ zip((p1.Fi_nrm, dhg.Fi_nrm), files)
        s = summary_row(f, c)
        (length(x) == s.N && isapprox(median(x), s.Q2; atol = 1e-6) && isapprox(median(L.x), s.Q2_long; atol = 1e-6) &&
         count(>(L.u), x) == s.gt_F99) || error("Case $(c) ($(code)): the tensions differ from $(f)")
    end
    return (; u = L.u, long = L.x, p1 = Float64.(p1.Fi_nrm), dhg = Float64.(dhg.Fi_nrm),
            inputs = vcat(L.inputs, [hgr], [joinpath(SETS_DIR, f) for f ∈ files]))
end

# Legend entry of a set of boxes: a small filled square
box_legend(colour, fill, label) = ["\\addlegendimage{area legend, draw=$(colour), fill=$(fill)}", LegendEntry(label)]

# Legend of the sets above the axis, its `anchor` at `at` (axis fractions), `n` entries in a row
box_legend_style(at, n; anchor = "south") = "{font=\\footnotesize, draw=none, fill=none, at={$(at)}, anchor=$(anchor), legend columns=$(n), " *
                          "/tikz/every even column/.append style={column sep=6pt}}"

# Labels of the shaded Tₚ groups (`group_shade!`) along the top `y1` of an axis with cases 1–7
function tp_labels!(ax, y1)
    for (k, (Tp, r)) ∈ enumerate(TP_GROUPS)
        lab = k == 1 ? "\$T_p=$(Tp)\$ s" : "$(Tp) s"
        push!(ax, "\\node[anchor=north, inner sep=3pt, font=\\scriptsize, text=black!70] at (axis cs:$((first(r) + last(r))/2),$(y1)) {$(lab)};")
    end
end

# Notes for source.txt: n, median, quartiles, largest value and number of outliers per case
set_note(B, x) = [@sprintf("  %d: %d, %.3f, %.3f, %.3f, %.3f, %d", c, B[c].n, B[c].q2, B[c].q1, B[c].q3, maximum(x[c]), length(B[c].out)) for c ∈ 1:7]

function fig_Fbox()
    D = [set_tensions(c) for c ∈ 1:7]
    sum(d -> length(d.long), D) == N_EVENTS || error("$(sum(d -> length(d.long), D)) events, not $(N_EVENTS)")
    y0, y1 = 0.0, 4.6
    all(d -> all(y0 .< vcat(d.long, d.p1, d.dhg) .< y1), D) || error("F̅ⁱ outside the axis")

    ax = pair_axis("a", AXW, y0, y1, raw"$\overline{F}^i$"; ticks = CASE_TICKS)
    ax["legend style"] = box_legend_style("(0.5,1.02)", 3)
    ax["legend cell align"] = "left"
    ax["ytick"] = "{0,1,2,3,4}"
    sets = ((:long, -0.26, "pfcwe", "pfcwe", "in-situ CWE"), (:p1, 0.0, "pfrp1d", "pfrp1", "first-pass reconstruction"),
            (:dhg, 0.26, "pfdhg", "pfdhg", "DHG"))
    B = map(sets) do (f, δ, col, fil, lab)
        b = [box_stats(getfield(d, f)) for d ∈ D]
        foreach(c -> box!(ax, b[c], c + δ; hw = 0.1, colour = col, fill = "$(fil)!$(BOX_FILL)"), 1:7)
        push!(ax, box_legend(col, "$(fil)!$(BOX_FILL)", lab)...)
        b
    end
    for c ∈ 1:7
        push!(ax, "\\addplot[pfthr, densely dashed, thick, forget plot] coordinates {($(c - 0.43),$(D[c].u)) ($(c + 0.43),$(D[c].u))};")
    end

    name = "Fbox"
    dir = joinpath(STAGE, name)
    build(dir, name, TikzPicture(ax))
    write_source(dir, name; figure = "New figure Fbox (with inputsA, inputsB replaces the old Figs 12 and 15; I-121)",
        inputs = reduce(vcat, [d.inputs for d ∈ D]),
        subject = "cases 1–7, FOWT $(FOWT_MDL), $(DEPTH), CET $(CET_LABEL); $(N_EVENTS) in-situ CWEs, their first-pass reconstructions, $(N_DHG) DHGs per case",
        notes = vcat(["F̅ⁱ = F/Fᵢʳᵉᶠ − 1; per case left to right: in-situ CWE (blue), first-pass reconstruction (gold), DHG (red); dashed black line: threshold u of the case",
                      "Box = quartiles and median, whiskers at 1.5 IQR, dots = outliers; every value is drawn",
                      "The in-situ CWE peaks are all ≥ u by definition; the two sets run from rest are not selected on their response",
                      "Checked: CWE peaks against resp_extremes and GPD_Distros; reconstructions of the same events; n, median and count over u of both sets against the summaries of PostSetsCalibration",
                      "u, cases 1–7: " * join((@sprintf("%.3f", d.u) for d ∈ D), ", ")],
                     (vcat(["$(s[5]). Case: n, median, Q1, Q3, max, outliers"], set_note(B[k], [getfield(d, s[1]) for d ∈ D])) for (k, s) ∈ enumerate(sets))...))
    return (; D, B)
end

#############################################################################################
# Inputs figures (new): the wave metrics of the in-situ CWEs and of the DHGs
"""
    input_metrics(c)

Wave metrics of case `c`, on the 1st-order elevation of both sets (author, 2026-12-24), over the
equivalent JONSWAP of the case: `cwe` (`params_lin` of `CWEs_<case>.db`, over the stored CWE window:
the band [t_lb, t_ub] and one up- and one down-crossing on each side) and `dhg` (`dhg_lin_resp` of
`HyperGroupsResp_<case>.db`, over the record), each with `Hmax`, `H13` (over Hₛ), `E` = (H₁/₃/Hₛ)²
and the absolute `Smax`; `Hrem`/Hₛ of the generator's screen (`CalibrationData.db`). H₁/₃ of the CWEs is
√E̅, i.e. `Hs13` without the ripples, the definition of the DHGs; the column `H13` keeps the ripples
(`nH13`: the events where the two differ by over 1 %).
The Sₘₐₓ of the CWEs is `Smax_nrm` times the reference of the DHG table (the same, unrounded).
Checked: the events of the datasets; Hₛ the same in the three databases; Hmax and H₁/₃ of the CWEs
recomputed from the stored records; Hmax, H₁/₃, E̅ and Sₘₐₓ of the DHGs against the elevations and `stats`
of `DHGenerator` (`ΔHmax`…: the largest differences, OpenFAST resampling the elevation).
"""
function input_metrics(c)
    code, label = CASES[c]
    cwe_db, hgr, dhg_db = joinpath(fowt_dir(c), "CWEs", "CWEs_$(label).db"), hgr_path(c), joinpath(DHG_DIR, "DHG_$(label).db")
    ref = only(eachrow(sql(CALIB_DB, "SELECT Hs, Hrem FROM cases WHERE case_id = ?", (code,))))
    p = sql(cwe_db, "SELECT run_id, local_id, Hmax, H13, E_nrm, Smax_nrm, Hs_ref FROM params_lin WHERE CET = ?", (CET_LABEL,))
    ev = sql(POOLED_DB, "SELECT run_id, local_id FROM Fmoor WHERE case_id = ?", (code,))
    d = sql(hgr, "SELECT dhg_id, Hmax_nrm, H13_nrm, E_nrm, Smax_nrm*Smax_JS AS Smax, Smax_JS, Hs_ref FROM dhg_lin_resp WHERE case_id = ? ORDER BY dhg_id", (code,))
    (nrow(p) == nrow(ev) == nrow(innerjoin(p, ev, on = [:run_id, :local_id])) && d.dhg_id == 1:N_DHG &&
     all(isapprox.(vcat(p.Hs_ref, d.Hs_ref), ref.Hs; atol = 1e-9))) || error("Case $(c) ($(code)): events, DHGs or Hₛ differ")

    # The CWEs, from their stored 1st-order records
    db = SQLite.DB(cwe_db)
    st = SQLite.Stmt(db, "SELECT time, lin AS elev FROM time_histories WHERE CET = ? AND run_id = ? AND local_id = ?")
    H13 = sqrt.(p.E_nrm)
    for (k, e) ∈ enumerate(eachrow(p))
        t, η = Float64.(read_lin_elev(st, CET_LABEL, e.run_id, e.local_id)[1]), Float64.(read_lin_elev(st, CET_LABEL, e.run_id, e.local_id)[2])
        (abs(HyperGroupsResponse.max_wave_height(η, t)[3] - e.Hmax) < 2e-3 && abs(HyperGroupsResponse.Hs13(η)[1]/ref.Hs - H13[k]) < 2e-3) ||
            error("Case $(c) ($(code)): Hmax or H₁/₃ of EV_$(e.run_id)_$(e.local_id) differs from its record")
    end
    close(db)

    # The DHGs, as generated
    g = sql(dhg_db, "SELECT * FROM stats ORDER BY run_id")
    th = sql(dhg_db, "SELECT run_id, time, amp FROM time_histories ORDER BY run_id, time")
    Hg = [HyperGroupsResponse.max_wave_height(Float64.(x.amp), Float64.(x.time))[3]/ref.Hs for x ∈ groupby(th, :run_id)]
    maximum(Hg) ≤ ref.Hrem/ref.Hs + 1e-9 || error("Case $(c) ($(code)): a generated DHG has Hmax > Hrem")
    Δ = (Hmax = maximum(abs.(Hg .- d.Hmax_nrm)), H13 = maximum(abs.(g[:, 2] .- d.H13_nrm)),
         E = maximum(abs.(g[:, 5] .- d.E_nrm)), Emin = minimum(g[:, 5]))
    return (; cwe = (Hmax = p.Hmax ./ ref.Hs, H13, E = Float64.(p.E_nrm), Smax = p.Smax_nrm .* only(unique(d.Smax_JS))),
            dhg = (Hmax = Float64.(d.Hmax_nrm), H13 = Float64.(d.H13_nrm), E = Float64.(d.E_nrm), Smax = Float64.(d.Smax)),
            Hrem = ref.Hrem/ref.Hs, nH13 = count(abs.(p.H13 ./ ref.Hs ./ H13 .- 1) .> 0.01), Δ, inputs = [cwe_db, hgr, dhg_db, CALIB_DB, POOLED_DB])
end

# Boxes of the in-situ CWEs (left, blue) and the DHGs (right, red) for metric `f`; returns their statistics
function input_boxes!(ax, D, f)
    map(((:cwe, -0.2, "pfcwe"), (:dhg, 0.2, "pfdhg"))) do (set, δ, col)
        B = [box_stats(getfield(getfield(d, set), f)) for d ∈ D]
        foreach(c -> box!(ax, B[c], c + δ; hw = 0.15, colour = col, fill = "$(col)!$(BOX_FILL)"), 1:7)
        B
    end
end

const INPUT_W, INPUT_GAP = 138.0, 44.0   # [pt] axis width and gap of the pairs
# The two axes of an inputs figure, the legend above and between them
function input_axes(yl, yr, labl, labr)
    l = pair_axis("l", INPUT_W, yl..., labl; ticks = CASE_TICKS)
    r = pair_axis("r", INPUT_W, yr..., labr; at = "l", gap = INPUT_GAP, ticks = CASE_TICKS)
    l["legend style"] = box_legend_style("($((INPUT_W + INPUT_GAP/2)/INPUT_W),1.02)", 2)
    l["legend cell align"] = "left"
    push!(l, box_legend("pfcwe", "pfcwe!$(BOX_FILL)", "in-situ CWE")..., box_legend("pfdhg", "pfdhg!$(BOX_FILL)", "DHG")...)
    return l, r
end
const INPUT_NOTES = ["1st-order elevation for both sets (author, 2026-12-24): the CWEs over their stored window ([t_lb, t_ub] and one up- and one down-crossing on each side), the DHGs over the 256 s record as OpenFAST read it",
                     "Box = quartiles and median, whiskers at 1.5 IQR, dots = outliers; every value is drawn",
                     "Checked: Hmax and H₁/₃ of every CWE recomputed from its stored record; the DHGs against DHGenerator's elevations and stats"]

function fig_inputsA()
    D = [input_metrics(c) for c ∈ 1:7]
    sum(d -> length(d.cwe.Hmax), D) == N_EVENTS || error("Not $(N_EVENTS) events")
    yl, yr = (0.6, 2.4), (0.6, 2.0)
    for (f, y) ∈ ((:Hmax, yl), (:H13, yr)), d ∈ D
        all(y[1] .< vcat(getfield(d.cwe, f), getfield(d.dhg, f)) .< y[2]) || error("$(f) outside its axis: $(extrema(vcat(getfield(d.cwe, f), getfield(d.dhg, f))))")
    end
    l, r = input_axes(yl, yr, raw"$\overline{H}_{max}$", raw"$\overline{H}_{1/3}$")
    BH, B3 = input_boxes!(l, D, :Hmax), input_boxes!(r, D, :H13)
    for c ∈ 1:7
        push!(l, "\\addplot[pfthr, densely dashed, thick, forget plot] coordinates {($(c - 0.43),$(D[c].Hrem)) ($(c + 0.43),$(D[c].Hrem))};")
    end

    name = "inputsA"
    dir = joinpath(STAGE, name)
    build(dir, name, TikzPicture(l, r))
    val(set, f) = [getfield(getfield(d, set), f) for d ∈ D]
    hd(s) = "$(s). Case: n, median, Q1, Q3, max, outliers"
    write_source(dir, name; figure = "New figure inputsA (with Fbox, inputsB replaces the old Figs 12 and 15; I-121)",
        inputs = reduce(vcat, [d.inputs for d ∈ D]),
        subject = "cases 1–7, FOWT $(FOWT_MDL), $(DEPTH), CET $(CET_LABEL); $(N_EVENTS) in-situ CWEs, $(N_DHG) DHGs per case",
        notes = vcat(["Left Hmax/Hₛ, right H₁/₃/Hₛ; blue in-situ CWE, red DHG; dashed black: H_rem/Hₛ of the case (screen of the generator)"], INPUT_NOTES,
                     ["H₁/₃ of both sets without ripples (Hs13); the column H13 of params_lin keeps them: over 1 % apart in $(sum(d -> d.nH13, D)) of $(N_EVENTS) events",
                      "H_rem/Hₛ, cases 1–7: " * join((@sprintf("%.3f", d.Hrem) for d ∈ D), ", "),
                      @sprintf("Largest difference between OpenFAST's and the generated elevation: Hmax/Hₛ %.3f, H₁/₃/Hₛ %.3f", maximum(d -> d.Δ.Hmax, D), maximum(d -> d.Δ.H13, D)),
                      "  H₁/₃ of so few waves (6–17 in the DHGs with the largest differences) is the mean of the 2–6 highest: one ripple more in the calm part changes that number, and H₁/₃ jumps",
                      "DHGs above the largest CWE of their case, cases 1–7: Hmax " * join((count(>(maximum(d.cwe.Hmax)), d.dhg.Hmax) for d ∈ D), ", ") *
                      "; H₁/₃ " * join((count(>(maximum(d.cwe.H13)), d.dhg.H13) for d ∈ D), ", ")],
                     (vcat([hd(n)], set_note(b, val(s, f))) for (n, b, s, f) ∈ (("Hmax/Hₛ, in-situ CWE", BH[1], :cwe, :Hmax), ("Hmax/Hₛ, DHG", BH[2], :dhg, :Hmax),
                                                                          ("H₁/₃/Hₛ, in-situ CWE", B3[1], :cwe, :H13), ("H₁/₃/Hₛ, DHG", B3[2], :dhg, :H13)))...))
    return (; D, BH, B3)
end

# The CWEs' normalised Sₘₐₓ of case `c` recomputed from the stored 1st-order records with the function
# of the pipeline (`spectral_parameters`): the largest difference from `params_lin` (3 decimals)
function check_smax(c)
    label = CASES[c][2]
    r = only(eachrow(sql(CALIB_DB, "SELECT Hs, Tp, gamma, fcut, Te FROM cases WHERE case_id = ?", (CASES[c][1],))))
    depth = only(sql(CALIB_DB, "SELECT depth FROM fowt").depth)
    JP = (r.Hs, r.Tp, r.gamma, 1/r.fcut, r.Te, depth, 9.81)
    path = joinpath(fowt_dir(c), "CWEs", "CWEs_$(label).db")
    p = sql(path, "SELECT run_id, local_id, Smax_nrm FROM params_lin WHERE CET = ?", (CET_LABEL,))
    db = SQLite.DB(path)
    st = SQLite.Stmt(db, "SELECT time, lin AS elev FROM time_histories WHERE CET = ? AND run_id = ? AND local_id = ?")
    Δ = map(eachrow(p)) do e
        t, η = read_lin_elev(st, CET_LABEL, e.run_id, e.local_id)
        abs(HyperGroupsResponse.spectral_parameters(η, t, JP)[1][5] - e.Smax_nrm)
    end
    close(db)
    return maximum(Δ)
end

function fig_inputsB()
    D = [input_metrics(c) for c ∈ 1:7]
    sum(d -> length(d.cwe.E), D) == N_EVENTS || error("Not $(N_EVENTS) events")
    ΔS = maximum(check_smax, 1:7)
    ΔS < 1e-3 || error("Sₘₐₓ of the CWEs differs from the stored records by up to $(ΔS)")
    for c ∈ 1:7   # E̅ of the DHGs against the summary of the set
        s = summary_row("DHGs_summary.csv", c)
        abs(count(>(s.Ethr), D[c].dhg.E) - s.gt_E1) ≤ 1 || error("Case $(c): the DHGs over Ethr differ from DHGs_summary.csv")
    end
    yl, yr = (0.5, 4.0), (0.0, 0.85)
    for (f, y) ∈ ((:E, yl), (:Smax, yr)), d ∈ D
        all(y[1] .< vcat(getfield(d.cwe, f), getfield(d.dhg, f)) .< y[2]) || error("$(f) outside its axis: $(extrema(vcat(getfield(d.cwe, f), getfield(d.dhg, f))))")
    end
    l, r = input_axes(yl, yr, raw"$\overline{E}$", raw"$S_{max}$")
    l["ytick"] = "{1,2,3,4}"
    BE, BS = input_boxes!(l, D, :E), input_boxes!(r, D, :Smax)
    for (ax, y) ∈ ((l, 1.0), (r, 0.5))   # limits of the screens
        push!(ax, "\\addplot[pfthr, densely dashed, thick, forget plot] coordinates {(0.5,$(y)) (7.5,$(y))};")
    end

    name = "inputsB"
    dir = joinpath(STAGE, name)
    build(dir, name, TikzPicture(l, r))
    val(set, f) = [getfield(getfield(d, set), f) for d ∈ D]
    hd(s) = "$(s). Case: n, median, Q1, Q3, max, outliers"
    cnt(g) = join((g(d) for d ∈ D), ", ")
    write_source(dir, name; figure = "New figure inputsB (with Fbox, inputsA replaces the old Figs 12 and 15; I-121)",
        inputs = vcat(reduce(vcat, [d.inputs for d ∈ D]), [joinpath(SETS_DIR, "DHGs_summary.csv")]),
        subject = "cases 1–7, FOWT $(FOWT_MDL), $(DEPTH), CET $(CET_LABEL); $(N_EVENTS) in-situ CWEs, $(N_DHG) DHGs per case",
        notes = vcat(["Left E̅ = (H₁/₃/Hₛ)², right the absolute Sₘₐₓ; blue in-situ CWE, red DHG; dashed black: limits of the generator's screens, E̅ = 1 and Sₘₐₓ = 0.5"], INPUT_NOTES,
                     [@sprintf("Also checked: Sₘₐₓ of every CWE, over that of the JONSWAP, recomputed from its record (largest difference %.1g, stored to 3 decimals); the DHGs over Ethr against DHGs_summary.csv (±1, Ethr rounded)", ΔS),
                      "The screens act on the generated elevation; below 1/32 Hz OpenFAST removes the input. Smallest E̅ as generated, cases 1–7: " * cnt(d -> @sprintf("%.3f", d.Δ.Emin)),
                      "E̅ < 1, cases 1–7: CWEs " * cnt(d -> count(<(1), d.cwe.E)) * "; DHGs " * cnt(d -> count(<(1), d.dhg.E)) * " (smallest " * cnt(d -> @sprintf("%.3f", minimum(d.dhg.E))) * ")",
                      "Sₘₐₓ > 0.5, cases 1–7: CWEs " * cnt(d -> count(>(0.5), d.cwe.Smax)) * "; DHGs " * cnt(d -> count(>(0.5), d.dhg.Smax)),
                      "DHGs above the largest CWE of their case, cases 1–7: E̅ " * cnt(d -> count(>(maximum(d.cwe.E)), d.dhg.E)) * "; Sₘₐₓ " * cnt(d -> count(>(maximum(d.cwe.Smax)), d.dhg.Smax))],
                     (vcat([hd(n)], set_note(b, val(s, f))) for (n, b, s, f) ∈ (("E̅, in-situ CWE", BE[1], :cwe, :E), ("E̅, DHG", BE[2], :dhg, :E),
                                                                          ("Sₘₐₓ, in-situ CWE", BS[1], :cwe, :Smax), ("Sₘₐₓ, DHG", BS[2], :dhg, :Smax)))...))
    return (; D, BE, BS)
end

#############################################################################################
# Fig. 16 (fig:DHG_eff): left, the difference of the DHGs' quantiles of F̅ⁱ from those of the in-situ CWE
# peaks; right, the efficiency EL (share of the trains over u) of the DHGs, the first-pass reconstructions
# and the isolated CWEs
function fig16_DHG_eff()
    D = [set_tensions(c) for c ∈ 1:7]
    iso = map(1:7) do c
        x = Float64.(sql(hgr_path(c), "SELECT Fi_nrm FROM cwe_iso_nln_resp").Fi_nrm)
        s = summary_row("CWEs_iso_summary.csv", c)
        (length(x) == length(D[c].long) == s.N && isapprox(median(x), s.Q2; atol = 1e-6) && count(>(D[c].u), x) == s.gt_F99) ||
            error("Case $(c): the isolated CWEs differ from CWEs_iso_summary.csv")
        x
    end
    EL(x, c) = 100count(>(D[c].u), x)/length(x)
    E = (dhg = [EL(D[c].dhg, c) for c ∈ 1:7], p1 = [EL(D[c].p1, c) for c ∈ 1:7], iso = [EL(iso[c], c) for c ∈ 1:7])
    for (f, e) ∈ (("DHGs_summary.csv", E.dhg), ("ReFoGWs_P1_summary.csv", E.p1), ("CWEs_iso_summary.csv", E.iso)), c ∈ 1:7
        isapprox(e[c], summary_row(f, c).EL0; atol = 1e-6) || error("Case $(c): EL differs from $(f)")
    end
    Q(p) = [(d = quantile(d.dhg, p), l = quantile(d.long, p)) for d ∈ D]
    Q50, Q95 = Q(0.5), Q(0.95)
    ΔQ(q) = [100(x.d/x.l - 1) for x ∈ q]
    Δ50, Δ95 = ΔQ(Q50), ΔQ(Q95)
    all(c -> isapprox(Δ50[c], summary_row("DHGs_summary.csv", c).dQ2; atol = 1e-6), 1:7) || error("ΔQ₅₀ differs from dQ2 of DHGs_summary.csv")

    yl, yr = (-20.0, 55.0), (0.0, 100.0)
    all(yl[1] .< vcat(Δ50, Δ95) .< yl[2]) && all(yr[1] .< vcat(E...) .< yr[2]) || error("Fig. 16: values outside the axes")
    w = INPUT_W - 3   # [pt] the labels of the left axis are wider than in the inputs figures
    l = pair_axis("l", w, yl..., raw"$\Delta Q$ [\%]"; ticks = CASE_TICKS)
    r = pair_axis("r", w, yr..., raw"$EL$ [\%]"; at = "l", gap = INPUT_GAP, ticks = CASE_TICKS)
    # Bars from 0, side by side in each case: (values, line, fill, label)
    function bars!(ax, sets, hw; at = "(0.5,1.02)", anchor = "south")
        n = length(sets)
        ax["legend style"] = replace(box_legend_style(at, n; anchor), "column sep=6pt" => "column sep=3pt")
        ax["legend cell align"] = "left"
        ax["legend image code/.code"] = raw"\draw[#1] (0pt,-2pt) rectangle (7pt,4pt);"
        ax["xtick style"] = "{draw=none}"
        for (k, (y, col, fil, lab)) ∈ enumerate(sets)
            for c ∈ 1:7
                x = c + (2k - n - 1)*hw
                push!(ax, "\\addplot[draw=$(col), fill=$(fil), forget plot] coordinates {($(x - hw),0) ($(x - hw),$(y[c])) ($(x + hw),$(y[c])) ($(x + hw),0)} -- cycle;")
            end
            push!(ax, "\\addlegendimage{draw=$(col), fill=$(fil)}", LegendEntry(lab))   # not `area legend`: its swatch is wider
        end
        tp_labels!(ax, ax["ymax"])
    end
    bars!(l, ((Δ50, "pfdhg", "pfdhg!30", raw"$\Delta Q_{50}$"), (Δ95, "pfdhg", "pfdhg", raw"$\Delta Q_{95}$")), 0.19)
    push!(l, "\\addplot[black, thin, forget plot] coordinates {(0.5,0) (7.5,0)};")
    # The order and colours of Fbox; the isolated CWE paler than the in-situ one
    bars!(r, ((E.iso, "pfcwe", "pfcwe!45", "isolated CWE"), (E.p1, "pfrp1d", "pfrp1", "first-pass"), (E.dhg, "pfdhg", "pfdhg", "DHG")), 0.13;
          at = "(1.0,1.02)", anchor = "south east")   # as wide as the panel

    name = "fig16_DHG_eff"
    dir = joinpath(STAGE, name)
    build(dir, name, TikzPicture(l, r))
    write_source(dir, name; figure = "Fig. 16 (fig:DHG_eff)",
        inputs = vcat(reduce(vcat, [d.inputs for d ∈ D]), [joinpath(SETS_DIR, "CWEs_iso_summary.csv")]),
        subject = "cases 1–7, FOWT $(FOWT_MDL), $(DEPTH), CET $(CET_LABEL); $(N_DHG) DHGs per case, $(N_EVENTS) CWEs in situ and isolated, their first-pass reconstructions",
        notes = vcat(["Left: ΔQ = (Q_DHG − Q_long)/Q_long of F̅ⁱ, empirical quantiles (Julia's default, linear), all DHGs of a case against its in-situ CWE peaks",
                      "Right: EL, the share of the trains with F̅ⁱ > u (u the case's F̅ⁱ₉₉ₜₕ); shaded: the Tₚ groups",
                      "Checked: tensions and counts as Fbox; EL and ΔQ₅₀ against the summaries of PostSetsCalibration (EL0, dQ2). Q₉₅ is computed here, stored nowhere",
                      "Case: ΔQ₅₀, ΔQ₉₅ [%] | Q₅₀ DHG, in situ | Q₉₅ DHG, in situ"],
                     [@sprintf("  %d: %+.1f, %+.1f | %.3f, %.3f | %.3f, %.3f", c, Δ50[c], Δ95[c], Q50[c].d, Q50[c].l, Q95[c].d, Q95[c].l) for c ∈ 1:7],
                     ["Case: EL [%] DHG, first-pass, isolated CWE"],
                     [@sprintf("  %d: %.1f, %.1f, %.1f", c, E.dhg[c], E.p1[c], E.iso[c]) for c ∈ 1:7]))
    return (; Δ50, Δ95, E)
end

#############################################################################################
# Fig. 17 (fig:DHG_validation): the efficiency EL of the DHGs on the validation pairs, FOWTs 1, 3, 4
# Validation sea states of the paper => code and label; FOWT => folder, depth and its sea states
const VAL_CASES = (("LCF", "Hs6_Tp10"), ("LEF", "Hs6_Tp12"), ("LGJ", "Hs10_Tp14"), ("LIL", "Hs12_Tp16"))
const VAL_FOWTS = ((mdl = "1_OC4Semi", depth = "d100m", N = 2:4), (mdl = "3_OC4Semi_OG", depth = "d200m", N = 1:4),
                   (mdl = "4_IEA_UMaineSemi", depth = "d200m", N = 1:4))

"""
    validation_EL(F, n)

EL [%] of the DHGs of FOWT `F` on the validation sea state `n`: the share with F̅ⁱ > u, from `dhg_nln_resp`
of `HyperGroupsResp_<case>.db` and the threshold of `OFastResp_<case>.db`, u = F₉₉ₜₕ/Fᵢʳᵉᶠ − 1 (both databases
tracked by git). Checked: $(N_DHG) DHGs; u against `long_stats` of `PostOFastValidation/DHGs_post.db` (3
decimals); EL against `PostSetsValidation/DHGs_summary.csv`. `Ncwe`: the CWEs of the long runs.
"""
function validation_EL(F, n)
    code, label = VAL_CASES[n]
    dir = joinpath(LIB, code, F.depth, "validation", "0", F.mdl)
    hgr, ofr = joinpath(dir, "HyperGroupsResponse", "HyperGroupsResp_$(label).db"), joinpath(dir, "OFastResp_$(label).db")
    tot = joinpath(LIB, "TotStats", F.mdl)
    post, csv = joinpath(tot, "PostOFastValidation", "DHGs_post.db"), joinpath(tot, "PostSetsValidation", "DHGs_summary.csv")
    d = sql(hgr, "SELECT Fi_nrm, Fi_ref FROM dhg_nln_resp WHERE case_id = ?", (code,))
    e = only(eachrow(sql(ofr, "SELECT threshold, Ncwe FROM ext_resp_stats WHERE CET = ?", (CET_LABEL,))))
    u = e.threshold/only(unique(d.Fi_ref)) - 1
    EL = 100count(>(u), d.Fi_nrm)/nrow(d)
    m, h = readdlm(csv, ','; header = true)
    S = DataFrame(m, vec(String.(h)))
    (nrow(d) == N_DHG && abs(u - only(sql(post, "SELECT Fi_norm_99th AS u FROM long_stats WHERE case_id = ?", (code,)).u)) < 6e-4 &&
     isapprox(EL, only(S.EL0[S.case_id .== code]); atol = 1e-6)) || error("$(F.mdl), $(code): u or EL differs from the stored values")
    return (; EL, u, Ncwe = e.Ncwe, inputs = [hgr, ofr, post, csv])
end

function fig17_DHG_validation()
    V = [[validation_EL(F, n) for n ∈ F.N] for F ∈ VAL_FOWTS]
    # FOWT 1 on N1: calibration case 3, the same sea state (its threshold from the 20 calibration runs)
    VAL_CASES[1][1] == CASES[3][1] || error("Fig. 17: N1 is not calibration case 3")
    C = set_tensions(3)
    ELc = 100count(>(C.u), C.dhg)/length(C.dhg)
    isapprox(ELc, summary_row("DHGs_summary.csv", 3).EL0; atol = 1e-6) || error("Fig. 17: EL of case 3 differs from DHGs_summary.csv")
    y0, y1 = 0.0, 100.0
    w, h = 190.0, PAIR_H   # [pt] 0.65 of the text width with the labels
    ax = @pgf Axis({ name = "a", width = "$(w)pt", height = "$(h)pt", scale_only_axis, axis_on_top,
                     tick_label_style = { font = raw"\footnotesize" }, label_style = { font = raw"\small" },
                     xmin = 0.5, xmax = 4.5, xtick = "{1,2,3,4}", xticklabels = "{$(join(("{N$(n)\\\\\\scriptsize\$$(h), $(T)\$}" for (n, (h, T)) ∈ enumerate(((6, 10), (6, 12), (10, 14), (12, 16)))), ","))}",
                     "xticklabel style" = "{align=center}", "xtick style" = "{draw=none}", xlabel = raw"Validation sea state ($H_s$ [m], $T_p$ [s])",
                     ymin = y0, ymax = y1, ylabel = raw"$EL$ [\%]", "legend cell align" = "left" })
    ax["legend style"] = box_legend_style("(0.5,1.02)", 2)
    push!(ax, shade(0.5, 2.5, y0, y1),
          "\\node[anchor=north, inner sep=3pt, font=\\scriptsize, text=black!70] at (axis cs:1.5,$(y1)) {within calibration range};")
    ax["legend image code/.code"] = raw"\draw[#1] (0pt,-2pt) rectangle (7pt,4pt);"
    hw = 0.13   # half the width of a bar
    bar!(k, n, y, sty) = (c = n + 2(k - 2)*hw; push!(ax, "\\addplot[$(sty), forget plot] coordinates {($(c - hw),0) ($(c - hw),$(y)) ($(c + hw),$(y)) ($(c + hw),0)} -- cycle;"))
    STY = ("draw=pfdhg, fill=pfdhg", "draw=pfrp1d, fill=pfwt3", "draw=pfwt4, fill=pfwt4")
    CAL = "draw=pfdhg, densely dashed, semithick, fill=pfdhg!15"
    bar!(1, 1, ELc, CAL)
    for (k, (F, v)) ∈ enumerate(zip(VAL_FOWTS, V)), (n, x) ∈ zip(F.N, v)
        bar!(k, n, x.EL, STY[k])
    end
    for (sty, lab) ∈ ((STY[1], "OC4, 100 m"), (CAL, "OC4, 100 m, calibration"), (STY[2], "OC4, 200 m"), (STY[3], "IEA 15 MW, 200 m"))
        push!(ax, "\\addlegendimage{$(sty)}", LegendEntry(lab))
    end

    name = "fig17_DHG_validation"
    dir = joinpath(STAGE, name)
    build(dir, name, TikzPicture(ax))
    write_source(dir, name; figure = "Fig. 17 (fig:DHG_validation)", inputs = vcat(reduce(vcat, [x.inputs for v ∈ V for x ∈ v]), C.inputs),
        subject = "DHGs ($(N_DHG) per pair) on the validation sea states N1–N4 = LCF, LEF, LGJ, LIL; FOWT 1 (d100m, N2–N4), FOWTs 3, 4 (d200m); CET $(CET_LABEL)",
        notes = vcat(["EL: share of the DHGs with F̅ⁱ > u, u from the long runs of the same FOWT and sea state (5 runs)",
                      "Shaded: N1, N2, sea states within the calibration range (Tₚ 8–12 s, Hₛ 5–8 m; I-65). OC4, 100 m = FOWT 1, OC4, 200 m = FOWT 3, IEA 15 MW, 200 m = FOWT 4",
                      @sprintf("Dashed: FOWT 1 on N1 is calibration case 3, not a validation result: EL %.1f %%, u %.4f, from the 20 calibration runs (the validation pairs: 5 runs)", ELc, C.u),
                      "Checked: EL against DHGs_summary.csv of PostSetsValidation, u against long_stats of PostOFastValidation",
                      "FOWT, sea state: EL [%], u, CWEs behind u"],
                     [@sprintf("  %s, N%d (%s): %.1f, %.4f, %d", F.mdl, n, VAL_CASES[n][1], x.EL, x.u, x.Ncwe) for (F, v) ∈ zip(VAL_FOWTS, V) for (n, x) ∈ zip(F.N, v)]))
    return V
end

#############################################################################################
# Fig. 9 (fig:multi_stat), case 6: the peak tensions of the DHGs. Top: all of them and the first-pass
# reconstructions, with their GEVs; bottom: the DHGs over u and the in-situ CWE peaks, with their
# GPDs. Left the histograms and densities, right the Q–Q.
const FIG9_CASE = 6

"""
    dhg_long_fits()

The DHGs (`set_fits`) and the in-situ CWE peaks (`cwe_gpd`) of cases 1–7 with their fits. Checked
besides: the long-run GPD of `GPD_Distros` against `GPD_long_Fi_norm` of `DHGs_post.db` and against its
refit to the peaks.
"""
function dhg_long_fits()
    G = [set_fits(k, :dhg) for k ∈ 1:7]       # checked against DHGs_post.db
    L = [cwe_gpd(k, G[k].F_ref) for k ∈ 1:7]  # against GPD_Distros
    for k ∈ 1:7
        s, l = G[k].sl, L[k]
        q = HyperGroupsResponse.gpd_summary(l.x, l.u)
        all(isapprox.((q.pars[1], q.pars[2], q.quants[3]), (l.ξ, l.σ, l.p99); atol = 1e-3)) ||
            error("Case $(k) ($(CASES[k][1])): the long-run GPD refitted to its peaks differs from GPD_Distros")
        (all(round.((l.ξ, l.σ, l.p99, l.NMSE); digits = 3) .≈ (s.xi, s.sigma, s.Q99th, s.NMSE)) && length(l.x) == s.n &&
         length(G[k].x) == N_DHG) || error("Case $(k) ($(CASES[k][1])): the DHGs or the long-run GPD differ between the databases")
    end
    return G, L
end

function fig09_multi_stat(; c = FIG9_CASE)
    G, L = dhg_long_fits()
    R = [set_fits(k, :p1) for k ∈ 1:7]        # against ReFoGWs_P1_post.db
    lgev = sql(SET_FITS.dhg[2], "SELECT case_id, xi, NMSE FROM GEV_long_Fi_norm ORDER BY case_no")
    (all(k -> G[k].u == R[k].u, 1:7) && lgev.case_id == [CASES[k][1] for k ∈ 1:7]) || error("Fig. 9: u or the cases differ between the databases")
    sum(r -> length(r.x), R) == N_EVENTS || error("$(sum(r -> length(r.x), R)) reconstructions, not $(N_EVENTS)")
    g, r, l = G[c], R[c], L[c]
    code, label = CASES[c]

    H, GX, GY = 112.0, 46.0, 40.0   # [pt] panel height, gaps
    pts(x, y) = join(("($(a),$(b))" for (a, b) ∈ zip(x, y)), " ")
    axis(name, opts) = @pgf Axis(merge({ name = name, width = "136pt", height = "$(H)pt", scale_only_axis, axis_on_top,
                     tick_label_style = { font = raw"\footnotesize" }, label_style = { font = raw"\small" }, legend_cell_align = "left",
                     legend_style = { font = raw"\footnotesize", draw = "none", fill = "none" } }, opts))
    # Two samples with their fits: (sample, distribution, line, fill, its opacity, label), the second
    # drawn in front, with the lighter fill
    function hist_panel(name, sets, e, opts)
        dens(x) = [count(v -> e[i] ≤ v < e[i+1], x) for i ∈ 1:length(e)-1] ./ (length(x)*step(e))
        h = [dens(s.x) for s ∈ sets]
        all(d -> isapprox(sum(d)*step(e), 1), h) || error("Fig. 9: peaks outside the histogram")
        xg = range(e[1], e[end]; length = 300)
        ymax = 1.08max(maximum(maximum.(h)), maximum(maximum(pdf.(s.d, xg)) for s ∈ sets))
        ax = axis(name, merge(opts, @pgf { xmin = e[1], xmax = e[end], ymin = 0, ymax = ymax, xlabel = raw"$\overline{F}^i$", ylabel = raw"$f(\overline{F}^i)$" }))
        for (s, d) ∈ zip(sets, h)
            push!(ax, "\\addplot[ybar interval, fill=$(s.fil), fill opacity=$(s.op), draw=$(s.col), draw opacity=0.6, forget plot] coordinates {$(pts(e, vcat(d, d[end])))};")
        end
        for s ∈ sets
            push!(ax, "\\addplot[color=$(s.col), very thick, forget plot] coordinates {$(pts(xg, pdf.(s.d, xg)))};")
        end
        ax["legend image code/.code"] = "{\\draw[#1] (0pt,-2.5pt) rectangle (10pt,3.5pt);}"
        for s ∈ reverse(sets)
            push!(ax, "\\addlegendimage{fill=$(s.fil), fill opacity=$(s.op), draw=$(s.col)}", "\\addlegendentry{$(s.lab)}")
        end
        push!(ax, "\\addplot[pfthr, densely dashed, thick, forget plot] coordinates {($(g.u),0) ($(g.u),$(ymax))};")
        return ax
    end
    qq(s) = (n = length(s.x); (quantile.(s.d, (1:n) ./ (n + 1)), sort(s.x)))
    function qq_panel(name, sets, lo, hi, fam, opts)
        Q = [qq(s) for s ∈ sets]
        all(q -> all(lo .≤ vcat(q...) .≤ hi), Q) || error("Fig. 9: quantiles outside the axis")
        ax = axis(name, merge(opts, @pgf { xmin = lo, xmax = hi, ymin = lo, ymax = hi, legend_pos = "north west",
                                           xlabel = "\$Q_\\mathrm{$(fam)}(p)\$", ylabel = raw"$\hat{Q}(p)$" }))
        push!(ax, "\\addplot[black!50, densely dashed, forget plot] coordinates {($(lo),$(lo)) ($(hi),$(hi))};")
        for (s, q) ∈ zip(sets, Q)
            push!(ax, "\\addplot[only marks, mark=*, mark size=0.9pt, color=$(s.col), forget plot] coordinates {$(pts(q...))};")
        end
        return ax
    end
    dhg(x, d) = (; x, d, col = "pfdhg", fil = "pfdhg", op = 0.3, lab = "DHG")
    top = [(; x = r.x, d = r.gev.dist, col = "pfrp1d", fil = "pfrp1", op = 0.45, lab = "first-pass"), dhg(g.x, g.gev.dist)]
    bot = [(; x = l.x, d = l.d, col = "pfcwe", fil = "pfcwe", op = 0.45, lab = "in-situ CWE"), dhg(g.xu, g.gpd.dist)]

    lo = 0.2*floor(5minimum(vcat(g.x, r.x)))
    hi = 0.2*ceil(5maximum(vcat(g.x, r.x, l.x, (qq(s)[1][end] for s ∈ vcat(top, bot))...)))
    eb = range(g.u; step = 0.1, length = ceil(Int, (hi - g.u)/0.1) + 1)
    a = hist_panel("a", top, range(lo, hi; step = 0.1), @pgf {})
    b = qq_panel("b", top, lo, hi, "GEV", @pgf { at = "{(a.south east)}", anchor = "south west", xshift = "$(GX)pt" })
    d = hist_panel("c", bot, eb, @pgf { at = "{(a.south west)}", anchor = "north west", yshift = "-$(GY)pt" })
    d["xmin"], d["xmax"] = lo, hi   # as above
    f = qq_panel("d", bot, 0.8, hi, "GPD", @pgf { at = "{(c.south east)}", anchor = "south west", xshift = "$(GX)pt" })

    name = "fig09_multi_stat"
    dir = joinpath(STAGE, name)
    build(dir, name, TikzPicture(a, b, d, f))
    write_source(dir, name; figure = "Fig. 9 (fig:multi_stat)",
        inputs = unique(vcat(reduce(vcat, [x.inputs for x ∈ G]), reduce(vcat, [x.inputs for x ∈ R]), reduce(vcat, [x.inputs for x ∈ L]))),
        subject = "case $(c) ($(code), $(label)), FOWT $(FOWT_MDL), $(DEPTH), CET $(CET_LABEL) (table: cases 1–7)",
        notes = vcat(["F̅ⁱ = F/Fᵢʳᵉᶠ − 1 (Fᵢʳᵉᶠ = $(g.F_ref) kN); dashed black line: u = F̅ⁱ₉₉ₜₕ = $(@sprintf("%.3f", g.u)); histograms of unit area, bins of 0.1 (bottom: from u)",
                      "Top: all $(length(g.x)) DHGs (red) and the $(length(r.x)) first-pass reconstructions (gold), GEVs; bottom: the $(length(g.xu)) DHGs ≥ u (red) and the $(length(l.x)) in-situ CWE peaks of the long runs (blue), GPDs over u, both given F̅ⁱ ≥ u. The GPD of the first-pass reconstructions is not drawn",
                      "Right: sorted peaks against the quantiles of their own fit, plotting positions i/(n+1); dashed grey: 1:1",
                      "Checked: the fits, refitted with the functions of PostOFastCalibration.jl, equal DHGs_post.db and ReFoGWs_P1_post.db for the 7 cases (parameters, quantiles, metrics; 3 decimals); the long-run GPDs of GPD_Distros equal GPD_long_Fi_norm and their refit to the peaks",
                      "Case: GEV of all DHGs ξ, σ, μ, 99 %, NMSE | GEV of the first pass ξ, σ, μ, 99 %, NMSE | long-run GEV ξ, NMSE"],
                     [@sprintf("  %d: %.3f, %.3f, %.3f, %.3f, %.3f | %.3f, %.3f, %.3f, %.3f, %.3f | %.3f, %.3f", k, G[k].sv.xi, G[k].sv.sigma, G[k].sv.mu, G[k].sv.Q99th, G[k].sv.NMSE,
                               R[k].sv.xi, R[k].sv.sigma, R[k].sv.mu, R[k].sv.Q99th, R[k].sv.NMSE, lgev.xi[k], lgev.NMSE[k]) for k ∈ 1:7],
                     ["Case: u | GPD of the DHGs ≥ u n, ξ, σ, 99 %, NMSE | long-run GPD n, ξ, σ, 99 %, NMSE | difference of the 99 % [%]"],
                     [@sprintf("  %d: %.3f | %d, %.3f, %.3f, %.3f, %.3f | %d, %.3f, %.3f, %.3f, %.3f | %+.1f", k, G[k].sp.u, G[k].sp.n, G[k].sp.xi, G[k].sp.sigma, G[k].sp.Q99th, G[k].sp.NMSE,
                               G[k].sl.n, G[k].sl.xi, G[k].sl.sigma, G[k].sl.Q99th, G[k].sl.NMSE, 100(G[k].gpd.quants[3]/L[k].p99 - 1)) for k ∈ 1:7]))
    return (; G, R, L)
end

#############################################################################################
# Fig. 10 (fig:DHG_GEVs), cases 1–7: P(F̅ⁱ > u + x | F̅ⁱ ≥ u) over the excess x = F̅ⁱ − u. a) DHGs, b) in-situ
# CWEs, each the peaks and their GPD; c) the two GPDs.
function fig10_exceedance()
    G, L = dhg_long_fits()
    W, H, GX = 97.0, 150.0, 9.0     # [pt] panel, gap
    Pl, P0 = 0.005, 0.0025           # the lines end at Pl, the case numbers below, the axis at P0
    pts(x, y) = join(("($(a),$(b))" for (a, b) ∈ zip(x, y)), " ")
    pg = exp10.(range(0, log10(Pl); length = 200))
    curve(d, u) = (quantile.(d, 1 .- pg) .- u, pg)
    ends(ds) = [quantile(d, 1 - Pl) - u for (d, u) ∈ ds]
    dhg, long = [(g.gpd.dist, g.u) for g ∈ G], [(l.d, l.u) for l ∈ L]
    xm(v) = 0.1*ceil(10*1.04*maximum(v))
    xa = xm(vcat(ends(dhg), [maximum(g.xu) - g.u for g ∈ G]))
    xb = xm(vcat(ends(long), [maximum(l.x) - l.u for l ∈ L]))
    xc = xm(vcat(ends(dhg), ends(long)))
    axis(name, xmax, opts) = @pgf Axis(merge({ name = name, width = "$(W)pt", height = "$(H)pt", scale_only_axis, axis_on_top, ymode = "log",
                     xmin = 0, xmax = xmax, ymin = P0, ymax = 1, tick_label_style = { font = raw"\footnotesize" }, label_style = { font = raw"\small" },
                     xlabel = raw"$x = \overline{F}^i - \overline{F}^i_{99\mathrm{th}}$", legend_cell_align = "left", legend_pos = "north east", "legend image post style" = "{xscale=0.6}",
                     legend_style = { font = raw"\footnotesize", draw = "none", fill = "none" } }, opts))
    # Case numbers under the ends of the lines, moved apart to `gap` pt
    function labels!(ax, e, xmax; gap = 6.5)
        o = sortperm(e); y = e[o] .* W/xmax
        for _ ∈ 1:500, i ∈ 1:length(y)-1
            δ = gap - (y[i+1] - y[i])
            δ > 0 && (y[i] -= δ/2; y[i+1] += δ/2)
        end
        for (k, v) ∈ zip(o, y)
            push!(ax, "\\node[anchor=north, inner sep=1.5pt, font=\\scriptsize\\bfseries, text=pfc$(k)] at (axis cs:$(v*xmax/W),$(Pl)) {$(k)};")
        end
    end
    function data_panel(name, sets, xs, xmax, lab, opts)
        ax = axis(name, xmax, opts)
        push!(ax, "\\addlegendimage{only marks, mark=*, mark size=0.6pt, black}", LegendEntry(lab), "\\addlegendimage{black, thick}", LegendEntry("GPD"))
        for k ∈ 1:7
            x = sort(xs[k]) .- sets[k][2]; n = length(x)
            all(0 .≤ x .≤ xmax) && 1/(n + 1) > P0 || error("Fig. 10: peaks outside the axis")
            push!(ax, "\\addplot[only marks, mark=*, mark size=0.6pt, color=pfc$(k), forget plot] coordinates {$(pts(x, 1 .- (1:n) ./ (n + 1)))};")
        end
        for k ∈ 1:7
            push!(ax, "\\addplot[color=pfc$(k), thick, forget plot] coordinates {$(pts(curve(sets[k]...)...))};")
        end
        labels!(ax, ends(sets), xmax)
        return ax
    end
    right(of) = @pgf { at = "{($(of).south east)}", anchor = "south west", xshift = "$(GX)pt", yticklabels = "{}" }
    a = data_panel("a", dhg, [g.xu for g ∈ G], xa, "DHG", @pgf { ylabel = raw"$P_\mathrm{exc}(x \mid \overline{F}^i \geq \overline{F}^i_{99\mathrm{th}})$" })
    b = data_panel("b", long, [l.x for l ∈ L], xb, "in-situ CWE", right("a"))
    c = axis("c", xc, right("b"))
    push!(c, "\\addlegendimage{black, thick}", LegendEntry("DHG"), "\\addlegendimage{black, thick, densely dotted}", LegendEntry("in-situ CWE"))
    for (sets, sty) ∈ ((long, "thick, densely dotted"), (dhg, "thick")), k ∈ 1:7
        push!(c, "\\addplot[color=pfc$(k), $(sty), forget plot] coordinates {$(pts(curve(sets[k]...)...))};")
    end
    labels!(c, ends(dhg), xc)

    name = "fig10_exceedance"
    dir = joinpath(STAGE, name)
    build(dir, name, TikzPicture(a, b, c))
    write_source(dir, name; figure = "Fig. 10 (fig:DHG_GEVs)", inputs = unique(vcat(reduce(vcat, [x.inputs for x ∈ G]), reduce(vcat, [x.inputs for x ∈ L]))),
        subject = "cases 1–7, FOWT $(FOWT_MDL), $(DEPTH), CET $(CET_LABEL)",
        notes = vcat(["Exceedance probability of the excess x = F̅ⁱ − u over u = F̅ⁱ₉₉ₜₕ of the case, given F̅ⁱ ≥ u. a) DHGs ≥ u, b) in-situ CWE peaks of the long runs: dots at the plotting positions i/(n+1), lines the GPDs; c) the GPDs of both. The x ranges of the panels differ",
                      "Colour: case (red Tₚ 8 s, gold 10 s, blue 12 s); case numbers at the ends of the lines ($(100Pl) %), moved apart where they would overlap; in c) at the ends of the DHG lines",
                      "Checked: the GPDs of the DHGs, refitted, equal DHGs_post.db; the long-run GPDs of GPD_Distros equal GPD_long_Fi_norm and their refit to the peaks",
                      "Case: u | DHGs n, ξ, σ, 99 %, largest | long runs n, ξ, σ, 99 %, largest | difference of the 99 % [%] of F̅ⁱ, ratio of the 99 % excesses"],
                     [@sprintf("  %d: %.3f | %d, %.3f, %.3f, %.3f, %.3f | %d, %.3f, %.3f, %.3f, %.3f | %+.1f, %.2f", k, g.u, length(g.xu), g.sp.xi, g.sp.sigma, g.sp.Q99th, maximum(g.x),
                               length(l.x), l.ξ, l.σ, l.p99, maximum(l.x), 100(g.gpd.quants[3]/l.p99 - 1), (g.gpd.quants[3] - g.u)/(l.p99 - g.u)) for (k, (g, l)) ∈ enumerate(zip(G, L))]))
    return (; G, L)
end

#############################################################################################
# Fig. 8 (fig:dhg_exam): one DHG of case 6 in OpenFAST, over its record. a) elevation, nonlinear (to 2nd
# order) and 1st order; b) its spectrum and the JONSWAP of the case; c) tension; d) the spectrum in orders
const FIG8 = (case = 6, dhg = 91)

"""
    dhg_record(c, id)

DHG `id` of case `c` from its OpenFAST output: `t`, the elevations `η` (to 2nd order) and `η₁`, the tension
`F` = F̅ⁱ(t); `u`, the parameters `JP` of the equivalent JONSWAP and the stored row `s` (`dhg_nln_resp`).
Checked: peak tension and its time, Hmax, E̅ and Sₘₐₓ of both elevations against `HyperGroupsResp_<case>.db`,
`η₁` against the elevation generated, without its content outside 1/Tₑ–fcut, which OpenFAST drops
(`Δgen`: the largest difference, with that content and without it).
"""
function dhg_record(c, id)
    code, label = CASES[c]
    hgr, dhg_db = hgr_path(c), joinpath(DHG_DIR, "DHG_$(label).db")
    out = joinpath(fowt_dir(c), "HyperGroupsResponse", CET_LABEL, "DHGs", "outD_DHG$(id)")
    A = HyperGroupsResponse.parse_fxw(out, 5)
    t, η, η₁ = (Vector{Float64}(A[:, k]) for k ∈ (1, 5, 6))
    q = only(eachrow(sql(CALIB_DB, "SELECT Hs, Tp, gamma, fcut, Te, Fi_norm_99th FROM cases WHERE case_id = ?", (code,))))
    JP = (q.Hs, q.Tp, q.gamma, 1/q.fcut, q.Te, only(sql(CALIB_DB, "SELECT depth FROM fowt").depth), 9.81)
    s, s₁ = (only(eachrow(sql(hgr, "SELECT * FROM $(T) WHERE case_id = ? AND dhg_id = ?", (code, id)))) for T ∈ ("dhg_nln_resp", "dhg_lin_resp"))
    F = Vector{Float64}(A[:, 8]) ./ s.Fi_ref .- 1
    ok = isapprox(maximum(F), s.Fi_nrm; atol = 1e-9) && t[argmax(F)] == s.t_Fmax
    for (x, r) ∈ ((η, s), (η₁, s₁))
        n = HyperGroupsResponse.spectral_parameters(x, t, JP; η¹ = η₁)[1]
        ok &= isapprox(HyperGroupsResponse.max_wave_height(x, t)[3]/q.Hs, r.Hmax_nrm; atol = 1e-6) &&
              isapprox(n[4], r.E_nrm; atol = 1e-6) && isapprox(n[5], r.Smax_nrm; atol = 1e-6)
    end
    ok || error("DHG $(id) of case $(c) ($(code)): its record does not give the stored row")
    u = case_tensions(c).u
    round(u; digits = 3) ≈ q.Fi_norm_99th || error("Case $(c): u differs from CalibrationData.db")
    g = sql(dhg_db, "SELECT amp FROM time_histories WHERE run_id = ? ORDER BY time", (id,)).amp
    N = length(g) - 1   # one period of the record
    f = (0:N-1) ./ (N*(t[2] - t[1]))
    G = HyperGroupsResponse.fft(g[1:N])
    G[.!(1/q.Te - 1e-9 .≤ min.(f, f[end] + f[2] .- f) .≤ q.fcut + 1e-9)] .= 0
    Δgen = (maximum(abs.(g .- η₁)), maximum(abs.(real.(HyperGroupsResponse.ifft(G)) .- η₁[1:N])))
    Δgen[2] < 0.05 || error("DHG $(id) of case $(c): OpenFAST's 1st-order elevation is not the generated one within 1/Tₑ–fcut")
    return (; t, η, η₁, F, u, JP, s, s₁, Δgen, inputs = [out, hgr, dhg_db, CALIB_DB])
end

function fig08_DHG_exam(; c = FIG8.case, id = FIG8.dhg)
    R = dhg_record(c, id)
    Hs, Tp, γ, Tcut, Te = R.JP[1:5]
    # Magnitudes A(f) [m] of the whole record, no window (the train is calm at both ends)
    sp(x) = HyperGroupsResponse.spectral_analysis(x, R.t; window = :none)
    S, S₁, S₂ = sp(R.η), sp(R.η₁), sp(R.η .- R.η₁)
    q = S.freq .* Tp
    # The JONSWAP as the magnitudes of a record of the same length: A = √(2S/T). `spectral_analysis` pads the
    # record to twice its length; √(2S·df) with that df, as in `spectral_parameters`, would be √2 too low
    T = length(R.t)*(R.t[2] - R.t[1])
    fJ, SJ = HyperGroupsResponse.spectrum(Hs, Tp, γ, Tcut, Te, 400)
    AJ = sqrt.(2 .* SJ ./ T)
    (isapprox(sum(S.asp.^2)/2 * S.df*T, sum(abs2, R.η)/length(R.η); rtol = 1e-3) && isapprox(sum(AJ.^2)/2 * (fJ[2] - fJ[1])*T, Hs^2/16; rtol = 1e-3)) ||
        error("Fig. 8: the two spectra are not on the same scale")

    H, GX, GY = 104.0, 46.0, 12.0   # [pt] panel height, gaps
    pts(x, y) = join((@sprintf("(%.6g,%.5g)", a, b) for (a, b) ∈ zip(x, y)), " ")
    axis(name, opts) = @pgf Axis(merge({ name = name, width = "130pt", height = "$(H)pt", scale_only_axis, axis_on_top,
                     tick_label_style = { font = raw"\footnotesize" }, label_style = { font = raw"\small" }, legend_cell_align = "left",
                     "legend image post style" = "{xscale=0.6}", legend_style = { font = raw"\footnotesize", draw = "none", fill = "none", inner_sep = "1pt" } }, opts))
    line!(ax, sty, x, y, lab = nothing) = (push!(ax, "\\addplot[$(sty)$(lab === nothing ? ", forget plot" : "")] coordinates {$(pts(x, y))};"); lab === nothing || push!(ax, LegendEntry(lab)))
    time = @pgf { xmin = R.t[1], xmax = R.t[end], xtick = "{0,64,128,192,256}" }
    # The panels of a column share the x axis: its numbers and label at the bottom only
    QMAX = 5
    freq = @pgf { xmin = 0, xmax = QMAX, xtick = "{0,1,...,$(QMAX)}" }
    top, tlab, qlab = @pgf({ xticklabels = "{}" }), @pgf({ xlabel = raw"$t$ [s]" }), @pgf({ xlabel = raw"$q = f/f_p$" })
    NL, NL₂, L1, L2 = "color=pfdhg, thick", "color=pfdhg, line width=1.4pt", "color=pfrp1, semithick", "color=pfso, semithick"

    a = axis("a", merge(time, top, @pgf { ymin = -6, ymax = 10, ylabel = raw"$\eta$ [m]", legend_pos = "north west" }))
    line!(a, NL₂, R.t, R.η, "nonlinear"); line!(a, L1, R.t, R.η₁, raw"$1^\mathrm{st}$ order")
    ib = findall(≤(QMAX), q)
    b = axis("b", merge(freq, top, @pgf { at = "{(a.south east)}", anchor = "south west", xshift = "$(GX)pt", ymin = 0,
                         ymax = 0.1ceil(10*1.1*max(maximum(S.asp), maximum(AJ))), ylabel = raw"$A(f)$ [m]", legend_pos = "north east" }))
    line!(b, NL, q[ib], S.asp[ib], "nonlinear")
    jb = findall(≤(QMAX), fJ .* Tp)
    line!(b, "color=black, semithick, densely dotted", fJ[jb] .* Tp, AJ[jb], "JONSWAP")
    yF = (floor(5minimum(R.F))/5, 0.2*ceil(5*1.1*maximum(R.F)))
    d = axis("c", merge(time, tlab, @pgf { at = "{(a.south west)}", anchor = "north west", yshift = "-$(GY)pt", ymin = yF[1], ymax = yF[2], ylabel = raw"$\overline{F}^i$" }))
    line!(d, NL, R.t, R.F)
    push!(d, "\\addplot[pfthr, densely dashed, thick, forget plot] coordinates {(0,$(R.u)) ($(R.t[end]),$(R.u))};",
             "\\node[anchor=south west, inner sep=2pt, font=\\footnotesize] at (axis cs:0,$(R.u)) {\$\\overline{F}^i_{99\\mathrm{th}}\$};")
    e = axis("d", merge(freq, qlab, @pgf { at = "{(c.south east)}", anchor = "south west", xshift = "$(GX)pt", ymode = "log", ymin = 1e-3, ymax = 10,
                         ylabel = raw"$A(f)$ [m]", legend_pos = "north east", legend_columns = 3 }))
    line!(e, NL₂, q[ib], S.asp[ib], "nonlinear"); line!(e, L1, q[ib], S₁.asp[ib], raw"$1^\mathrm{st}$"); line!(e, L2, q[ib], S₂.asp[ib], raw"$2^\mathrm{nd}$")

    share(X, lo, hi) = 100sum(X.asp[lo .≤ q .< hi].^2)/sum(X.asp.^2)
    name = "fig08_DHG_exam"
    dir = joinpath(STAGE, name)
    build(dir, name, TikzPicture(a, b, d, e))
    write_source(dir, name; figure = "Fig. 8 (fig:dhg_exam)", inputs = R.inputs,
        subject = "DHG $(id) of case $(c) ($(CASES[c][1]), $(CASES[c][2])), FOWT $(FOWT_MDL), $(DEPTH), CET $(CET_LABEL)",
        notes = ["a) elevation in OpenFAST: Wave1Elev (to 2nd order, red), Wave1Elev1 (1st order, gold); b) magnitudes of the nonlinear elevation, the JONSWAP of the case (dotted); c) F̅ⁱ(t), dashed: u = $(@sprintf("%.3f", R.u)); d) magnitudes of the nonlinear elevation, its 1st-order part and their difference (2nd order, green); b), d) to q = 5",
                 "The 1st order exceeds the nonlinear one where the 2nd is out of phase with it (complex sum; e.g. q = 2.5): cancellation",
                 @sprintf("JONSWAP fitted to the long runs: Hₛ %.3f m, Tₚ %.3f s, γ %.3f", Hs, Tp, γ),
                 "Magnitudes: spectral_analysis, whole record, no window; the JONSWAP on the same record length, A = √(2S/T), T = $(T) s",
                 "Unlike train_figure (HyperGroupsResponse.jl): its JONSWAP uses the df of the zero-padded record (√2 too low against the train), its decomposition a Hann window (about twice the magnitudes, as the train is in the middle)",
                 "Checked: peak tension and its time, Hmax, E̅, Sₘₐₓ of both elevations against HyperGroupsResp; $(@sprintf("largest difference of the 1st-order elevation from the generated one %.2f m, and %.2f m once the content outside 1/Tₑ–fcut, which OpenFAST drops, is taken out", R.Δgen...))",
                 @sprintf("Peak F̅ⁱ %.3f (F = %.0f kN = %.2f Fᵢʳᵉᶠ) at %.3f s; highest crest %.2f m (1st order %.2f m) at %.3f s; 2nd-order part %.2f to %.2f m", maximum(R.F), R.s.F_max, R.s.F_max/R.s.Fi_ref, R.s.t_Fmax, maximum(R.η), maximum(R.η₁), R.t[argmax(R.η)], extrema(R.η .- R.η₁)...),
                 @sprintf("Hmax/Hₛ %.3f (1st order %.3f), H₁/₃/Hₛ %.3f (%.3f), E̅ %.3f (%.3f), Sₘₐₓ %.3f (%.3f)", R.s.Hmax_nrm, R.s₁.Hmax_nrm, R.s.H13_nrm, R.s₁.H13_nrm, R.s.E_nrm, R.s₁.E_nrm, R.s.Smax_nrm*R.s.Smax_JS, R.s₁.Smax_nrm*R.s₁.Smax_JS),
                 @sprintf("Variance over the record / (Hₛ²/16): %.3f; share of it at q < 0.37 (1/Tₑ), 0.37–0.5, 0.5–1.5, 1.5–3, > 3 [%%]: nonlinear %s; 1st order %s", sum(abs2, R.η)/length(R.η)/(Hs^2/16),
                          (join((@sprintf("%.2f", share(X, lo, hi)) for (lo, hi) ∈ ((0, Tp/Te), (Tp/Te, 0.5), (0.5, 1.5), (1.5, 3), (3, Inf))), ", ") for X ∈ (S, S₁))...),
                 @sprintf("Largest magnitude %.3f m at q = %.2f (JONSWAP %.3f m)", maximum(S.asp), q[argmax(S.asp)], maximum(AJ))])
    return (; R, S, S₁, S₂)
end

#############################################################################################
# Fig. 4 (fig:marg_dists): the two marginals the generator draws from, on the pooled GEEs of the kept
# events: the centre of the dominant GEE, t̅ᶜ_d,dom, and the spacing s of adjacent GEEs
const STATS_DB = joinpath(LIB, "TotStats", FOWT_MDL, "StatsERGEEs", "P1", "ERGEEsStats.db")
const MODEL_DB = joinpath(LIB, "TotStats", FOWT_MDL, "FitDHGModel", "P1", "direct", "DHGModel.db")

"""
    marginals()

`tdom` and `s`, each the sample within its fences (`x`), all values (`all`), the fences (`lb`, `ub`), the
fitted distribution `d` with its `shift`, and the stored row `row`. Built from the pooled `CleanDsets.db` as
`BatchStatsERGEEs.jl` does, with the functions of `StatsERGEEs.jl`: `tdom`, the kept GEE closest to the response
peak in each event (`dominant_tcd`), within 1.5·IQR, Student-t (`student_fit`); `s`, the pairs of kept GEEs
adjacent in time (`pair_s`), above 1/√2 and below the upper 1.5·IQR fence, Gamma of s − 1/√2 (`dist_fit`).
Checked against `ERGEEsStats.db`: numbers, fences, parameters and metrics; and `DHGModel.db`, which the
generator reads, holds the same parameters.
"""
function marginals()
    SE = StatsERGEEs
    ev(g) = collect(zip(g.case_id, g.run_id, g.local_id))
    fence(v) = only(eachrow(sql(STATS_DB, "SELECT * FROM fences WHERE variable = ?", (v,))))
    model(v) = only(eachrow(sql(MODEL_DB, "SELECT * FROM marginals WHERE variable = ?", (v,))))
    g = sql(POOLED_DB, "SELECT G.* FROM GEE G JOIN event_flags E USING (case_id, run_id, local_id) WHERE E.kept = 1")
    k = g[g.kept .== 1, :]
    nk = only(sql(POOLED_DB, "SELECT count(*) AS n FROM GEE WHERE kept = 1").n)
    nrow(k) == nk || error("Kept GEEs in events not kept")

    all_t = SE.dominant_tcd(ev(k), k.tcd)
    lb, ub = SE.iqr_fences(all_t)
    x = all_t[lb .≤ all_t .≤ ub]
    θ, d, _, _, _, m = SE.student_fit(x, [median(x), std(x), 10.0], [-Inf, 0.0, 2.0], [Inf, Inf, 100.0]; fplot = false)
    r, mr = only(eachrow(sql(STATS_DB, "SELECT * FROM TDist WHERE variable = 'tcd_dom'"))), model("tcd_dom")
    (length(x) == r.n && length(all_t) == r.n_all && all(isapprox.((lb, ub), (r.x_lb, r.x_ub); atol = 1e-9)) &&
     all(isapprox.((θ..., m["NMSE"], m["AIC"], m["BIC"], m["KS_Stat"]), (r.mu, r.sigma, r.v, r.NMSE, r.AIC, r.BIC, r.KS_stat); rtol = 1e-4)) &&
     (mr.par1, mr.par2, mr.par3) == (r.mu, r.sigma, r.v)) || error("t̅ᶜ_d,dom: the sample or its fit differs from ERGEEsStats.db or DHGModel.db")
    tdom = (; x, all = all_t, lb, ub, d, shift = 0.0, row = r)

    all_s = SE.pair_s(ev(g), g.tcd, g.Td, g.kept)
    lo, up = SE.S_FLOOR, SE.iqr_fences(all_s)[2]
    y = all_s[lo .< all_s .≤ up]
    _, _, e, _, _, me, _, _ = SE.dist_fit(y .- lo, Gamma, 2^9; fplot = false)
    r, f, mr = only(eachrow(sql(STATS_DB, "SELECT * FROM distributions WHERE variable = 's'"))), fence("s"), model("s")
    (length(y) == f.n && length(all_s) == f.n_all && all(isapprox.((lo, up), (f.x_lb, f.x_ub); atol = 1e-9)) && r.shift ≈ lo &&
     all(isapprox.(round.((params(e)..., me["NMSE"], me["AIC"], me["BIC"]); digits = 3), (r.par1, r.par2, r.NMSE, r.AIC, r.BIC); atol = 1e-9)) &&
     (mr.par1, mr.par2, mr.shift) == (r.par1, r.par2, r.shift)) || error("s: the sample or its fit differs from ERGEEsStats.db or DHGModel.db")
    return (; tdom, s = (; x = y, all = all_s, lb = lo, ub = up, d = e, shift = lo, row = r), inputs = [POOLED_DB, STATS_DB, MODEL_DB])
end

function fig04_marg_dists()
    M = marginals()
    H, GX, GY = 104.0, 46.0, 40.0   # [pt] panel height, gaps
    pts(x, y) = join((@sprintf("(%.6g,%.6g)", a, b) for (a, b) ∈ zip(x, y)), " ")
    axis(name, opts) = @pgf Axis(merge({ name = name, width = "132pt", height = "$(H)pt", scale_only_axis, axis_on_top,
                     tick_label_style = { font = raw"\footnotesize" }, label_style = { font = raw"\small" } }, opts))
    # Histogram with the density | Q–Q of the sample `m` against its fit; `e`: bin edges, `lims`: the axis, `fam`: the
    # index of the fitted quantiles
    function row!(m, e, lims, sym, fam, names, place, ticks)
        f(x) = pdf(m.d, x - m.shift)
        h = [count(v -> e[i] ≤ v < e[i+1], m.x) for i ∈ 1:length(e)-1] ./ (length(m.x)*step(e))
        isapprox(sum(h)*step(e), 1) || error("Fig. 4: values of $(sym) outside the histogram")
        xg = range(max(lims[1], m.shift > 0 ? m.shift : lims[1]), lims[2]; length = 300)
        ymax = 1.1max(maximum(h), maximum(f, xg))
        l = axis(names[1], merge(place, @pgf { xmin = lims[1], xmax = lims[2], ymin = 0, ymax = ymax, xtick = ticks, xlabel = "\$$(sym)\$", ylabel = "\$f($(sym))\$" }))
        push!(l, "\\addplot[ybar interval, fill=pfrp1!$(BOX_FILL), draw=pfrp1d, forget plot] coordinates {$(pts(e, vcat(h, h[end])))};",
                 "\\addplot[color=pfdhg, very thick, forget plot] coordinates {$(pts(xg, f.(xg)))};")
        n = length(m.x)
        # The sample ends at the fences, so the fit is cut there too (author, 2026-12-25): the full fit bends the ends flat
        Q, q̂ = quantile.(truncated(m.d, m.lb - m.shift, m.ub - m.shift), (1:n) ./ (n + 1)) .+ m.shift, sort(m.x)
        all(lims[1] .≤ vcat(Q, q̂) .≤ lims[2]) || error("Fig. 4: quantiles of $(sym) outside the axis: $(extrema(vcat(Q, q̂)))")
        r = axis(names[2], @pgf { at = "{($(names[1]).south east)}", anchor = "south west", xshift = "$(GX)pt", xmin = lims[1], xmax = lims[2],
                                  ymin = lims[1], ymax = lims[2], xtick = ticks, ytick = ticks, xlabel = "\$Q_{$(fam)}(p)\$", ylabel = raw"$\hat{Q}(p)$" })
        push!(r, "\\addplot[black!50, densely dashed, forget plot] coordinates {($(lims[1]),$(lims[1])) ($(lims[2]),$(lims[2]))};",
                 "\\addplot[only marks, mark=*, mark size=0.7pt, color=pfrp1d, forget plot] coordinates {$(pts(Q, q̂))};")
        return l, r, ymax, (Q, q̂)
    end
    a, b, _, qt = row!(M.tdom, range(-0.45, 0.35; step = 0.05), (-0.5, 0.4), raw"\overline{t}^c_{d,\mathrm{dom}}", "t", ("a", "b"), @pgf({}), "{-0.4,-0.2,0,0.2,0.4}")
    c, d, yc, qs = row!(M.s, range(M.s.lb; step = 0.05, length = 20), (0.6, 2.0), "s", raw"\Gamma", ("c", "d"),
                    @pgf({ at = "{(a.south west)}", anchor = "north west", yshift = "-$(GY)pt" }), "{0.8,1.2,1.6,2}")
    a["legend style"] = "{font=\\footnotesize, draw=none, fill=none, at={(0.02,0.98)}, anchor=north west}"
    a["legend cell align"] = "left"
    a["legend image post style"] = "{xscale=0.6}"
    push!(a, box_legend("pfrp1d", "pfrp1!$(BOX_FILL)", "data")..., "\\addlegendimage{color=pfdhg, very thick}", LegendEntry("fit"))
    push!(c, "\\addplot[pfthr, densely dashed, thick, forget plot] coordinates {($(M.s.lb),0) ($(M.s.lb),$(yc))};",
             "\\node[anchor=north west, inner sep=2pt, font=\\footnotesize] at (axis cs:$(M.s.lb),$(yc)) {\$1/\\sqrt{2}\$};")

    name = "fig04_marg_dists"
    dir = joinpath(STAGE, name)
    build(dir, name, TikzPicture(a, b, c, d))
    t, s = M.tdom, M.s
    write_source(dir, name; figure = "Fig. 4 (fig:marg_dists)", inputs = M.inputs, subject = "cases 1–7 pooled, first-pass GEEs of the kept events",
        notes = ["Left: histogram (gold, bins of 0.05, unit area) and fitted density (red); right: sorted sample against the quantiles of the fit truncated to the fences of the sample, plotting positions i/(n+1), dashed: 1:1",
                 @sprintf("t̅ᶜ_d,dom = centre of the GEE closest to the response peak, over T₀ᵖ: Student-t μ %.4f, σ %.4f, ν %.1f; NMSE %.3f, KS %.3f; n %d of %d events, within [%.3f, %.3f] (1.5·IQR)", t.row.mu, t.row.sigma, t.row.v, t.row.NMSE, t.row.KS_stat, length(t.x), length(t.all), t.lb, t.ub),
                 @sprintf("  outside the fences: %d below, %d above; the values reach %.2f and %.2f", count(<(t.lb), t.all), count(>(t.ub), t.all), extrema(t.all)...),
                 @sprintf("s = Δt̅ᶜ_d/(T̅_d,i + T̅_d,i+1) of adjacent GEEs: s − 1/√2 ~ Gamma(%.2f, %.3f) (shape, scale); NMSE %.3f, KS %.3f; n %d of %d pairs, within (1/√2, %.3f]", s.row.par1, s.row.par2, s.row.NMSE, s.row.KS_stat, length(s.x), length(s.all), s.ub),
                 @sprintf("  left out: %d at or below 1/√2, %d above the upper fence (largest %.2f)", count(≤(s.lb), s.all), count(>(s.ub), s.all), maximum(s.all)),
                 @sprintf("  the fit above that fence: %.2f %%, all the pairs: %.2f %%", 100ccdf(s.d, s.ub - s.shift), 100count(>(s.ub), s.all)/length(s.all)),
                 @sprintf("Largest distance from the 1:1 line: t̅ᶜ_d,dom %.3f, s %.3f", maximum(abs.(qt[1] .- qt[2])), maximum(abs.(qs[1] .- qs[2]))),
                 "Checked: numbers, fences, parameters and metrics against ERGEEsStats.db; the generator's DHGModel.db holds the same parameters"])
    return M
end

#############################################################################################
# Maps of joint probabilities (Figs 5, 6, 14): filled contours in plasma, `MAP_LEVELS` equal levels per panel from 0
const MAP_LEVELS = 16
const MAP_REFINE = 4      # points per cell of the interpolation: the shading of coarser meshes shows its diagonals
const PLASMA = [get(ColorSchemes.plasma, (k - 0.5)/MAP_LEVELS) for k ∈ 1:MAP_LEVELS]
tex_rgb(z) = @sprintf("%.4f,%.4f,%.4f", z.r, z.g, z.b)
const MAP_COLOURS = "{pfplasma}{" * join(("rgb=($(tex_rgb(z)))" for z ∈ PLASMA), " ") * "}"
const GEE_LABELS = Dict("tcd" => raw"$\overline{t}^c_d$", "A" => raw"$\overline{A}$", "Td" => raw"$\overline{T}_d$", "Omn" => raw"$\Omega_n$",
                        "DTev" => raw"$\overline{\Delta T}_{ev}$", "N" => raw"$\overline{N}$")

"""
    heat_plot(P, e₁, e₂, wx, wy)

The `\\addplot` of the probabilities `P` [%] (x₂ cells × x₁ cells) over the bin edges `e₁`, `e₂` as filled contours in
the windows `wx`, `wy`, and the largest value at a cell centre in them. The values belong to the centres of the cells
and are interpolated bilinearly between them (no smoothing); beyond the outer edges they are 0. The `contourf`
of `joint_pdf_hmap` puts them at the lower edges instead, half a cell too low and too far to the left.
"""
function heat_plot(P, e₁, e₂, wx, wy)
    # Cell centres, continued to cover the window; the number of cells added below and above
    function centres(e, w)
        h = step(e); c = e[1:end-1] .+ h/2
        lo, hi = max(0, ceil(Int, (c[1] - w[1])/h)), max(0, ceil(Int, (w[2] - c[end])/h))
        return vcat(c[1] .- h .* (lo:-1:1), c, c[end] .+ h .* (1:hi)), lo, hi
    end
    (c₁, l₁, h₁), (c₂, l₂, h₂) = centres(e₁, wx), centres(e₂, wy)
    Z = zeros(length(c₂), length(c₁))
    Z[l₂+1:end-h₂, l₁+1:end-h₁] .= P
    inside(c, w) = findall(v -> w[1] ≤ v ≤ w[2], c)
    pmax = maximum(Z[inside(c₂, wy), inside(c₁, wx)])
    # From the last centre before the window to the first one after it (the axis clips), in steps of 1/MAP_REFINE cell
    cover(c, w) = (a = max(1, searchsortedlast(c, w[1])); b = min(length(c), searchsortedfirst(c, w[2]));
                   range(a, b; length = MAP_REFINE*(b - a) + 1))
    lin(v, s) = (a = min(floor(Int, s), length(v) - 1); v[a] + (s - a)*(v[a+1] - v[a]))
    bilin(s, r) = (a = min(floor(Int, s), size(Z, 1) - 1); (1 - s + a)*lin(view(Z, a, :), r) + (s - a)*lin(view(Z, a + 1, :), r))
    i, j = cover(c₁, wx), cover(c₂, wy)
    # One point per line: TeX limits the length of a line
    rows = join((@sprintf("%.6g %.6g %.4g\\\\", lin(c₁, a), lin(c₂, b), bilin(b, a)) for b ∈ j for a ∈ i), "\n")
    return "\\addplot[surf, shader=interp, mesh/cols=$(length(i)), point meta=explicit, forget plot] table[row sep=\\\\, x index=0, y index=1, meta index=2] {$(rows)};", pmax
end

# Axis of a map with its colour bar (probability per cell in %) along the top
heat_axis(name, w, h, wx, wy, pmax, opts) = @pgf Axis(merge({ name = name, width = "$(w)pt", height = "$(h)pt", scale_only_axis, axis_on_top,
    xmin = wx[1], xmax = wx[2], ymin = wy[1], ymax = wy[2], "colormap" = MAP_COLOURS, "colormap access" = "piecewise constant", "point meta min" = 0, "point meta max" = pmax,
    "colorbar horizontal", "colorbar style" = "{at={(0,1.03)}, anchor=south west, width=$(w)pt, height=4pt, xticklabel pos=upper, xticklabel style={font=\\scriptsize, inner sep=1.5pt}, tick style={draw=none}, scaled ticks=false}",
    tick_label_style = { font = raw"\footnotesize" }, label_style = { font = raw"\small" } }, opts))

# The pooled GEEs and events the model is fitted to, as FitDHGModel.jl reads them
function gee_sample()
    db = SQLite.DB(POOLED_DB)
    q(t, c) = Matrix{Float64}(DBInterface.execute(db, "SELECT $(c) FROM $(t) WHERE kept = 1") |> DataFrame)
    G, E = q("GEE", "A, T, Td, tc, tcd, Om_n, phi_n"), q("CWE", "Om, phi_tld, DTev, N, max_A")
    close(db)
    n = sql(STATS_DB, "SELECT variable, n_all FROM fences WHERE variable IN ('Td', 'DTev')")
    (size(G, 1), size(E, 1)) == (n.n_all[n.variable .== "Td"][1], n.n_all[n.variable .== "DTev"][1]) || error("The pooled GEEs or events are not those of ERGEEsStats.db")
    return (; G, E, x = Dict("A" => G[:, 1], "Td" => G[:, 3], "tcd" => G[:, 5], "Omn" => G[:, 6], "DTev" => E[:, 3], "N" => E[:, 4]))
end

# Fig. 5 (fig:jpds_all): the empirical joint probabilities of six pairs of parameters
function fig05_jpds_all()
    D = gee_sample()
    mpv = Dict(r.variable => r.value for r ∈ eachrow(sql(MODEL_DB, "SELECT * FROM mpv")))
    new = Dict(DHGModel.most_probable(D.G, D.E; N̅ = mpv["N"]))
    all(k -> isapprox(new[k], mpv[k]; rtol = 1e-9), keys(new)) || error("Fig. 5: the most probable values differ from DHGModel.db")

    PAIRS = (("tcd", "A"), ("tcd", "Td"), ("A", "Td"), ("Td", "Omn"), ("tcd", "Omn"), ("DTev", "N"))
    W, H, GX, GY = 80.0, 84.0, 36.0, 52.0   # [pt] panel, gaps
    axs, notes = [], String[]
    for (k, (a, b)) ∈ enumerate(PAIRS)
        x, y = D.x[a], D.x[b]
        _, P, e₁, e₂, N = DHGModel.joint_pdf_hmap(x, y, 1)   # as jpd_figures: Freedman–Diaconis bins
        isapprox(sum(P), 1) || error("Fig. 5: the probabilities of ($(a), $(b)) do not sum to 1")
        wx, wy = DHGModel.window(x), DHGModel.window(y)      # central 99 % of each, widened by 5 %
        plt, pmax = heat_plot(100P, e₁, e₂, wx, wy)
        pmax ≈ 100maximum(P) || error("Fig. 5: the fullest cell of ($(a), $(b)) is not drawn")
        place = k == 1 ? @pgf({}) : k == 4 ? @pgf({ at = "{(p1.south west)}", anchor = "north west", yshift = "-$(GY)pt" }) :
                @pgf({ at = "{(p$(k-1).south east)}", anchor = "south west", xshift = "$(GX)pt" })
        ax = heat_axis("p$(k)", W, H, wx, wy, pmax, merge(place, @pgf { xlabel = GEE_LABELS[a], ylabel = GEE_LABELS[b] }))
        push!(ax, plt)
        i = argmax(P)
        inw = count((wx[1] .≤ x .≤ wx[2]) .& (wy[1] .≤ y .≤ wy[2]))
        push!(notes, @sprintf("  %s) (%s, %s): n %d (%d in no cell), %d × %d cells of %.3g × %.3g; fullest cell %.2f %% (%d) at (%.3g, %.3g); %d outside the axes; Spearman ρ %.3f",
                              'a' + k - 1, a, b, length(x), length(x) - sum(N), length(e₁) - 1, length(e₂) - 1, step(e₁), step(e₂), 100maximum(P), maximum(N),
                              (e₁[i[2]] + e₁[i[2]+1])/2, (e₂[i[1]] + e₂[i[1]+1])/2, length(x) - inw, DHGModel.corspearman(x, y)))
        if k == 6   # the values the generator uses
            push!(ax, "\\addplot[only marks, mark=x, mark size=3.5pt, very thick, color=white, forget plot] coordinates {($(mpv["DTev"]),$(mpv["N"]))};")
            r, c = searchsortedlast(e₂, mpv["N"]), searchsortedlast(e₁, mpv["DTev"])
            push!(notes, @sprintf("     cross: the most probable values of the generator (%.2f, %.3f): N̅ the median of its Normal, ΔT̅ₑᵥ the centre of the fullest cell of the row of that N̅ (%d events, against %d in the fullest cell of all)", mpv["DTev"], mpv["N"], N[c, r], maximum(N)))
        end
        push!(axs, ax)
    end

    name = "fig05_jpds_all"
    dir = joinpath(STAGE, name)
    build(dir, name, TikzPicture(axs...))
    write_source(dir, name; figure = "Fig. 5 (fig:jpds_all)", inputs = [POOLED_DB, STATS_DB, MODEL_DB], subject = "cases 1–7 pooled, first-pass GEEs of the kept events ($(size(D.G, 1)) GEEs, $(size(D.E, 1)) events)",
        notes = vcat(["Probability per cell [%] (colour bar above each panel, each with its own scale); joint_pdf_hmap with Freedman–Diaconis bins, as jpd_figures of DHGModel.jl; axes on the central 99 % of each variable, widened by 5 %",
                      "Filled contours, $(MAP_LEVELS) equal levels, of the cell values at the cell centres, bilinear in between, no smoothing; those of jpd_figures have the values at the lower edges, so half a cell lower and to the left",
                      "Checked: the numbers of GEEs and events against ERGEEsStats.db; the most probable values, recomputed, equal DHGModel.db"], notes))
    return D
end

"""
    cond_models(D)

The conditional models of the generator, rebuilt from `DHGModel.db` as `read_cond_models` does (`model_from_rows`),
name => model. Checked on the GEEs `D` (`gee_sample`): the bins (centre, limits, number, `bin_conditional`)
and the shares of the GEEs below the model's 10, 50 and 90 % quantiles against `cond_bins` and `fit_metrics`.
`cov`: those shares and their p; `x1`, `x2`, `x3`: the samples of each model.
"""
function cond_models(D)
    M, C, B, F = (sql(MODEL_DB, "SELECT * FROM $(t)") for t ∈ ("cond_models", "cond_coefs", "cond_bins", "fit_metrics"))
    key = Dict("Om_n" => "Omn")
    return map(eachrow(M)) do r
        c = [(Int(x.param), String(x.term), Int(x.k), Float64(x.value)) for x ∈ eachrow(C) if x.name == r.name]
        b = [(Int(x.i), x.centre, x.lo, x.hi, Int(x.count), x.par1, x.par2, x.loglik) for x ∈ eachrow(B) if x.name == r.name]
        m = DHGModel.model_from_rows(r.kind, r.family, r.binning, (r.lo, r.hi), c, b; parametrisation = r.parametrisation, fit = r.fit)
        x₁, x₂ = D.x[r.x1], D.x[get(key, r.x2, r.x2)]
        x₃ = DHGModel.uses_x3(m) ? D.x[r.x3] : nothing
        t = DHGModel.bin_conditional(x₁, x₂, m.family; nmin = r.nmin)
        (length(x₁) == r.n && t.counts == m.bins.counts && all(t.centres .≈ m.bins.centres) && all(t.lo .≈ m.bins.lo) && all(t.hi .≈ m.bins.hi)) ||
            error("$(r.name): the bins differ from DHGModel.db")
        d = [DHGModel.cond_dist(m, x₁[i]; x₃ = x₃ === nothing ? nothing : x₃[i]) for i ∈ eachindex(x₁)]
        cov = map((10, 50, 90)) do p
            v = mean(x₂ .≤ quantile.(d, p/100))
            w = only(F.value[(F.model .== r.name) .& (F.metric .== "coverage_q$(p)")])
            abs(v - w) < 1e-6 || error("$(r.name): $(v) of the GEEs below the $(p) % quantile, not $(w)")
            v
        end
        (; name = String(r.name), m, x₁, x₂, x₃, d, cov, fit = String(r.fit), npar = DHGModel.model_nparams(m),
           maxdev = only(F.value[(F.model .== r.name) .& (F.metric .== "coverage_maxdev_bins")]))
    end
end

# Fig. 6 (fig:jpd_models): the conditional models of the generator on the empirical joint probabilities. A̅ | t̅ᶜ_d,
# T̅_d | A̅, Ωₙ | (T̅_d, t̅ᶜ_d) against T̅_d and against t̅ᶜ_d: 10, 50 and 90 % quantiles of the model and of bins
function fig06_jpd_models()
    D = gee_sample()
    M = Dict(m.name => m for m ∈ cond_models(D))
    Ω = M["Omn_Td"]
    tb = DHGModel.bin_conditional(Ω.x₃, Ω.x₂, Ω.m.family; nmin = minimum(Ω.m.bins.counts))   # equal-count bins of t̅ᶜ_d, as x3_figures
    PANELS = (("A_tcd", "tcd", "A", M["A_tcd"].m.bins), ("Td_A", "A", "Td", M["Td_A"].m.bins), ("Omn_Td", "Td", "Omn", Ω.m.bins), ("Omn_Td", "tcd", "Omn", tb))
    PS = (0.1, 0.5, 0.9)
    W, H, GX, GY = 132.0, 106.0, 46.0, 54.0   # [pt] panel, gaps
    pts(x, y) = join((@sprintf("(%.6g,%.6g)", a, b) for (a, b) ∈ zip(x, y)), " ")
    axs, notes = [], String[]
    for (k, (mod, a, b, bins)) ∈ enumerate(PANELS)
        m, x, y = M[mod], D.x[a], D.x[b]
        _, P, e₁, e₂, _ = DHGModel.joint_pdf_hmap(x, y, 1)   # the maps of Fig. 5
        wx, wy = DHGModel.window(x), DHGModel.window(y)
        plt, pmax = heat_plot(100P, e₁, e₂, wx, wy)
        place = k == 1 ? @pgf({}) : k == 2 ? @pgf({ at = "{(q1.south east)}", anchor = "south west", xshift = "$(GX)pt" }) :
                k == 3 ? @pgf({ at = "{(q1.south west)}", anchor = "north west", yshift = "-$(GY)pt" }) : @pgf({ at = "{(q3.south east)}", anchor = "south west", xshift = "$(GX)pt" })
        ax = heat_axis("q$(k)", W, H, wx, wy, pmax, merge(place, @pgf { xlabel = GEE_LABELS[a], ylabel = GEE_LABELS[b] }))
        push!(ax, plt)
        mem = [findall(bins.lo[i] .≤ x .≤ bins.hi[i]) for i ∈ eachindex(bins.centres)]
        # The model: at each x; with a second conditioning variable, the mixture over the GEEs of each bin
        xm = m.x₃ === nothing ? collect(range(wx...; length = 300)) : bins.centres
        mq(p) = m.x₃ === nothing ? [quantile(DHGModel.cond_dist(m.m, v), p) for v ∈ xm] : [DHGModel.mix_quantile(m.d[i], p) for i ∈ mem]
        for p ∈ PS
            push!(ax, "\\addplot[color=white, $(p == 0.5 ? "very thick" : "thick, densely dashed"), forget plot] coordinates {$(pts(xm, mq(p)))};")
        end
        bq = [[quantile(y[i], p) for i ∈ mem] for p ∈ PS]
        for (p, v) ∈ zip(PS, bq)
            push!(ax, "\\addplot[only marks, $(p == 0.5 ? "mark=*, mark size=1.3pt" : "mark=diamond*, mark size=1.4pt"), mark options={fill=white, draw=black, line width=0.4pt}, forget plot] coordinates {$(pts(bins.centres, v))};")
        end
        # How far the bins lie from the model, as shares of the GEEs of a bin below its quantiles
        q̂ = [mean(y[i] .≤ quantile.(m.d[i], p)) - p for i ∈ mem, p ∈ PS]
        w = argmax(abs.(q̂))
        if k ≤ 3
            abs(abs(q̂[w]) - m.maxdev) < 1e-6 || error("$(mod): largest deviation of a bin $(q̂[w]), not $(m.maxdev)")
        end
        push!(notes, @sprintf("  %s | %s (%s): %d bins of %d–%d GEEs%s; largest deviation of a bin %+.3f of the %.0f %% quantile at %.3g", b, a, mod, length(bins.centres), extrema(bins.counts)...,
                              m.x₃ === nothing ? "" : ", model lines = mixture over the GEEs of each bin", q̂[w], 100PS[w[2]], bins.centres[w[1]]))
        push!(axs, ax)
    end
    LG = (("white, very thick", "model, median"), ("white, thick, densely dashed", raw"model, 10, 90\%"),
          ("only marks, mark=*, mark size=1.3pt, mark options={fill=white, draw=black, line width=0.4pt}", "bins, median"),
          ("only marks, mark=diamond*, mark size=1.4pt, mark options={fill=white, draw=black, line width=0.4pt}", raw"bins, 10, 90\%"))
    # On the darkest colour of the map, for the white lines
    axs[1]["legend style"] = "{font=\\footnotesize, draw=none, fill={rgb,1:red,$(PLASMA[1].r);green,$(PLASMA[1].g);blue,$(PLASMA[1].b)}, text=white, at={($((W + GX/2)/W),1.21)}, anchor=south, legend columns=4, /tikz/every even column/.append style={column sep=6pt}}"
    foreach(l -> push!(axs[1], "\\addlegendimage{$(l[1])}", "\\addlegendentry{$(l[2])}"), LG)

    name = "fig06_jpd_models"
    dir = joinpath(STAGE, name)
    build(dir, name, TikzPicture(axs...))
    write_source(dir, name; figure = "Fig. 6 (fig:jpd_models)", inputs = [POOLED_DB, STATS_DB, MODEL_DB], subject = "cases 1–7 pooled, $(size(D.G, 1)) first-pass GEEs of the kept events; models of the variant direct",
        notes = vcat(["Maps as in Fig. 5 (probability per cell, %). White lines: 10, 50 and 90 % quantiles of the model; white marks: those of equal-count bins of the GEEs, at the median of the bin",
                      "Models as the generator reads them (DHGModel.db); fit: direct = maximum likelihood on all GEEs, binned = polynomials through the maximum-likelihood fits of the bins"],
                     [@sprintf("  %s: %s, %d parameters, fit %s; GEEs below its 10, 50, 90 %% quantiles: %.1f, %.1f, %.1f %%", n, nameof(M[n].m.family), M[n].npar, M[n].fit, (100 .* M[n].cov)...) for n ∈ ("A_tcd", "Td_A", "Omn_Td")],
                     notes, ["Beyond the outer bins the parameters of the models are held at their edge values",
                      "Checked: the bins, the shares below the quantiles and the largest deviation of a bin against cond_bins and fit_metrics of DHGModel.db"]))
    return M
end

#############################################################################################
"""
    phase_sample()

The phases `ϕ` of the pooled GEEs at `u` = (tᶜ − t_l)/Tₚ, the distance from the elevation crest in periods of
the case (Tₚ of `Wave1Elev1`), and the phase model `m` of the generator, as `FitDHGModel.jl` makes them. `lag`:
the crest lag t_l in T₀ᵖ, in s and in Tₚ (`crest_lag`: the mode over the kept events). Checked against
`DHGModel.db`: the lag, the log-likelihood of the stored model on these GEEs and every band of `phase_bands`.
"""
function phase_sample()
    Tp, dtc, Tpe = Dict{String, Float64}(), Float64[], Float64[]
    inputs = [POOLED_DB, MODEL_DB, CALIB_DB]
    for c ∈ 1:7
        code, label = CASES[c]
        ofr, cwe = joinpath(fowt_dir(c), "OFastResp_$(label).db"), joinpath(fowt_dir(c), "CWEs", "CWEs_$(label).db")
        Tp[code] = only(sql(ofr, "SELECT Tp FROM inp_sea_state WHERE source = 'Wave1Elev1'").Tp)
        p = sql(cwe, "SELECT run_id, local_id, dt_crest FROM params_lin WHERE CET = ?", (CET_LABEL,))
        k = sql(POOLED_DB, "SELECT run_id, local_id FROM event_flags WHERE kept = 1 AND case_id = ?", (code,))
        j = innerjoin(p, k, on = [:run_id, :local_id])
        nrow(j) == nrow(k) || error("Case $(c) ($(code)): kept events without a crest")
        append!(dtc, j.dt_crest); append!(Tpe, fill(Tp[code], nrow(j)))
        append!(inputs, [ofr, cwe])
    end
    T0p = only(sql(CALIB_DB, "SELECT T0p FROM fowt").T0p)
    lag = DHGModel.crest_lag(dtc, Tpe, T0p)
    g = sql(POOLED_DB, "SELECT case_id, tc, phi_n FROM GEE WHERE kept = 1")
    Tg = [Tp[k] for k ∈ g.case_id]
    u, ϕ = g.tc .- lag.mode*T0p ./ Tg, Float64.(g.phi_n)
    R = sql(MODEL_DB, "SELECT * FROM phase_model")
    m = DHGModel.phase_from_rows([(String(x.param), Float64(x.value)) for x ∈ eachrow(R)])
    B, S = DHGModel.phase_coherence(m, u, ϕ), sql(MODEL_DB, "SELECT * FROM phase_bands")
    (isapprox(lag.mode, only(sql(MODEL_DB, "SELECT value FROM mpv WHERE variable = 'tlag'").value); atol = 1e-6) &&
     isapprox(sum(DHGModel.phase_logpdf.(Ref(m), u, ϕ)), m.loglik; atol = 1e-2) && length(B) == nrow(S) &&
     all(b.side == s.side && b.n == s.n && isapprox(b.R_data, s.R_data; atol = 1e-6) && isapprox(b.R_model, s.R_model; atol = 1e-6) for (b, s) ∈ zip(B, eachrow(S)))) ||
        error("The phases, the crest lag or the phase model differ from DHGModel.db")
    return (; u, ϕ, m, B, lag = (T0p = lag.mode, s = lag.mode*T0p, Tp = lag.mode_Tp), Tp, inputs)
end

# Fig. 7 (fig:phin): a) the phases ϕₙ over ±3 periods about the response peak, with the mean and the circular
# standard deviation of the model; b) the coherence R of the phases about that mean against the distance from the crest
function fig07_phin()
    D = phase_sample()
    m, l = D.m, D.lag.Tp
    pts(x, y) = join((isnan(b) ? "\n\n" : @sprintf("(%.5g,%.5g)", a, b) for (a, b) ∈ zip(x, y)), " ")
    function wrapped(x, y)   # broken where it jumps
        out, seg = String[], [1]
        for i ∈ 2:length(x)+1
            if i > length(x) || abs(y[i] - y[i-1]) > π
                push!(out, pts(x[seg], y[seg])); seg = Int[]
            end
            i ≤ length(x) && push!(seg, i)
        end
        return out
    end
    H, GX = 130.0, 44.0
    axis(name, w, opts) = @pgf Axis(merge({ name = name, width = "$(w)pt", height = "$(H)pt", scale_only_axis, axis_on_top, legend_cell_align = "left",
                     tick_label_style = { font = raw"\footnotesize" }, label_style = { font = raw"\small" } }, opts))
    LEG(n) = "{font=\\footnotesize, draw=none, fill=none, at={(0.5,1.02)}, anchor=south, legend columns=$(n), /tikz/every even column/.append style={column sep=4pt}}"

    # t̅ᶜ = u + t_l/Tₚ, with one t_l/Tₚ for all cases (as t_phin_scat): each phase keeps its place against the model
    x = D.u .+ l
    i = findall(abs.(x) .≤ 3)
    a = axis("a", 150, @pgf { xmin = -3, xmax = 3, ymin = -Float64(π), ymax = Float64(π), ytick = "{-3.14159,-1.5708,0,1.5708,3.14159}",
                              yticklabels = raw"{$-\pi$,$-\pi/2$,$0$,$\pi/2$,$\pi$}", xlabel = raw"$\overline{t}^c = t^c/T_p$", ylabel = raw"$\phi_n$" })
    a["legend style"] = LEG(3)
    # Light grid behind the data, one line per period
    a["axis on top"] = "false"
    a["xtick"] = "{-3,-2,-1,0,1,2,3}"
    a["grid"] = "major"
    a["major grid style"] = "{black!15, very thin}"
    a["legend image post style"] = "{xscale=0.6}"
    a["clip mode"] = "individual"   # else PGFPlots draws all marks last, over the lines of the model
    push!(a, "\\addplot[only marks, mark=*, mark size=0.85pt, mark options={fill opacity=0.65, draw opacity=0}, color=pfrp1d, forget plot] coordinates {$(pts(x[i], D.ϕ[i]))};")
    uu = range(-3 - l, 3 - l; length = 1501)
    μ = DHGModel.phase_mean.(Ref(m), uu)
    sd = min.(π, sqrt.(-2 .* log.(DHGModel.vm_resultant.(DHGModel.phase_kappa.(Ref(m), uu)))))
    for q ∈ wrapped(uu .+ l, μ)
        push!(a, "\\addplot[color=pfdhg, thick, forget plot] coordinates {$(q)};")
    end
    for sg ∈ (-1, 1), q ∈ wrapped(uu .+ l, DHGModel.wrap_angle.(μ .+ sg .* sd))
        push!(a, "\\addplot[color=pfdhg, thin, densely dashed, forget plot] coordinates {$(q)};")
    end
    push!(a, vline(l, -Float64(π), Float64(π), "black, densely dotted, thick"))
    for (sty, lab) ∈ (("pfdhg, thick", "model mean"), ("pfdhg, thin, densely dashed", raw"$\pm$ s.d."), ("black, densely dotted, thick", "crest"))
        push!(a, "\\addlegendimage{$(sty)}", "\\addlegendentry{$(lab)}")
    end

    mid(b) = b.hi < 1e3 ? (b.lo + b.hi)/2 : b.lo + 2     # the last band has no upper limit
    b = axis("b", 115, @pgf { at = "{(a.south east)}", anchor = "south west", xshift = "$(GX)pt", xmin = 0, xmax = 11, ymin = 0, ymax = 1.05,
                              xtick = "{0,2,4,6,8,10}", xlabel = raw"$|u| = |t^c - t_l|/T_p$", ylabel = raw"$R$", legend_pos = "north east" })
    b["legend style"] = "{font=\\footnotesize, draw=none, fill=none}"
    b["legend image code/.code"] = "{\\draw[mark repeat=2, mark phase=2, #1] plot coordinates {(0cm,0cm) (0.18cm,0cm) (0.36cm,0cm)};}"
    dd = range(0, 11; length = 300)
    push!(b, "\\addplot[color=pfdhg, very thick] coordinates {$(pts(dd, DHGModel.vm_resultant.(DHGModel.κ_curve.(dd, Ref(m.κ[1])))))};", "\\addlegendentry{model}")
    for (side, sty, lab) ∈ (("before", "mark=*, mark size=1.6pt, mark options={draw=pfrp1d, fill=pfrp1d}", "before the crest"),
                            ("after", "mark=*, mark size=1.6pt, mark options={draw=pfrp1d, fill=white, line width=0.7pt}", "after the crest"))
        q = [z for z ∈ D.B if z.side == side]
        push!(b, "\\addplot[only marks, $(sty)] coordinates {$(pts(mid.(q), [z.R_data for z ∈ q]))};", "\\addlegendentry{$(lab)}")
    end
    q = [[z for z ∈ D.B if z.side == side] for side ∈ ("before", "after")]
    lev = [sqrt(π/(2*(y.n + z.n))) for (y, z) ∈ zip(q...)]     # √(π/4n), n the mean number of the two sides
    push!(b, "\\addplot[black, densely dotted, thick] coordinates {$(pts(mid.(q[1]), lev))};", "\\addlegendentry{uniform phases}")

    name = "fig07_phin"
    dir = joinpath(STAGE, name)
    build(dir, name, TikzPicture(a, b))
    f(z) = z.hi < 1e3 ? @sprintf("%.4g–%.4g", z.lo, z.hi) : @sprintf("> %.4g", z.lo)
    write_source(dir, name; figure = "Fig. 7 (fig:phin)", inputs = D.inputs, subject = "cases 1–7 pooled, $(length(D.u)) first-pass GEEs of the kept events",
        notes = vcat(["a) $(length(i)) GEEs within ±3 Tₚ of the response peak (t = 0); mean of the model, ± its circular standard deviation √(−2 ln A(κ)); dotted: the elevation crest",
                      @sprintf("Crest lag t_l: mode %.4f T₀ᵖ = %.2f s, %.3f Tₚ. The model is in u = (tᶜ − t_l)/Tₚ; a) is drawn at u + %.3f, one lag in Tₚ for all cases, where t_l/Tₚ is %.3f to %.3f: the points are up to %.2f Tₚ from their own t̅ᶜ, but in place against the model",
                               D.lag.T0p, D.lag.s, l, l, extrema(D.lag.s ./ values(D.Tp))..., maximum(abs.(D.lag.s ./ values(D.Tp) .- l))),
                      @sprintf("Model: ϕₙ | u ~ VonMises(c − 2πΩ±u, κ₀/(1 + (|u|/L)^p)); c %.4f rad, Ω₋ %.4f, Ω₊ %.4f, κ₀ %.2f, L %.4f, p %.4f", m.c, m.Ω..., m.κ[1]...),
                      "b) R: mean resultant length of the phases about the mean of the model, by bands of |u| (at their middle; the last, > 8, at 10); the model: A(κ(|u|)); dotted: √(π/4n), the level of uniform phases for the number of GEEs of the band",
                      "Checked: the lag, the log-likelihood and the bands (n, R of the data and of the model) against DHGModel.db", "Side, |u|: n, R data, R model, mean angle [rad]"],
                     [@sprintf("  %s, %s: %d, %.3f, %.3f, %+.2f", z.side, f(z), z.n, z.R_data, z.R_model, z.angle_data) for z ∈ D.B]))
    return D
end

#############################################################################################
"""
    neighbours(key, tcd, Td, kept = trues(length(key)))

The pairs of GEEs adjacent in time within an event or DHG (`key`), both kept, as `StatsERGEEs.pair_s` forms them:
`T`, the sum of their widths, `Δt`, the distance of their centres, and the `key` of each. Checked against `pair_s`.
"""
function neighbours(key, tcd, Td, kept = trues(length(key)))
    o = sortperm(collect(zip(key, tcd)))
    j = [k for k ∈ 1:length(o)-1 if key[o[k]] == key[o[k+1]] && kept[o[k]] == 1 && kept[o[k+1]] == 1]
    T = [Td[o[k]] + Td[o[k+1]] for k ∈ j]
    Δt = [tcd[o[k+1]] - tcd[o[k]] for k ∈ j]
    Δt ./ T ≈ StatsERGEEs.pair_s(key, tcd, Td, kept) || error("The pairs differ from those of pair_s")
    return (; T, Δt, key = [key[o[k]] for k ∈ j])
end

# Fig. 14 (fig:jpmds_DHGs): the joint probabilities of the GEE parameters in the data (top) and in the DHGs as
# generated (bottom), on the bins of the data and one colour scale per column
function fig14_jpmds_DHGs()
    D = gee_sample()
    g = sql(POOLED_DB, "SELECT G.* FROM GEE G JOIN event_flags E USING (case_id, run_id, local_id) WHERE E.kept = 1")
    pd = neighbours(collect(zip(g.case_id, g.run_id, g.local_id)), g.tcd, g.Td, g.kept)
    npair = only(sql(STATS_DB, "SELECT n_all FROM fences WHERE variable = 's'").n_all)
    length(pd.T) == npair || error("Fig. 14: $(length(pd.T)) pairs of the data, not $(npair)")
    dbs = [joinpath(DHG_DIR, "DHG_$(CASES[c][2]).db") for c ∈ 1:7]
    q = reduce(vcat, [insertcols!(sql(p, "SELECT run_id, tcr, Tr, A, Omn FROM gees"), 1, :case => c) for (c, p) ∈ enumerate(dbs)])
    key = collect(zip(q.case, q.run_id))
    length(unique(key)) == 7N_DHG || error("Fig. 14: not 7 × $(N_DHG) DHGs")
    pg = neighbours(key, q.tcr, q.Tr)
    COLS = ((D.x["tcd"], D.x["A"], q.tcr, q.A, key, GEE_LABELS["tcd"], GEE_LABELS["A"]), (D.x["A"], D.x["Td"], q.A, q.Tr, key, GEE_LABELS["A"], GEE_LABELS["Td"]),
            (D.x["tcd"], D.x["Omn"], q.tcr, q.Omn, key, GEE_LABELS["tcd"], GEE_LABELS["Omn"]),
            (pd.T, pd.Δt, pg.T, pg.Δt, pg.key, raw"$\overline{T}_{d,a}+\overline{T}_{d,b}$", raw"$\overline{\Delta t}^c_d$"))
    NAMES = ("(tcd, A)", "(A, Td)", "(tcd, Omn)", "(Td,a + Td,b, Dtcd)")
    W, H, GX, GY = 57.0, 72.0, 31.0, 8.0   # [pt] panel, gaps
    XT = ("{-5,0,5}", "{0.2,0.6,1}", "{-5,0,5}", "{0.4,0.8}")
    CT = ("{0,0.5,1,1.5}", "{0,0.5,1}", "{0,0.5,1}", "{0,1,2}")   # ticks of the colour bars
    ρ = map(f -> (f(pd.T, pd.Δt), f(pg.T, pg.Δt)), (cor, DHGModel.corspearman))
    rng = MersenneTwister(1)
    axs, notes = [], String[]
    for (k, (x, y, u, v, kk, lx, ly)) ∈ enumerate(COLS)
        _, P, e₁, e₂, N = DHGModel.joint_pdf_hmap(x, y, 1)   # bins of the data
        hist(a, b) = DHGModel.fit(DHGModel.Histogram, (a, b), (e₁, e₂), closed = :right).weights'
        hist(x, y) == N' || error("Fig. 14: the histograms are not alike")
        Pd, Pg = 100hist(x, y)/length(x), 100hist(u, v)/length(u)   # % of all, those outside the bins included
        wx, wy = DHGModel.window(x), DHGModel.window(y)
        (p1, m1), (p2, m2) = heat_plot(Pd, e₁, e₂, wx, wy), heat_plot(Pg, e₁, e₂, wx, wy)
        pmax = max(m1, m2)
        place = k == 1 ? @pgf({}) : @pgf({ at = "{(t$(k-1).south east)}", anchor = "south west", xshift = "$(k == 4 ? GX + 4 : GX)pt" })
        t = heat_axis("t$(k)", W, H, wx, wy, pmax, merge(place, @pgf { ylabel = ly, xtick = XT[k], xticklabels = "{}", "ylabel shift" = "-4pt" }))
        t["colorbar style"] = replace(t["colorbar style"], "scaled ticks=false" => "scaled ticks=false, xtick=$(CT[k])")
        push!(t, p1)
        b = heat_axis("b$(k)", W, H, wx, wy, pmax, @pgf { at = "{(t$(k).south west)}", anchor = "north west", yshift = "-$(GY)pt", xlabel = lx, ylabel = ly, xtick = XT[k], "ylabel shift" = "-4pt" })
        delete!(b, "colorbar horizontal"); delete!(b, "colorbar style")
        push!(b, p2)
        for (ax, lab) ∈ ((t, "data"), (b, "DHG"))
            k == 1 && push!(ax, "\\node[anchor=north west, inner sep=2pt, font=\\footnotesize, text=white] at (rel axis cs:0,1) {$(lab)};")
        end
        if k == 4
            for (ax, z) ∈ ((t, ρ[2][1]), (b, ρ[2][2]))
                push!(ax, "\\node[anchor=north west, inner sep=2pt, font=\\footnotesize, text=white] at (rel axis cs:0,1) {\$\\rho=$(@sprintf("%.2f", z))\$};")
            end
        end
        append!(axs, [t, b])
        # Distances of the two (compare_jpmds), and their floor: DHGs drawn at random, as many GEEs as the data, against the rest
        M = DHGModel.compare_jpmds(Pd, Pg; verbose = false)
        idx = Dict{eltype(kk), Vector{Int}}()
        foreach(i -> push!(get!(idx, kk[i], Int[]), i), eachindex(kk))
        ks = sort!(collect(keys(idx)))
        F = map(1:50) do _
            s, a = shuffle(rng, ks), Int[]
            while length(a) < length(x)
                append!(a, idx[pop!(s)])
            end
            r = setdiff(eachindex(u), a)
            c = DHGModel.compare_jpmds(hist(u[a], v[a]), hist(u[r], v[r]); verbose = false)
            [c.KL_Divergence, c.NRMSE, c.Hellinger, c.Log_MSE_Tails]
        end
        fl = mean(F)
        push!(notes, @sprintf("  %s: n %d, %d; %d × %d cells; DHG outside the bins %.2f %%; fullest cell %.2f, %.2f %%; D_KL %.3f (%.3f), NRMSE %.3f (%.3f), H %.3f (%.3f), Log-MSE %.3f (%.3f)", NAMES[k], length(x), length(u),
                              length(e₁) - 1, length(e₂) - 1, 100 - sum(Pg), maximum(Pd), maximum(Pg), M.KL_Divergence, fl[1], M.NRMSE, fl[2], M.Hellinger, fl[3], M.Log_MSE_Tails, fl[4]))
    end
    name = "fig14_jpmds_DHGs"
    dir = joinpath(STAGE, name)
    build(dir, name, TikzPicture(axs...))
    qs(z) = join((@sprintf("%.3f", quantile(z, p)) for p ∈ (0.05, 0.25, 0.5, 0.75, 0.95)), ", ")
    qt(z) = join((@sprintf("%.2f", quantile(z, p)) for p ∈ (0.01, 0.05, 0.25, 0.5, 0.75, 0.95, 0.99)), ", ")
    share(z) = join((@sprintf("%.1f", 100count(==(c), z)/length(z)) for c ∈ 1:7), ", ")
    gc = [findfirst(c -> CASES[c][1] == id, 1:7) for id ∈ g.case_id[g.kept .== 1]]
    write_source(dir, name; figure = "Fig. 14 (fig:jpmds_DHGs)", inputs = vcat([POOLED_DB, STATS_DB], dbs),
        subject = "cases 1–7 pooled; data: $(size(D.G, 1)) first-pass GEEs of the kept events, $(length(pd.T)) pairs; DHGs as generated (before OpenFAST): 7 × $(N_DHG), $(nrow(q)) GEEs, $(length(pg.T)) pairs",
        notes = vcat(["Top: data, bottom: DHGs. Probability per cell [%] of all GEEs (pairs); Freedman–Diaconis bins of the data for both; one colour scale per column (bar above it); axes and filled contours as in Fig. 5",
                      "Last column: pairs of GEEs adjacent in time (pair_s; of the data only those with both GEEs kept), the sum of their widths and the distance of their centres",
                      @sprintf("  correlation: Spearman (in the panels) data %.3f, DHG %.3f; Pearson %.3f, %.3f", ρ[2]..., ρ[1]...),
                      "  s = Δt̅ᶜ_d/(sum of the widths), 5, 25, 50, 75, 95 %: data $(qs(pd.Δt ./ pd.T)); DHG $(qs(pg.Δt ./ pg.T))",
                      "t̅ᶜ_d, 1, 5, 25, 50, 75, 95, 99 %: data $(qt(D.x["tcd"])); DHG $(qt(q.tcr))",
                      @sprintf("  GEEs over 2.5 T₀ᵖ from the response peak: data %.1f %%, DHG %.1f %%", 100mean(abs.(D.x["tcd"]) .> 2.5), 100mean(abs.(q.tcr) .> 2.5)),
                      "GEEs per case, 1–7 [%]: data $(share(gc)); DHG $(share(q.case))",
                      "Checked: numbers of GEEs and pairs against ERGEEsStats.db; the pairs against pair_s",
                      "Column: n data, DHG; cells; distances of the two histograms (compare_jpmds), in brackets the floor: the mean of 50 random splits of the DHGs, as many GEEs (pairs) as the data against the rest"], notes))
    return (; D, q, pd, pg)
end

#############################################################################################
# Double-centred matrix of the Euclidean distances between the points `X` (vectors of the coordinates)
function centred_distances(X...)
    n = length(X[1])
    D = [sqrt(sum(abs2(x[i] - x[j]) for x ∈ X)) for i ∈ 1:n, j ∈ 1:n]
    m = vec(mean(D; dims = 1))
    return D .- m .- m' .+ mean(m)
end

# Σ A[a, b] B[p[a], p[b]]: the distance covariance (times n²) of two samples, the second in the order `p`
function dcov_sum(A::Matrix{Float64}, B::Matrix{Float64}, p::AbstractVector{Int})
    s = 0.0
    @inbounds for b ∈ axes(A, 2)
        q = p[b]
        @simd for a ∈ axes(A, 1)
            s += A[a, b]*B[p[a], q]
        end
    end
    return s
end

# Fig. 20 (fig:dependece_metrics): the dependence of the GEE parameters in the data, pair by pair: Spearman ρ and
# distance correlation; ϕₙ, an angle, only in the second, as the point (cos ϕₙ, sin ϕₙ)
function fig20_dependence_metrics(; nperm = 100)
    D = gee_sample()
    ϕ = D.G[:, 7]
    V = ("tcd", "A", "Td", "Omn", "phin")
    LAB = (GEE_LABELS["tcd"], GEE_LABELS["A"], GEE_LABELS["Td"], GEE_LABELS["Omn"], raw"$\phi_n$")
    n, K = length(ϕ), length(V)
    ρ = [i == K || j == K ? NaN : DHGModel.corspearman(D.x[V[i]], D.x[V[j]]) for i ∈ 1:K, j ∈ 1:K]
    C = [k == K ? centred_distances(cos.(ϕ), sin.(ϕ)) : centred_distances(D.x[V[k]]) for k ∈ 1:K]
    v = [sum(abs2, c) for c ∈ C]
    dcor(i, j, p = 1:n) = sqrt(max(0.0, dcov_sum(C[i], C[j], p))/sqrt(v[i]*v[j]))
    dc = [i == j ? 1.0 : 0.0 for i ∈ 1:K, j ∈ 1:K]
    prs = [(i, j) for i ∈ 1:K for j ∈ i+1:K]
    # The level of independent variables: 95 % of the dCor of the pair with one of the two shuffled
    lev = Dict{Tuple{Int, Int}, Float64}()
    rng = MersenneTwister(1)
    perms = [randperm(rng, n) for _ ∈ 1:nperm]
    for (i, j) ∈ prs
        dc[i, j] = dc[j, i] = dcor(i, j)
        lev[(i, j)] = quantile([dcor(i, j, p) for p ∈ perms], 0.95)
    end
    # Against the stored dependence of the four modelled variables
    S = sql(MODEL_DB, "SELECT * FROM dependence WHERE source = 'empirical' AND stat IN ('spearman', 'dcor')")
    nm(x) = x == "Om_n" ? "Omn" : x
    for z ∈ eachrow(S)
        i, j = findfirst(==(nm(z.x1)), V), findfirst(==(nm(z.x2)), V)
        abs((z.stat == "dcor" ? dc : ρ)[i, j] - z.value) < 1e-6 && z.n == n || error("Fig. 20: $(z.stat) of ($(z.x1), $(z.x2)) differs from DHGModel.db")
    end

    W, GX = 140.0, 38.0
    FULL = 0.3   # |value| of the full colour: the pairs reach 0.29, only the diagonal 1
    all(abs(M[i, j]) ≤ FULL for M ∈ (ρ, dc) for (i, j) ∈ prs if !isnan(M[i, j])) || error("Fig. 20: a value beyond the colour scale")
    negligible(i, j) = i != j && dc[i, j] < lev[minmax(i, j)]   # not above the level of independent variables
    pct(z) = 100abs(z)/FULL
    # Colour bar above a panel, from `lo` to FULL: the mixtures with white of the cells
    tex(k) = "rgb255=($(join(COLOURS[k], ",")))"
    bar(map, lo, ticks) = @pgf { "colormap" = "{$(map[1])}{$(join(map[2], " "))}", "point meta min" = lo, "point meta max" = FULL, "colorbar horizontal",
        "colorbar style" = "{at={(0,1.03)}, anchor=south west, width=$(W)pt, height=4pt, xtick={$(ticks)}, xticklabel pos=upper, xticklabel style={font=\\scriptsize, inner sep=1.5pt}, tick style={draw=none}, scaled ticks=false}" }
    function panel(name, M, col, ttl, grey, opts)
        ax = @pgf Axis(merge({ name = name, width = "$(W)pt", height = "$(0.8W)pt", scale_only_axis, axis_on_top, xmin = 0.5, xmax = K + 0.5, ymin = 0.5, ymax = K + 0.5,
                 "y dir" = "reverse", xtick = "{1,...,$(K)}", ytick = "{1,...,$(K)}", xticklabels = "{$(join(LAB, ","))}", yticklabels = "{$(join(LAB, ","))}",
                 "tick style" = "{draw=none}", tick_label_style = { font = raw"\small" }, title_style = { font = raw"\small", yshift = "13pt" }, title = "\\strut " * ttl }, opts))
        for i ∈ 1:K, j ∈ 1:K
            z = M[i, j]
            push!(ax, "\\fill[$(isnan(z) ? "black!8" : i == j ? "black!25" : col(z))] (axis cs:$(j - 0.5),$(i - 0.5)) rectangle (axis cs:$(j + 0.5),$(i + 0.5));")
            isnan(z) || push!(ax, "\\node[font=\\footnotesize, text=$(grey(i, j) ? "black!45" : i != j && pct(z) > 75 ? "white" : "black")] at (axis cs:$(j),$(i)) {\$$(@sprintf("%.2f", z))\$};")
        end
        for k ∈ 1:K-1
            push!(ax, "\\draw[white, thin] (axis cs:$(k + 0.5),0.5) -- (axis cs:$(k + 0.5),$(K + 0.5)) (axis cs:0.5,$(k + 0.5)) -- (axis cs:$(K + 0.5),$(k + 0.5));")
        end
        return ax
    end
    pc(z) = @sprintf("%.0f", pct(z))
    a = panel("a", ρ, z -> (z < 0 ? "pfcwe!" : "pfdhg!") * pc(z), raw"Spearman $\rho$", (i, j) -> false,
              bar(("pfdiv", (tex(:cwe), "rgb255=(255,255,255)", tex(:dhg))), -FULL, "-0.3,-0.2,-0.1,0,0.1,0.2,0.3"))
    b = panel("b", dc, z -> "pfcwe!" * pc(z), "Distance correlation", negligible,
              merge(bar(("pfseq", ("rgb255=(255,255,255)", tex(:cwe))), 0, "0,0.1,0.2,0.3"), @pgf { at = "{(a.south east)}", anchor = "south west", xshift = "$(GX)pt" }))
    name = "fig20_dependence_metrics"
    dir = joinpath(STAGE, name)
    build(dir, name, TikzPicture(a, b))
    ci(i, j, st) = (z = S[(nm.(S.x1) .== V[i]) .& (nm.(S.x2) .== V[j]) .& (S.stat .== st), :]; nrow(z) == 1 ? @sprintf(" [%.2f, %.2f]", z.lo[1], z.hi[1]) : "")
    write_source(dir, name; figure = "Fig. 20 (fig:dependece_metrics)", inputs = [POOLED_DB, STATS_DB, MODEL_DB], subject = "cases 1–7 pooled, data only: $(n) first-pass GEEs of the kept events",
        notes = vcat(["Left: Spearman ρ, blue negative, red positive, full colour at ±$(FULL); empty light grey: ϕₙ, an angle wrapped at ±π, has no rank. Right: distance correlation, white 0 to blue $(FULL); ϕₙ as (cos ϕₙ, sin ϕₙ). Diagonal (1 by definition) grey",
                      "Right, printed in grey: below the level of independent variables (last column here): " * join(("($(V[i]), $(V[j]))" for (i, j) ∈ prs if negligible(i, j)), ", "),
                      "Checked: the 6 pairs of t̅ᶜ_d, A̅, T̅_d, Ωₙ against the table dependence of DHGModel.db",
                      "Pair: ρ, dCor (with their 95 % intervals from DHGModel.db); level of dCor for independent variables (95 % of $(nperm) shuffles of the pair)"],
                     [@sprintf("  (%s, %s): %s; dCor %.3f%s; %.3f", V[i], V[j], isnan(ρ[i, j]) ? "–" : @sprintf("ρ %.3f%s", ρ[i, j], ci(i, j, "spearman")), dc[i, j], ci(i, j, "dcor"), lev[(i, j)]) for (i, j) ∈ prs]))
    return (; ρ, dc, lev)
end

#############################################################################################
const FIGS = Dict(:Fbox => fig_Fbox, :inputsA => fig_inputsA, :inputsB => fig_inputsB,
                  :fig16 => fig16_DHG_eff, :fig17 => fig17_DHG_validation, :fig09 => fig09_multi_stat,
                  :fig10 => fig10_exceedance, :fig08 => fig08_DHG_exam, :fig04 => fig04_marg_dists,
                  :fig05 => fig05_jpds_all, :fig06 => fig06_jpd_models,
                  :fig07 => fig07_phin, :fig14 => fig14_jpmds_DHGs,
                  :fig20 => fig20_dependence_metrics)
for f ∈ RUN
    FIGS[f]()
end

end # module
