module SetsSummary
# Summary of the responses to the sets of input wave trains over the cases: the
# reconstructions of the CWEs (ReFoGWs, ReFoGWs_P1) and the Design Hyper-Groups (DHGs, with or
# without the a-priori energy screening). Used by PostSetsCalibration.jl (which replaces
# PostDHGsCalibration.jl, 2026-12-15); used by PostSetsValidation.jl too (2026-12-21).
# Load once with `include("SetsSummary.jl")`; the module reads no globals, files or
# databases: the batch script reads the post databases of PostOFastCalibration.jl, the
# response databases, the long-run statistics and the clean datasets, and passes them in.
#
# Parts:
# 1. `set_table`, `power_law_fits`, `box_figures`, `set_figures`: one set over the cases (its
#    median against the long runs', its GPD over the threshold against theirs (since 2026-12-18;
#    the GEV locations until then), efficiency, power-law coefficients), for every set.
# 2. `cwe_figure`: the critical-event rates of the long runs, once (they do not depend on the set).
# 3. `compare_figure`: the sets side by side; `fowts_figure`: one set over several FOWTs on the
#    same sea states (the validation chain), against Tₚ/T₀ₕ.
# 4. `paired_recon`, `paired_summary`, `paired_figures`: the reconstructions only, the response
#    to ReFoGWs_P1 against that to ReFoGWs and to the CWE, event by event; `recon_correlations`,
#    their reconstruction metrics against that response.
# 5. `generator_check`: the DHGs only, the parameters of the generated GEEs against the clean
#    GEEs of the long runs (the method of PostDHGsCalibration.jl), and their phases against the
#    phase model of the generator (func/phase_model.jl).

using Plots, StatsPlots, LaTeXStrings, DataFrames
using Plots.PlotMeasures
using LinearAlgebra, Statistics, StatsBase, Distributions, Optim, HypothesisTests, InformationMeasures
import SpecialFunctions: besselix   # read by phase_model.jl
import Random                       # read by phase_model.jl
import Polynomials: fit as pfit
import ColorSchemes.darkrainbow

const cb = darkrainbow   # read by stat_process.jl
include("func/stat_process.jl")
include("func/phase_model.jl")   # the phase model of the generator (generator_check)

gr()
default(titlefontsize = 11, guidefontsize = 11, tickfontsize = 10, legendfontsize = 9,
        fontfamily = "Computer Modern")

export SETS, set_table, power_law_fits, cwe_table, box_figures, set_figures, cwe_figure,
       compare_figure, fowts_figure, paired_recon, paired_summary, paired_figures, recon_correlations,
       generator_check

#############################################################################################
# Sets
"""
    SETS

The sets of input wave trains, by the table prefix of `HyperGroupsResp_<case>.db` (as
`HyperGroupsResponse.SET_INFO`): `post`, the name of the statistics database
`<post>_post.db` of `PostOFastCalibration.jl`; `label`, for figures and folders; `kind`,
`:recon` (reconstructions of the CWEs, keyed by event) or `:dhg` (generated).
"""
const SETS = Dict(
    "refogws_p1" => (post = "ReFoGWs_P1", label = "ReFoGWs_P1", kind = :recon),
    "refogws"    => (post = "ReFoGWs",    label = "ReFoGWs",    kind = :recon),
    "cwe_iso"    => (post = "CWEs_iso",   label = "CWEs_iso",   kind = :recon),
    "dhg"        => (post = "DHGs",       label = "DHGs",       kind = :dhg),
    "dhg_e99"    => (post = "DHGs_E99",   label = "DHGs_E99",   kind = :dhg))

#############################################################################################
# 1. One set over the cases
"""
    set_table(post, N, Fnw; T₀ₚ, Q2_set = nothing, Q2_cwe = nothing)

One row per case with the statistics of one set, from its `<Set>_post.db` (`post`, a named
tuple of `DataFrame`s ordered by `case_no`: `gev` = `GEV_DHGs_Fi_norm`, `long` =
`GPD_long_Fi_norm` and `f99` = `GPD_DHGs_F99_Fi_norm` (either may be empty or hold fewer
cases), `power` = `E1_power_law`, `long_stats`), the number of trains of each case `N` and the
normalised peak tension of the NewWave of each case `Fnw` (`missing` where it has no response),
and the empirical medians per case of the set's trains `Q2_set` and of the CWE peaks of the long
runs `Q2_cwe` (`missing` allowed; all missing if not given). Columns:
- `case_no`, `case_id`, `Hs`, `Tp`, `ess` (reference sea state of the long runs), `Fthr` (F̅ⁱ₉₉ₜₕ);
- `N`; `Q2`, `Q2_long` (the empirical medians `Q2_set`, `Q2_cwe`: model-free, since 2026-12-18);
  `mu`, `Q2_gev` (GEV of all the trains of the set), `Q2_gpd_long` (median of the GPD of the CWE
  peaks), `F_nw`;
- `sigma_long`, `xi_long`, `n_long` (GPD of the CWE peaks over F̅ⁱ₉₉ₜₕ), `sigma_f99`, `xi_f99`,
  `n_f99` (GPD of the set's trains over F̅ⁱ₉₉ₜₕ): the same threshold, so σ and ξ compare directly
  (methodology.md §5.3, 2026-12-18);
- `dsigma`, `dQ2`, `dNW` [%]: Δσ = (σ_f99 − σ_long)/σ_long, ΔQ₂ = (Q₂ − Q₂_long)/Q₂_long, ΔF_NW =
  (F_nw − Q₂_long)/Q₂_long, on the empirical medians; `dxi` = ξ_f99 − ξ_long (a difference: ξ is
  near 0). Until 2026-12-18 `dmu`, Δμ of the GEV locations of the set and of the long runs, and
  Q₂ and Q₂_long the medians of their GEVs;
- `a`, `b`, `Ethr` (power law F̅ᵢ = aE̅₁ᵇ and E̅₉₉ₜₕ), `gt_E1`, `false_pos`, `false_neg`, `gt_F99`;
- `EL0` = gt_F99/N [%] (trains above the threshold of the long runs), `ELt` = (gt_E1 −
  false_pos)/gt_E1 [%] (of those above E̅₉₉ₜₕ, the share above the threshold; `missing` if none);
- `W` = √Hₛ/(1 − (Tₚ/T₀ₚ)²), the weight of the fit of `a` (`power_law_fits`).
"""
function set_table(post::NamedTuple, N::AbstractVector{<:Integer}, Fnw::AbstractVector; T₀ₚ::Real,
                   Q2_set = nothing, Q2_cwe = nothing)
    L, G, P = post.long_stats, post.gev, post.power
    Q2_set === nothing && (Q2_set = fill(missing, length(N)))
    Q2_cwe === nothing && (Q2_cwe = fill(missing, length(N)))
    nrow(L) == nrow(G) == nrow(P) == length(N) == length(Fnw) == length(Q2_set) == length(Q2_cwe) ||
        throw(ArgumentError("set_table: the tables and vectors must have one row per case"))
    L.case_id == G.case_id == P.case_id || throw(ArgumentError("set_table: the tables are not in the same case order"))
    S = DataFrame(case_no = L.case_no, case_id = L.case_id, Hs = L.Hs, Tp = L.Tp, ess = L.ess,
                  Fthr = L.Fi_norm_99th, N = collect(N), Q2 = collect(Q2_set), Q2_long = collect(Q2_cwe),
                  mu = G.mu, Q2_gev = G.Q2)
    col(T, c) = (d = Dict(r.case_id => r[c] for r ∈ eachrow(T)); [get(d, k, missing) for k ∈ S.case_id])
    S.Q2_gpd_long = col(post.long, :Q2)
    S.sigma_long, S.xi_long, S.n_long = col(post.long, :sigma), col(post.long, :xi), col(post.long, :n)
    S.sigma_f99, S.xi_f99, S.n_f99 = col(post.f99, :sigma), col(post.f99, :xi), col(post.f99, :n)
    S.F_nw = collect(Fnw)
    pc(x, r) = (x .- r) ./ r .* 100
    S.dsigma, S.dQ2, S.dNW = pc(S.sigma_f99, S.sigma_long), pc(S.Q2, S.Q2_long), pc(S.F_nw, S.Q2_long)
    S.dxi = S.xi_f99 .- S.xi_long
    S.a, S.b, S.Ethr = P.a, P.b, P.E1_norm_99th
    S.gt_E1, S.false_pos, S.false_neg, S.gt_F99 = P.gt_E1_99th, P.false_pos, P.false_neg, P.gt_F99th_long
    S.EL0 = S.gt_F99 ./ S.N .* 100
    S.ELt = [g > 0 ? (g - f)/g * 100 : missing for (g, f) ∈ zip(S.gt_E1, S.false_pos)]
    S.W = sqrt.(S.Hs) ./ (1 .- (S.Tp ./ T₀ₚ) .^ 2)
    return S
end

"""
    power_law_fits(S)

The coefficients of the power law of each case against the sea state (`S` from `set_table`):
a = λ·(W·F̅ⁱ₉₉ₜₕ) + β (linear) and b = b₂ϵₛₛ² + b₁ϵₛₛ + b₀. Returns `(λ, β, b0, b1, b2)`.
The old script labelled the fit of a as quadratic; it was linear.
"""
function power_law_fits(S::AbstractDataFrame)
    x = S.W .* S.Fthr
    af = pfit(Float64.(x), Float64.(S.a), 1)
    p = sortperm(S.ess)
    bf = pfit(Float64.(S.ess[p]), Float64.(S.b[p]), 2)
    return (λ = af[1], β = af[0], b0 = bf[0], b1 = bf[1], b2 = bf[2])
end

caselab(S) = (1:nrow(S), String.(S.case_id))
nan(x) = Float64[ismissing(v) ? NaN : v for v in x]   # missing values as gaps in the plots

"""
    box_figures(lin, S; nw = nothing)

Box plots of the trains of one set per case: H̅ₘₐₓ, H̅₁/₃, F̅ⁱ (`box_set1`) and E̅, Sₘₐₓ
(`box_set2`), with the NewWave of each case (`nw`: a `DataFrame` with `Fi_nrm`, `Hmax_nrm`,
`H13_nrm`, `Smax`, one row per case, `missing` allowed) and F̅ⁱ₉₉ₜₕ of the long runs. `lin` are
the 1st-order response tables of the cases (`<set>_lin_resp`), in the order of `S`. Returns a
vector of `name => figure`.
"""
function box_figures(lin::AbstractVector{<:AbstractDataFrame}, S::AbstractDataFrame; nw = nothing)
    Nc = nrow(S)
    vars = (("Hmax", L"\overline{H}_{max}", d -> d.Hmax_nrm, :Hmax_nrm),
            ("H13", L"\overline{H}_{1/3}", d -> d.H13_nrm, :H13_nrm),
            ("F", L"\overline{F}^i", d -> d.Fi_nrm, :Fi_nrm),
            ("E", L"\overline{E}_1", d -> d.E_nrm, nothing),
            ("Smax", L"S_{max}", d -> d.Smax_nrm .* d.Smax_JS, :Smax))
    P = Dict{String,Any}()
    for (nm, yl, f, nwcol) ∈ vars
        p = plot(ylab = yl, xticks = caselab(S), leg = :outerright)
        for i ∈ 1:Nc
            lab = L"%$(round(S.Hs[i], digits=2))~\mathrm{m},%$(round(S.Tp[i], digits=2))~\mathrm{s}"
            boxplot!(p, fill(i, nrow(lin[i])), f(lin[i]), lab = lab, color = get(cb, i/Nc))
        end
        if nw !== nothing && nwcol !== nothing
            y = nw[:, nwcol]
            k = findall(!ismissing, y)
            isempty(k) || scatter!(p, k, Float64.(y[k]), m = :square, mc = :black, ms = 4, lab = "NewWave")
        end
        nm == "F" && scatter!(p, 1:Nc, S.Fthr, m = :diamond, mc = :red, ms = 4, lab = L"\overline{F}^i_{99th}")
        P[nm] = p
    end
    return ["box_set1" => plot(P["Hmax"], P["H13"], P["F"], layout = (1, 3), size = (1500, 330), left_margin = 8mm, bottom_margin = 5mm),
            "box_set2" => plot(P["E"], P["Smax"], layout = (1, 2), size = (1000, 330), left_margin = 8mm, bottom_margin = 5mm)]
end

"""
    set_figures(S, fits = nothing)

Figures of one set over the cases (`S` from `set_table`, `fits` from `power_law_fits`):
`Dmed_ess` (Δσ, ΔQ₂, ΔF_NW against ϵₛₛ, and Δξ), `efficiency` (the same per case, and EL₀, ELₜ),
`pl_coeffs` (a, b per case) and `power_law` (a against W·F̅ⁱ₉₉ₜₕ, b against ϵₛₛ, with the fits;
left out with `fits = nothing`, as in the validation chain since 2026-12-21). Returns a vector of
`name => figure`.
"""
function set_figures(S::AbstractDataFrame, fits::Union{NamedTuple,Nothing} = nothing)
    figs = Pair{String,Any}[]
    line!(p, x, y; kw...) = (plot!(p, x, y; lw = 2, m = :circle, ms = 3, kw...); p)
    ds = ((:dsigma, L"\Delta \sigma"), (:dQ2, L"\Delta Q_2"), (:dNW, L"\Delta F_{NW}"))

    p = plot(xlab = L"\epsilon_{ss}", ylab = "[%]", palette = [cb[11]; cb[8]; cb[4]])
    o = sortperm(S.ess)
    for (c, l) ∈ ds
        line!(p, S.ess[o], nan(S[o, c]), lab = l)
    end
    px = plot(xlab = L"\epsilon_{ss}", ylab = L"\Delta \xi = \xi_{set} - \xi_{long}", palette = [cb[11]])
    line!(px, S.ess[o], nan(S[o, :dxi]), lab = false)
    hline!(px, [0.0], ls = :dash, lc = :gray, lab = false)
    push!(figs, "Dmed_ess" => plot(p, px, layout = (1, 2), size = (1000, 400), left_margin = 5mm, bottom_margin = 5mm))

    pm = plot(xlab = "Case", ylab = "Relative difference [%]", xticks = caselab(S), palette = [cb[11]; cb[8]; cb[4]])
    for (c, l) ∈ ds
        line!(pm, 1:nrow(S), nan(S[:, c]), lab = l)
    end
    pe = plot(xlab = "Case", ylab = "EL [%]", ylim = (0, 100), xticks = caselab(S), palette = [cb[11]; cb[8]])
    line!(pe, 1:nrow(S), S.EL0, lab = L"EL_0")
    line!(pe, 1:nrow(S), nan(S.ELt), lab = L"EL_t")
    push!(figs, "efficiency" => plot(pm, pe, layout = (1, 2), size = (1000, 400), left_margin = 5mm, bottom_margin = 5mm))

    p = plot(xlab = "Case", ylab = "coefficient", xticks = caselab(S), palette = [cb[11]; cb[8]])
    line!(p, 1:nrow(S), S.a, lab = "a")
    line!(p, 1:nrow(S), S.b, lab = "b")
    push!(figs, "pl_coeffs" => p)
    fits === nothing && return figs

    x = S.W .* S.Fthr
    xr = range(minimum(x), maximum(x), length = 100)
    pa = plot(x, S.a, st = :scatter, xlab = L"W \cdot \overline{F}^i_{99th}", ylab = "a", lab = false, mc = cb[11])
    plot!(pa, xr, fits.λ .* xr .+ fits.β, lc = :black, ls = :dot, lw = 1.5,
          lab = L"a = %$(round(fits.λ, digits=2))\, W \overline{F}^i_{99th} + %$(round(fits.β, digits=2))")
    er = range(minimum(S.ess), maximum(S.ess), length = 100)
    pb = plot(S.ess, S.b, st = :scatter, xlab = L"\epsilon_{ss}", ylab = "b", lab = false, mc = cb[11])
    plot!(pb, er, fits.b2 .* er .^ 2 .+ fits.b1 .* er .+ fits.b0, lc = :black, ls = :dot, lw = 1.5,
          lab = L"b = %$(round(fits.b2, digits=2)) \epsilon_{ss}^2 + %$(round(fits.b1, digits=2)) \epsilon_{ss} + %$(round(fits.b0, digits=2))")
    push!(figs, "power_law" => plot(pa, pb, layout = (2, 1), size = (630, 700)))
    return figs
end

#############################################################################################
# 2. Critical-event rates of the long runs
"""
    cwe_table(ext, case_id)

The critical-event statistics of the long runs of the cases, from the row of the CET in
`ext_resp_stats` of each `OFastResp_<case>.db` (`ext`, a `DataFrame` with one such row per
case, in the order of `case_id`): `Np_thr` (peaks over rms after the transient), `Np_99th`, `Ncwe`, `Nr`, `Lr`,
`r0` = Np_thr/(Nr·Lr) [1/s] (λ₀), `P99th` = Np_99th/Np_thr, `Ccwe` = Ncwe/Np_99th (declustering
ratio), `rcwe` = Ncwe/(Nr·Lr) = r0·P99th·Ccwe [1/s] (λ_cwe), and `rcwe_3h`, the expected CWEs in 3 h.
Replaces the counts of the old campaign hard-coded in PostDHGsCalibration.jl.
"""
function cwe_table(ext::AbstractDataFrame, case_id::AbstractVector)
    C = select(ext, :Np_thr, :Np_99th, :Ncwe, :Nr, :Lr, :r0, :P99th, :Ccwe, :rcwe)
    insertcols!(C, 1, :case_id => String.(case_id))
    C.rcwe_3h = 3 * 3600 .* C.rcwe
    return C
end

"""
    cwe_figure(C)

The critical-event rates per case (`C` from `cwe_table`): λ₀, C_cwe, P₉₉, λ_cwe.
"""
function cwe_figure(C::AbstractDataFrame)
    x = (1:nrow(C), C.case_id)
    ps = [plot(1:nrow(C), C[:, c], xlab = "Case", ylab = l, xticks = x, lab = false, lw = 2, m = :circle, ms = 3, lc = cb[11], mc = cb[11])
          for (c, l) ∈ ((:r0, L"\lambda_0~[1/s]"), (:Ccwe, L"C_{cwe}"), (:P99th, L"P_{99^{th}}"), (:rcwe, L"\lambda_{cwe}~[1/s]"))]
    plot!(ps[2], ylim = (0, 1))
    return plot(ps..., layout = (1, 4), size = (1500, 330), left_margin = 8mm, bottom_margin = 5mm)
end

#############################################################################################
# 3. The sets side by side
"""
    compare_figure(Ss)

The sets side by side (`Ss`: a vector of `label => S`, `S` from `set_table`, all over the same
cases): Q₂ of the set (and of the long runs), ΔQ₂, Δσ and Δξ (GPDs over the threshold; Δμ
until 2026-12-18), EL₀, a and b per case.
"""
function compare_figure(Ss::AbstractVector{<:Pair})
    S1 = last(Ss[1])
    x = caselab(S1)
    panels = [(:Q2, L"Q_2(\overline{F}^i)"), (:dQ2, L"\Delta Q_2~[\%]"), (:dsigma, L"\Delta \sigma~[\%]"),
              (:dxi, L"\Delta \xi"), (:EL0, L"EL_0~[\%]"), (:a, "a"), (:b, "b")]
    ps = [plot(xlab = "Case", ylab = l, xticks = x, palette = [cb[11]; cb[8]; cb[4]; cb[2]]) for (_, l) ∈ panels]
    for (lab, S) ∈ Ss
        S.case_id == S1.case_id || throw(ArgumentError("compare_figure: the sets are not over the same cases"))
        for (k, (c, _)) ∈ enumerate(panels)
            plot!(ps[k], 1:nrow(S), nan(S[:, c]), lw = 2, m = :circle, ms = 3, lab = lab)
        end
    end
    plot!(ps[1], 1:nrow(S1), nan(S1.Q2_long), lw = 2, ls = :dash, lc = :black, lab = "Long runs")
    plot!(ps[1], 1:nrow(S1), S1.Fthr, lw = 1.5, ls = :dot, lc = :gray, lab = L"\overline{F}^i_{99th}")
    return plot(ps..., plot(framestyle = :none), layout = (2, 4), size = (2000, 800), left_margin = 8mm, bottom_margin = 5mm)
end

"""
    fowts_figure(Fs)

One set over several FOWTs on the same sea states (the validation pairs; `Fs`: a vector of
`label => S`, `S` from `set_table` with the columns `Tp_T0h` = Tₚ/T₀ₕ (the reference Tₚ of the
long runs over the FOWT's heave natural period), `r_set` and `r_cwe` (Pearson r of F̅ᵢ with E̅
for the set's trains and for the CWEs of the long runs, `missing` allowed) added; the FOWTs may
have different pairs). Every panel is against Tₚ/T₀ₕ, with heave resonance at 1 (dashed): Q₂ of
the set (solid) and of the long runs (dashed), ΔQ₂, ΔF_NW, Δσ, Δξ, EL₀, the power-law exponent b,
and r(F̅ᵢ, E̅) of the set (solid) and of the CWEs (dashed). The case ids label the points of the
first panel. For the question whether the extreme tension stops following the wave group near
heave resonance (`methodology.md` §5.17).
"""
function fowts_figure(Fs::AbstractVector{<:Pair})
    panels = [(:Q2, L"Q_2(\overline{F}^i)"), (:dQ2, L"\Delta Q_2~[\%]"), (:dNW, L"\Delta F_{NW}~[\%]"),
              (:dsigma, L"\Delta \sigma~[\%]"), (:dxi, L"\Delta \xi"), (:EL0, L"EL_0~[\%]"), (:b, "b"),
              (:r_set, L"r(\overline{F}^i, \overline{E})")]
    ps = [plot(xlab = L"T_p / T_{0h}", ylab = l) for (_, l) ∈ panels]
    n = length(Fs)
    for (i, (lab, S)) ∈ enumerate(Fs)
        c = get(cb, n == 1 ? 1.0 : (i - 1)/(n - 1))
        o = sortperm(S.Tp_T0h)
        x = S.Tp_T0h[o]
        for (k, (col, _)) ∈ enumerate(panels)
            plot!(ps[k], x, nan(S[o, col]), lw = 2, m = :circle, ms = 4, lc = c, mc = c, lab = lab)
        end
        plot!(ps[1], x, nan(S.Q2_long[o]), lw = 1.5, ls = :dash, m = :square, ms = 3, lc = c, mc = c, lab = false)
        plot!(ps[8], x, nan(S.r_cwe[o]), lw = 1.5, ls = :dash, m = :square, ms = 3, lc = c, mc = c, lab = false)
        annotate!(ps[1], [(x[j], S.Q2[o][j], text(" " * String(S.case_id[o][j]), 7, :left, :bottom, c)) for j ∈ eachindex(x)])
    end
    for p ∈ ps
        vline!(p, [1.0], ls = :dash, lc = :gray, lab = false)
    end
    hline!(ps[5], [0.0], ls = :dot, lc = :gray, lab = false)
    plot!(ps[1], title = "solid: set, dashed: long runs", titlefontsize = 9)
    plot!(ps[8], title = "solid: set, dashed: CWEs", titlefontsize = 9)
    return plot(ps..., layout = (2, 4), size = (2000, 800), left_margin = 8mm, bottom_margin = 6mm)
end

#############################################################################################
# 4. The reconstructions, event by event
"""
    paired_recon(p1, all, flags)

The responses to the two reconstructions of each event side by side with the CWE: `p1`, `all`
are the 1st-order response tables of `refogws_p1` and `refogws` with a `case_id` column added
(`case_id`, `run_id`, `local_id`, `t_Fmax`, `F_max`), `flags` the `event_flags` of the
`CleanDsets` databases (pass 1) with `case_id` (`F_cwe`, `kept`). Events with both
reconstructions only. Columns: the key, `F_p1`, `F_all`, `F_cwe` [kN], `t_p1`, `t_all` [s]
(time of the peak in each run), `kept` (event condition), the ratios `r_p1_all` = F_p1/F_all,
`r_p1_cwe`, `r_all_cwe`, and `dt` = t_p1 − t_all [s]. The reconstructions share the time axis
of the event, so `dt` says whether the peak comes from the same part of the record.
"""
function paired_recon(p1::AbstractDataFrame, all::AbstractDataFrame, flags::AbstractDataFrame)
    k = [:case_id, :run_id, :local_id]
    a = select(p1, k..., :F_max => :F_p1, :t_Fmax => :t_p1)
    b = select(all, k..., :F_max => :F_all, :t_Fmax => :t_all)
    f = select(flags, k..., :F_cwe, :kept)
    P = leftjoin(innerjoin(a, b, on = k), f, on = k)
    sort!(P, k)
    P.r_p1_all = P.F_p1 ./ P.F_all
    P.r_p1_cwe = P.F_p1 ./ P.F_cwe
    P.r_all_cwe = P.F_all ./ P.F_cwe
    P.dt = P.t_p1 .- P.t_all
    return P
end

"""
    paired_summary(P; tol = 0.2)

Per case and over all cases (`case_id` = "All"), from `paired_recon`: the number of events, the
median and 10–90th percentiles of F_p1/F_all, the events with |F_p1/F_all − 1| > `tol`, the
medians of F_p1/F_cwe and F_all/F_cwe, the correlation of F_p1 and F_all, and the median and
90th percentile of |Δt| [s].
"""
function paired_summary(P::AbstractDataFrame; tol::Real = 0.2)
    q(x, p) = round(quantile(collect(skipmissing(x)), p), digits = 3)
    row(d, id) = (case_id = id, n = nrow(d), r_med = q(d.r_p1_all, 0.5), r_q10 = q(d.r_p1_all, 0.1),
                  r_q90 = q(d.r_p1_all, 0.9), n_off = count(abs.(d.r_p1_all .- 1) .> tol),
                  r_p1_cwe = q(d.r_p1_cwe, 0.5), r_all_cwe = q(d.r_all_cwe, 0.5),
                  cor = round(cor(d.F_p1, d.F_all), digits = 3),
                  dt_med = q(abs.(d.dt), 0.5), dt_q90 = q(abs.(d.dt), 0.9))
    rows = [row(g, g.case_id[1]) for g ∈ groupby(P, :case_id; sort = false)]
    push!(rows, row(P, "All"))
    return DataFrame(rows)
end

"""
    paired_figures(P)

Figures of `paired_recon`: `paired_F` (F_p1 against F_all, and both against F_cwe; one colour
per case, 1:1 lines), `paired_ratios` (histograms of the three ratios) and `paired_dt`
(F_p1/F_all against Δt). Returns a vector of `name => figure`.
"""
function paired_figures(P::AbstractDataFrame)
    ids = unique(P.case_id)
    col(i) = get(cb, i/length(ids))
    lim = extrema(skipmissing(vcat(P.F_p1, P.F_all, P.F_cwe)))
    sc(xl, yl) = plot(xlab = xl, ylab = yl, legend = :topleft, aspect_ratio = :equal, xlim = lim, ylim = lim)
    p1 = sc(L"F^{all}_{max}~[kN]", L"F^{P1}_{max}~[kN]")
    p2 = sc(L"F^{cwe}_{max}~[kN]", L"F^{P1}_{max}~[kN]")
    p3 = sc(L"F^{cwe}_{max}~[kN]", L"F^{all}_{max}~[kN]")
    pt = plot(xlab = L"t^{P1}_{F_{max}} - t^{all}_{F_{max}}~[s]", ylab = L"F^{P1}_{max}/F^{all}_{max}", legend = :outerright)
    for (i, c) ∈ enumerate(ids)
        d = P[P.case_id .== c, :]
        scatter!(p1, d.F_all, d.F_p1, ms = 2, mc = col(i), msc = col(i), lab = c)
        scatter!(p2, d.F_cwe, d.F_p1, ms = 2, mc = col(i), msc = col(i), lab = false)
        scatter!(p3, d.F_cwe, d.F_all, ms = 2, mc = col(i), msc = col(i), lab = false)
        scatter!(pt, d.dt, d.r_p1_all, ms = 2, mc = col(i), msc = col(i), lab = c)
    end
    for p ∈ (p1, p2, p3)
        plot!(p, collect(lim), collect(lim), lc = :black, ls = :dash, lab = false)
    end
    hline!(pt, [1.0], lc = :black, ls = :dash, lab = false)
    ph = plot(xlab = "Ratio", ylab = "PDF", palette = [cb[11]; cb[8]; cb[4]])
    for (c, l) ∈ ((:r_p1_all, L"F^{P1}/F^{all}"), (:r_p1_cwe, L"F^{P1}/F^{cwe}"), (:r_all_cwe, L"F^{all}/F^{cwe}"))
        stephist!(ph, collect(skipmissing(P[:, c])), normalize = :pdf, lw = 2, lab = l)
    end
    vline!(ph, [1.0], lc = :black, ls = :dash, lab = false)
    return ["paired_F" => plot(p1, p2, p3, layout = (1, 3), size = (1500, 500), left_margin = 5mm, bottom_margin = 5mm),
            "paired_ratios" => ph, "paired_dt" => plot(pt, size = (800, 500))]
end

"""
    RECON_METRICS

The reconstruction metrics of `recon_correlations`: `NMSE_u` of the envelope fit (`cwe_pars`) and
the errors of the elevation in time (`t_`) and of its amplitude spectrum (`s_`) of `recon_stats`.
"""
const RECON_METRICS = (:NMSE_u, :t_NMSE, :t_CCR, :t_CS, :s_NMSE, :s_CCR, :s_CS)

"""
    recon_correlations(R)

Pearson and Spearman correlation of the reconstruction metrics (`RECON_METRICS`) with the peak
fairlead tension of the reconstructions (`methodology.md` §5.4). `R` has one row per event and
reconstruction: `case_id`, `recon`, the metrics, `F_rec`, `F_cwe` (the CWE in its long run) and
`F_iso` (the exact CWE from rest) [kN]; `F_cwe`, `F_iso` may be `missing`. The `response` is
- `F_rec`: the tension itself, standardised within each case (so that the pooled value does not
  measure the differences between the sea states);
- `F_rec/F_cwe`, `F_rec/F_iso`: the ratios to the two references;
- `abs(F_rec/F_iso-1)`: the size of the mismatch, whatever its sign.
Returns a `DataFrame` with `recon`, `response`, `metric`, `case_id`, `n`, `pearson`, `spearman`
(3 decimals): one row per case and one over all cases (`case_id` = "All"), over the rows with
both values, none where fewer than 3.
"""
function recon_correlations(R::AbstractDataFrame)
    out = DataFrame(recon = String[], response = String[], metric = String[], case_id = String[],
                    n = Int[], pearson = Float64[], spearman = Float64[])
    for g ∈ groupby(R, :recon; sort = false)
        ids = unique(g.case_id)
        F_std = Vector{Float64}(undef, nrow(g))
        for c ∈ ids
            i = g.case_id .== c
            F_std[i] = (g.F_rec[i] .- mean(g.F_rec[i])) ./ std(g.F_rec[i])
        end
        r_iso = g.F_rec ./ g.F_iso
        for (resp, y) ∈ ("F_rec" => F_std, "F_rec/F_cwe" => g.F_rec ./ g.F_cwe, "F_rec/F_iso" => r_iso,
                         "abs(F_rec/F_iso-1)" => abs.(r_iso .- 1)), m ∈ RECON_METRICS, c ∈ [ids; "All"]
            ok = findall(((c == "All") .| (g.case_id .== c)) .& .!ismissing.(y) .& .!ismissing.(g[!, m]))
            length(ok) ≥ 3 || continue
            a, b = Float64.(g[ok, m]), Float64.(y[ok])
            push!(out, (g.recon[1], resp, string(m), c, length(ok), round(cor(a, b), digits = 3),
                        round(corspearman(a, b), digits = 3)))
        end
    end
    return out
end

#############################################################################################
# 5. The DHG generator against the clean GEEs of the long runs
"""
    generator_check(dhg, emp, u; phase = nothing)

The parameters of the generated GEEs (`dhg`: a named tuple with the vectors `tcr`, `A`, `Tr`,
`Omn`, `phin`, `Dtcr` of all DHGs of all cases, `read_dhg_pars` concatenated) against the clean
GEEs of the long runs (`emp`: the GEE matrix of the pooled `CleanDsets.db`, columns `[A, T, Td,
tc, tcd, Om_n, phi_n]`): the joint PDFs P(t̅ᶜ_d, A̅), P(A̅, T̅_d), P(T̅_d, Ωₙ) of both on the same
bins and their distances (`compare_jpmds`); ϕₙ against u = (tᶜ − tₗ)/Tₚ, the distance of each
centre from the elevation crest in periods (`u`, computed by the caller per case from t̅ᶜ_d and
the crest lag), with the mean and the 10–90 % band of the phase model `phase` (a `PhaseModel`,
`methodology.md` §5.10; none drawn if `nothing`); and the Weibull of Δt̅ᶜ_d above floor(min, 3).
Until 2026-12-16 the phases were drawn against t̅ᶜ_d·T₀ₚ/Tₚ with −π·erf(e·t̅), the model before
§5.10. Returns `(figs, metrics)`: `name => figure` pairs and a named tuple of the three
`compare_jpmds` results and `phase_band`, the share of the phases within the band of the model
(0.8 if the generator follows it; `missing` without a model).
"""
function generator_check(dhg::NamedTuple, emp::AbstractMatrix, u::AbstractVector; phase = nothing)
    figs = Pair{String,Any}[]
    eA, eTd, etcd, eΩ = emp[:, 1], emp[:, 3], emp[:, 5], emp[:, 6]
    function jpmd(x₁, x₂, e₁, e₂)
        h = fit(Histogram, (x₁, x₂), (e₁, e₂), closed = :right)
        P = (h.weights / sum(h.weights))'
        return contourf(h.edges[1][1:end-1], h.edges[2][1:end-1], P * 100, color = :plasma,
                        colorbar_title = "P [%]", lw = 0, size = (630, 540), grid = false), P
    end

    println("P(t̅ᶜ_d, A̅)")
    h12, P12, e1, e2, _ = joint_pdf_hmap(dhg.tcr, dhg.A, 1)
    plot!(h12, title = L"\mathrm{P(\overline{t}^c_d,\overline{A})}", xlab = L"\overline{t}^c_d", ylab = L"\overline{A}")
    m12, E12 = jpmd(etcd, eA, e1, e2)
    plot!(m12, ylab = L"\overline{A}")
    M12 = compare_jpmds(E12, P12)

    println("P(A̅, T̅_d)")
    h23, P23, _, e3, _ = joint_pdf_hmap(dhg.A, dhg.Tr, 1)
    plot!(h23, title = L"\mathrm{P(\overline{A}, \overline{T}_d)}", xlab = L"\overline{A}", ylab = L"\overline{T}_d")
    m23, E23 = jpmd(eA, eTd, e2, e3)
    plot!(m23, ylab = L"\overline{T}_d")
    M23 = compare_jpmds(E23, P23)

    println("P(T̅_d, Ωₙ)")
    h34, P34, _, e4, _ = joint_pdf_hmap(dhg.Tr, dhg.Omn, 1)
    lims = (xlim = extrema(dhg.Tr), ylim = (mean(dhg.Omn) - 3std(dhg.Omn), mean(dhg.Omn) + 3std(dhg.Omn)))
    plot!(h34; xlab = L"\overline{T}_d", ylab = L"\Omega_n", title = L"\mathrm{P(\overline{T}_d,\Omega_n)}", lims...)
    m34, E34 = jpmd(eTd, eΩ, e3, e4)
    plot!(m34; ylab = L"\Omega_n", lims...)
    M34 = compare_jpmds(E34, P34)
    push!(figs, "hmap_tdA_dhg" => h12, "hmap_ATd_dhg" => h23, "hmap_TdOmn_dhg" => h34,
                "comp_plt" => plot(h12, h23, h34, m12, m23, m34, layout = (2, 3), size = (1500, 900)))

    # The phases near the crest (|u| ≤ 3) with the model's mean and band; over all u, their residual
    # about the mean against the band
    p = plot(xlab = L"u=(t^c-t_l)/T_p", ylab = L"\phi_n", xlim = (-3, 3), ylim = (-π, π), legend = :outertop, legendcolumns = 3)
    scatter!(p, u, dhg.phin, ms = 1.5, msw = 0, alpha = 0.5, mc = :black, lab = "DHGs")
    phase_band = missing
    if phase !== nothing
        uu = range(-3, 3, length = 3001)
        ϕm = phase_mean.(Ref(phase), uu)
        w = phase_halfwidth.(Ref(phase), uu; p = 0.8)
        brk(y) = (y = wrap_angle.(y); y[[false; abs.(diff(y)) .> π]] .= NaN; y)   # broken at the wraps
        plot!(p, uu, brk(ϕm), lw = 2, lc = cb[11], lab = L"\mathrm{model~mean}~c-2\pi\Omega_\pm u")
        plot!(p, uu, brk(ϕm .- w), lw = 1, ls = :dash, lc = cb[8], lab = "10–90 %")
        plot!(p, uu, brk(ϕm .+ w), lw = 1, ls = :dash, lc = cb[8], lab = false)
        r = wrap_angle.(dhg.phin .- phase_mean.(Ref(phase), u))
        wu = phase_halfwidth.(Ref(phase), u; p = 0.8)
        phase_band = mean(abs.(r) .≤ wu)
        println("Phases within the 10–90 % band of the model: $(round(100*phase_band, digits = 1)) % (80 % expected)")
        ua = range(extrema(u)..., length = 4001)
        wa = phase_halfwidth.(Ref(phase), ua; p = 0.8)
        pr = plot(xlab = L"u=(t^c-t_l)/T_p", ylab = L"\phi_n-\mathrm{mean}", xlim = extrema(u), ylim = (-π, π), legend = false)
        scatter!(pr, u, r, ms = 1.5, msw = 0, alpha = 0.5, mc = :black)
        plot!(pr, ua, wa, lw = 1.5, ls = :dash, lc = cb[8]);  plot!(pr, ua, -wa, lw = 1.5, ls = :dash, lc = cb[8])
        hline!(pr, [0.0], lc = cb[11], lw = 1.5)
        p = plot(p, pr, layout = (2, 1), size = (900, 700))
    end
    push!(figs, "t_phin_dhg" => p)

    shift = floor(minimum(dhg.Dtcr), digits = 3)
    x = dhg.Dtcr .- shift
    _, _, dist, pars, _, _, _ = dist_fit(x, Weibull, 2^9; fplot = false)
    hn, _, _ = histogram_fit_1d(dhg.Dtcr)
    p = plot(hn, lab = false, palette = [cb[8]; cb[11]; cb[5]], size = (630, 540))
    xs = sort(dhg.Dtcr)
    plot!(p, xs, pdf.(dist, xs .- shift), lw = 2, lab = generate_param_label(Weibull, pars) * ", shift=$(shift)")
    plot!(p, title = latexstring(raw"\mathrm{PDF-f(\overline{\Delta t}^c_d)}"), xlab = L"\overline{\Delta t}^c_d", ylab = L"f(\overline{\Delta t}^c_d)")
    push!(figs, "dist_Dtcr_dhg" => p)
    return figs, (tdA = M12, ATd = M23, TdOmn = M34, phase_band = phase_band)
end

end # module
