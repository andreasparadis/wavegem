module DHGModel
# The DHG parameter model: the conditional distributions of the GEE parameters that
# DHGenerator.jl samples, fitted to the pooled clean GEE dataset (AggregateCleanDBs), with the
# most probable values of the joint histograms and figures of the empirical joint PDFs. Load
# once with `include("DHGModel.jl")`; the batch driver is BatchDHGModel.jl, which reads the
# pooled CleanDsets.db and ERGEEsStats.db and writes DHGModel.db (init_dhgmodel_db). The module
# reads no globals, files or databases.
#
# The models (func/cond_model.jl, methodology.md §5.5, §5.6), fitted through the maximum-
# likelihood fits of equal-count bins of the conditioning variable (`nmin` GEEs each), the
# parameters held at their edge values beyond the fitted range:
# - A̅ | t̅ᶜ_d ~ Weibull(κ, λ), κ and λ each a constant plus two Gaussians of t̅ᶜ_d (`A_tcd`);
# - T̅_d | A̅ ~ InverseGaussian(μ, λ), cubic in A̅ (`Td_A`);
# - Ωₙ | T̅_d ~ Gamma(α, θ), its mean αθ quadratic and its shape α linear in T̅_d (`Omn_Td`; §5.8).
# The phase is not fitted here: ϕₙ = −π erf(e (t̅ − t̅ₗ)), t̅ₗ the most probable lag of the
# elevation crest behind the response peak (`crest_lag`, §5.9), computed by the driver from the
# events of each case.
# Until 2026-12-15 DHGModel.jl was a script: fixed-width bins (distros_from_jpd,
# poly_interp_jpd), κ and λ of A̅ | t̅ᶜ_d a Gaussian + 4 Fourier terms fitted in two stages,
# cubic Ωₙ | T̅_d, the polynomials extrapolated, and the coefficients copied by hand into
# DHGen_IO.jl from its log. It also fitted A̅ | T̅_d and Ωₙ | A̅, which nothing used, and kept a
# commented copula study (in sandbox/).

using Plots, LaTeXStrings
using LinearAlgebra, Statistics, StatsBase, Distributions, Optim, FFTW, SpecialFunctions
using BSplineKit, HypothesisTests, InformationMeasures
import ColorSchemes.darkrainbow
import Polynomials: fit as pfit

# stat_process.jl reads `cb`
const cb = darkrainbow
include("func/stat_process.jl")   # joint_pdf_hmap, conditional_matrix
include("func/cond_model.jl")

gr()
default(size = (630, 540), titlefontsize = 11, guidefontsize = 11, tickfontsize = 10,
        legendfontsize = 9, fontfamily = "Computer Modern")

export MODELS, LABELS, fit_models, most_probable, model_figures, jpd_figures, model_summary,
       model_record, cond_dist, cond_params, cond_samp

#############################################################################################
# Models and labels
"""
    MODELS

The conditional models x₂ | x₁ of the generator, in sampling order: `name` (the key in
`DHGModel.db`), the variables `x1`, `x2` (names as in `ERGEEsStats.db`), their columns in the
GEE dataset (`A, T, Td, tc, tcd, Om_n, phi_n`, `read_combined_clean_db`) and the family of x₂.
"""
const MODELS = ((name = "A_tcd",  x1 = "tcd", x2 = "A",    c1 = 5, c2 = 1, family = Weibull),
                (name = "Td_A",   x1 = "A",   x2 = "Td",   c1 = 1, c2 = 3, family = InverseGaussian),
                (name = "Omn_Td", x1 = "Td",  x2 = "Om_n", c1 = 3, c2 = 6, family = Gamma))

"""
    LABELS

LaTeX label of each variable and of the parameters of each family, for the figures.
"""
const LABELS = Dict(
    "A" => raw"\overline{A}", "T" => raw"\overline{T}", "Td" => raw"\overline{T}_d",
    "tc" => raw"\overline{t}^c", "tcd" => raw"\overline{t}^c_d", "Om_n" => raw"\Omega_n",
    "phi_n" => raw"\phi_n", "DTev" => raw"\overline{\Delta T}_{ev}", "N" => raw"\overline{N}",
    "Weibull" => (raw"\kappa", raw"\lambda"), "InverseGaussian" => (raw"\mu", raw"\lambda"),
    "Gamma" => (raw"\alpha", raw"\theta"))
lab(v) = latexstring(LABELS[v])
const PNAMES = Dict("Weibull" => ("κ", "λ"), "InverseGaussian" => ("μ", "λ"), "Gamma" => ("α", "θ"))
# Labels of the fitted curves: the natural parameters, or the mean and the shape
const SHAPE = Dict("Weibull" => 1, "InverseGaussian" => 2, "Gamma" => 1)   # index of the shape in params
curve_names(fam, p) = p == :natural ? PNAMES[fam] : ("mean", PNAMES[fam][SHAPE[fam]] * " (shape)")
curve_labels(fam, x2, p) = p == :natural ? latexstring.(LABELS[fam]) :
    (latexstring("\\mathrm{E}[", LABELS[x2], "]"), latexstring(LABELS[fam][SHAPE[fam]]))
# The fitted curves of a model at x (held beyond the range) and the bin values, in its parametrisation
fitted_curves(m::CondModel, x) = (y = clamp(x, m.range...); (evalpoly(y, m.coefs[1]), evalpoly(y, m.coefs[2])))
fitted_curves(m::CurveCondModel, x) = cond_params(m, x)
bin_values(m::CondModel) = m.parametrisation == :natural ? m.bins.params :
    reduce(vcat, [collect(to_mean_shape(m.family, m.bins.params[i, :]))' for i in axes(m.bins.params, 1)])
bin_values(m::CurveCondModel) = m.bins.params
param_kind(m::CondModel) = m.parametrisation
param_kind(::CurveCondModel) = :natural

#############################################################################################
# Fits
"""
    fit_models(gee; nmin = 100, binning = :count, degrees = (Td_A = 3, Omn_Td = (2, 1)),
               parametrisations = (Td_A = :natural, Omn_Td = :mean_shape),
               A_tcd = (nf = 0, asym = false, bump = true))

Fit the conditional models of [`MODELS`](@ref) to the GEE dataset `gee` (columns `A, T, Td,
tc, tcd, Om_n, phi_n`): bins of `nmin` GEEs (`binning = :count`) or of fixed width (`:width`,
bins with fewer than `nmin` left out); for `Td_A` and `Omn_Td` polynomials of `degrees` (one
degree for both curves, or a tuple) of the parameters of `parametrisations` (`:natural` or
`:mean_shape`; the InverseGaussian's natural parameters are its mean and shape already); for
`A_tcd` the Gaussian curves of `fit_conditional_gf` with the options `A_tcd` (default: two
Gaussians, no Fourier term). Returns a named tuple of the models by name.
"""
function fit_models(gee::AbstractMatrix{<:Real}; nmin::Integer = 100, binning::Symbol = :count,
                    degrees = (Td_A = 3, Omn_Td = (2, 1)),
                    parametrisations = (Td_A = :natural, Omn_Td = :mean_shape),
                    A_tcd = (nf = 0, asym = false, bump = true))
    size(gee, 2) == 7 || error("gee has $(size(gee, 2)) columns, expected 7 (A, T, Td, tc, tcd, Om_n, phi_n)")
    col(c) = collect(Float64, gee[:, c])
    a, t, o = MODELS
    return (A_tcd = fit_conditional_gf(col(a.c1), col(a.c2), a.family; nf = A_tcd.nf, asym = A_tcd.asym,
                                       bump = A_tcd.bump, binning, nmin),
            Td_A = fit_conditional(col(t.c1), col(t.c2), t.family; degree = degrees.Td_A,
                                   parametrisation = parametrisations.Td_A, binning, nmin),
            Omn_Td = fit_conditional(col(o.c1), col(o.c2), o.family; degree = degrees.Omn_Td,
                                     parametrisation = parametrisations.Omn_Td, binning, nmin))
end

"""
    most_probable(gee, cwe)

The most probable values of the joint histograms (Freedman–Diaconis bins, `joint_pdf_hmap`),
at the centre of the fullest cell: ΔT̅ₑᵥ and N̅ of P(ΔT̅ₑᵥ, N̅) (event dataset `cwe`, columns
`Om, phi_tld, DTev, N, maxA`), t̅ᶜ_d and A̅ of P(t̅ᶜ_d, A̅), T̅_d of P(t̅ᶜ_d, T̅_d). Returns
`variable => value` pairs. (Until 2026-12-15 the lower edge of the cell.)
"""
function most_probable(gee::AbstractMatrix{<:Real}, cwe::AbstractMatrix{<:Real})
    function mpv(x₁, x₂)
        _, P, e₁, e₂, _ = joint_pdf_hmap(collect(Float64, x₁), collect(Float64, x₂), 1)
        i = argmax(P)            # P is (x₂ cells × x₁ cells)
        return (e₁[i[2]] + e₁[i[2]+1]) / 2, (e₂[i[1]] + e₂[i[1]+1]) / 2
    end
    DTev, N = mpv(cwe[:, 3], cwe[:, 4])
    tcd, A = mpv(gee[:, 5], gee[:, 1])
    _, Td = mpv(gee[:, 5], gee[:, 3])
    return ["DTev" => DTev, "N" => N, "tcd" => tcd, "A" => A, "Td" => Td]
end

# Mode of a Gaussian kernel density estimate (Silverman's bandwidth) on a grid of 2001 points
function kde_mode(x::AbstractVector{<:Real})
    h = 0.9 * min(std(x), iqr(x) / 1.34) * length(x)^(-1/5)
    g = range(extrema(x)..., length = 2001)
    return g[argmax([sum(exp.(-0.5 .* ((xg .- x) ./ h) .^ 2)) for xg in g])]
end

"""
    crest_lag(dt, Tp, T₀ₚ)

The lag of the elevation crest behind the response peak (methodology.md §5.9). `dt` [s] is the
time of the highest crest of the 1st-order elevation from the response peak of each event
(`dt_crest` of `params_lin`, negative: the crest comes first), `Tp` [s] the peak period of the
case of each event. Each lag is wrapped into the period about the response peak,
[−Tₚ/2, Tₚ/2), because in the steep cases the highest crest is often one period before.
Returns the most probable value (mode of a kernel density estimate) and the median in units of
T₀ₚ (`mode`, `median`, what the generator uses) and in units of the case Tₚ (`mode_Tp`,
`median_Tp`, for the figure of ϕₙ against t̅ᶜ), and the number of events `n`.
"""
function crest_lag(dt::AbstractVector{<:Real}, Tp::AbstractVector{<:Real}, T₀ₚ::Real)
    w = mod.(dt .+ Tp ./ 2, Tp) .- Tp ./ 2
    return (mode = kde_mode(w) / T₀ₚ, median = median(w) / T₀ₚ,
            mode_Tp = kde_mode(w ./ Tp), median_Tp = median(w ./ Tp), n = length(w))
end

#############################################################################################
# Figures
# Window of a variable for the figures: its central 99 % (one extreme value would otherwise set
# the axis), widened by 5 %
function window(x; p = (0.005, 0.995))
    lo, hi = quantile(x, collect(p))
    return (lo - 0.05(hi - lo), hi + 0.05(hi - lo))
end

"""
    model_figures(name, m, x₁, x₂; marginal = nothing)

Figures of the conditional model `m` (named `name`, a key of [`MODELS`](@ref)) against the
data (x₁, x₂) it was fitted on:
- `<name>_pars`: the parameters of the bin fits and the fitted curves, in the parametrisation
  of the model (natural, or mean and shape), beyond the fitted range dashed (held at the edge); for the Gaussian curves of `A_tcd` also their components;
- `<name>_jpd`: the empirical joint PDF (histogram) with the model's median and 10 and 90 %
  quantiles, and those of the bins;
- `<name>_bins`: the empirical joint PDF of `joint_pdf_hmap` with the boundaries of the bins;
- with the marginal distribution of x₁, `<name>_joint`: the empirical joint PDF next to the
  model's f(x₁) f(x₂ | x₁), on one colour scale.
Returns `name => figure` pairs.
"""
function model_figures(name::AbstractString, m::AbstractCondModel, x₁::AbstractVector{<:Real},
                       x₂::AbstractVector{<:Real}; marginal = nothing)
    spec = only(s for s in MODELS if s.name == name)
    fam = string(nameof(m.family))
    plab = curve_labels(fam, spec.x2, param_kind(m))
    bv = bin_values(m)
    figs = Pair{String, Any}[]
    xl, yl = window(x₁), (max(0.0, window(x₂)[1]), window(x₂)[2])
    xs = range(xl..., length = 400)
    inr = m.range[1] .≤ xs .≤ m.range[2]
    b = m.bins

    # Parameters: bins and curves
    pp = map(1:2) do j
        v = [fitted_curves(m, x)[j] for x in xs]
        p = scatter(b.centres, bv[:, j], mc = :black, ms = 3, lab = "bins of $(b.counts[1]) (MLE)",
                    xlab = lab(spec.x1), ylab = plab[j], xlim = xl, legend = :best)
        plot!(p, xs[inr], v[inr], lc = :red, lw = 2, lab = "model")
        for (k, side) in enumerate((xs .< m.range[1], xs .> m.range[2]))
            any(side) && plot!(p, xs[side], v[side], lc = :red, lw = 1.5, ls = :dash,
                               lab = k == 1 ? "held at the edge" : false)
        end
        if m isa CurveCondModel
            g = m.curves[j]
            g.K₂ != 0 && plot!(p, xs, g.s .+ g.K .* split_gauss.(xs, g.μ, g.Tₗ, g.Tᵣ), lc = :red, ls = :dash,
                               lw = 1, lab = "main Gaussian")
            g.K₂ != 0 && plot!(p, xs, g.s .+ g.K₂ .* exp.(-((xs .- g.μ₂) ./ g.T₂).^2), lc = :orange, ls = :dash,
                               lw = 1.2, lab = "second Gaussian")
        end
        vline!(p, collect(m.range), lc = :grey, ls = :dot, lab = false)
        p
    end
    push!(figs, "$(name)_pars" => plot(pp..., layout = (2, 1), size = (630, 760), left_margin = 3Plots.mm))

    # Empirical joint PDF with the model's and the bins' quantiles
    h = normalize(fit(Histogram, (x₁, x₂), (range(xl..., length = 61), range(yl..., length = 41))), mode = :pdf)
    cen(e) = (e[1:end-1] .+ e[2:end]) ./ 2
    q(p) = [quantile(cond_dist(m, x), p) for x in xs]
    Z = isnothing(marginal) ? nothing : [pdf(marginal, x) * pdf(cond_dist(m, x), y) for y in range(yl..., length = 300), x in xs]
    cl = isnothing(Z) ? :auto : (0, 1.15 * maximum(Z))
    pj = heatmap(cen(h.edges[1]), cen(h.edges[2]), h.weights', c = :plasma, clim = cl, colorbar_title = "pdf",
                 xlab = lab(spec.x1), ylab = lab(spec.x2), xlim = xl, ylim = yl,
                 title = "Data, with the model's conditional quantiles")
    plot!(pj, xs, q(0.5), lc = :white, lw = 2, lab = "model median")
    plot!(pj, xs, q(0.1), lc = :white, lw = 1.2, ls = :dash, lab = "model 10, 90 %")
    plot!(pj, xs, q(0.9), lc = :white, lw = 1.2, ls = :dash, lab = "")
    bq(p) = [quantile(x₂[b.lo[i] .≤ x₁ .≤ b.hi[i]], p) for i in eachindex(b.centres)]
    sel = xl[1] .≤ b.centres .≤ xl[2]
    scatter!(pj, b.centres[sel], bq(0.5)[sel], mc = :white, ms = 3, msc = :black, lab = "bins: median")
    scatter!(pj, b.centres[sel], bq(0.1)[sel], mc = :white, ms = 2, m = :diamond, msc = :black, lab = "bins: 10, 90 %")
    scatter!(pj, b.centres[sel], bq(0.9)[sel], mc = :white, ms = 2, m = :diamond, msc = :black, lab = "")
    plot!(pj, legend = :topright, legend_background_color = RGBA(0, 0, 0, 0.35), legend_font_color = :white)
    push!(figs, "$(name)_jpd" => plot(pj, bottom_margin = 3Plots.mm))

    # The empirical joint PDF (Freedman–Diaconis cells, joint_pdf_hmap) with the bin boundaries,
    # as the script drew them before 2026-12-15 (then fixed-width bins, now equal-count): the
    # boundary between two bins is midway between their extreme x₁
    ph, _ = joint_pdf_hmap(collect(Float64, x₁), collect(Float64, x₂), 1; lims = (xl, yl))
    bnd = [b.lo[1]; [(b.hi[i] + b.lo[i+1]) / 2 for i in 1:length(b.centres)-1]; b.hi[end]]
    vline!(ph, bnd, lc = :white, ls = :dash, lw = 0.8, lab = false)
    plot!(ph, xlab = lab(spec.x1), ylab = lab(spec.x2), xlim = xl, ylim = yl, size = (630, 540),
          title = latexstring("\\mathrm{P}(", LABELS[spec.x1], ",", LABELS[spec.x2], ")",
                              "\\mathrm{:~$(length(b.centres))~bins~of~$(minimum(b.counts))-$(maximum(b.counts))}"))
    push!(figs, "$(name)_bins" => ph)

    if !isnothing(Z)
        pm = heatmap(xs, range(yl..., length = 300), Z, c = :plasma, clim = cl, colorbar_title = "pdf",
                     xlab = lab(spec.x1), ylab = lab(spec.x2), xlim = xl, ylim = yl,
                     title = latexstring("\\mathrm{Model:}~f(", LABELS[spec.x1], ")\\,f(", LABELS[spec.x2],
                                         "\\,|\\,", LABELS[spec.x1], ")"))
        push!(figs, "$(name)_joint" => plot(pj, pm, layout = (1, 2), size = (1400, 560), margin = 6Plots.mm))
    end
    return figs
end

"""
    jpd_figures(gee, cwe; lag = 0)

The empirical joint PDFs of the GEE and event parameters (Freedman–Diaconis bins,
`joint_pdf_hmap`, axes on the central 99 % of each variable): P(ΔT̅ₑᵥ, N̅), the pairs of t̅ᶜ_d,
A̅, T̅_d, Ωₙ, P(t̅ᶜ, ϕₙ) and ϕₙ against t̅ᶜ with −π erf(e (t̅ − `lag`)), `lag` the crest lag in
units of Tₚ ([`crest_lag`](@ref)); the products of the row-normalised
histograms that chain t̅ᶜ_d → A̅ → T̅_d → Ωₙ (`*_chain`, as the script computed them before
2026-12-15; see `issues.md`); and two multi-panel figures. Returns `name => figure` pairs.
"""
function jpd_figures(gee::AbstractMatrix{<:Real}, cwe::AbstractMatrix{<:Real}; lag::Real = 0.0)
    A, Td, tc, tcd, Ωₙ, ϕₙ = (collect(Float64, gee[:, c]) for c in (1, 3, 4, 5, 6, 7))
    DTev, N = collect(Float64, cwe[:, 3]), collect(Float64, cwe[:, 4])
    figs = Pair{String, Any}[]
    function hm(x₁, v₁, x₂, v₂; ylim = window(x₂))
        p, P, e₁, e₂, W = joint_pdf_hmap(x₁, x₂, 1)
        plot!(p, xlab = lab(v₁), ylab = lab(v₂), xlim = window(x₁), ylim = ylim,
              title = latexstring("\\mathrm{P}(", LABELS[v₁], ",", LABELS[v₂], ")"), size = (630, 540))
        return p, P, e₁, e₂, W
    end
    h_DN, = hm(DTev, "DTev", N, "N")
    h_tA, _, e_t, _, W_tA = hm(tcd, "tcd", A, "A")
    h_AT, _, _, e_T, W_AT = hm(A, "A", Td, "Td")
    h_TA, P_TA, _, e_A, _ = hm(Td, "Td", A, "A")
    h_tT, P_tT, = hm(tcd, "tcd", Td, "Td")
    h_tΩ, = hm(tcd, "tcd", Ωₙ, "Om_n")
    h_AΩ, = hm(A, "A", Ωₙ, "Om_n")
    h_TΩ, _, _, e_Ω, W_TΩ = hm(Td, "Td", Ωₙ, "Om_n")
    h_tϕ, = hm(tc, "tc", ϕₙ, "phi_n"; ylim = (-π, π))
    push!(figs, "hmap_DTev_N" => h_DN, "hmap_tcd_A" => h_tA, "hmap_A_Td" => h_AT, "hmap_Td_A" => h_TA,
          "hmap_tcd_Td" => h_tT, "hmap_tcd_Omn" => h_tΩ, "hmap_A_Omn" => h_AΩ, "hmap_Td_Omn" => h_TΩ,
          "hmap_tc_phin" => h_tϕ)

    # Products of the row-normalised histograms (unchanged from the script)
    CM_At, CM_TA, CM_ΩT = conditional_matrix(W_tA'), conditional_matrix(W_AT'), conditional_matrix(W_TΩ')
    chain(Z, e₁, e₂, ttl, v₂) = contourf(e₁[1:end-1], e₂[1:end-1], Z * 100, color = :plasma, colorbar_title = "P[%]",
                                         lw = 0, title = ttl, xlab = lab("tcd"), ylab = lab(v₂), size = (630, 540), grid = false)
    push!(figs, "TAt_chain" => chain(CM_TA * CM_At, e_t, e_T,
                    L"\mathrm{P(\overline{T}_d|\overline{t}^c_d) = E_A[P(\overline{T}_d|\overline{A})|\overline{t}^c_d]}", "Td"))
    push!(figs, "OmnTAt_chain" => chain(CM_ΩT * CM_TA * CM_At, e_t, e_Ω,
                    L"\mathrm{P(\Omega_n|\overline{t}^c_d) = E_A[P(\Omega_n|(\overline{T}_d|\overline{A}))|\overline{t}^c_d]}", "Om_n"))
    push!(figs, "ATt_chain" => chain((P_TA * 100) * (P_tT * 100) / 100, e_t, e_A,
                    L"\mathrm{P(\overline{A}|\overline{t}^c_d) =  E_T[P(\overline{A}|\overline{T}_d)|\overline{t}^c_d]}", "A"))

    # ϕₙ against t̅ᶜ, with −π erf(e (t̅ − t̅ₗ)) on each period, t̅ₗ the crest lag in Tₚ
    p = scatter(tc, ϕₙ, ms = 2, mc = :black, lab = false, xlab = L"\overline{t}=\frac{t}{T_p}", ylab = L"\phi_n",
                xlim = (-3, 3), size = (630, 270))
    tm = range(-0.5, 0.5, length = 100)
    for k in -2:2
        plot!(p, tm .+ k .+ lag, -π .* erf.(exp(1) .* tm), lw = 3, lc = :red,
              lab = k == 0 ? (lag == 0 ? L"\phi_n=-\pi ~\mathrm{erf}(e \overline{t})" :
                              latexstring("\\phi_n=-\\pi ~\\mathrm{erf}(e (\\overline{t}", lag < 0 ? "+" : "-",
                                          round(abs(lag), digits = 3), "))")) : false)
    end
    vline!(p, [-1.5, -0.5, 0.5, 1.5] .+ lag, ls = :dot, lw = 1, lc = :red, lab = false)
    lag == 0 || vline!(p, [lag], ls = :dash, lw = 1, lc = :blue, lab = "crest lag")
    push!(figs, "t_phin_scat" => p)

    push!(figs, "multi_hmap_emp" => plot(h_tA, h_tT, h_tϕ, h_AT, layout = (2, 2), size = (1260, 1080)))
    push!(figs, "multi_hmap_emp2" => plot(h_tT, h_TΩ, h_AT, h_DN, layout = (2, 2), size = (1260, 1080)))
    return figs
end

#############################################################################################
"""
    model_summary(models)

A text summary of the fitted models (named tuple of [`fit_models`](@ref)): per model the
family, bins, fitted range and the coefficients of its parameter curves.
"""
function model_summary(models)
    io = IOBuffer()
    for s in MODELS
        m = models[Symbol(s.name)]
        fam = string(nameof(m.family))
        b = m.bins
        println(io, "$(s.name): $(s.x2) | $(s.x1) ~ $(fam); $(length(b.centres)) bins ($(b.binning), ",
                "$(minimum(b.counts))–$(maximum(b.counts)) GEEs); fitted range ",
                join(round.(collect(m.range), digits = 4), " to "))
        for j in 1:2
            pn = curve_names(fam, param_kind(m))[j]
            if m isa CondModel
                println(io, "  $(pn): ascending coefficients ", join(round.(m.coefs[j], sigdigits = 6), ", "))
            else
                g = m.curves[j]
                f(x) = round(x, digits = 4)
                println(io, "  $(pn): s $(f(g.s)) | K $(f(g.K)) μ $(f(g.μ)) Tₗ $(f(g.Tₗ)) Tᵣ $(f(g.Tᵣ)) | ",
                        "K₂ $(f(g.K₂)) μ₂ $(f(g.μ₂)) T₂ $(f(g.T₂))",
                        isempty(g.a) ? "" : " | a $(f.(g.a)) ω $(f.(g.ω)) ϕ $(f.(g.ϕ))")
            end
        end
    end
    return String(take!(io))
end

end # module
