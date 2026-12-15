module DHGModel
# The DHG parameter model: the conditional distributions of the GEE parameters that
# DHGenerator.jl samples, fitted to the pooled clean GEE dataset (AggregateCleanDBs), with the
# most probable values of the joint histograms and figures of the empirical joint PDFs. Load
# once with `include("DHGModel.jl")`; the driver script is FitDHGModel.jl, which reads the
# pooled CleanDsets.db and ERGEEsStats.db and writes DHGModel.db (init_dhgmodel_db). The module
# reads no globals, files or databases.
#
# The models (func/cond_model.jl, methodology.md §5.5, §5.6), in two variants (`fit_models`,
# `variant`; §5.12). `binned`: fitted through the maximum-likelihood fits of equal-count bins
# of the conditioning variable (`nmin` GEEs each), the parameters held at their edge values
# beyond the fitted range:
# - A̅ | t̅ᶜ_d ~ Weibull(κ, λ), κ and λ each a constant plus two Gaussians of t̅ᶜ_d (`A_tcd`);
# - T̅_d | A̅ ~ InverseGaussian(μ, λ), cubic in A̅ (`Td_A`);
# - Ωₙ | T̅_d ~ Gamma(α, θ), its mean αθ quadratic and its shape α linear in T̅_d (`Omn_Td`; §5.8).
# `direct`: the same A̅ | t̅ᶜ_d curves fitted by maximum likelihood on all GEEs (the second
# Gaussian kept in a window and no narrower than a bin), T̅_d | A̅ as binned, and
# Ωₙ | (T̅_d, t̅ᶜ_d) ~ Gamma, the mean and shape of `Omn_Td` times factors of t̅ᶜ_d
# (`ProductCondModel`), by maximum likelihood on all GEEs.
# The phase (func/phase_model.jl, §5.10): ϕₙ | u ~ VonMises(c − 2πΩ±u, κ(|u|)), u = (tᶜ − tₗ)/Tₚ
# the distance from the elevation crest, tₗ the most probable lag of the crest behind the
# response peak (`crest_lag`, §5.9); the driver computes u from the events of each case.
# The location of the dominant group (`dominant_location`, §5.14): t̅ᶜ_d of the dominant GEE
# (n = 1) of each event ~ Student-t.
# `dependence_table` and `fit_checks` compare the models with the data (§5.11): the dependence
# statistics of the data and of the generator's chain, and per model the held-out
# log-likelihood, the PIT, quantile coverage, an energy test and the histogram distances of
# the paper with the floor of a perfect model.
# Until 2026-12-15 (later the same day) the phase was −π erf(e (t̅ − t̅ₗ)), not fitted.
# Until 2026-12-15 DHGModel.jl was a script: fixed-width bins (distros_from_jpd,
# poly_interp_jpd), κ and λ of A̅ | t̅ᶜ_d a Gaussian + 4 Fourier terms fitted in two stages,
# cubic Ωₙ | T̅_d, the polynomials extrapolated, and the coefficients copied by hand into
# DHGen_IO.jl from its log. It also fitted A̅ | T̅_d and Ωₙ | A̅, which nothing used, and kept a
# commented copula study (in sandbox/).

using Plots, LaTeXStrings
using LinearAlgebra, Statistics, StatsBase, Distributions, Optim, FFTW, SpecialFunctions, Random
using BSplineKit, HypothesisTests, InformationMeasures
import ColorSchemes.darkrainbow
import Polynomials: fit as pfit

# stat_process.jl reads `cb`
const cb = darkrainbow
include("func/stat_process.jl")   # joint_pdf_hmap, conditional_matrix, distance_corr, compare_jpmds
include("func/cond_model.jl")
include("func/phase_model.jl")

gr()
default(size = (630, 540), titlefontsize = 11, guidefontsize = 11, tickfontsize = 10,
        legendfontsize = 9, fontfamily = "Computer Modern")

export MODELS, LABELS, fit_models, most_probable, model_figures, jpd_figures, model_summary,
       model_record, cond_dist, cond_params, cond_samp, cond_logpdfs, uses_x3, fit_method, x3_data,
       ProductCondModel, mean_factor, shape_factor,
       PhaseModel, fit_phase_model, phase_samp, phase_coherence, phase_rows, phase_figures, phase_summary,
       mi_ksg, dependence_table, fit_checks, spacing_window, window_sensitivity,
       dominant_location, dominant_figure

#############################################################################################
# Models and labels
"""
    MODELS

The conditional models x₂ | x₁ of the generator, in sampling order: `name` (the key in
`DHGModel.db`), the variables `x1`, `x2` (names as in `ERGEEsStats.db`), their columns in the
GEE dataset (`A, T, Td, tc, tcd, Om_n, phi_n`, `read_combined_clean_db`) and the family of x₂;
`x3`, `c3`: the second conditioning variable of the model in the `direct` variant (`""`, 0 if
none; [`x3_data`](@ref)).
"""
const MODELS = ((name = "A_tcd",  x1 = "tcd", x2 = "A",    c1 = 5, c2 = 1, x3 = "",    c3 = 0, family = Weibull),
                (name = "Td_A",   x1 = "A",   x2 = "Td",   c1 = 1, c2 = 3, x3 = "",    c3 = 0, family = InverseGaussian),
                (name = "Omn_Td", x1 = "Td",  x2 = "Om_n", c1 = 3, c2 = 6, x3 = "tcd", c3 = 5, family = Gamma))

"""
    x3_data(s, m, gee)

The second conditioning variable of the model `m` (spec `s` of [`MODELS`](@ref)) from the GEE
dataset `gee`, or `nothing` if `m` has none.
"""
x3_data(s, m::AbstractCondModel, gee::AbstractMatrix) = uses_x3(m) ? collect(Float64, gee[:, s.c3]) : nothing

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
fitted_curves(m::ProductCondModel, x) = (y = clamp(x, m.range...); (evalpoly(y, m.coefs[1]), evalpoly(y, m.coefs[2])))
bin_values(m::Union{CondModel, ProductCondModel}) = param_kind(m) == :natural ? m.bins.params :
    reduce(vcat, [collect(to_mean_shape(m.family, m.bins.params[i, :]))' for i in axes(m.bins.params, 1)])
bin_values(m::CurveCondModel) = m.bins.params
param_kind(m::CondModel) = m.parametrisation
param_kind(::CurveCondModel) = :natural
param_kind(::ProductCondModel) = :mean_shape

# The p-quantile of the mixture of the distributions `ds` (equal weights), by bisection
function mix_quantile(ds, p::Real)
    lo = minimum(quantile(d, p) for d in ds);  hi = maximum(quantile(d, p) for d in ds)
    for _ in 1:60
        mid = (lo + hi) / 2
        mean(cdf(d, mid) for d in ds) < p ? (lo = mid) : (hi = mid)
    end
    return (lo + hi) / 2
end

#############################################################################################
# Fits
"""
    fit_models(gee; variant = :binned, nmin = 100, binning = :count,
               degrees = (Td_A = 3, Omn_Td = (2, 1)),
               parametrisations = (Td_A = :natural, Omn_Td = :mean_shape),
               A_tcd = (nf = 0, asym = false, bump = true),
               direct = (μ₂_window = nothing, T₂_min = nothing, shared_bump = false))

Fit the conditional models of [`MODELS`](@ref) to the GEE dataset `gee` (columns `A, T, Td,
tc, tcd, Om_n, phi_n`): bins of `nmin` GEEs (`binning = :count`) or of fixed width (`:width`,
bins with fewer than `nmin` left out); for `Td_A` and `Omn_Td` polynomials of `degrees` (one
degree for both curves, or a tuple) of the parameters of `parametrisations` (`:natural` or
`:mean_shape`; the InverseGaussian's natural parameters are its mean and shape already); for
`A_tcd` the Gaussian curves with the options `A_tcd` (default: two Gaussians, no Fourier term).
- `variant = :binned`: the curves through the bin fits (`fit_conditional_gf`, `fit_conditional`);
- `variant = :direct` (`methodology.md` §5.12): `A_tcd` by maximum likelihood on all GEEs
  (`fit_conditional_gf_ml` with the options `direct`: the window of μ₂, the least T₂, and
  whether κ and λ share μ₂ and T₂),
  `Td_A` as binned, and `Omn_Td` conditioned on t̅ᶜ_d as well, Ωₙ | (T̅_d, t̅ᶜ_d)
  (`fit_conditional_product`, the polynomials of `degrees.Omn_Td` in mean and shape).
Returns a named tuple of the models by name.
"""
function fit_models(gee::AbstractMatrix{<:Real}; variant::Symbol = :binned, nmin::Integer = 100,
                    binning::Symbol = :count, degrees = (Td_A = 3, Omn_Td = (2, 1)),
                    parametrisations = (Td_A = :natural, Omn_Td = :mean_shape),
                    A_tcd = (nf = 0, asym = false, bump = true),
                    direct = (μ₂_window = nothing, T₂_min = nothing, shared_bump = false))
    size(gee, 2) == 7 || error("gee has $(size(gee, 2)) columns, expected 7 (A, T, Td, tc, tcd, Om_n, phi_n)")
    variant in (:binned, :direct) || throw(ArgumentError("variant must be :binned or :direct"))
    col(c) = collect(Float64, gee[:, c])
    a, t, o = MODELS
    Td_A = fit_conditional(col(t.c1), col(t.c2), t.family; degree = degrees.Td_A,
                           parametrisation = parametrisations.Td_A, binning, nmin)
    if variant == :binned
        return (A_tcd = fit_conditional_gf(col(a.c1), col(a.c2), a.family; nf = A_tcd.nf, asym = A_tcd.asym,
                                           bump = A_tcd.bump, binning, nmin),
                Td_A = Td_A,
                Omn_Td = fit_conditional(col(o.c1), col(o.c2), o.family; degree = degrees.Omn_Td,
                                         parametrisation = parametrisations.Omn_Td, binning, nmin))
    end
    return (A_tcd = fit_conditional_gf_ml(col(a.c1), col(a.c2), a.family; nf = A_tcd.nf, asym = A_tcd.asym,
                                          bump = A_tcd.bump, binning, nmin, μ₂_window = direct.μ₂_window,
                                          T₂_min = direct.T₂_min, shared_bump = direct.shared_bump),
            Td_A = Td_A,
            Omn_Td = fit_conditional_product(col(o.c1), col(o.c3), col(o.c2), o.family;
                                             degree = degrees.Omn_Td, binning, nmin))
end

"""
    spacing_window(Δ; q = (0.1, 0.9))

The window of μ₂, the centre of the second Gaussian of A̅ | t̅ᶜ_d (the GEEs before the dominant
group, `methodology.md` §5.6, §5.12), from the distribution `Δ` of the spacing Δt̅ᶜ_d of
consecutive GEE centres: from two long spacings (quantile `q[2]`) to one short spacing
(`q[1]`) before the main peak, μ of the main Gaussian of κ in the binned fit. Returns a
function of the binned fit, for `μ₂_window` of `fit_conditional_gf_ml`, so that each refit
(cross-validation) takes its own main peak.
"""
spacing_window(Δ; q = (0.1, 0.9)) = m₀ -> (m₀.curves[1].μ - 2quantile(Δ, q[2]), m₀.curves[1].μ - quantile(Δ, q[1]))

"""
    window_sensitivity(gee, m; direct, nmin = 100, binning = :count,
                       A_tcd = (nf = 0, asym = false, bump = true), δ = 0.2)

The sensitivity of the direct A̅ | t̅ᶜ_d fit `m` to the window of μ₂: refits with each edge of
the window (`direct.μ₂_window`, resolved on the binned fit) moved by ±`δ`, against `m`. Rows
`(model, metric, value, se, p, n)` for `fit_metrics`: `mu2_window_lo`, `_hi` (the window of
`m`); per refit `window_<edge><±δ>_mu2`, `_T2`, `_dloglik` (log-likelihood per GEE minus that
of `m`) and `_curve_maxdev` (largest relative change of κ or λ over the fitted range); and
`window_maxdev`, the largest of these changes.
"""
function window_sensitivity(gee::AbstractMatrix{<:Real}, m::CurveCondModel; direct, nmin::Integer = 100,
                            binning::Symbol = :count, A_tcd = (nf = 0, asym = false, bump = true), δ::Real = 0.2)
    s = MODELS[1]
    x₁, x₂ = collect(Float64, gee[:, s.c1]), collect(Float64, gee[:, s.c2])
    n = length(x₁)
    w = direct.μ₂_window
    if w isa Function
        w = w(fit_conditional_gf(x₁, x₂, s.family; nf = A_tcd.nf, asym = A_tcd.asym, bump = A_tcd.bump, binning, nmin))
    end
    ll₀ = mean(cond_logpdfs(m, x₁, x₂))
    grid = range(m.range..., length = 400)
    rows = Tuple{String, String, Float64, Union{Float64, Missing}, Union{Float64, Missing}, Int}[]
    push!(rows, (s.name, "mu2_window_lo", w[1], missing, missing, n), (s.name, "mu2_window_hi", w[2], missing, missing, n))
    worst = 0.0
    for (edge, j) in (("lo", 1), ("hi", 2)), sg in (-1, 1)
        wk = collect(Float64, w);  wk[j] += sg * δ
        mk = fit_conditional_gf_ml(x₁, x₂, s.family; nf = A_tcd.nf, asym = A_tcd.asym, bump = A_tcd.bump, binning, nmin,
                                   μ₂_window = Tuple(wk), T₂_min = direct.T₂_min, shared_bump = direct.shared_bump)
        dev = maximum(maximum(abs(cond_params(mk, x)[i] / cond_params(m, x)[i] - 1) for x in grid) for i in 1:2)
        worst = max(worst, dev)
        tag = "window_$(edge)$(sg > 0 ? "+" : "-")$(δ)"
        push!(rows, (s.name, tag * "_mu2", mk.curves[1].μ₂, missing, missing, n),
                    (s.name, tag * "_T2", mk.curves[1].T₂, missing, missing, n),
                    (s.name, tag * "_dloglik", mean(cond_logpdfs(mk, x₁, x₂)) - ll₀, missing, missing, n),
                    (s.name, tag * "_curve_maxdev", dev, missing, missing, n))
    end
    push!(rows, (s.name, "window_maxdev", worst, missing, missing, n))
    return rows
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

"""
    dominant_location(tcd; ν = (0.5, 100.0))

The location of the dominant wave group (methodology.md §5.14): a location-scale Student-t
fitted by maximum likelihood (`student_fit`, ν within the bounds `ν`) to `tcd`, the t̅ᶜ_d of
the dominant GEE (`n = 1`, the largest A̅) of each event. The tails are heavy (ν near 1), so
the generator draws from it truncated to the realisation. Returns the distribution `dist`,
its parameters `μ`, `σ`, `ν`, the log-likelihood `loglik` and the number of events `n`.
"""
function dominant_location(tcd::AbstractVector{<:Real}; ν = (0.5, 100.0))
    x = collect(Float64, tcd)
    θ, d, _ = student_fit(x, [median(x), iqr(x) / 2, 3.0], [-Inf, 0.0, ν[1]], [Inf, Inf, ν[2]]; fplot = false)
    return (dist = d, μ = θ[1], σ = θ[2], ν = θ[3], loglik = loglikelihood(d, x), n = length(x))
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
    model_figures(name, m, x₁, x₂; marginal = nothing, x₃ = nothing)

Figures of the conditional model `m` (named `name`, a key of [`MODELS`](@ref)) against the
data (x₁, x₂) it was fitted on (and x₃, for a model conditioned on it, [`ProductCondModel`](@ref)):
- `<name>_pars`: the parameters of the bin fits and the fitted curves, in the parametrisation
  of the model (natural, or mean and shape), beyond the fitted range dashed (held at the edge); for the Gaussian curves of `A_tcd` also their components;
- `<name>_jpd`: the empirical joint PDF (histogram) with the model's median and 10 and 90 %
  quantiles, and those of the bins;
- `<name>_bins`: the empirical joint PDF of `joint_pdf_hmap` with the boundaries of the bins;
- with the marginal distribution of x₁, `<name>_joint`: the empirical joint PDF next to the
  model's f(x₁) f(x₂ | x₁), on one colour scale.
For a model conditioned on x₃ the curves of `_pars` are the polynomials (the factors at 1),
the model's quantiles in `_jpd` those of the mixture of its distributions at the (x₁, x₃) of
each bin's GEEs, and two more figures: `<name>_jpd_x3`, the same against x₃ in equal-count
bins of x₃; `<name>_factors`, the factors g(x₃) and h(x₃) with, per bin of x₃, the mean of
x₂ / P_m(x₁) and the shape of the Gamma fit of x₂ / (P_m(x₁) g(x₃)) over the mean P_k(x₁).
Returns `name => figure` pairs.
"""
function model_figures(name::AbstractString, m::AbstractCondModel, x₁::AbstractVector{<:Real},
                       x₂::AbstractVector{<:Real}; marginal = nothing, x₃ = nothing)
    spec = only(s for s in MODELS if s.name == name)
    uses_x3(m) && isnothing(x₃) && throw(ArgumentError("$name is conditioned on $(spec.x3) as well: give x₃"))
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
        plot!(p, xs[inr], v[inr], lc = :red, lw = 2, lab = uses_x3(m) ? "model, factors of $(spec.x3) at 1" : "model")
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
    Z = isnothing(marginal) || uses_x3(m) ? nothing : [pdf(marginal, x) * pdf(cond_dist(m, x), y) for y in range(yl..., length = 300), x in xs]
    cl = isnothing(Z) ? :auto : (0, 1.15 * maximum(Z))
    pj = heatmap(cen(h.edges[1]), cen(h.edges[2]), h.weights', c = :plasma, clim = cl, colorbar_title = "pdf",
                 xlab = lab(spec.x1), ylab = lab(spec.x2), xlim = xl, ylim = yl,
                 title = "Data, with the model's conditional quantiles")
    bq(p) = [quantile(x₂[b.lo[i] .≤ x₁ .≤ b.hi[i]], p) for i in eachindex(b.centres)]
    sel = xl[1] .≤ b.centres .≤ xl[2]
    if uses_x3(m)
        dsb = [[cond_dist(m, x₁[k]; x₃ = x₃[k]) for k in findall(b.lo[i] .≤ x₁ .≤ b.hi[i])] for i in eachindex(b.centres)]
        mq(p) = [mix_quantile(d, p) for d in dsb][sel]
        plot!(pj, b.centres[sel], mq(0.5), lc = :white, lw = 2, lab = "model median (bins' GEEs)")
        plot!(pj, b.centres[sel], mq(0.1), lc = :white, lw = 1.2, ls = :dash, lab = "model 10, 90 %")
        plot!(pj, b.centres[sel], mq(0.9), lc = :white, lw = 1.2, ls = :dash, lab = "")
    else
        plot!(pj, xs, q(0.5), lc = :white, lw = 2, lab = "model median")
        plot!(pj, xs, q(0.1), lc = :white, lw = 1.2, ls = :dash, lab = "model 10, 90 %")
        plot!(pj, xs, q(0.9), lc = :white, lw = 1.2, ls = :dash, lab = "")
    end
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
    uses_x3(m) && append!(figs, x3_figures(name, spec, m, x₁, x₂, collect(Float64, x₃), minimum(b.counts), yl))
    return figs
end

# The figures of a model conditioned on x₃ against x₃ (`model_figures`)
function x3_figures(name, spec, m::ProductCondModel, x₁, x₂, x₃, nb, yl)
    figs = Pair{String, Any}[]
    tb = bin_conditional(x₃, x₂, m.family; nmin = nb)       # equal-count bins of x₃
    mem = [findall(tb.lo[i] .≤ x₃ .≤ tb.hi[i]) for i in eachindex(tb.centres)]
    tl = window(x₃)
    ts = range(tl..., length = 400)

    h = normalize(fit(Histogram, (x₃, x₂), (range(tl..., length = 61), range(yl..., length = 41))), mode = :pdf)
    cen(e) = (e[1:end-1] .+ e[2:end]) ./ 2
    pj = heatmap(cen(h.edges[1]), cen(h.edges[2]), h.weights', c = :plasma, colorbar_title = "pdf",
                 xlab = lab(spec.x3), ylab = lab(spec.x2), xlim = tl, ylim = yl,
                 title = "Data, with the model's quantiles (bins of $(lab(spec.x3)))")
    sel = tl[1] .≤ tb.centres .≤ tl[2]
    dsb = [[cond_dist(m, x₁[k]; x₃ = x₃[k]) for k in idx] for idx in mem]
    for (p, w, ls, l) in ((0.5, 2, :solid, "model median"), (0.1, 1.2, :dash, "model 10, 90 %"), (0.9, 1.2, :dash, ""))
        plot!(pj, tb.centres[sel], [mix_quantile(d, p) for d in dsb][sel], lc = :white, lw = w, ls = ls, lab = l)
    end
    for (p, ms, mk, l) in ((0.5, 3, :circle, "bins: median"), (0.1, 2, :diamond, "bins: 10, 90 %"), (0.9, 2, :diamond, ""))
        scatter!(pj, tb.centres[sel], [quantile(x₂[idx], p) for idx in mem][sel], mc = :white, ms = ms, m = mk,
                 msc = :black, lab = l)
    end
    plot!(pj, legend = :topright, legend_background_color = RGBA(0, 0, 0, 0.35), legend_font_color = :white)
    push!(figs, "$(name)_jpd_x3" => plot(pj, bottom_margin = 3Plots.mm))

    Pm = [evalpoly(clamp(x, m.range...), m.coefs[1]) for x in x₁]
    Pk = [evalpoly(clamp(x, m.range...), m.coefs[2]) for x in x₁]
    gx = mean_factor.(Ref(m), x₃)
    rg = [mean(x₂[idx] ./ Pm[idx]) for idx in mem]
    rh = [shape(fit(m.family, x₂[idx] ./ (Pm[idx] .* gx[idx]))) / mean(Pk[idx]) for idx in mem]
    pg = scatter(tb.centres, rg, mc = :black, ms = 3, lab = "bins of $(nb): mean of x₂/P_m(x₁)",
                 xlab = lab(spec.x3), ylab = "mean factor g", xlim = tl)
    plot!(pg, ts, mean_factor.(Ref(m), ts), lc = :red, lw = 2, lab = "g")
    hline!(pg, [1.0], lc = :grey, ls = :dot, lab = false)
    ph = scatter(tb.centres, rh, mc = :black, ms = 3, lab = "bins: shape of x₂/(P_m g) / mean P_k",
                 xlab = lab(spec.x3), ylab = "shape factor h", xlim = tl)
    plot!(ph, ts, shape_factor.(Ref(m), ts), lc = :red, lw = 2, lab = "h")
    hline!(ph, [1.0], lc = :grey, ls = :dot, lab = false)
    push!(figs, "$(name)_factors" => plot(pg, ph, layout = (2, 1), size = (630, 760), left_margin = 3Plots.mm))
    return figs
end

"""
    jpd_figures(gee, cwe)

The empirical joint PDFs of the GEE and event parameters (Freedman–Diaconis bins,
`joint_pdf_hmap`, axes on the central 99 % of each variable): P(ΔT̅ₑᵥ, N̅), the pairs of t̅ᶜ_d,
A̅, T̅_d, Ωₙ and P(t̅ᶜ, ϕₙ); the products of the row-normalised
histograms that chain t̅ᶜ_d → A̅ → T̅_d → Ωₙ (`*_chain`, as the script computed them before
2026-12-15; see `issues.md`); and two multi-panel figures. Returns `name => figure` pairs. The
scatter of ϕₙ against t̅ᶜ with the phase model is drawn by [`phase_figures`](@ref).
"""
function jpd_figures(gee::AbstractMatrix{<:Real}, cwe::AbstractMatrix{<:Real})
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
        println(io, "$(s.name): $(s.x2) | $(s.x1)", uses_x3(m) ? ", $(s.x3)" : "", " ~ $(fam), fit $(fit_method(m)), ",
                "$(model_nparams(m)) parameters; $(length(b.centres)) bins ($(b.binning), ",
                "$(minimum(b.counts))–$(maximum(b.counts)) GEEs); fitted range ",
                join(round.(collect(m.range), digits = 4), " to "))
        if m isa ProductCondModel
            r5(x) = round(x, sigdigits = 5)
            println(io, "  mean = P_m($(s.x1))·g($(s.x3)), g = 1 + a(t − t₀)exp(−((t − t₀)/w)²): a $(r5(m.g[1])) t₀ $(r5(m.g[2])) w $(r5(m.g[3]))")
            println(io, "  shape = P_k($(s.x1))·h($(s.x3)), h = exp(b·exp(−((t − μ)/w)²)): b $(r5(m.h[1])) μ $(r5(m.h[2])) w $(r5(m.h[3]))")
        end
        for j in 1:2
            pn = curve_names(fam, param_kind(m))[j]
            if !(m isa CurveCondModel)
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

#############################################################################################
# Phase model: figures and summary
"""
    dominant_figure(fit, tcd)

`tcd_dom`: the histogram of the t̅ᶜ_d of the dominant GEEs with the fitted Student-t
([`dominant_location`](@ref)) on a linear and a logarithmic scale of density. Returns a
`name => figure` pair.
"""
function dominant_figure(fit, tcd::AbstractVector{<:Real})
    x = collect(Float64, tcd)
    xx = range(extrema(x)..., length = 1001)
    lab = "Student-t: μ $(round(fit.μ, digits = 3)), σ $(round(fit.σ, digits = 3)), ν $(round(fit.ν, digits = 2))"
    ps = map((:identity, :log10)) do sc
        p = histogram(x, normalize = :pdf, bins = range(extrema(x)..., length = 61), lab = "data ($(fit.n))",
                      fc = :lightgray, lc = :gray, xlab = lab_tcd_dom, ylab = "PDF", yscale = sc,
                      legend = :topleft)
        plot!(p, xx, pdf.(fit.dist, xx), lw = 2, lc = :red, lab = sc == :identity ? lab : false)
        p
    end
    return "tcd_dom" => plot(ps..., layout = (1, 2), size = (1000, 420), bottom_margin = 6Plots.mm,
                             left_margin = 6Plots.mm)
end
const lab_tcd_dom = L"\overline{t}^c_{d}\ \mathrm{of\ the\ dominant\ GEE}"

"""
    phase_figures(m, u, ϕ; lag = 0)

Figures of the phase model `m` ([`PhaseModel`](@ref)) against the phases `ϕ` at the distances
`u` from the crest [periods]:
- `t_phin_scat`: ϕₙ against t̅ = u + `lag`, the time from the response peak in Tₚ (`lag` the
  crest lag in Tₚ), over ±3 periods, with the model's mean phase and its circular standard
  deviation √(−2 ln A(κ)) (capped at π);
- `phase_coherence`: the mean resultant length R of the residuals about the model's mean by
  bands of |u|, before and after the crest ([`phase_coherence`](@ref)), against the model's
  A(κ(|u|)) and the level of uniform phases √(π/4n); below, the mean angle of the residuals.
Returns `name => figure` pairs.
"""
function phase_figures(m::PhaseModel, u::AbstractVector{<:Real}, ϕ::AbstractVector{<:Real}; lag::Real = 0.0)
    figs = Pair{String, Any}[]
    function brk(x, y)   # a wrapped curve, broken where it jumps
        xs, ys = Float64[], Float64[]
        for i in eachindex(x)
            i > 1 && abs(y[i] - y[i-1]) > π && (push!(xs, NaN); push!(ys, NaN))
            push!(xs, x[i]);  push!(ys, y[i])
        end
        return xs, ys
    end
    t̅ = u .+ lag
    sel = abs.(t̅) .≤ 3
    p = scatter(t̅[sel], ϕ[sel], ms = 2, mc = :black, msw = 0, lab = false, xlab = L"\overline{t}=t/T_p",
                ylab = L"\phi_n", xlim = (-3, 3), ylim = (-π, π), size = (900, 380), legend = :outertopright)
    uu = range(-3 - lag, 3 - lag, length = 3001)
    μ = phase_mean.(Ref(m), uu)
    s = min.(π, sqrt.(-2 .* log.(max.(vm_resultant.(phase_kappa.(Ref(m), uu)), 1e-300))))
    plot!(p, brk(uu .+ lag, μ)..., lw = 2.5, lc = :red, lab = "model mean")
    for sg in (-1, 1)
        plot!(p, brk(uu .+ lag, wrap_angle.(μ .+ sg .* s))..., lw = 1, lc = :red, ls = :dash,
              lab = sg == 1 ? "± circular s.d." : false)
    end
    vline!(p, [lag], ls = :dash, lw = 1, lc = :blue, lab = "crest")
    push!(figs, "t_phin_scat" => p)

    rows = phase_coherence(m, u, ϕ)
    mid(r) = isfinite(r.hi) ? (r.lo + r.hi) / 2 : r.lo + 2
    dmax = maximum(mid.(rows)) + 1
    dd = range(0, dmax, length = 400)
    pR = plot(xlab = L"|u| = |t^c - t_l|/T_p", ylab = L"R", ylim = (0, 1.02), xlim = (0, dmax),
              title = "Phase coherence about the model's mean")
    pA = plot(xlab = L"|u|", ylab = "mean residual angle [rad]", xlim = (0, dmax))
    hline!(pA, [0.0], lc = :grey, lab = false)
    for (j, nm, col) in ((1, "before", :blue), (2, "after", :red))
        rs = [r for r in rows if r.side == nm]
        scatter!(pR, mid.(rs), [r.R_data for r in rs], mc = col, lab = "data, $(nm) the crest")
        plot!(pR, dd, vm_resultant.(κ_curve.(dd, Ref(m.κ[j]))), lc = col, lw = 2,
              lab = j == 1 || m.split_κ ? "model" * (m.split_κ ? ", $(nm)" : "") : false)
        plot!(pR, mid.(rs), sqrt.(π ./ (4 .* [r.n for r in rs])), lc = col, ls = :dot, lw = 1,
              lab = j == 1 ? "uniform phases" : false)
        scatter!(pA, mid.(rs), [r.angle_data for r in rs], mc = col, lab = nm)
    end
    push!(figs, "phase_coherence" => plot(pR, pA, layout = (2, 1), size = (630, 760), left_margin = 3Plots.mm))
    return figs
end

"""
    phase_summary(m)

A text summary of the phase model `m`: the parameters, log-likelihood, AIC and BIC.
"""
function phase_summary(m::PhaseModel)
    f(x) = round(x, digits = 4)
    k = nparams(m)
    κs = m.split_κ ? "before κ₀ $(f(m.κ[1][1])) L $(f(m.κ[1][2])) p $(f(m.κ[1][3])); after κ₀ $(f(m.κ[2][1])) L $(f(m.κ[2][2])) p $(f(m.κ[2][3]))" :
                     "κ₀ $(f(m.κ[1][1])) L $(f(m.κ[1][2])) p $(f(m.κ[1][3]))"
    return "phi_u: ϕₙ | u ~ VonMises(c − 2πΩ±u, κ₀/(1 + (|u|/L)^p)), u = (tᶜ − tₗ)/Tₚ; c $(f(m.c)) rad, " *
           "Ω₋ $(f(m.Ω[1])), Ω₊ $(f(m.Ω[2])); $(κs); log-likelihood $(round(m.loglik, digits = 1)) on $(m.n) GEEs, " *
           "AIC $(round(2k - 2m.loglik, digits = 1)), BIC $(round(k * log(m.n) - 2m.loglik, digits = 1))\n"
end

#############################################################################################
# Checks of the models against the data (methodology.md §5.7, §5.11)
"""
    CHAIN_VARS

The GEE variables of the generator's chain t̅ᶜ_d → A̅ → T̅_d → Ωₙ and their columns in the GEE
dataset.
"""
const CHAIN_VARS = ("tcd" => 5, "A" => 1, "Td" => 3, "Om_n" => 6)

"""
    mi_ksg(x, y; k = 3, rng = Random.default_rng())

Mutual information of x and y [nats], by the k-nearest-neighbour estimator 1 of Kraskov,
Stögbauer and Grassberger (2004), on the ranks of x and y: the mutual information does not
change under monotone transforms, and the ranks make the max-norm free of the scales of the two
variables. Ties (the stored values have 3 digits) are broken at random. Unlike a histogram
estimate (`get_mutual_information` in `joint_pdf_hmap`) it needs no grid.
"""
function mi_ksg(x::AbstractVector{<:Real}, y::AbstractVector{<:Real}; k::Integer = 3,
                rng = Random.default_rng())
    n = length(x)
    n == length(y) || throw(ArgumentError("x and y differ in length"))
    n > k || throw(ArgumentError("$n samples for k = $k"))
    jit(v) = (w = collect(Float64, v); w .+ (maximum(w) - minimum(w) + 1) * 1e-9 .* rand(rng, n))
    X, Y = ordinalrank(jit(x)), ordinalrank(jit(y))
    ord = invperm(X)                 # ord[q]: the sample of rank q in x
    best = zeros(Int, k)
    acc = 0.0
    for i in 1:n
        q = X[i]
        fill!(best, typemax(Int))
        l, r = q - 1, q + 1
        while true
            dl = l ≥ 1 ? q - l : typemax(Int)
            dr = r ≤ n ? r - q : typemax(Int)
            dx = min(dl, dr)
            dx ≥ best[k] && break
            if dl ≤ dr
                j = ord[l];  l -= 1
            else
                j = ord[r];  r += 1
            end
            dist = max(dx, abs(Y[j] - Y[i]))
            if dist < best[k]
                pos = k
                while pos > 1 && best[pos-1] > dist
                    best[pos] = best[pos-1];  pos -= 1
                end
                best[pos] = dist
            end
        end
        ε = best[k]
        nx = min(q - 1, ε - 1) + min(n - q, ε - 1)
        ny = min(Y[i] - 1, ε - 1) + min(n - Y[i], ε - 1)
        acc += digamma(nx + 1) + digamma(ny + 1)
    end
    return digamma(k) + digamma(n) - acc / n
end

# The dependence statistics of one pair
dependence_stats(x, y; rng = Random.default_rng()) =
    (spearman = corspearman(x, y), kendall = corkendall(x, y),
     dcor = distance_corr(collect(Float64, x), collect(Float64, y)), mi = mi_ksg(x, y; rng))

# One draw of the generator's chain from the given t̅ᶜ_d: A̅ | t̅ᶜ_d, T̅_d | A̅, Ωₙ | T̅_d (or
# Ωₙ | (T̅_d, t̅ᶜ_d) in the direct variant)
function chain_draw(models, tcd::AbstractVector{<:Real})
    A, _, _ = cond_samp(models.A_tcd, tcd)
    Td, _, _ = cond_samp(models.Td_A, A)
    Ω, _, _ = cond_samp(models.Omn_Td, Td; x₃ = collect(Float64, tcd))
    return Dict("tcd" => collect(Float64, tcd), "A" => A, "Td" => Td, "Om_n" => Ω)
end

"""
    dependence_table(gee, models; nboot = 200, nrep = 200, rng = Random.default_rng())

The dependence statistics (Spearman ρ, Kendall τ, distance correlation, mutual information by
[`mi_ksg`](@ref)) of every pair of the chain variables ([`CHAIN_VARS`](@ref)):
- `empirical`: of the GEE dataset `gee`, with a 95 % interval by half-sampling: the statistics
  of `nboot` subsamples of n/2 GEEs drawn without replacement, whose spread about their mean is
  that of the full-sample estimate (the variance of a mean over half the sample, drawn without
  replacement, is σ²/n); the interval is the value plus the 2.5 and 97.5 % deviations. Not the
  bootstrap: its repeated GEEs are each other's nearest neighbours, which inflates the
  mutual information of [`mi_ksg`](@ref) (0.28 → 1.0 on the pooled P1 data);
- `model`: the mean and the 2.5 and 97.5 % percentiles over `nrep` draws of the generator's
  chain ([`fit_models`](@ref) `models`) from the empirical t̅ᶜ_d, each of the size of the data.
The model reproduces the dependence of the data if its values lie within the data's interval.
The pairs not modelled directly (e.g. t̅ᶜ_d, T̅_d) check the chain. Returns rows `(x1, x2, stat,
source, value, lo, hi, n, nrep)`.
"""
function dependence_table(gee::AbstractMatrix{<:Real}, models; nboot::Integer = 200,
                          nrep::Integer = 200, rng = Random.default_rng())
    n = size(gee, 1)
    V = Dict(v => collect(Float64, gee[:, c]) for (v, c) in CHAIN_VARS)
    names = first.(CHAIN_VARS)
    prs = [(names[i], names[j]) for i in 1:length(names) for j in i+1:length(names)]
    stats = (:spearman, :kendall, :dcor, :mi)
    collect_stats(D) = Dict(p => dependence_stats(D[p[1]], D[p[2]]; rng) for p in prs)
    emp = collect_stats(V)
    half = [collect_stats(Dict(v => V[v][idx] for v in names)) for idx in (randperm(rng, n)[1:n÷2] for _ in 1:nboot)]
    mdl = [collect_stats(chain_draw(models, V["tcd"])) for _ in 1:nrep]
    rows = Tuple{String, String, String, String, Float64, Float64, Float64, Int, Int}[]
    for p in prs, s in stats
        h = [getfield(B[p], s) for B in half]
        d = [getfield(M[p], s) for M in mdl]
        v = getfield(emp[p], s)
        push!(rows, (p[1], p[2], String(s), "empirical", v, v + quantile(h, 0.025) - mean(h), v + quantile(h, 0.975) - mean(h), n, nboot))
        push!(rows, (p[1], p[2], String(s), "model", mean(d), quantile(d, 0.025), quantile(d, 0.975), n, nrep))
    end
    return rows
end

"""
    energy_test(X, Y; nperm = 200, rng = Random.default_rng())

The two-sample energy statistic of Székely and Rizzo, (nm/(n + m))·(2E|X − Y| − E|X − X′| −
E|Y − Y′|), of the samples in the rows of `X` and `Y` (Euclidean distance), and its permutation
p-value over `nperm` relabellings. Returns `(stat, p)`.
"""
function energy_test(X::AbstractMatrix{<:Real}, Y::AbstractMatrix{<:Real}; nperm::Integer = 200,
                     rng = Random.default_rng())
    Z = vcat(X, Y)
    N, n = size(Z, 1), size(X, 1)
    m = N - n
    D = Matrix{Float32}(undef, N, N)
    for j in 1:N, i in 1:j
        D[i, j] = sqrt(sum(abs2, @view(Z[i, :]) .- @view(Z[j, :])))
    end
    T = 0.0
    for j in 1:N, i in 1:j-1
        T += D[i, j]
    end
    function stat(lab::Vector{Bool})   # lab: true for the first sample
        sxx, syy = 0.0, 0.0
        @inbounds for j in 1:N
            lj = lab[j]
            for i in 1:j-1
                if lab[i] == lj
                    lj ? (sxx += D[i, j]) : (syy += D[i, j])
                end
            end
        end
        sxy = T - sxx - syy
        return n * m / N * (2sxy / (n * m) - 2sxx / n^2 - 2syy / m^2)
    end
    lab = Vector{Bool}([trues(n); falses(m)])
    e = stat(lab)
    exceed = count(_ -> stat(shuffle(rng, lab)) ≥ e, 1:nperm)
    return e, (1 + exceed) / (nperm + 1)
end

# Joint probability matrix of (a, b) on the edges (e₁, e₂), as `generator_check` builds it
jpm(a, b, e₁, e₂) = (h = fit(Histogram, (a, b), (e₁, e₂), closed = :right); (h.weights / sum(h.weights))')
# Freedman–Diaconis edges over the range of x, as `joint_pdf_hmap` builds them
fd_edges(x) = (lo = minimum(x); hi = maximum(x); range(lo, hi, length = max(2, Int(floor((hi - lo) / fd_width(x))) + 1)))

"""
    fit_checks(gee, models; nmin = 100, fit_kw = (;), nfold = 5, nrep = 50, nperm = 200,
               nmax = 2000, rng = Random.default_rng())

Metrics of each conditional model x₂ | x₁ of [`MODELS`](@ref) (`models` of [`fit_models`](@ref),
fitted on `gee` with `nmin` and the options `fit_kw`) against the data; x₁ is taken from the
data, so each conditional is checked alone. Per model, rows `(model, metric, value, se, p, n)`:
- `loglik_mean`: mean log-likelihood per GEE; `loglik_cv`: the same on held-out GEEs,
  `nfold`-fold cross-validation (the models refitted on the other folds), `se` over the folds,
  and each fold's value (`loglik_cv_fold<k>`);
- `pit_AD`, `pit_KS`: Anderson–Darling and Kolmogorov–Smirnov statistics of the probability
  integral transform uᵢ = F(x₂ᵢ | x₁ᵢ) against Uniform(0, 1), with their p-values;
  `pit_x1_spearman`: Spearman ρ of the PIT with x₁ (0 if the model carries the dependence on x₁);
  `pit_x3_spearman`: the same with the second conditioning variable of [`MODELS`](@ref) (also
  for a model not conditioned on it: then it tests whether it should be);
- `coverage_q10`, `_q50`, `_q90`: the fraction of the data below the model's 10, 50 and 90 %
  conditional quantiles (`se` binomial); `coverage_maxdev_bins`: the largest deviation of these
  fractions from 0.1, 0.5, 0.9 over the model's bins (binomial s.d. 0.05 for a bin of 100 at
  0.5); `pinball`: the quantile loss averaged over the three quantiles;
- `energy`: the energy statistic of the standardised pairs (x₁, x₂) (triples (x₁, x₃, x₂) for a
  model conditioned on x₃) against the same with a draw of x₂ from the model, on at most `nmax`
  GEEs, with its permutation p-value (`nperm`);
- `hist_KL`, `hist_NRMSE`, `hist_Hellinger`, `hist_LogMSE`: the histogram distances of the paper
  (`compare_jpmds`, the grid of `generator_check`: Freedman–Diaconis edges of the generated set)
  of the data against a draw of the model, the mean over `nrep` draws (`se`: their s.d.), and
  `*_floor`: the same with the data replaced by a second draw of the model, the value a perfect
  model reaches with this sample size and grid (methodology.md §5.7).
"""
function fit_checks(gee::AbstractMatrix{<:Real}, models; nmin::Integer = 100, fit_kw = (;),
                    nfold::Integer = 5, nrep::Integer = 50, nperm::Integer = 200, nmax::Integer = 2000,
                    rng = Random.default_rng())
    n = size(gee, 1)
    fold = zeros(Int, n);  fold[randperm(rng, n)] = mod1.(1:n, nfold)
    cvfits = [fit_models(gee[fold .!= k, :]; nmin, fit_kw...) for k in 1:nfold]
    rows = Tuple{String, String, Float64, Union{Float64, Missing}, Union{Float64, Missing}, Int}[]
    qs = (0.1, 0.5, 0.9)
    hist_names = (KL_Divergence = "hist_KL", NRMSE = "hist_NRMSE", Hellinger = "hist_Hellinger",
                  Log_MSE_Tails = "hist_LogMSE")
    for s in MODELS
        nm = s.name
        m = models[Symbol(nm)]
        x₁, x₂ = collect(Float64, gee[:, s.c1]), collect(Float64, gee[:, s.c2])
        x₃ = x3_data(s, m, gee)
        sub(v, sel) = isnothing(v) ? nothing : v[sel]
        x3i(i) = isnothing(x₃) ? nothing : x₃[i]
        push!(rows, (nm, "loglik_mean", mean(cond_logpdfs(m, x₁, x₂; x₃)), missing, missing, n))
        cv = [mean(cond_logpdfs(cvfits[k][Symbol(nm)], x₁[fold .== k], x₂[fold .== k]; x₃ = sub(x₃, fold .== k)))
              for k in 1:nfold]
        push!(rows, (nm, "loglik_cv", mean(cv), std(cv) / sqrt(nfold), missing, n))
        for k in 1:nfold
            push!(rows, (nm, "loglik_cv_fold$(k)", cv[k], missing, missing, count(fold .== k)))
        end

        dists = [cond_dist(m, x₁[i]; x₃ = x3i(i)) for i in 1:n]
        pit = cdf.(dists, x₂)
        ad = OneSampleADTest(pit, Uniform())
        push!(rows, (nm, "pit_AD", ad.A², missing, pvalue(ad), n))
        ks = ApproximateOneSampleKSTest(pit, Uniform())
        push!(rows, (nm, "pit_KS", ks.δ, missing, pvalue(ks), n))
        ρ = corspearman(pit, x₁)
        tρ = ρ * sqrt((n - 2) / (1 - ρ^2))
        push!(rows, (nm, "pit_x1_spearman", ρ, missing, 2ccdf(TDist(n - 2), abs(tρ)), n))
        if s.c3 > 0
            ρ₃ = corspearman(pit, collect(Float64, gee[:, s.c3]))
            t₃ = ρ₃ * sqrt((n - 2) / (1 - ρ₃^2))
            push!(rows, (nm, "pit_x3_spearman", ρ₃, missing, 2ccdf(TDist(n - 2), abs(t₃)), n))
        end

        Q = Dict(q => quantile.(dists, q) for q in qs)
        for q in qs
            push!(rows, (nm, "coverage_q$(round(Int, 100q))", mean(x₂ .≤ Q[q]), sqrt(q * (1 - q) / n), missing, n))
        end
        b = m.bins
        dev = 0.0
        for i in eachindex(b.centres)
            sb = b.lo[i] .≤ x₁ .≤ b.hi[i]
            any(sb) || continue
            dev = max(dev, maximum(abs(mean(x₂[sb] .≤ Q[q][sb]) - q) for q in qs))
        end
        push!(rows, (nm, "coverage_maxdev_bins", dev, missing, missing, n))
        pin = mean(mean(max.(q .* (x₂ .- Q[q]), (q - 1) .* (x₂ .- Q[q]))) for q in qs)
        push!(rows, (nm, "pinball", pin, missing, missing, n))

        idx = n > nmax ? randperm(rng, n)[1:nmax] : collect(1:n)
        z(v, w) = (v .- mean(w)) ./ std(w)
        d₂, _, _ = cond_samp(m, x₁[idx]; x₃ = sub(x₃, idx))
        C = isnothing(x₃) ? z(x₁[idx], x₁) : [z(x₁[idx], x₁) z(x₃[idx], x₃)]
        e, pe = energy_test([C z(x₂[idx], x₂)], [C z(d₂, x₂)]; nperm, rng)
        push!(rows, (nm, "energy", e, missing, pe, length(idx)))

        H = Dict(k => Float64[] for k in keys(hist_names))
        F = Dict(k => Float64[] for k in keys(hist_names))
        for _ in 1:nrep
            dm, _, _ = cond_samp(m, x₁; x₃)
            df, _, _ = cond_samp(m, x₁; x₃)
            e₁, e₂ = fd_edges(x₁), fd_edges(dm)
            P = jpm(x₁, dm, e₁, e₂)
            M = compare_jpmds(jpm(x₁, x₂, e₁, e₂), P; verbose = false)
            Mf = compare_jpmds(jpm(x₁, df, e₁, e₂), P; verbose = false)
            for k in keys(hist_names)
                push!(H[k], getfield(M, k));  push!(F[k], getfield(Mf, k))
            end
        end
        for (k, hn) in pairs(hist_names)
            push!(rows, (nm, hn, mean(H[k]), std(H[k]), missing, n))
            push!(rows, (nm, hn * "_floor", mean(F[k]), std(F[k]), missing, n))
        end
    end
    return rows
end

end # module
