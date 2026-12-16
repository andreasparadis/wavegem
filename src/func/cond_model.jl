# Conditional models of the DHG parameters: x₂ | x₁ ~ family(Π₁(x₁), Π₂(x₁)). The parameters are
# fitted by maximum likelihood in bins of x₁ (`bin_conditional`), then as curves of x₁:
# polynomials (`fit_conditional`) or a Gaussian plus Fourier terms (`fit_conditional_gf`, for
# A̅ | t̅ᶜ_d: two Gaussians, §5.6). `cond_params`, `cond_dist`, `cond_logpdf` and `cond_samp`
# evaluate a fitted model, in `DHGModel` and `DHGenerator` alike; beyond the fitted range the
# parameters are held at their values at the nearest end by default (`methodology.md` §5.5).
# `coef_rows`, `bin_rows` and `model_from_rows` convert a model to and from the rows of
# `DHGModel.db` (`add_cond_model`, `read_cond_models`). The `direct` variant of the DHG model
# (2026-12-15) fits by maximum likelihood on all samples instead of through the bin fits:
# `fit_conditional_gf_ml` (A̅ | t̅ᶜ_d, the same curves) and `fit_conditional_product`
# (Ωₙ | (T̅_d, t̅ᶜ_d), `ProductCondModel`). No globals, files or figures. Replaces
# `distros_from_jpd`, `poly_interp_jpd` and `fourier_approx` of `stat_process.jl`, the Gaussian +
# Fourier fit of `DHGModel.jl` and `A_cond_samp`, `Tr_cond_samp`, `Omn_cond_samp` of
# `DHGFunctions.jl` (2026-12-15).
#
# Needs `Statistics`, `Distributions`, `Optim` and `FFTW` in the including module.

"""
    BinnedFits

The fits of one two-parameter `family` in bins of the conditioning variable x₁: per bin, the
centre, the smallest and largest x₁ of its samples (`lo`, `hi`), the number of samples, the
fitted parameters (one row per bin, in the order of `Distributions.params`) and the
log-likelihood of the bin's samples under its fit. `binning` is `:count` or `:width`.
"""
struct BinnedFits
    family::Type
    binning::Symbol
    centres::Vector{Float64}
    lo::Vector{Float64}
    hi::Vector{Float64}
    counts::Vector{Int}
    params::Matrix{Float64}
    loglik::Vector{Float64}
end

abstract type AbstractCondModel end

"""
    CondModel

A fitted conditional model: x₂ | x₁ ~ `family`(Π₁(x₁), Π₂(x₁)), fitted over `range` (the outer
bin centres), with the bin fits it was fitted on. The curves are polynomials,
`evalpoly(x, coefs[j])` (coefficients in ascending order), of the parameters of
`parametrisation`: `:natural`, those of `Distributions.params`; or `:mean_shape`, the mean and
the shape of the family ([`to_mean_shape`](@ref)), converted back to the natural parameters
when evaluated.
"""
struct CondModel <: AbstractCondModel
    family::Type
    degrees::NTuple{2, Int}
    coefs::NTuple{2, Vector{Float64}}
    range::Tuple{Float64, Float64}
    bins::BinnedFits
    parametrisation::Symbol
end
CondModel(family, degrees, coefs, range, bins) = CondModel(family, degrees, coefs, range, bins, :natural)

"""
    to_mean_shape(family, θ), from_mean_shape(family, ψ)

The mean and the shape (ψ = (m, k)) of a two-parameter family from its natural parameters θ
(the order of `Distributions.params`), and back:
- `Gamma(α, θ)`: (αθ, α), back θ = m/α;
- `Weibull(κ, λ)`: (λ Γ(1 + 1/κ), κ), back λ = m/Γ(1 + 1/κ);
- `InverseGaussian(μ, λ)`: (μ, λ), its parameters already are the mean and the shape.
For these families the maximum-likelihood fit of a bin fixes its mean well (for the Gamma it
is the sample mean), while the two natural parameters are strongly correlated: curves of the
mean and the shape do not let the noise of one parameter shift the mean (`methodology.md` §5.8).
"""
function to_mean_shape(F::Type, θ)
    F === Gamma && return (θ[1] * θ[2], θ[1])
    F === Weibull && return (θ[2] * mean(Weibull(θ[1], 1.0)), θ[1])
    F === InverseGaussian && return (θ[1], θ[2])
    throw(ArgumentError("no mean–shape parametrisation for $(nameof(F))"))
end
function from_mean_shape(F::Type, ψ)
    F === Gamma && return (ψ[2], ψ[1] / ψ[2])
    F === Weibull && return (ψ[2], ψ[1] / mean(Weibull(ψ[2], 1.0)))
    F === InverseGaussian && return (ψ[1], ψ[2])
    throw(ArgumentError("no mean–shape parametrisation for $(nameof(F))"))
end

# Freedman–Diaconis bin width, as `joint_pdf_hmap` computes it
fd_width(x) = 2 * (quantile(x, 0.75) - quantile(x, 0.25)) * length(x)^(-1/3)

"""
    bin_conditional(x₁, x₂, family; binning = :count, nmin = 100, width = nothing)

Fit `family` (two parameters, `Distributions.fit`) to the x₂ of each bin of x₁.

- `binning = :count`: ⌊n/nmin⌋ bins of consecutive x₁ (sorted), of equal size to within one
  sample, so each holds at least `nmin`; the centre of a bin is the median of its x₁.
- `binning = :width`: bins of equal width over the range of x₁ (`width`, by default the
  Freedman–Diaconis width, the edges built as in `joint_pdf_hmap`), each sample in exactly one
  bin (half-open, the last bin closed); bins with fewer than `nmin` samples are not fitted;
  the centre of a bin is its midpoint.

Returns a [`BinnedFits`](@ref).
"""
function bin_conditional(x₁::AbstractVector{<:Real}, x₂::AbstractVector{<:Real}, family::Type;
                         binning::Symbol = :count, nmin::Integer = 100, width = nothing)
    n = length(x₁)
    length(x₂) == n || throw(ArgumentError("x₁ and x₂ differ in length"))
    all(isfinite, x₁) && all(isfinite, x₂) || throw(ArgumentError("non-finite values"))
    nmin ≥ 2 || throw(ArgumentError("nmin must be at least 2"))
    n ≥ nmin || throw(ArgumentError("fewer samples ($n) than nmin ($nmin)"))

    members = Vector{Vector{Int}}()
    centres = Float64[]
    if binning == :count
        nb = n ÷ nmin
        p = sortperm(x₁)
        b = round.(Int, range(0, n, length = nb + 1))
        for i in 1:nb
            idx = p[b[i]+1:b[i+1]]
            push!(members, idx)
            push!(centres, median(x₁[idx]))
        end
    elseif binning == :width
        w = isnothing(width) ? fd_width(x₁) : Float64(width)
        w > 0 || throw(ArgumentError("bin width must be positive"))
        x₁ˡᵇ, x₁ᵘᵇ = extrema(x₁)
        Nₑ = Int(floor((x₁ᵘᵇ - x₁ˡᵇ) / w)) + 1   # number of edges
        Nₑ ≥ 2 || throw(ArgumentError("bin width larger than the range of x₁"))
        e = range(x₁ˡᵇ, x₁ᵘᵇ, length = Nₑ)
        j = clamp.(searchsortedlast.(Ref(e), x₁), 1, Nₑ - 1)
        for i in 1:Nₑ-1
            idx = findall(==(i), j)
            length(idx) ≥ nmin || continue
            push!(members, idx)
            push!(centres, (e[i] + e[i+1]) / 2)
        end
    else
        throw(ArgumentError("binning must be :count or :width"))
    end
    isempty(members) && throw(ArgumentError("no bin holds nmin = $nmin samples"))

    nb = length(members)
    pars = zeros(nb, 2)
    ll = zeros(nb)
    for (i, idx) in enumerate(members)
        d = fit(family, x₂[idx])
        θ = collect(Float64, params(d))
        length(θ) == 2 || throw(ArgumentError("$(nameof(family)) is not a two-parameter family"))
        pars[i, :] = θ
        ll[i] = sum(logpdf.(d, x₂[idx]))
    end
    lo = [minimum(x₁[idx]) for idx in members]
    hi = [maximum(x₁[idx]) for idx in members]
    return BinnedFits(family, binning, centres, lo, hi, length.(members), pars, ll)
end

# Least-squares polynomial of degree d through (x, y); coefficients in ascending order
function poly_coefs(x::AbstractVector{<:Real}, y::AbstractVector{<:Real}, d::Integer)
    length(x) > d || throw(ArgumentError("$(length(x)) bins for a polynomial of degree $d"))
    V = [xᵢ^k for xᵢ in x, k in 0:d]
    return V \ collect(Float64, y)
end

"""
    fit_conditional(x₁, x₂, family; degree = 3, parametrisation = :natural, binning = :count,
                    nmin = 100, width = nothing)

Fit the conditional model x₂ | x₁ ~ `family`(Π₁(x₁), Π₂(x₁)): the bin fits of
[`bin_conditional`](@ref), then a least-squares polynomial of x₁ through each parameter
(`degree`: one degree for both, or a tuple (d₁, d₂)) of `parametrisation` (`:natural`, or
`:mean_shape`: the mean and the shape, [`to_mean_shape`](@ref)). With `binning = :count` the
bins have equal sizes, so the parameters are about equally noisy and an unweighted fit is the
right one. Returns a [`CondModel`](@ref), valid over the outer bin centres (`range`).
"""
function fit_conditional(x₁, x₂, family::Type; degree = 3, parametrisation::Symbol = :natural,
                         binning::Symbol = :count, nmin::Integer = 100, width = nothing)
    parametrisation in (:natural, :mean_shape) ||
        throw(ArgumentError("parametrisation must be :natural or :mean_shape"))
    bins = bin_conditional(x₁, x₂, family; binning, nmin, width)
    d = degree isa Integer ? (Int(degree), Int(degree)) : (Int(degree[1]), Int(degree[2]))
    P = parametrisation == :natural ? bins.params :
        reduce(vcat, [collect(to_mean_shape(family, bins.params[i, :]))' for i in axes(bins.params, 1)])
    c = (poly_coefs(bins.centres, P[:, 1], d[1]), poly_coefs(bins.centres, P[:, 2], d[2]))
    return CondModel(family, d, c, (first(bins.centres), last(bins.centres)), bins, parametrisation)
end

# The parameter curves of a model at x (no range rule), as the natural parameters of the family
function param_curves(m::CondModel, x::Real)
    p = (evalpoly(x, m.coefs[1]), evalpoly(x, m.coefs[2]))
    return m.parametrisation == :natural ? p : from_mean_shape(m.family, p)
end

# Whether a model is conditioned on a second variable x₃ as well ([`ProductCondModel`](@ref))
uses_x3(::AbstractCondModel) = false

"""
    cond_params(m, x; x₃ = nothing, outside = :clamp)

The parameters (Π₁, Π₂) of the model `m` at x₁ = `x` (and x₃ = `x₃` for a model conditioned on
it, [`ProductCondModel`](@ref); other models ignore `x₃`). Beyond the fitted range of x₁ the
parameters are held at their values at the nearest end of the range (`outside = :clamp`, the
default, `methodology.md` §5.5) or the curves are extrapolated (`:extrapolate`).
"""
function cond_params(m::AbstractCondModel, x::Real; x₃ = nothing, outside::Symbol = :clamp)
    outside in (:extrapolate, :clamp) || throw(ArgumentError("outside must be :extrapolate or :clamp"))
    y = outside == :clamp ? clamp(x, m.range...) : x
    uses_x3(m) || return param_curves(m, y)
    x₃ isa Real || throw(ArgumentError("the model is conditioned on x₃ as well: give x₃"))
    return param_curves(m, y, x₃)
end

"""
    cond_dist(m, x; x₃ = nothing, outside = :clamp)

The distribution of x₂ given x₁ = `x` (and x₃, see [`cond_params`](@ref)); throws if the
parameters are invalid for the family there (e.g. a negative Weibull shape).
"""
cond_dist(m::AbstractCondModel, x::Real; x₃ = nothing, outside::Symbol = :clamp) =
    m.family(cond_params(m, x; x₃, outside)...)

"""
    cond_logpdf(m, x₁, x₂; x₃ = nothing, outside = :clamp)

The log-density of x₂ given x₁ (and x₃) under the model `m`; −Inf where the parameters are
invalid. [`cond_logpdfs`](@ref) for vectors.
"""
function cond_logpdf(m::AbstractCondModel, x₁::Real, x₂::Real; x₃ = nothing, outside::Symbol = :clamp)
    d = try
        cond_dist(m, x₁; x₃, outside)
    catch e
        e isa DomainError || e isa ArgumentError || rethrow()
        return -Inf
    end
    return logpdf(d, x₂)
end

"""
    cond_logpdfs(m, x₁, x₂; x₃ = nothing, outside = :clamp)

[`cond_logpdf`](@ref) of each (x₁ᵢ, x₂ᵢ) (and x₃ᵢ, `x₃` a vector or `nothing`).
"""
cond_logpdfs(m::AbstractCondModel, x₁::AbstractVector, x₂::AbstractVector; x₃ = nothing,
             outside::Symbol = :clamp) =
    [cond_logpdf(m, x₁[i], x₂[i]; x₃ = isnothing(x₃) ? nothing : x₃[i], outside) for i in eachindex(x₁)]

#############################################################################################
# Gaussian + Fourier parameter curves (A̅ | t̅ᶜ_d)

"""
    GaussFourier

A parameter curve s + K·exp(−((x − μ)/T)²) + K₂·exp(−((x − μ₂)/T₂)²) + c₀ + Σᵢ aᵢ·cos(ωᵢx + ϕᵢ),
called as `g(x)`. The main Gaussian has the width T = Tₗ before its peak (x < μ) and T = Tᵣ
after it: symmetric when Tₗ = Tᵣ, split otherwise. The second Gaussian (a secondary bump, e.g.
the preceding group) is absent when K₂ = 0. Constructors: `GaussFourier(μ, K, T, s, c₀, a, ω, ϕ)`
(symmetric, no bump), `GaussFourier(μ, K, Tₗ, Tᵣ, s, c₀, a, ω, ϕ)` (no bump), or all fields. The
layout of `DHGen_IO.jl` (symmetric, no bump): (μ, K, T, s) = (sₜ, K, T, s),
(c₀, a₁, …) = (K₀ᶠ, K₁ᶠ, …), ω, ϕ.
"""
struct GaussFourier
    μ::Float64
    K::Float64
    Tₗ::Float64
    Tᵣ::Float64
    μ₂::Float64
    K₂::Float64
    T₂::Float64
    s::Float64
    c₀::Float64
    a::Vector{Float64}
    ω::Vector{Float64}
    ϕ::Vector{Float64}
end
GaussFourier(μ, K, Tₗ, Tᵣ, s, c₀, a, ω, ϕ) = GaussFourier(μ, K, Tₗ, Tᵣ, 0.0, 0.0, 1.0, s, c₀, a, ω, ϕ)
GaussFourier(μ, K, T, s, c₀, a, ω, ϕ) = GaussFourier(μ, K, T, T, s, c₀, a, ω, ϕ)

# The Gaussian part with widths Tₗ (x < μ) and Tᵣ (x ≥ μ)
split_gauss(x, μ, Tₗ, Tᵣ) = exp(-((x - μ) / (x < μ ? Tₗ : Tᵣ))^2)

(g::GaussFourier)(x::Real) = g.s + g.K * split_gauss(x, g.μ, g.Tₗ, g.Tᵣ) +
                             g.K₂ * exp(-((x - g.μ₂) / g.T₂)^2) + g.c₀ +
                             sum(g.a .* cos.(g.ω .* x .+ g.ϕ); init = 0.0)

"""
    fourier_terms(r, t, nf)

The `nf` largest Fourier components of `r` sampled on the uniform grid `t`: returns the mean
c₀ (with its sign; `fourier_approx` of `stat_process.jl` took its absolute value), and the
amplitudes, angular frequencies [rad per unit of t] and phases of r ≈ c₀ + Σ a·cos(ωt + ϕ),
largest first, phases in (−π, π]. The frequencies are the harmonics k/(L·Δt) of the grid.
"""
function fourier_terms(r::AbstractVector{<:Real}, t::AbstractRange, nf::Integer)
    L = length(r)
    L == length(t) || throw(ArgumentError("r and t differ in length"))
    H = fft(collect(Float64, r))
    c₀ = real(H[1]) / L
    nf == 0 && return c₀, Float64[], Float64[], Float64[]
    k = 1:(L ÷ 2)
    mags = 2 .* abs.(H[k .+ 1]) ./ L
    top = sortperm(mags, rev = true)[1:min(nf, length(k))]
    f = k[top] ./ (L * step(t))
    ϕ = rem2pi.(angle.(H[k[top] .+ 1]) .- 2π .* f .* first(t), RoundNearest)
    return c₀, mags[top], 2π .* f, ϕ
end

# Linear interpolation of (x, y), x sorted, at xq inside [x[1], x[end]]
function lin_interp(x::AbstractVector, y::AbstractVector, xq::Real)
    j = clamp(searchsortedlast(x, xq), 1, length(x) - 1)
    w = (xq - x[j]) / (x[j+1] - x[j])
    return (1 - w) * y[j] + w * y[j+1]
end

"""
    fit_gauss_fourier(x, y; nf = 4, asym = false, bump = false, ngrid = 1000)

Fit a [`GaussFourier`](@ref) curve to the points (x, y) (bin centres, sorted, and a parameter of
the bin fits), by least squares at the points. Given the positions and widths of the Gaussians
and the frequencies, the curve is linear in s, K, K₂ and the cosine and sine amplitudes, which
are solved; the positions and log-widths are searched by Nelder–Mead.

1. The main Gaussian alone: symmetric (μ, T) or with `asym = true` split (μ, Tₗ, Tᵣ), started
   at the largest y with the width between the crossings of s + K·e^(−1/4) (as `DHGModel.jl`
   set it).
2. With `bump = true`, the main and a second Gaussian jointly; the search is started with μ₂
   at every point x and the main Gaussian of step 1, and the best is kept.
3. The frequencies: the `nf` largest Fourier components of the residual, interpolated linearly
   on `ngrid` uniform points over [x₁, xₙ] (harmonics of that window, [`fourier_terms`](@ref));
   then all terms jointly, so that the Gaussians do not absorb part of the oscillation.

The constant is s; c₀ = 0. The earlier fit was step 1 (by heuristics) and step 3 without the
joint refit, on a B-spline through the bin values, with c₀ = |mean|.
"""
function fit_gauss_fourier(x::AbstractVector{<:Real}, y::AbstractVector{<:Real};
                           nf::Integer = 4, asym::Bool = false, bump::Bool = false,
                           ngrid::Integer = 1000)
    n = length(x)
    n == length(y) || throw(ArgumentError("x and y differ in length"))
    issorted(x) || throw(ArgumentError("x must be sorted"))
    n ≥ 5 + asym + 3bump + 2nf ||
        throw(ArgumentError("$n points for the Gaussians and $nf Fourier terms"))
    xs, ys = collect(Float64, x), collect(Float64, y)

    # Start: peak, baseline, width at the level s + K e^(−1/4) (|x − μ| = T/2 there)
    i = argmax(ys)
    s₀ = median(ys);  K₀ = ys[i] - s₀
    lvl = s₀ + K₀ * exp(-1/4)
    l = findlast(<(lvl), ys[1:i]);  r = findfirst(<(lvl), ys[i:end])
    T₀ = (isnothing(l) || isnothing(r)) ? (xs[end] - xs[1]) / 10 : xs[i+r-1] - xs[l]
    T₀ = max(T₀, minimum(diff(xs)))

    # θ = (μ, log T) or (μ, log Tₗ, log Tᵣ), then (μ₂, log T₂) if the bump is fitted
    nm = asym ? 3 : 2
    main(θ) = asym ? (θ[1], exp(θ[2]), exp(θ[3])) : (θ[1], exp(θ[2]), exp(θ[2]))
    function design(θ, wb, ω)
        μ, Tₗ, Tᵣ = main(θ)
        cols = [ones(n) split_gauss.(xs, μ, Tₗ, Tᵣ)]
        wb && (cols = [cols exp.(-((xs .- θ[nm+1]) ./ exp(θ[nm+2])).^2)])
        return hcat(cols, cos.(xs .* ω'), sin.(xs .* ω'))
    end
    function sse(θ, wb, ω)
        X = design(θ, wb, ω)
        c = X \ ys
        return c, sum(abs2, ys .- X * c)
    end
    function search(θ₀, wb, ω)
        res = Optim.optimize(θ -> sse(θ, wb, ω)[2], θ₀, Optim.NelderMead(),
                             Optim.Options(g_tol = 1e-12, iterations = 20000))
        return Optim.minimizer(res), Optim.minimum(res)
    end

    θ, _ = search(asym ? [xs[i], log(T₀), log(T₀)] : [xs[i], log(T₀)], false, Float64[])
    if bump
        T₂₀ = max(log(T₀), log(minimum(diff(xs))))
        best = nothing
        for μ₂ in xs
            θb, f = search([θ; μ₂; T₂₀], true, Float64[])
            (isnothing(best) || f < best[2]) && (best = (θb, f))
        end
        θ = best[1]
    end
    ω = Float64[]
    if nf > 0
        c, _ = sse(θ, bump, ω)
        resid = ys .- design(θ, bump, ω) * c
        tg = range(xs[1], xs[end], length = ngrid)
        _, _, ω, _ = fourier_terms([lin_interp(xs, resid, t) for t in tg], tg, nf)
        θ, _ = search(θ, bump, ω)
    end
    c, _ = sse(θ, bump, ω)
    μ, Tₗ, Tᵣ = main(θ)
    μ₂, K₂, T₂ = bump ? (θ[nm+1], c[3], exp(θ[nm+2])) : (0.0, 0.0, 1.0)
    k = length(ω);  o = 2 + bump
    α, β = c[o+1:o+k], c[o+k+1:o+2k]      # α cos(ωx) + β sin(ωx) = a cos(ωx + ϕ)
    return GaussFourier(μ, c[2], Tₗ, Tᵣ, μ₂, K₂, T₂, c[1], 0.0, hypot.(α, β), ω, atan.(-β, α))
end

"""
    CurveCondModel

A conditional model x₂ | x₁ ~ `family`(g₁(x₁), g₂(x₁)) with [`GaussFourier`](@ref) parameter
curves, fitted over `range` (the outer bin centres), with its bin fits. `fit`: `:binned` (the
curves fitted through the bin fits, [`fit_conditional_gf`](@ref)) or `:direct` (by maximum
likelihood on all samples, [`fit_conditional_gf_ml`](@ref)).
"""
struct CurveCondModel <: AbstractCondModel
    family::Type
    curves::NTuple{2, GaussFourier}
    range::Tuple{Float64, Float64}
    bins::BinnedFits
    fit::Symbol
end
CurveCondModel(family, curves, range, bins) = CurveCondModel(family, curves, range, bins, :binned)

param_curves(m::CurveCondModel, x::Real) = (m.curves[1](x), m.curves[2](x))

"""
    fit_conditional_gf(x₁, x₂, family; nf = 4, asym = false, bump = false, binning = :count,
                       nmin = 100, width = nothing)

Fit x₂ | x₁ ~ `family`(g₁(x₁), g₂(x₁)), each parameter curve a [`GaussFourier`](@ref) with `nf`
Fourier terms, a symmetric or (`asym = true`) split main Gaussian and (`bump = true`) a second
Gaussian (each one value for both curves or a tuple), through the bin fits of
[`bin_conditional`](@ref). Returns a [`CurveCondModel`](@ref).
"""
function fit_conditional_gf(x₁, x₂, family::Type; nf = 4, asym = false, bump = false,
                            binning::Symbol = :count, nmin::Integer = 100, width = nothing)
    bins = bin_conditional(x₁, x₂, family; binning, nmin, width)
    k = nf isa Integer ? (Int(nf), Int(nf)) : (Int(nf[1]), Int(nf[2]))
    as = asym isa Bool ? (asym, asym) : (Bool(asym[1]), Bool(asym[2]))
    bp = bump isa Bool ? (bump, bump) : (Bool(bump[1]), Bool(bump[2]))
    g = (fit_gauss_fourier(bins.centres, bins.params[:, 1]; nf = k[1], asym = as[1], bump = bp[1]),
         fit_gauss_fourier(bins.centres, bins.params[:, 2]; nf = k[2], asym = as[2], bump = bp[2]))
    return CurveCondModel(family, g, (first(bins.centres), last(bins.centres)), bins)
end

#############################################################################################
# Direct maximum-likelihood fits (the `direct` variant of the DHG model, 2026-12-15): the
# parameters of the curves maximise the log-likelihood of all samples, Σᵢ log f(x₂ᵢ | x₁ᵢ),
# instead of being fitted by least squares through the bin fits. Only Optim's Nelder–Mead and
# the log-densities of Distributions are needed; the bins are kept for the start, the figures
# and the checks.

# Nelder–Mead from θ₀, restarted from its minimum until it improves by less than `tol`
function nm_min(f, θ₀::AbstractVector{<:Real}; iterations::Integer = 20000, restarts::Integer = 3,
                tol::Real = 1e-6)
    o = Optim.Options(iterations = iterations, g_tol = 1e-10)
    θ, v = collect(Float64, θ₀), f(θ₀)
    for _ in 0:restarts
        r = Optim.optimize(f, θ, Optim.NelderMead(), o)
        improved = v - Optim.minimum(r)
        θ, v = Optim.minimizer(r), Optim.minimum(r)
        improved < tol && break
    end
    return θ, v
end

# The families whose two parameters must both be positive (all the direct fits accept)
const POSITIVE_FAMILIES = (Weibull, Gamma, InverseGaussian)

"""
    fit_conditional_gf_ml(x₁, x₂, family; nf = 0, asym = false, bump = true, binning = :count,
                          nmin = 100, width = nothing, μ₂_window = nothing, T₂_min = nothing,
                          shared_bump = false, ngrid = 200, nstart = 3)

The model of [`fit_conditional_gf`](@ref) (x₂ | x₁ ~ `family`(g₁(x₁), g₂(x₁)), each gⱼ a
[`GaussFourier`](@ref)), its curves fitted by maximum likelihood on all samples: both curves
jointly maximise Σᵢ log f(x₂ᵢ | g₁(x₁ᵢ), g₂(x₁ᵢ)), x₁ held at the ends of the fitted range
beyond it, as the model is evaluated. The search (Nelder–Mead on s, K, μ, log T, K₂, μ₂, T₂
and the Fourier amplitudes; the frequencies are those of the binned fit) starts at the binned
fit and at `nstart` positions of μ₂ spread over its window, and keeps the best. Against the
instability of the second Gaussian (`issues.md`):
- μ₂ of each curve is kept in `μ₂_window = (lo, hi)` (one window for both curves or a tuple;
  default the fitted range; or a function of the binned fit that returns one, e.g. a window
  set by the group spacing, `DHGModel.spacing_window`), so the second Gaussian cannot move to
  another feature;
- T₂ ≥ `T₂_min` (default: the median spacing of the bin centres), so it cannot become a spike
  that fits a few samples;
- both parameters must be positive at `ngrid` points over the fitted range and at the samples
  (the likelihood is −∞ otherwise);
- with `shared_bump = true` the second Gaussians of the two curves share μ₂ and T₂ (one
  feature, e.g. the preceding group, changes both parameters; two parameters fewer).
Returns a [`CurveCondModel`](@ref) with `fit = :direct` and the bins of the binned fit.
"""
function fit_conditional_gf_ml(x₁, x₂, family::Type; nf = 0, asym = false, bump = true,
                               binning::Symbol = :count, nmin::Integer = 100, width = nothing,
                               μ₂_window = nothing, T₂_min = nothing, shared_bump::Bool = false,
                               ngrid::Integer = 200, nstart::Integer = 3)
    family in POSITIVE_FAMILIES || throw(ArgumentError("$(nameof(family)) is not supported"))
    m₀ = fit_conditional_gf(x₁, x₂, family; nf, asym, bump, binning, nmin, width)
    rg = m₀.range
    μ₂_window isa Function && (μ₂_window = μ₂_window(m₀))
    as = asym isa Bool ? (asym, asym) : (Bool(asym[1]), Bool(asym[2]))
    bp = bump isa Bool ? (bump, bump) : (Bool(bump[1]), Bool(bump[2]))
    win = isnothing(μ₂_window) ? (rg, rg) :
          μ₂_window[1] isa Real ? (Float64.(Tuple(μ₂_window)), Float64.(Tuple(μ₂_window))) :
          (Float64.(Tuple(μ₂_window[1])), Float64.(Tuple(μ₂_window[2])))
    all(w -> w[1] < w[2], win) || throw(ArgumentError("μ₂_window must be (lo, hi) with lo < hi"))
    shared_bump && !all(bp) && throw(ArgumentError("shared_bump needs the second Gaussian in both curves"))
    shared_bump && (win = (win[1], win[1]))
    Tmin = isnothing(T₂_min) ? median(diff(m₀.bins.centres)) : Float64(T₂_min)
    Tmin > 0 || throw(ArgumentError("T₂_min must be positive"))
    xc = clamp.(collect(Float64, x₁), rg...)
    y = collect(Float64, x₂)
    grid = range(rg..., length = ngrid)

    # θ of one curve: s, K, μ, log Tₗ, (log Tᵣ), (K₂, logit μ₂, log(T₂ − T₂_min)), α, β
    logit(v, w) = (f = clamp((v - w[1]) / (w[2] - w[1]), 0.02, 0.98); log(f / (1 - f)))
    function to_θ(g::GaussFourier, a::Bool, b::Bool, w)
        θ = [g.s + g.c₀, g.K, g.μ, log(g.Tₗ)]
        a && push!(θ, log(g.Tᵣ))
        b && append!(θ, [g.K₂, logit(g.μ₂, w), log(max(g.T₂ - Tmin, 0.2Tmin))])
        return [θ; g.a .* cos.(g.ϕ); -g.a .* sin.(g.ϕ)]
    end
    function from_θ(θ, g₀::GaussFourier, a::Bool, b::Bool, w)
        Tₗ = exp(θ[4]);  i = 5
        Tᵣ = a ? exp(θ[i]) : Tₗ;  i += a
        K₂, μ₂, T₂ = b ? (θ[i], w[1] + (w[2] - w[1]) / (1 + exp(-θ[i+1])), Tmin + exp(θ[i+2])) : (0.0, 0.0, 1.0)
        i += 3b
        k = length(g₀.ω)
        α, β = θ[i:i+k-1], θ[i+k:i+2k-1]
        return GaussFourier(θ[3], θ[2], Tₗ, Tᵣ, μ₂, K₂, T₂, θ[1], 0.0, hypot.(α, β), copy(g₀.ω), atan.(-β, α))
    end
    n₁ = length(to_θ(m₀.curves[1], as[1], bp[1], win[1]))
    # With a shared bump, μ₂ and T₂ of curve 2 (positions j₂, j₂ + 1 of its θ) are those of curve 1
    j₁, j₂ = 6 + as[1], 6 + as[2]
    full(θ) = shared_bump ? [θ[1:n₁+j₂-1]; θ[j₁]; θ[j₁+1]; θ[n₁+j₂:end]] : θ
    curves(θ) = (θf = full(θ); (from_θ(θf[1:n₁], m₀.curves[1], as[1], bp[1], win[1]),
                                from_θ(θf[n₁+1:end], m₀.curves[2], as[2], bp[2], win[2])))
    function nll(θ)
        g₁, g₂ = curves(θ)
        all(t -> g₁(t) > 0 && g₂(t) > 0, grid) || return Inf
        s = 0.0
        @inbounds for i in eachindex(y)
            p₁, p₂ = g₁(xc[i]), g₂(xc[i])
            (p₁ > 0 && p₂ > 0) || return Inf
            s -= logpdf(family(p₁, p₂; check_args = false), y[i])
        end
        return isfinite(s) ? s : Inf
    end

    θ₂ = to_θ(m₀.curves[2], as[2], bp[2], win[2])
    θ₀ = [to_θ(m₀.curves[1], as[1], bp[1], win[1]); shared_bump ? θ₂[[1:j₂-1; j₂+2:end]] : θ₂]
    starts = [θ₀]
    if any(bp)
        for f in (nstart == 1 ? [0.5] : range(0.1, 0.9, length = nstart))
            θ = copy(θ₀)
            bp[1] && (θ[j₁] = log(f / (1 - f)))
            bp[2] && !shared_bump && (θ[n₁ + j₂] = log(f / (1 - f)))
            push!(starts, θ)
        end
        # Fallback: the binned fit can place a narrow negative second Gaussian between two bin
        # centres (issues.md, fit_gauss_fourier), which makes a parameter non-positive at every
        # start; then start again with the amplitudes K₂ at 0 (the curves s + K·Gaussian)
        if !any(θs -> isfinite(nll(θs)), starts)
            for θs in copy(starts)
                θ = copy(θs)
                bp[1] && (θ[j₁ - 1] = 0.0)
                bp[2] && (θ[n₁ + j₂ - 1] = 0.0)
                push!(starts, θ)
            end
        end
    end
    best = nothing
    for θs in starts
        isfinite(nll(θs)) || continue
        θ, v = nm_min(nll, θs)
        (isnothing(best) || v < best[2]) && (best = (θ, v))
    end
    isnothing(best) && error("no start of fit_conditional_gf_ml has a finite likelihood")
    return CurveCondModel(family, curves(best[1]), rg, m₀.bins, :direct)
end

"""
    ProductCondModel

A conditional model of x₂ on two variables, x₁ and x₃: x₂ | (x₁, x₃) ~ `family` with the mean
and the shape
    m(x₁, x₃) = P_m(x₁) · g(x₃),   g(x₃) = 1 + a (x₃ − t₀) exp(−((x₃ − t₀)/w_g)²),
    k(x₁, x₃) = P_k(x₁) · h(x₃),   h(x₃) = exp(b exp(−((x₃ − μ_h)/w_h)²)),
P_m and P_k polynomials of x₁ (`coefs`, ascending, `degrees`; x₁ held at the ends of `range`
beyond it), `g = (a, t₀, w_g)` and `h = (b, μ_h, w_h)`. Both factors tend to 1 away from their
centres, so far from them the model is the polynomial model of x₁ alone. For Ωₙ | (T̅_d, t̅ᶜ_d)
(`methodology.md` §5.12): g, odd about t₀, shifts the mean carrier frequency up before the
peak and down after it; h sharpens (b > 0) the distribution near the peak. `bins`: the bin fits
of x₁ (the start of the fit, the figures and the checks).
"""
struct ProductCondModel <: AbstractCondModel
    family::Type
    degrees::NTuple{2, Int}
    coefs::NTuple{2, Vector{Float64}}
    g::NTuple{3, Float64}
    h::NTuple{3, Float64}
    range::Tuple{Float64, Float64}
    bins::BinnedFits
end
uses_x3(::ProductCondModel) = true

"""
    mean_factor(m, x₃), shape_factor(m, x₃)

The factors g(x₃) and h(x₃) of a [`ProductCondModel`](@ref).
"""
mean_factor(m::ProductCondModel, t::Real) = (z = (t - m.g[2]) / m.g[3]; 1 + m.g[1] * (t - m.g[2]) * exp(-z^2))
shape_factor(m::ProductCondModel, t::Real) = exp(m.h[1] * exp(-((t - m.h[2]) / m.h[3])^2))

param_curves(m::ProductCondModel, x::Real, t::Real) =
    from_mean_shape(m.family, (evalpoly(x, m.coefs[1]) * mean_factor(m, t),
                               evalpoly(x, m.coefs[2]) * shape_factor(m, t)))

"""
    fit_conditional_product(x₁, x₃, x₂, family; degree = (2, 1), binning = :count, nmin = 100,
                            width = nothing, ngrid = 200)

Fit the [`ProductCondModel`](@ref) x₂ | (x₁, x₃) by maximum likelihood on all samples: the
polynomials start at the mean–shape fit of x₂ | x₁ through the bins ([`fit_conditional`](@ref)),
the factors at 1 (a = ±0.1 and b = 0.5, centred on the median of x₃ with widths from its
interquartile range: both signs of a are tried); then all parameters jointly by Nelder–Mead.
The mean and the shape must be positive on `ngrid` points of the fitted range of x₁ and of the
range of x₃ (and at the samples). Returns the model with the bins of the polynomial fit.
"""
function fit_conditional_product(x₁, x₃, x₂, family::Type; degree = (2, 1), binning::Symbol = :count,
                                 nmin::Integer = 100, width = nothing, ngrid::Integer = 200)
    family in POSITIVE_FAMILIES || throw(ArgumentError("$(nameof(family)) is not supported"))
    length(x₃) == length(x₁) || throw(ArgumentError("x₁ and x₃ differ in length"))
    base = fit_conditional(x₁, x₂, family; degree, parametrisation = :mean_shape, binning, nmin, width)
    d₁, d₂ = base.degrees
    rg = base.range
    X = clamp.(collect(Float64, x₁), rg...)
    t, y = collect(Float64, x₃), collect(Float64, x₂)
    g₁ = range(rg..., length = ngrid)
    g₃ = range(extrema(t)..., length = ngrid)
    model(θ) = ProductCondModel(family, (d₁, d₂), (θ[1:d₁+1], θ[d₁+2:d₁+d₂+2]),
                                (θ[end-5], θ[end-4], exp(θ[end-3])), (θ[end-2], θ[end-1], exp(θ[end])),
                                rg, base.bins)
    function nll(θ)
        m = model(θ)
        all(x -> evalpoly(x, m.coefs[1]) > 0 && evalpoly(x, m.coefs[2]) > 0, g₁) || return Inf
        all(v -> mean_factor(m, v) > 0, g₃) || return Inf
        s = 0.0
        @inbounds for i in eachindex(y)
            μ = evalpoly(X[i], m.coefs[1]) * mean_factor(m, t[i])
            k = evalpoly(X[i], m.coefs[2]) * shape_factor(m, t[i])
            (μ > 0 && k > 0) || return Inf
            s -= logpdf(family(from_mean_shape(family, (μ, k))...; check_args = false), y[i])
        end
        return isfinite(s) ? s : Inf
    end
    tm, tw = median(t), log(iqr(t))
    best = nothing
    for a in (-0.1, 0.1)
        θ₀ = [base.coefs[1]; base.coefs[2]; a; tm; tw; 0.5; tm; tw - log(2)]
        θ, v = nm_min(nll, θ₀; iterations = 60000)
        (isnothing(best) || v < best[2]) && (best = (θ, v))
    end
    return model(best[1])
end

#############################################################################################
# Sampling, and the rows of a model for a database (`add_cond_model`, `read_cond_models` of the
# SQLite files)

"""
    cond_samp(m, x; x₃ = nothing, mode = false, lims = nothing, outside = :clamp)

One value of x₂ per value of x₁ in `x` (and of x₃ in `x₃`, a vector of the same length, for a
model conditioned on it), from the model `m`: a random draw, or with
`mode = true` the mode of each conditional distribution (the "most probable value" curves of
`DHGenerator`). `lims = (lo, hi)` truncates each conditional distribution to the interval from lo to hi,
the same as redrawing until a value falls inside (the mode is not truncated). Returns
`(x₂, Π₁, Π₂)`: the values and the parameters at each x.
"""
function cond_samp(m::AbstractCondModel, x::AbstractVector{<:Real}; x₃ = nothing, mode::Bool = false,
                   lims = nothing, outside::Symbol = :clamp)
    n = length(x)
    isnothing(x₃) || length(x₃) == n || throw(ArgumentError("x and x₃ differ in length"))
    y, Π₁, Π₂ = zeros(n), zeros(n), zeros(n)
    for i in 1:n
        d = cond_dist(m, x[i]; x₃ = isnothing(x₃) ? nothing : x₃[i], outside)
        Π₁[i], Π₂[i] = params(d)
        y[i] = mode ? Distributions.mode(d) : rand(isnothing(lims) ? d : truncated(d, lims...))
    end
    return y, Π₁, Π₂
end

# The families a model may be stored with, by the bare type name
const COND_FAMILIES = Dict(string(nameof(D)) => D for D in
                           (Weibull, InverseGaussian, Gamma, LogNormal, Normal))

"""
    family_type(name)

The distribution type of a stored family name (`"Weibull"`, `"InverseGaussian"`, `"Gamma"`,
`"LogNormal"`, `"Normal"`).
"""
family_type(name::AbstractString) = haskey(COND_FAMILIES, name) ? COND_FAMILIES[name] :
    throw(ArgumentError("unknown family $name; known: $(join(sort(collect(keys(COND_FAMILIES))), ", "))"))

model_kind(::CondModel) = "poly"
model_kind(::CurveCondModel) = "curves"
model_kind(::ProductCondModel) = "product"

const GF_SCALARS = ("mu", "K", "T_l", "T_r", "mu2", "K2", "T2", "s", "c0")
const PRODUCT_TERMS = (("g_a", "g_t0", "g_w"), ("h_b", "h_mu", "h_w"))

"""
    coef_rows(m)

The coefficients of the model `m` as rows `(param, term, k, value)`: `param` 1 or 2 (the
parameter of the family, in the order of `Distributions.params`); for a [`CondModel`](@ref)
`term = "c"` and `k` the power of x (`param` 1 and 2 the mean and the shape if the model is
fitted in `:mean_shape`); for a [`CurveCondModel`](@ref) the scalars of each
[`GaussFourier`](@ref) curve (`mu, K, T_l, T_r, mu2, K2, T2, s, c0`, `k = 0`) and its Fourier
terms (`a, omega, phi`, `k = 1, 2, …`); for a [`ProductCondModel`](@ref) the polynomials of
the mean (`param` 1) and the shape (`param` 2) as for a `CondModel`, and the factors, `k = 0`:
`g_a, g_t0, g_w` (`param` 1) and `h_b, h_mu, h_w` (`param` 2).
"""
function coef_rows(m::CondModel)
    return [(j, "c", k - 1, m.coefs[j][k]) for j in 1:2 for k in eachindex(m.coefs[j])]
end
function coef_rows(m::CurveCondModel)
    rows = Tuple{Int, String, Int, Float64}[]
    for (j, g) in enumerate(m.curves)
        for (t, v) in zip(GF_SCALARS, (g.μ, g.K, g.Tₗ, g.Tᵣ, g.μ₂, g.K₂, g.T₂, g.s, g.c₀))
            push!(rows, (j, t, 0, v))
        end
        for i in eachindex(g.a)
            push!(rows, (j, "a", i, g.a[i]), (j, "omega", i, g.ω[i]), (j, "phi", i, g.ϕ[i]))
        end
    end
    return rows
end
function coef_rows(m::ProductCondModel)
    rows = [(j, "c", k - 1, m.coefs[j][k]) for j in 1:2 for k in eachindex(m.coefs[j])]
    for (j, f) in ((1, m.g), (2, m.h)), (t, v) in zip(PRODUCT_TERMS[j], f)
        push!(rows, (j, t, 0, v))
    end
    return rows
end

"""
    model_nparams(m)

The number of free parameters of the model `m` (a Gaussian curve: s, K, μ, T or Tₗ and Tᵣ, and
K₂, μ₂, T₂ with the second Gaussian, and per Fourier term a, ω, ϕ; a second Gaussian shared by
both curves, the same μ₂ and T₂, counts its position and width once).
"""
model_nparams(m::CondModel) = sum(length, m.coefs)
model_nparams(m::ProductCondModel) = sum(length, m.coefs) + 6
function model_nparams(m::CurveCondModel)
    g₁, g₂ = m.curves
    shared = g₁.K₂ != 0 && g₂.K₂ != 0 && g₁.μ₂ == g₂.μ₂ && g₁.T₂ == g₂.T₂
    return sum(4 + (g.Tₗ != g.Tᵣ) + 3(g.K₂ != 0) + 3length(g.a) for g in m.curves) - 2shared
end

"""
    bin_rows(b)

The bins of a [`BinnedFits`](@ref) as rows `(i, centre, lo, hi, count, par1, par2, loglik)`.
"""
bin_rows(b::BinnedFits) = [(i, b.centres[i], b.lo[i], b.hi[i], b.counts[i], b.params[i, 1],
                            b.params[i, 2], b.loglik[i]) for i in eachindex(b.centres)]

"""
    model_record(m)

What `add_cond_model` stores of the model `m`, as plain values: `family` (bare type name),
`kind`, `parametrisation`, `fit` ([`fit_method`](@ref)), `binning`, `range`, and the rows
`coefs` ([`coef_rows`](@ref)) and `bins` ([`bin_rows`](@ref)).
"""
model_record(m::AbstractCondModel) = (family = string(nameof(m.family)), kind = model_kind(m),
                                      parametrisation = string(parametrisation(m)),
                                      fit = string(fit_method(m)),
                                      binning = string(m.bins.binning), range = m.range,
                                      coefs = coef_rows(m), bins = bin_rows(m.bins))
parametrisation(m::CondModel) = m.parametrisation
parametrisation(::CurveCondModel) = :natural
parametrisation(::ProductCondModel) = :mean_shape

"""
    fit_method(m)

How the curves of the model `m` were fitted: `:binned` (through the bin fits) or `:direct`
(by maximum likelihood on all samples).
"""
fit_method(::CondModel) = :binned
fit_method(m::CurveCondModel) = m.fit
fit_method(::ProductCondModel) = :direct

"""
    model_from_rows(kind, family, binning, range, coefs, bins; parametrisation = "natural",
                    fit = "binned")

Rebuild a model from its stored rows: `kind` `"poly"`, `"curves"` or `"product"`, `family` a
type or its name, `binning` the binning of its bins, `range` the fitted range (of x₁), `coefs`
rows as [`coef_rows`](@ref) gives them (any order), `bins` rows as [`bin_rows`](@ref) gives
them, `parametrisation` of a `"poly"` model (`"natural"` or `"mean_shape"`), `fit` of a
`"curves"` model (`"binned"` or `"direct"`).
"""
function model_from_rows(kind::AbstractString, family, binning, range, coefs, bins;
                         parametrisation = "natural", fit = "binned")
    F = family isa Type ? family : family_type(family)
    bs = sort(collect(bins), by = r -> r[1])
    b = BinnedFits(F, Symbol(binning), [Float64(r[2]) for r in bs], [Float64(r[3]) for r in bs],
                   [Float64(r[4]) for r in bs], [Int(r[5]) for r in bs],
                   [Float64(r[c]) for r in bs, c in 6:7], [Float64(r[8]) for r in bs])
    rg = (Float64(range[1]), Float64(range[2]))
    val(j, t, k) = only(Float64(r[4]) for r in coefs if r[1] == j && r[2] == t && r[3] == k)
    terms(j, t) = [Float64(r[4]) for r in sort([r for r in coefs if r[1] == j && r[2] == t], by = r -> r[3])]
    if kind == "poly"
        c = (terms(1, "c"), terms(2, "c"))
        return CondModel(F, (length(c[1]) - 1, length(c[2]) - 1), c, rg, b, Symbol(parametrisation))
    elseif kind == "curves"
        g = ntuple(j -> GaussFourier((val(j, t, 0) for t in GF_SCALARS)..., terms(j, "a"),
                                     terms(j, "omega"), terms(j, "phi")), 2)
        return CurveCondModel(F, g, rg, b, Symbol(fit))
    elseif kind == "product"
        c = (terms(1, "c"), terms(2, "c"))
        f(j) = Tuple(val(j, t, 0) for t in PRODUCT_TERMS[j])
        return ProductCondModel(F, (length(c[1]) - 1, length(c[2]) - 1), c, f(1), f(2), rg, b)
    end
    throw(ArgumentError("kind must be \"poly\", \"curves\" or \"product\""))
end
