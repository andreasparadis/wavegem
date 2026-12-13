# peak_dist.jl
# Distributions of the response peaks over the rms threshold (BatchPostOFast): the Rayleigh
# exceedance, used for pitch and heave (`peak_fit` in func/cet.jl).
# Needs `using Distributions` in the including script (the type extends its methods).

"""
    RayleighExceedance(ℓ, σ)

Distribution of the normalised peaks over the threshold, y = (x − μ)/ref − 1 ≥ 0, when the
peaks x of the response follow a Rayleigh distribution with location ℓ and scale σ above the
threshold (all in the units of y; the threshold is y = 0, ℓ ≤ 0):

S(y) = exp(−((y − ℓ)² − ℓ²)/(2σ²)),   f(y) = (y − ℓ)/σ² · S(y),   y ≥ 0.

ℓ = 0 is a Rayleigh starting at the threshold (density 0 there); ℓ → −∞ tends to an
exponential. Unlike `Distributions.Rayleigh`, the density at the threshold is free, as the
peaks over rms require. Quantile: ℓ + √(ℓ² − 2σ² ln(1 − p)). Fit with `fit(RayleighExceedance,
y)` (maximum likelihood, [`fit_mle`](@ref)). The Gaussian-type tail is that of the peaks of
a narrow-band process; ℓ and σ are fitted, not taken from the process (docs/plan.md, step F).
"""
struct RayleighExceedance{T<:Real} <: ContinuousUnivariateDistribution
    ℓ::T
    σ::T
    function RayleighExceedance{T}(ℓ::T, σ::T) where {T<:Real}
        ℓ ≤ 0 || throw(ArgumentError("RayleighExceedance: location ℓ = $(ℓ) must be ≤ 0 (the threshold is y = 0)"))
        σ > 0 || throw(ArgumentError("RayleighExceedance: scale σ = $(σ) must be > 0"))
        return new{T}(ℓ, σ)
    end
end
RayleighExceedance(ℓ::Real, σ::Real) = RayleighExceedance{Float64}(Float64(ℓ), Float64(σ))

Distributions.params(d::RayleighExceedance) = (d.ℓ, d.σ)
Distributions.minimum(::RayleighExceedance) = 0.0
Distributions.maximum(::RayleighExceedance) = Inf
Distributions.insupport(::RayleighExceedance, y::Real) = y ≥ 0

# exponent of S: −((y − ℓ)² − ℓ²)/(2σ²) = −y(y − 2ℓ)/(2σ²)
_re_logS(d::RayleighExceedance, y::Real) = -y * (y - 2d.ℓ) / (2d.σ^2)

Distributions.logccdf(d::RayleighExceedance, y::Real) = y ≤ 0 ? 0.0 : _re_logS(d, y)
Distributions.ccdf(d::RayleighExceedance, y::Real) = exp(logccdf(d, y))
Distributions.cdf(d::RayleighExceedance, y::Real) = y ≤ 0 ? 0.0 : -expm1(_re_logS(d, y))
Distributions.logpdf(d::RayleighExceedance, y::Real) =
    y < 0 ? -Inf : log(y - d.ℓ) - 2log(d.σ) + _re_logS(d, y)
Distributions.pdf(d::RayleighExceedance, y::Real) = exp(logpdf(d, y))
Distributions.quantile(d::RayleighExceedance, p::Real) =
    (0 ≤ p ≤ 1) ? d.ℓ + sqrt(d.ℓ^2 - 2d.σ^2 * log1p(-p)) : throw(DomainError(p, "p must be in [0, 1]"))

# Moments: E[Y] = ∫S = σ√(2π)·exp(ℓ²/2σ²)·Φ̄(−ℓ/σ) (log form, no overflow as ℓ → −∞);
# E[Y²] = 2∫y S = 2(σ² + ℓ E[Y])
function Distributions.mean(d::RayleighExceedance)
    return d.σ * sqrt(2π) * exp(d.ℓ^2 / (2d.σ^2) + logccdf(Normal(), -d.ℓ / d.σ))
end
function Distributions.var(d::RayleighExceedance)
    m = mean(d)
    return 2(d.σ^2 + d.ℓ * m) - m^2
end

"""
    fit_mle(RayleighExceedance, y)

Maximum-likelihood fit to the normalised peaks `y` (all ≥ 0). For a given ℓ the scale is
closed-form, σ² = Σ y(y − 2ℓ)/(2n), so only ℓ ≤ 0 is searched: ℓ = −ȳ·eᵇ over b ∈ [−12, 8]
(a grid, then golden-section refinement around its best point).
"""
function Distributions.fit_mle(::Type{<:RayleighExceedance}, y::AbstractArray{<:Real})
    isempty(y) && throw(ArgumentError("RayleighExceedance: no data"))
    all(≥(0), y) || throw(ArgumentError("RayleighExceedance: the data must be ≥ 0 (peaks over the threshold)"))
    n = length(y)
    ȳ = sum(y) / n
    ȳ > 0 || throw(ArgumentError("RayleighExceedance: all data are 0"))
    σ²(ℓ) = sum(v -> v * (v - 2ℓ), y) / (2n)
    # profile log-likelihood: Σ log(y − ℓ) − n log σ² − n
    prof(b) = (ℓ = -ȳ * exp(b); s2 = σ²(ℓ); sum(v -> log(v - ℓ), y) - n * log(s2) - n)
    bs = range(-12.0, 8.0; length = 81)
    i = argmax(prof.(bs))
    lo, hi = bs[max(i - 1, 1)], bs[min(i + 1, length(bs))]
    φ = (√5 - 1) / 2
    for _ in 1:100
        b1, b2 = hi - φ * (hi - lo), lo + φ * (hi - lo)
        prof(b1) ≥ prof(b2) ? (hi = b2) : (lo = b1)
    end
    ℓ = -ȳ * exp((lo + hi) / 2)
    return RayleighExceedance(ℓ, sqrt(σ²(ℓ)))
end
