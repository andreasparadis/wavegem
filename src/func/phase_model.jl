# Phase model of the GEEs (methodology.md §5.10): the phase ϕₙ of a GEE against u, the distance
# of its centre from the crest of the elevation in periods, u = (tᶜ − tₗ)/Tₚ (tₗ the crest lag,
# `DHGModel.crest_lag`), unwrapped. ϕₙ follows the phase of one carrier through the crest,
# c − 2πΩu, with Ω = Ω₋ before the crest (u < 0) and Ω₊ after it, scattered about it by a von
# Mises distribution whose concentration falls with the distance, κ(|u|) = κ₀/(1 + (|u|/L)^p)
# (the same κ on both sides, or one per side). Close to the crest the groups are locked to the
# phase of the crest; far from it their phases are close to uniform. Replaces −π erf(e·wrap(u))
# of §5.9 (2026-12-15). `fit_phase_model` fits it by maximum likelihood; `phase_mean`,
# `phase_kappa`, `phase_halfwidth` (its 10–90 % band), `phase_logpdf`, `phase_samp` evaluate it, in DHGModel and DHGenerator alike;
# `phase_rows` and `phase_from_rows` convert it to and from the rows of `DHGModel.db`
# (`add_phase_model`, `read_dhg_model`); `phase_coherence` compares it with data by bands of |u|.
# No globals, files or figures.
#
# Needs `Statistics`, `Distributions`, `Optim` and `SpecialFunctions` in the including module.

"""
    PhaseModel

The phase model ϕₙ | u ~ VonMises(c − 2πΩ±u, κ(|u|)), u the distance from the crest in periods:
`c` [rad], `Ω` = (Ω₋, Ω₊) the slopes before and after the crest (in units of 2π per period), `κ`
= ((κ₀, L, p) before, (κ₀, L, p) after), κ(d) = κ₀/(1 + (d/L)^p); whether the slopes and the
concentrations were fitted per side (`split_Ω`, `split_κ`; otherwise the two sides are equal);
the log-likelihood `loglik` of the fit on its `n` GEEs.
"""
struct PhaseModel
    c::Float64
    Ω::NTuple{2, Float64}
    κ::NTuple{2, NTuple{3, Float64}}
    split_Ω::Bool
    split_κ::Bool
    loglik::Float64
    n::Int
end

"""
    nparams(m::PhaseModel)

The number of fitted parameters: c, one or two slopes, three or six of the concentration.
"""
nparams(m::PhaseModel) = 1 + (m.split_Ω ? 2 : 1) + (m.split_κ ? 6 : 3)

# Angle wrapped into (−π, π]
wrap_angle(x::Real) = rem2pi(Float64(x), RoundNearest)
# log I₀(κ), stable for large κ
log_besseli0(κ::Real) = log(besselix(0, κ)) + κ
# Mean resultant length of a von Mises distribution, A(κ) = I₁(κ)/I₀(κ)
vm_resultant(κ::Real) = besselix(1, κ) / besselix(0, κ)

side(u::Real) = u < 0 ? 1 : 2
κ_curve(d::Real, (κ₀, L, p)) = κ₀ / (1 + (d / L)^p)

"""
    phase_mean(m, u), phase_kappa(m, u)

The mean phase c − 2πΩ±u (wrapped into (−π, π]) and the concentration κ(|u|) of the model `m`
at the distance `u` from the crest [periods].
"""
phase_mean(m::PhaseModel, u::Real) = wrap_angle(m.c - 2π * m.Ω[side(u)] * u)
phase_kappa(m::PhaseModel, u::Real) = κ_curve(abs(u), m.κ[side(u)])

"""
    phase_halfwidth(m, u; p = 0.8)

The half-width w [rad] of the central interval of probability `p` of ϕₙ about the mean phase of
the model `m` at the distance `u` from the crest [periods]: P(|ϕₙ − phase_mean(m, u)| ≤ w) = p
under the von Mises of concentration κ(|u|), by bisection on its cdf (`Distributions` has no
quantile of the von Mises). w tends to pπ as κ → 0. For the band of the model in figures.
"""
function phase_halfwidth(m::PhaseModel, u::Real; p::Real = 0.8)
    0 < p < 1 || throw(ArgumentError("p = $p must lie in (0, 1)"))
    d = VonMises(0.0, phase_kappa(m, u))
    lo, hi = 0.0, Float64(π)
    for _ in 1:60
        w = (lo + hi)/2
        2cdf(d, w) - 1 < p ? (lo = w) : (hi = w)
    end
    return (lo + hi)/2
end

"""
    phase_logpdf(m, u, ϕ)

The log-density of the phase ϕ at the distance u from the crest under the model `m`.
"""
function phase_logpdf(m::PhaseModel, u::Real, ϕ::Real)
    κ = phase_kappa(m, u)
    return κ * cos(ϕ - phase_mean(m, u)) - log(2π) - log_besseli0(κ)
end

"""
    phase_samp(m, u; rng = Random.default_rng())

One phase per distance in `u` from the model `m`, in (−π, π]: the mean phase plus a von Mises
draw of concentration κ(|u|) (uniform where κ < 1e-8).
"""
function phase_samp(m::PhaseModel, u::AbstractVector{<:Real}; rng = Random.default_rng())
    return map(u) do uᵢ
        κ = phase_kappa(m, uᵢ)
        ε = κ < 1e-8 ? rand(rng, Uniform(-π, π)) : rand(rng, VonMises(0.0, κ))
        wrap_angle(phase_mean(m, uᵢ) + ε)
    end
end

"""
    fit_phase_model(u, ϕ; split_Ω = true, split_κ = false)

Fit the [`PhaseModel`](@ref) to the phases `ϕ` [rad] at the distances `u` from the crest
[periods] by maximum likelihood (Nelder–Mead on c, the slopes, and the logarithms of κ₀, L, p,
restarted once from the optimum). `split_Ω`: one slope before and one after the crest (the
default; on the pooled P1 data of 2026-12-15 the split raised the log-likelihood by 110 for
one parameter); `split_κ`: one concentration curve per side (AIC lower by 14, BIC higher by 4:
an option).
"""
function fit_phase_model(u::AbstractVector{<:Real}, ϕ::AbstractVector{<:Real};
                         split_Ω::Bool = true, split_κ::Bool = false)
    n = length(u)
    n == length(ϕ) || throw(ArgumentError("u and ϕ differ in length"))
    all(isfinite, u) && all(isfinite, ϕ) || throw(ArgumentError("non-finite values"))
    us, ϕs = collect(Float64, u), collect(Float64, ϕ)
    before = us .< 0
    d = abs.(us)
    nΩ = split_Ω ? 2 : 1
    function unpack(θ)
        Ω = split_Ω ? (θ[2], θ[3]) : (θ[2], θ[2])
        k₁ = Tuple(exp.(θ[nΩ+2:nΩ+4]))
        k₂ = split_κ ? Tuple(exp.(θ[nΩ+5:nΩ+7])) : k₁
        return θ[1], Ω, (k₁, k₂)
    end
    function nll(θ)
        c, Ω, K = unpack(θ)
        s = 0.0
        @inbounds for i in 1:n
            j = before[i] ? 1 : 2
            κ = κ_curve(d[i], K[j])
            s += κ * cos(ϕs[i] - c + 2π * Ω[j] * us[i]) - log_besseli0(κ)
        end
        return -(s - n * log(2π))
    end
    c₀ = angle(mean(exp.(im .* (ϕs .+ 2π .* us))))
    k₀ = log.([30.0, 0.5, 2.0])
    θ₀ = [c₀; ones(nΩ); k₀; split_κ ? k₀ : Float64[]]
    opts = Optim.Options(iterations = 100_000, g_tol = 1e-10)
    res = Optim.optimize(nll, θ₀, Optim.NelderMead(), opts)
    res = Optim.optimize(nll, Optim.minimizer(res), Optim.NelderMead(), opts)
    c, Ω, K = unpack(Optim.minimizer(res))
    return PhaseModel(wrap_angle(c), Ω, K, split_Ω, split_κ, -Optim.minimum(res), n)
end

"""
    phase_coherence(m, u, ϕ; edges = [0, 0.25, 0.5, 1, 1.5, 2, 3, 4, 6, 8, Inf])

The phases against the model by bands of |u| (`edges`, periods), before and after the crest:
per band and side the number of GEEs `n`, the mean resultant length `R_data` of the residuals
ϕ − (c − 2πΩ±u) (1: all on the model's mean, ≈ √(π/4n) for uniform phases) and their mean
angle `angle_data`, and the model's mean resultant length `R_model` (the mean of A(κ(|u|))
over the band's GEEs). Bands without GEEs are left out. Returns a vector of named tuples
`(side, lo, hi, n, R_data, angle_data, R_model)`, `side` `"before"` or `"after"`.
"""
function phase_coherence(m::PhaseModel, u::AbstractVector{<:Real}, ϕ::AbstractVector{<:Real};
                         edges = [0, 0.25, 0.5, 1, 1.5, 2, 3, 4, 6, 8, Inf])
    rows = NamedTuple{(:side, :lo, :hi, :n, :R_data, :angle_data, :R_model),
                      Tuple{String, Float64, Float64, Int, Float64, Float64, Float64}}[]
    r = [wrap_angle(ϕ[i] - phase_mean(m, u[i])) for i in eachindex(u)]
    for (j, nm) in ((1, "before"), (2, "after"))
        for b in 1:length(edges)-1
            s = [side(u[i]) == j && edges[b] ≤ abs(u[i]) < edges[b+1] for i in eachindex(u)]
            any(s) || continue
            z = mean(exp.(im .* r[s]))
            push!(rows, (side = nm, lo = Float64(edges[b]), hi = Float64(edges[b+1]), n = count(s),
                         R_data = abs(z), angle_data = angle(z),
                         R_model = mean(vm_resultant.(phase_kappa.(Ref(m), u[s])))))
        end
    end
    return rows
end

const PHASE_PARAMS = ("c", "Omega_before", "Omega_after", "kappa0_before", "L_before", "p_before",
                      "kappa0_after", "L_after", "p_after", "split_Omega", "split_kappa", "loglik", "n")

"""
    phase_rows(m)

The model `m` as `(param, value)` rows, the names of `PHASE_PARAMS` (`split_Omega`,
`split_kappa` as 0 or 1).
"""
phase_rows(m::PhaseModel) = collect(zip(PHASE_PARAMS,
    (m.c, m.Ω[1], m.Ω[2], m.κ[1]..., m.κ[2]..., Float64(m.split_Ω), Float64(m.split_κ), m.loglik, Float64(m.n))))

"""
    phase_from_rows(rows)

Rebuild a [`PhaseModel`](@ref) from `(param, value)` rows as [`phase_rows`](@ref) gives them (any
order).
"""
function phase_from_rows(rows)
    v = Dict(String(r[1]) => Float64(r[2]) for r in rows)
    missing_p = [p for p in PHASE_PARAMS if !haskey(v, p)]
    isempty(missing_p) || throw(ArgumentError("phase model rows lack $(join(missing_p, ", "))"))
    return PhaseModel(v["c"], (v["Omega_before"], v["Omega_after"]),
                      ((v["kappa0_before"], v["L_before"], v["p_before"]),
                       (v["kappa0_after"], v["L_after"], v["p_after"])),
                      v["split_Omega"] != 0, v["split_kappa"] != 0, v["loglik"], round(Int, v["n"]))
end
