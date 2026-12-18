module StatsERGEEs
# Marginal distributions of the clean datasets (CleanDatasets.jl) of one case or of the pool of
# the calibration cases. Load once with `include("StatsERGEEs.jl")` and call
# `StatsERGEEs.stats_dataset` per dataset; the batch driver is BatchStatsERGEEs.jl, which reads
# the CleanDsets databases and writes the ERGEEsStats databases. The module reads no globals,
# files or databases: the caller passes the datasets and the interval floors.
#
# Fits of one dataset (rows of ERGEEsStats_<case>.db / ERGEEsStats.db):
# - GEV (`GEV_Distros`): the normalised peak tension F̅ⁱ (`Fi_moor`), A̅ and max A̅ of the events;
# - GPD (`GPD_Distros`, since 2026-12-18; per case, given the threshold `Fthr`): F̅ⁱ over its
#   threshold, the long-run reference of the tail (methodology.md §5.3); the quantiles of the F̅ⁱ
#   fit (`Fmoor_quants`: the GPD's, the GEV's for the pool);
# - Student-t (`TDist`): t̅ᶜ_d; for the pool also t̅ᶜ_d of the dominant GEE of each event, the one
#   closest to the response peak, within the 1.5·IQR fences (`tcd_dom`, methodology.md §5.14;
#   fitted in FitDHGModel.jl to the largest GEE, n = 1, until 2026-12-16);
# - one family per variable (`distributions`), by maximum likelihood: the GEE variables
#   (A̅ Weibull, T̅ and T̅_d InverseGaussian, t̅ᶜ and t̅ᶜ_d Normal, Ωₙ Gamma, ϕₙ Uniform), the
#   event variables (Ω LogNormal, ϕ̃ Beta on (ϕ̃ + π)/2π, ΔT̅ₑᵥ Gamma, N̅ and max A̅ Normal), and
#   the intervals: Δt̅ᶜ and Δt̅ᶜ_d Weibull above their floors (the shift: the shortest interval
#   the peak detection allows, MinPeakDist over Tₚ or T₀ᵖ); the low regime of Δt̅ᶜ_d Uniform
#   (`Dtcd_1`) and its high regime Weibull above floor(min, 3) (`Dtcd_2`), the regimes of the
#   2-component Gaussian mixture (`gmm_cluster`, the sets without the ambiguous band); and,
#   for comparison with the mixture (docs/methodology.md §4.2), Δt̅ᶜ_d Gamma and LogNormal above
#   its floor (`Dtcd_gamma`, `Dtcd_lognormal`); when given (`s_pairs`), the scale of the
#   intervals s = Δt̅ᶜ_d/(T̅_d,i + T̅_d,i+1), Gamma above 1/√2 (`s`; methodology.md §5.15, since
#   2026-12-17), the generator's interval;
# - the mixture itself (`mixtures`): weights, means, stds, boundary, log-likelihood, AIC, BIC;
# - pass 1, when given (`rp1`): the wave metrics of the 1st-pass reconstructions (ReFoGWs_P1)
#   of the kept events, `<metric>_rp1`, one family each (`RP1_FITS`; E̅ a GEV in `GEV_Distros`,
#   the others in `distributions`), unfenced (methodology.md §5.15, idea 1; since 2026-12-17).
# Each variable is fitted within its own 1.5·IQR fences, applied once to the sample of the
# dataset (`fences`: the fences and the values kept), every fit of a variable on the same values;
# not F̅ⁱ, whose GPD is the long-run reference of the tail (methodology.md §5.2, §5.3), nor the variables
# fenced upstream (`prefenced`: T̅_d, t̅ᶜ_d, Ωₙ, fenced per case in CleanDatasets.jl, so that they
# are fenced once). Until 2026-12-16 only tcd_dom was fenced here; on 2026-12-16 every variable
# but F̅ⁱ (CleanDatasets did not fence the GEEs that day).
# Until 2026-12-15 StatsERGEEs.jl was a script of one case or of the pool (`wtot`); the two
# branches split the mixture differently (hard assignment against the sets without the
# ambiguous band) and shifted the intervals differently (none per case, floor(min, 3) pooled),
# and it also computed a correlation, joint PDFs and an envelope interpolation that nothing
# used. The figures: `stats_figures`, GR or PGFPlotsX by the backend active when it is called.

using Plots, StatsPlots, LaTeXStrings, DataFrames
using LinearAlgebra, Statistics, StatsBase, Distributions, Optim, HypothesisTests
using GaussianMixtures
import ColorSchemes.darkrainbow

# stat_process.jl reads `cb`
const cb = darkrainbow
include("func/stat_process.jl")

gr()
default(size = (630, 540), titlefontsize = 11, guidefontsize = 11, tickfontsize = 10,
        legendfontsize = 9, fontfamily = "Computer Modern")

export stats_dataset, stats_figures, fit_figure, dominant_tcd, iqr_fences, pair_s, S_FLOOR,
       GEE_FITS, CWE_FITS, RP1_FITS, LABELS

#############################################################################################
# Variables and families
"""
    GEE_FITS, CWE_FITS

The family fitted to each column of the GEE dataset (`A, T, Td, tc, tcd, Om_n, phi_n`) and of
the event dataset (`Om, phi_tld, DTev, N, maxA`), in the column order of `read_clean_dbs`.
"""
const GEE_FITS = (("A", Weibull), ("T", InverseGaussian), ("Td", InverseGaussian),
                  ("tc", Normal), ("tcd", Normal), ("Om_n", Gamma), ("phi_n", Uniform))
const CWE_FITS = (("Om", LogNormal), ("phi_tld", Beta), ("DTev", Gamma), ("N", Normal), ("maxA", Normal))

"""
    RP1_FITS

The family fitted to each wave metric of the 1st-pass reconstructions (ReFoGWs_P1) of the kept
events (`HyperGroupsResponse.WAVE_METRICS` but s_min), stored as `<metric>_rp1`: E̅ (`E_nrm`) a
GEV (`GEV_Distros`; its fitted ξ is about 0, the Gumbel), Sₘₐₓ, H₁/₃/Hₛ and Gₘₐₓ a LogNormal,
Hmax/Hₛ and GF_siweh a Gamma. The best of each in the pooled comparison of methodology.md
§5.15, idea 1 (2026-12-17); s_min is not fitted (no family describes its resolution floor).
"""
const RP1_FITS = (("E_nrm", GeneralizedExtremeValue), ("Smax", LogNormal), ("Hmax_nrm", Gamma),
                  ("H13_nrm", LogNormal), ("GF_siweh", Gamma), ("Gmax", LogNormal))

"""
    LABELS

LaTeX label of each variable, for the figures.
"""
const LABELS = Dict(
    "Fi_moor" => raw"\overline{F}^i_{moor}", "A" => raw"\overline{A}", "T" => raw"\overline{T}",
    "Td" => raw"\overline{T}_d", "tc" => raw"\overline{t}^c", "tcd" => raw"\overline{t}^c_d",
    "Om_n" => raw"\Omega_n", "phi_n" => raw"\phi_n", "Om" => raw"\Omega",
    "phi_tld" => raw"(\tilde{\phi} + \pi)/2\pi", "DTev" => raw"\overline{\Delta T}_{ev}",
    "N" => raw"\overline{N}", "maxA" => raw"\overline{A}_{max}", "Dtc" => raw"\overline{\Delta t}^c",
    "Dtcd" => raw"\overline{\Delta t}^c_d", "Dtcd_1" => raw"\overline{\Delta t}^c_{d,1}",
    "Dtcd_2" => raw"\overline{\Delta t}^c_{d,2}", "Dtcd_gamma" => raw"\overline{\Delta t}^c_d",
    "Dtcd_lognormal" => raw"\overline{\Delta t}^c_d", "tcd_dom" => raw"\overline{t}^c_{d,dom}",
    "E_nrm_rp1" => raw"\overline{E}^{P1}", "Smax_rp1" => raw"S_{max}^{P1}",
    "Hmax_nrm_rp1" => raw"\overline{H}_{max}^{P1}", "H13_nrm_rp1" => raw"\overline{H}_{1/3}^{P1}",
    "GF_siweh_rp1" => raw"GF^{P1}_{siweh}", "Gmax_rp1" => raw"G_{max}^{P1}", "s" => raw"s")

"""
    S_FLOOR

The lower fence and the shift of the fit of s, 1/√2: two GEEs of equal width T̅ closer than
√2·T̅ (s ≤ 1/√2) have one envelope maximum, so ERGEEs cannot have told them apart
(`gee_pair_resolved` of DHGFunctions.jl; methodology.md §5.15).
"""
const S_FLOOR = 1 / √2

#############################################################################################
# Fits
# A sample above its shift: every value must lie strictly above it (a value at the shift is
# 0 after shifting, where Weibull, Gamma and LogNormal have no likelihood)
function above(x::AbstractVector{<:Real}, s::Real, name)
    m = minimum(x)
    m > s || error("$name: smallest value $m is not above the shift $s (interval floor)")
    return x .- s
end

"""
    dominant_tcd(keys, tcd)

t̅ᶜ_d of the dominant GEE of each event: the GEE whose centre is closest to the response peak
(t = 0), on either side (methodology.md §5.14). `keys` identify the event of each GEE (any
values that compare equal within an event, e.g. `(case_id, run_id, local_id)`), `tcd` their
centres. One value per event, in the order of the sorted keys.
"""
function dominant_tcd(keys::AbstractVector, tcd::AbstractVector{<:Real})
    length(keys) == length(tcd) || error("$(length(keys)) keys, $(length(tcd)) centres")
    best = Dict{eltype(keys), Float64}()
    for (k, t) ∈ zip(keys, tcd)
        (!haskey(best, k) || abs(t) < abs(best[k])) && (best[k] = Float64(t))
    end
    return [best[k] for k ∈ sort!(collect(Base.keys(best)))]
end

"""
    pair_s(keys, tcd, Td, kept)

s = (t̅ᶜ_d,i+1 − t̅ᶜ_d,i)/(T̅_d,i + T̅_d,i+1) of each pair of GEEs adjacent in time within an
event, both kept (methodology.md §5.15): the interval of the pair over the sum of its widths.
`keys` identify the event of each GEE (e.g. `(case_id, run_id, local_id)`), `tcd`, `Td` and
`kept` (`Bool` or 0/1) are per GEE; give all the GEEs of the events, the fenced ones
(`kept` false) among them, so that a pair is formed only by GEEs adjacent in time: two kept GEEs
with a fenced one between them are not a pair (pairing the kept GEEs alone made false pairs,
§5.15, the correction of 2026-12-17). The pairs in the order of the sorted keys, then of time.
"""
function pair_s(keys::AbstractVector, tcd::AbstractVector{<:Real}, Td::AbstractVector{<:Real},
                kept::AbstractVector)
    n = length(keys)
    length(tcd) == length(Td) == length(kept) == n || error("keys, tcd, Td and kept differ in length")
    groups = Dict{eltype(keys), Vector{Int}}()
    for (i, k) ∈ enumerate(keys)
        push!(get!(groups, k, Int[]), i)
    end
    s = Float64[]
    for k ∈ sort!(collect(Base.keys(groups)))
        i = groups[k][sortperm(tcd[groups[k]])]
        for j ∈ 1:length(i)-1
            Bool(kept[i[j]]) && Bool(kept[i[j+1]]) || continue
            push!(s, (tcd[i[j+1]] - tcd[i[j]]) / (Td[i[j]] + Td[i[j+1]]))
        end
    end
    return s
end

"""
    iqr_fences(x; k = 1.5)

The fences `(q₁ − k·IQR, q₃ + k·IQR)` of the sample `x` (applied once); `(-Inf, Inf)` for fewer
than 4 values.
"""
function iqr_fences(x::AbstractVector{<:Real}; k::Real = 1.5)
    length(x) < 4 && return (-Inf, Inf)
    q₁, q₃ = quantile(x, [0.25, 0.75])
    return (q₁ - k * (q₃ - q₁), q₃ + k * (q₃ - q₁))
end

"""
    stats_dataset(gee, cwe, dt, Fi; dtc_floor, dtcd_floor, tdist_init = nothing,
                  tcd_dom = nothing, iqr_k = 1.5, prefenced = (), rp1 = nothing, s_pairs = nothing,
                  Fthr = nothing, nbins = 2^9, digits = 3)

The fits of one clean dataset (a case, or the pool of the calibration cases), as
`read_clean_dbs` returns it: `gee` (columns `A, T, Td, tc, tcd, Om_n, phi_n`), `cwe` (`Om,
phi_tld, DTev, N, max_A`), `dt` (`Dtc, Dtcd`) and `Fi`, the normalised peak tension of the
events: in `BatchStatsERGEEs` of all CWEs (`read_cwe_peaks`), while the other datasets are the
kept rows. `Fthr`: the threshold of the CWE peaks of the case, F̅ⁱ₉₉ₜₕ (the 99th percentile of
the peaks of the long runs, normalised as `Fi`), or `nothing` (the pool, whose cases have
different thresholds): when given, `Fi` is fitted with a generalised Pareto over `Fthr`
([`GPD_fit`](@ref)), the long-run reference of the tail (methodology.md §5.3, 2026-12-18: the
CWEs are peaks over the threshold, which a GEV fits badly), and `quantiles` are the GPD's; the
GEV of F̅ⁱ is fitted either way (`GEV_Distros` unchanged). `dtc_floor` and `dtcd_floor` are the shortest intervals the peak detection allows, in
units of Tₚ and T₀ᵖ (MinPeakDist/Tₚ, MinPeakDist/T₀ᵖ; for a pool, the smallest of its cases):
the shifts of the interval fits. Every variable but F̅ⁱ is fitted within its fences
([`iqr_fences`](@ref), factor `iqr_k`, applied once to the sample of the dataset; `nothing`: no
fences), all the fits of a variable on the same values (the GEV and the Weibull of A̅, the
mixture and the families of Δt̅ᶜ_d). `prefenced`: the names of the variables (of `GEE_FITS`,
`CWE_FITS`, `Dtc`, `Dtcd`) already fenced by the caller's data (CleanDatasets: `Td`, `tcd`,
`Om_n`), fitted on all their values, their `fences` row without fences. `tdist_init`: initial (μ, σ, ν) of the Student-t fit of t̅ᶜ_d,
ν ∈ [2, 100] (`nothing`: the median and std of the sample, ν = 10; until 2026-12-15 the fixed
start (0.183, 2.918, 10), from which the old Fminbox fit could stall: `student_fit`). `tcd_dom`:
t̅ᶜ_d of the dominant GEE of each event ([`dominant_tcd`](@ref)), or `nothing`; when given (the
pool), the values within its fences are fitted with a Student-t, ν ∈ [2, 100], the location of the dominant group the generator draws
(methodology.md §5.14). `rp1`: the wave metrics of the 1st-pass reconstructions (ReFoGWs_P1) of
the kept events, a `DataFrame` (or any table indexable by the metric name) with a column per
metric of [`RP1_FITS`](@ref) (`recon_p1_metrics` of func/hgresp_io.jl), or `nothing` (pass 2):
each metric is fitted unfenced, on its finite values, as `<metric>_rp1` (E̅ a GEV, the others a
row of `distributions`), with a `fences` row without fences (methodology.md §5.15, idea 1); an
`ArgumentError` if a metric is missing. `s_pairs`: s of the pairs of adjacent kept GEEs
([`pair_s`](@ref)), or `nothing`: when given, the values above [`S_FLOOR`](@ref) (1/√2) and at
most q₃ + `iqr_k`·IQR of all of them (no upper fence with `iqr_k = nothing`) are fitted with a
Gamma above 1/√2, the row `s` of `distributions` (its `fences` row: `x_lb` 1/√2), the marginal
of the interval of the generator, Δt̅ᶜ_d = s·(T̅_d,i + T̅_d,i+1) (methodology.md §5.15, the author's
decision of 2026-12-17). `digits`: rounding of the `distributions` rows (as
before 2026-12-15; the shifts are not rounded).

Returns a named tuple:
- `distributions`: `(variable, distribution, stats, shift)` for `add_distributions`, `stats`
  the rows of `extract_fit_summary`;
- `gev`, `tdist`: the rows for `add_gev_distr` and `add_TDist` (`tcd`, and `tcd_dom` when
  given); `tdist_sample`: per `tdist` row, `(n, n_all, x_lb, x_ub)`, the values fitted, the
  values given and the fences (`missing` where none), the keywords of `add_TDist`;
- `fences`: per variable fenced, `(variable, k, n, n_all, x_lb, x_ub)`, for `add_fences`
  (`k`, `x_lb`, `x_ub` `missing` without fences);
- `mixtures`: the rows for `add_mixture` (one, `Dtcd`);
- `gpd`: with `Fthr`, one row `(variable = "Fi_moor", u, xi, sigma, p99th, NMSE, AIC, BIC,
  KS_stat, n)` for `add_gpd_distr`; empty without;
- `quantiles`: `(Fi_norm_th, Qth, Fi_norm_emp, Qemp)` of the F̅ⁱ GPD (of the GEV without `Fthr`),
  for `add_gev_quantiles`;
- `fits`: per fit, `(name, variable, x, dist, shift, label)`: the sample, the fitted
  distribution of `x − shift`, for `stats_figures`.
"""
function stats_dataset(gee::AbstractMatrix{<:Real}, cwe::AbstractMatrix{<:Real},
                       dt::AbstractMatrix{<:Real}, Fi::AbstractVector{<:Real};
                       dtc_floor::Real, dtcd_floor::Real, tdist_init = nothing,
                       tcd_dom = nothing, iqr_k::Union{Real, Nothing} = 1.5, prefenced = (),
                       rp1 = nothing, s_pairs = nothing, Fthr = nothing, nbins::Int = 2^9, digits::Int = 3)
    size(gee, 2) == length(GEE_FITS) || error("gee has $(size(gee, 2)) columns, expected $(length(GEE_FITS))")
    known = (first.(GEE_FITS)..., first.(CWE_FITS)..., "Dtc", "Dtcd")
    for v ∈ prefenced
        v ∈ known || throw(ArgumentError("prefenced: unknown variable $v"))
    end
    size(cwe, 2) == length(CWE_FITS) || error("cwe has $(size(cwe, 2)) columns, expected $(length(CWE_FITS))")
    size(dt, 2) == 2 || error("dt has $(size(dt, 2)) columns, expected 2")
    if rp1 !== nothing
        cols = string.(propertynames(rp1))
        for (m, _) ∈ RP1_FITS
            m ∈ cols || throw(ArgumentError("rp1: no metric $m"))
        end
    end
    fits = NamedTuple[]
    fit!(name, var, x, d, s, lab) = push!(fits, (name = name, variable = var, x = collect(Float64, x),
                                                 dist = d, shift = Float64(s), label = lab))

    # The sample of each variable within its fences, once (not those fenced upstream, nor
    # `fenced = false`); a value that is not finite falls outside any fences
    fences = NamedTuple[]
    function clean(var, x; fenced = true)
        x = collect(Float64, x)
        none = !fenced || iqr_k === nothing || var ∈ prefenced
        lb, ub = none ? (-Inf, Inf) : iqr_fences(x; k = iqr_k)
        xs = x[lb .<= x .<= ub]
        fin(v) = isfinite(v) ? v : missing
        push!(fences, (variable = var, k = none ? missing : Float64(iqr_k), n = length(xs),
                       n_all = length(x), x_lb = fin(lb), x_ub = fin(ub)))
        return xs
    end
    ϕ̃ = (cwe[:, 2] .+ π) ./ 2π                 # ϕ̃ ∈ [−π, π] mapped to [0, 1] for the Beta
    X = Dict{String, Vector{Float64}}()
    for (j, (var, _)) ∈ enumerate(GEE_FITS)
        X[var] = clean(var, gee[:, j])
    end
    for (j, (var, _)) ∈ enumerate(CWE_FITS)
        X[var] = clean(var, j == 2 ? ϕ̃ : cwe[:, j])
    end
    X["Dtc"], X["Dtcd"] = clean("Dtc", dt[:, 1]), clean("Dtcd", dt[:, 2])
    fence(var) = only(f for f ∈ fences if f.variable == var)

    # GEV: peak tension (all values), A̅, max A̅
    gev = Tuple{String, Vararg{Float64, 8}}[]
    quantiles = nothing
    for (var, x) ∈ (("Fi_moor", Fi), ("A", X["A"]), ("maxA", X["maxA"]))
        d, ξ, σ, μ, _, _, _, _, _, ccdf, _, _, _, _, m = GEV_fit(Vector{Float64}(x); fplot = false)
        push!(gev, (var, ξ, σ, μ, quantile(d, 0.99), m["NMSE"], m["AIC"], m["BIC"], m["KS_Stat"]))
        var == "Fi_moor" && (quantiles = ccdf)
        fit!("GEV_$var", var, x, d, 0.0, "GEV")
    end

    # GPD: the peak tension over its threshold, the long-run reference of the tail (the CWEs are
    # peaks over F̅ⁱ₉₉ₜₕ; methodology.md §5.3, 2026-12-18); its quantiles replace the GEV's
    gpd = NamedTuple[]
    if Fthr !== nothing
        x = Vector{Float64}(Fi)
        d, ξ, σ, ccdf, m = GPD_fit(x, Fthr)
        push!(gpd, (variable = "Fi_moor", u = Float64(Fthr), xi = ξ, sigma = σ, p99th = quantile(d, 0.99),
                    NMSE = m["NMSE"], AIC = m["AIC"], BIC = m["BIC"], KS_stat = m["KS_Stat"], n = length(x)))
        quantiles = ccdf
        fit!("GPD_Fi_moor", "Fi_moor", x, GeneralizedPareto(0.0, σ, ξ), Float64(Fthr), "GPD")
    end

    # Student-t: t̅ᶜ_d, ν ∈ [2, 100]
    x = X["tcd"]
    θ₀ = tdist_init === nothing ? [median(x), std(x), 10.0] : Float64.(tdist_init)
    θ, d, _, _, _, m = student_fit(x, θ₀, [-Inf, 0.0, 2.0], [Inf, Inf, 100.0]; fplot = false)
    tdist = [("tcd", θ[1], θ[2], θ[3], m["NMSE"], m["AIC"], m["BIC"], m["KS_Stat"])]
    f = fence("tcd")
    tdist_sample = NamedTuple[(n = f.n, n_all = f.n_all, x_lb = f.x_lb, x_ub = f.x_ub)]
    fit!("TDist_tcd", "tcd", x, d, 0.0, "Student-t")

    # Student-t: the location of the dominant group, within its fences, ν ∈ [2, 100]
    if tcd_dom !== nothing
        xd = clean("tcd_dom", tcd_dom)
        θ, d, _, _, _, m = student_fit(xd, [median(xd), std(xd), 10.0], [-Inf, 0.0, 2.0], [Inf, Inf, 100.0];
                                       fplot = false)
        push!(tdist, ("tcd_dom", θ[1], θ[2], θ[3], m["NMSE"], m["AIC"], m["BIC"], m["KS_Stat"]))
        f = fence("tcd_dom")
        push!(tdist_sample, (n = f.n, n_all = f.n_all, x_lb = f.x_lb, x_ub = f.x_ub))
        fit!("TDist_tcd_dom", "tcd_dom", xd, d, 0.0, "Student-t")
    end

    # One family per variable
    vars, dnames, shifts = String[], String[], Float64[]
    rows = Vector{Vector{Float64}}()
    function family!(var, x, D, s)
        xs = s == 0 ? Vector{Float64}(x) : above(Vector{Float64}(x), s, var)
        _, _, d, _, _, m, _, _ = dist_fit(xs, D, nbins; fplot = false)
        # The bare type name, as string_to_distribution reads it (string(D) is module-qualified
        # when Distributions is not loaded in Main)
        push!(vars, var); push!(dnames, string(nameof(D))); push!(shifts, s)
        push!(rows, extract_fit_summary(d, m))
        fit!("fit_$var", var, x, d, s, string(nameof(D)))
    end
    for (var, D) ∈ (GEE_FITS..., CWE_FITS...)
        family!(var, X[var], D, 0.0)
    end

    # Intervals: above their floors; the regimes of the Gaussian mixture of Δt̅ᶜ_d
    Dtc, Dtcd = X["Dtc"], X["Dtcd"]
    family!("Dtc", Dtc, Weibull, Float64(dtc_floor))
    family!("Dtcd", Dtcd, Weibull, Float64(dtcd_floor))
    _, _, ER₁, ER₂, _, _, R₁, R₂, x_crit = gmm_cluster(Dtcd, "Δt̅ᶜ_d", 0)
    _, _, mix, _, _, mm, _, _ = mixture_dist_fit(Dtcd, R₁, R₂, nbins; fplot = false)
    mixtures = [(variable = "Dtcd", w1 = R₁[3], mu1 = R₁[1], sigma1 = R₁[2], w2 = R₂[3], mu2 = R₂[1],
                 sigma2 = R₂[2], x_crit = x_crit, loglik = mm.LogLikelihood, AIC = mm.AIC, BIC = mm.BIC,
                 n = length(Dtcd))]
    fit!("GMM_Dtcd", "Dtcd", Dtcd, mix, 0.0, "Gaussian mixture")
    family!("Dtcd_1", ER₁, Uniform, 0.0)
    s₂ = floor(minimum(ER₂), digits = 3)
    s₂ == minimum(ER₂) && (s₂ -= 1e-3)          # a value at floor(min) would be 0 after the shift
    family!("Dtcd_2", ER₂, Weibull, s₂)
    family!("Dtcd_gamma", Dtcd, Gamma, Float64(dtcd_floor))
    family!("Dtcd_lognormal", Dtcd, LogNormal, Float64(dtcd_floor))

    # s, the interval over the sum of the widths of the pair: Gamma above 1/√2, below the upper
    # fence of all the pairs (the lower fence is the resolution of two equal GEEs, not the IQR's)
    if s_pairs !== nothing
        x = collect(Float64, s_pairs)
        ub = iqr_k === nothing ? Inf : iqr_fences(x; k = iqr_k)[2]
        xs = x[(x .> S_FLOOR) .& (x .<= ub)]
        push!(fences, (variable = "s", k = iqr_k === nothing ? missing : Float64(iqr_k), n = length(xs),
                       n_all = length(x), x_lb = S_FLOOR, x_ub = isfinite(ub) ? ub : missing))
        family!("s", xs, Gamma, S_FLOOR)
    end

    # The wave metrics of the 1st-pass reconstructions of the kept events, unfenced (their tails
    # are what the DHGs are compared with)
    if rp1 !== nothing
        for (m, D) ∈ RP1_FITS
            var = "$(m)_rp1"
            x = clean(var, getproperty(rp1, Symbol(m)); fenced = false)
            if D === GeneralizedExtremeValue
                d, ξ, σ, μ, _, _, _, _, _, _, _, _, _, _, mg = GEV_fit(x; fplot = false)
                push!(gev, (var, ξ, σ, μ, quantile(d, 0.99), mg["NMSE"], mg["AIC"], mg["BIC"], mg["KS_Stat"]))
                fit!("GEV_$var", var, x, d, 0.0, "GEV")
            else
                family!(var, x, D, 0.0)
            end
        end
    end

    stats = round.(reduce(vcat, permutedims.(rows)); digits)
    return (distributions = (variable = vars, distribution = dnames, stats = stats, shift = shifts),
            gev = gev, gpd = gpd, tdist = tdist, tdist_sample = tdist_sample, fences = fences, mixtures = mixtures,
            quantiles = quantiles, fits = fits)
end

#############################################################################################
# Figures
"""
    fit_figure(x, d; shift = 0, var = "", label = "")

Quick-look figure of a fit: the histogram of the sample `x` with the pdf of `shift + d`, the
Q–Q plot (quantiles of `shift + d` at the plotting positions i/(n + 1) against the sorted
sample) and the survival functions (fitted and empirical, log scale). Built with the active
Plots backend; `var` is a key of [`LABELS`](@ref), `label` the name of the fit in the legend.
"""
function fit_figure(x::AbstractVector{<:Real}, d; shift::Real = 0.0, var::AbstractString = "",
                    label::AbstractString = "")
    xl = latexstring(get(LABELS, var, var))
    n = length(x)
    lo, hi = extrema(x)
    xr = range(lo - 0.05(hi - lo), hi + 0.05(hi - lo), length = 256)
    p = (1:n) ./ (n + 1)
    Qemp = sort(x)
    Qfit = quantile.(Ref(d), p) .+ shift

    h = histogram(x, normalize = :pdf, lab = false, palette = [cb[8]; cb[11]; cb[5]], xlab = xl, ylab = "pdf")
    plot!(h, xr, pdf.(Ref(d), xr .- shift), lw = 2, lab = label)
    qq = plot(Qfit, Qemp, lw = 2, lab = false, xlab = "fitted quantile", ylab = "sample quantile",
              palette = [cb[11]; cb[8]])
    plot!(qq, Qfit, Qfit, ls = :dash, lc = :black, lab = false)
    yl = (min(1e-4, 0.5/(n + 1)), 1)
    S = plot(xr, max.(ccdf.(Ref(d), xr .- shift), yl[1]), lw = 2, lab = "fit", yscale = :log10, ylim = yl,
             xlab = xl, ylab = "survival", palette = [cb[11]; cb[8]])
    plot!(S, Qemp, 1 .- p, lw = 2, lab = "sample")
    return plot(h, qq, S, layout = @layout [a; b c])
end

"""
    stats_figures(res)

The figures of the fits of [`stats_dataset`](@ref), `[(name, plot)]`, built with the active
Plots backend (GR for `.svg`, PGFPlotsX for `.tex`).
"""
stats_figures(res) = [(f.name, fit_figure(f.x, f.dist; shift = f.shift, var = f.variable, label = f.label))
                      for f ∈ res.fits]

end # module
