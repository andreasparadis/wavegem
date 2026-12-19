module HyperGroupsResponse
# Post-processing of the OpenFAST responses to sets of input wave trains (hyper-groups): the
# reconstructions of the CWEs (ReFoGWs, ReFoGWs_P1) and the Design Hyper-Groups (DHGs, with or
# without the a-priori energy screening). Shared by the calibration chain
# (PostOFastCalibration.jl) and the validation chain (PostOFastValidation.jl). Load once with
# `include("HyperGroupsResponse.jl")`; the module reads no globals, files or databases: the
# batch scripts read the OpenFAST outputs and the databases and pass them in.
#
# Steps of one case and set:
# 1. `set_responses`: per train (`train_response`) the peak tension and the wave parameters of
#    the nonlinear and 1st-order elevation, normalised by the equivalent JONSWAP of the case
#    (`spectral_parameters`, as Events.jl; the NewWave normalisation was dropped on 2026-12-14).
# 2. `set_stats`: power law of the response on the 1st-order energy, false positives and
#    negatives at the threshold of the long runs, breaking counts, GEV fits of the set (all
#    trains, and post-hoc screened at the threshold).
# 3. `wave_metrics`, `metric_correlations`: the correlations of the wave metrics (with those of
#    the GEEs of each train, `gee_metrics`) with the response.
# 4. `set_figures`, `train_figure`: quick-look figures (GR, built only when asked for).
# `newwave` builds the NewWave of the case once (its response is a reference, not a set).

using Plots, StatsPlots, LaTeXStrings, DataFrames
using DSP, FFTW, BSplineKit, LinearAlgebra, DelimitedFiles
using Statistics, StatsBase, Distributions, Optim, HypothesisTests
import Polynomials: fit as pfit
import ColorSchemes.darkrainbow

# Helpers. wave_theory.jl reads the globals ρ and g (only in the spectral wave power, whose
# normalised value does not depend on them, and in the steepness); stat_process.jl reads `cb`.
const ρ, g = 1025.0, 9.81
const cb = darkrainbow
include("func/text_process.jl");  include("func/signal_processing.jl")
include("func/jonswap.jl");       include("func/wave_theory.jl")
include("func/stat_process.jl")

gr()
default(size = (630, 540), titlefontsize = 11, guidefontsize = 11, tickfontsize = 10,
        legendfontsize = 9, fontfamily = "Computer Modern")

export SET_INFO, set_files, set_keys, train_response, set_responses, newwave, set_stats, long_gev,
       gpd_summary, long_gpd, set_figures, train_figure, WAVE_METRICS, gee_metrics, wave_metrics, metric_correlations

#############################################################################################
# Sets of input wave trains
"""
    SET_INFO

The sets of input wave trains, by the table prefix of `HyperGroupsResp_<case>.db`:
- `folder`: sub-folder of `<FOWT>/HyperGroupsResponse/MaxFair/` with the OpenFAST outputs
  (written there by ofpipe: `ofpipe dhg --set <folder>`, `ofpipe refogw --variant <folder>`);
- `pattern`: their file names, the key in the capture groups;
- `keyed`: `:generated` (keyed by `dhg_id`, the file number: `outD_DHG<n>`) or `:event` (keyed
  by the event, `outD_EV<run_id>_<local_id>_<variant>`);
- `post`: name of the statistics database, `<post>_post.db`.

`dhg` are the DHGs generated without screening, `dhg_e99` those generated with the a-priori
energy screening (E̅₁ ≥ E̅₉₉ₜₕ of the `dhg` power law). `cwe_iso` are the exact CWEs (the
1st-order elevation of the long run, `event.Elev` of `BatchReEvent`), run from rest on the record
and time axis of their reconstructions (`ofpipe cwe`; since 2026-12-19,
`methodology.md` §5.4, §5.16): the benchmark that separates the reconstruction from the start
at rest. Before 2026-12-14 the screened set was
at the top of `V02/postOFAST/MaxFair/` (table `dhg`) and the unscreened one in `NonCondDHGs/`
(table `ncdhg`). Before 2026-12-15 the reconstructions were gathered from the run folders by
`gather_outD`, renumbered `outD_EV<global_id>_<variant>`, with an `EVmap.txt`.
"""
const SET_INFO = Dict(
    "dhg"        => (folder = "DHGs",       pattern = r"^outD_DHG(\d+)$",                 keyed = :generated, post = "DHGs"),
    "dhg_e99"    => (folder = "DHGs_E99",   pattern = r"^outD_DHG(\d+)$",                 keyed = :generated, post = "DHGs_E99"),
    "refogws"    => (folder = "ReFoGWs",    pattern = r"^outD_EV(\d+)_(\d+)_ReFoGWs$",    keyed = :event,     post = "ReFoGWs"),
    "refogws_p1" => (folder = "ReFoGWs_P1", pattern = r"^outD_EV(\d+)_(\d+)_ReFoGWs_P1$", keyed = :event,     post = "ReFoGWs_P1"),
    "cwe_iso"    => (folder = "cwe_iso",    pattern = r"^outD_EV(\d+)_(\d+)_cwe_iso$",    keyed = :event,     post = "CWEs_iso"))

"""
    set_keys(files, set)

The keys of the OpenFAST outputs `files` of `set`, from their names: `(n,)` for the generated
sets (`outD_DHG<n>`), `(run_id, local_id)` for the reconstructions. Returns a vector of tuples.
"""
set_keys(files, set::AbstractString) =
    [Tuple(parse.(Int, match(SET_INFO[set].pattern, basename(f)).captures)) for f ∈ files]

"""
    set_files(dir, set)

The OpenFAST outputs of `set` in `dir`, ordered by their key (`set_keys`). The generated sets
must be numbered 1, 2, …, N without gaps (an error otherwise). Returns a vector of paths.
"""
function set_files(dir::AbstractString, set::AbstractString)
    pat = SET_INFO[set].pattern
    found = [joinpath(dir, f) for f ∈ readdir(dir) if occursin(pat, f)]
    isempty(found) && error("No OpenFAST outputs of set '$set' in $dir")
    k = set_keys(found, set)
    p = sortperm(k)
    found, k = found[p], k[p]
    SET_INFO[set].keyed === :generated && first.(k) != 1:length(k) &&
        error("The outputs of '$set' in $dir are not numbered 1:$(length(k))")
    return found
end

#############################################################################################
# One train
"""
    elev_params(η, t, JP; η¹ = η)

Wave parameters of one elevation record `η` (time `t`), normalised by the equivalent JONSWAP
`JP = (Hₛᴿ, Tₚᴿ, γ, Tᶜᵘᵗ, Tₑ, d, g)` (`spectral_parameters`; `η¹` is the 1st-order part, whose
instantaneous frequency sets the wavenumber of the steepness). Returns a named tuple with
`Hmax_nrm`, `H13_nrm`, `Tp_nrm`, `ess_nrm`, `E_nrm`, `Smax_nrm`, `Cs_nrm`, `P_nrm`, `GF_siweh`
(SIWEH groupiness factor of `η` over the whole record, Bartlett window of length Tₚᴿ, as
`Events.jl` for the CWEs), `wdot` (maximum vertical acceleration [m/s²]), `Smax` (absolute)
and the references `E_JS`, `Smax_JS`, `Cs_JS`.
"""
function elev_params(η::Vector{Float64}, t::Vector{Float64}, JP::Tuple; η¹::Vector{Float64} = η)
    Hmax = max_wave_height(η, t)[3]
    _, acc = derivatives(η, t)
    nrm, ab, js, _ = spectral_parameters(η, t, JP; η¹ = η¹)
    H̅₁₃, T̅ₚ, ϵ̅ₛₛ, E̅, S̅, C̅ₛ, P̅ = nrm
    GF = siweh_groupiness(η, t, JP[2])[1]
    return (Hmax_nrm = Hmax/JP[1], H13_nrm = H̅₁₃, Tp_nrm = T̅ₚ, ess_nrm = ϵ̅ₛₛ, E_nrm = E̅,
            Smax_nrm = S̅, Cs_nrm = C̅ₛ, P_nrm = P̅, GF_siweh = GF, wdot = maximum(acc), Smax = ab[5],
            E_JS = js[4], Smax_JS = js[5], Cs_JS = js[6])
end

"""
    train_response(cont, JP; Fref, resp_col = 8)

Response and wave parameters of one OpenFAST run of an input wave train. `cont` is the output
(`parse_fxw(<outD file>, 5)`: time, surge, heave, pitch, `Wave1Elev`, `Wave1Elev1`, `FAIRTEN1`,
`FAIRTEN2`, …), `JP` the equivalent JONSWAP of the case (see `elev_params`), `Fref` the initial
fairlead tension Fᵢʳᵉᶠ [kN], `resp_col` the column of the response (8 = `FAIRTEN2`; 7 for
FOWT 4). F_max is the maximum of the response over the whole record, wherever it comes: the
input trains build up slowly from rest, so there is no start-up transient to skip, and a peak
from another part of a reconstruction than the rebuilt event counts too (`decisions.md`).

Returns `(nln, lin)`, two named tuples with the response (`t_Fmax`, `F_max`, `Fi_nrm` =
F_max/Fref − 1), the 2nd-order energies `E2m`, `E2p` (difference- and sum-frequency parts of
`Wave1Elev − Wave1Elev1`, split at the 1st-order peak frequency, over the 1st-order energy),
the reference values and the `elev_params` of `Wave1Elev` (`nln`) and `Wave1Elev1` (`lin`).
Replaces `extreme_event_process` of func/openfast.jl, which read `Hₛᴿ`, `JP` and filled
`enrg_2nd` as globals.
"""
function train_response(cont::AbstractMatrix, JP::Tuple; Fref::Real, resp_col::Int = 8)
    t = Vector{Float64}(cont[:, 1])
    η, η¹ = Vector{Float64}(cont[:, 5]), Vector{Float64}(cont[:, 6])
    F = @view cont[:, resp_col]
    F_max, k = findmax(F)
    resp = (t_Fmax = t[k], F_max = F_max, Fi_nrm = F_max/Fref - 1)

    # Energy of the 2nd-order difference- and sum-frequency parts, over the 1st-order energy
    spec1 = spectral_analysis(η¹, t; window = :hann)
    spec2 = spectral_analysis(η .- η¹, t; window = :hann)
    jₚ = findfirst(>(spec1.fp), spec2.freq)
    m₀₁ = sum(spec1.psd) * spec1.df
    E2 = (E2m = sum(spec2.psd[1:jₚ]) * spec2.df / m₀₁, E2p = sum(spec2.psd[jₚ+1:end]) * spec2.df / m₀₁)

    ref = (Fi_ref = Float64(Fref), Hs_ref = JP[1], Tp_ref = JP[2])
    nln = merge(resp, elev_params(η, t, JP; η¹ = η¹), E2, ref)
    lin = merge(resp, elev_params(η¹, t, JP), E2, ref)
    return nln, lin
end

"""
    set_responses(files, JP; Fref, resp_col = 8)

`train_response` of every OpenFAST output in `files` (e.g. `set_files(dir, set)`), in order.
Returns `(nln, lin)`, two `DataFrame`s with one row per file.
"""
function set_responses(files::AbstractVector{<:AbstractString}, JP::Tuple; kw...)
    rows = [train_response(parse_fxw(f, 5), JP; kw...) for f ∈ files]
    return DataFrame(first.(rows)), DataFrame(last.(rows))
end

#############################################################################################
# NewWave of the case
"""
    newwave(JP; Nr, Lr, fₛ)

The NewWave of the case: the most probable profile (NewWave, Tromans et al.) of the expected
Rayleigh maximum wave height in `Nr` runs of `Lr` seconds of the equivalent JONSWAP `JP`.
Nwaves = Nr·Lr/Tz, Hrem = Hₛᴿ·√(ln(Nwaves)/2), with Tz = √(m₀/m₂) the mean zero up-crossing
period of the spectrum (moments in Hz, f ≤ fcut; ≈ 0.785Tₚ on LEH). Until 2026-12-16 m₂ ≈
0.043ωₚ²m₀ of the earlier scripts, which gave Tz ≈ 4.8Tₚ, Nwaves ≈ 6× too few and Hrem ≈ 10 % low;
before 2026-12-14 Nwaves assumed 20 runs of 8192 s for every case. `fₛ` is the sampling frequency of the profile [Hz].

Returns a named tuple: the profile `η`, `t` (centred on the crest), and the fields of the
`newwave` table (`NEWWAVE_COLS`) except the response (`t_Fmax`, `F_max`, `Fi_nrm`, `Fi_ref`).
"""
function newwave(JP::Tuple; Nr::Integer, Lr::Real, fₛ::Real)
    Hₛᴿ, Tₚᴿ, γ, Tᶜᵘᵗ, Tₑ, d, _ = JP
    Δf = 2.0^-8
    Nₛⱼ = Int(floor(1/Δf * (1/Tᶜᵘᵗ - 1/Tₑ)) + 1)
    fⱼ, Sⱼ = spectrum(Hₛᴿ, Tₚᴿ, γ, Tᶜᵘᵗ, Tₑ, Nₛⱼ)
    m₀ = sum(Sⱼ * Δf)
    m₂ = sum(fⱼ.^2 .* Sⱼ * Δf)
    Tz = sqrt(m₀/m₂)
    Nwaves = Nr * Lr / Tz
    Hrem = Hₛᴿ * sqrt(log(Nwaves)/2)
    η, t, _, _ = NewWave(Hrem, collect(fⱼ), Sⱼ, fₛ, d)
    p = elev_params(η, t, JP)
    H13, _ = Hs13(η; threshold_factor = 0.05)
    return (η = η, t = t, Hs_ref = Hₛᴿ, Tp_ref = Tₚᴿ, gamma = γ, Nr = Nr, Lr = Lr, Tz = Tz,
            Nwaves = Nwaves, Hrem = Hrem, Hmax = p.Hmax_nrm*Hₛᴿ, H13 = H13, Smax = p.Smax,
            Hmax_nrm = p.Hmax_nrm, H13_nrm = H13/Hₛᴿ, E_nrm = p.E_nrm, Smax_nrm = p.Smax_nrm)
end

#############################################################################################
# Statistics of a set
"""
    gev_summary(x)

GEV fit of the sample `x` (`GEV_fit`): a named tuple with the distribution `dist`, the
parameters `(xi, sigma, mu)`, the quantiles `(Q2, Q1st, Q99th)` (median, 1st and 99th
percentiles), the metrics `(NMSE, AIC, BIC, KS_stat)`, the sample `x` and the figures of
`GEV_fit` (`hplt`, `QQplt`, `CCDFplt`) and its x range.
"""
function gev_summary(x::AbstractVector{<:Real})
    dist, ξ, σ, μ, _, _, _, _, _, _, hplt, QQplt, CCDFplt, xr, m = GEV_fit(Vector{Float64}(x))
    return (dist = dist, pars = (ξ, σ, μ),
            quants = (median(dist), quantile(dist, 0.01), quantile(dist, 0.99)),
            metrics = (m["NMSE"], m["AIC"], m["BIC"], m["KS_Stat"]),
            x = collect(x), hplt = hplt, QQplt = QQplt, CCDFplt = CCDFplt, xrange = xr)
end

"""
    long_gev(gev_row, Fi)

The GEV of the CWE peak tensions of the long runs as stored by `StatsERGEEs` (`gev_row` from
`read_gev_distr(<ERGEEsStats_<case>.db>, "Fi_moor")`) in the form of `gev_summary`, without
refitting; `Fi` are the normalised peaks it was fitted to (all CWEs of
`CleanDsets_<case>.db`, `read_cwe_peaks`, for the empirical curves). No figures.
"""
function long_gev(r, Fi::AbstractVector{<:Real})
    dist = GeneralizedExtremeValue(r.mu, r.sigma, r.xi)
    return (dist = dist, pars = (r.xi, r.sigma, r.mu),
            quants = (median(dist), quantile(dist, 0.01), Float64(r.p99th)),
            metrics = (r.NMSE, r.AIC, r.BIC, r.KS_stat), x = collect(Float64, Fi))
end

"""
    gpd_summary(x, u)

Generalised Pareto fit of the peaks `x` over the threshold `u` (`GPD_fit`; methodology.md §5.3,
2026-12-18): a named tuple with the distribution `dist` (`GeneralizedPareto(u, σ, ξ)`), the
parameters `pars = (xi, sigma, u)`, the quantiles `(Q2, Q1st, Q99th)`, the metrics `(NMSE, AIC,
BIC, KS_stat)` (AIC and BIC of 2 parameters), the sample `x` and its size `n`.
"""
function gpd_summary(x::AbstractVector{<:Real}, u::Real)
    dist, ξ, σ, _, m = GPD_fit(Vector{Float64}(x), u)
    return (dist = dist, pars = (ξ, σ, Float64(u)),
            quants = (median(dist), quantile(dist, 0.01), quantile(dist, 0.99)),
            metrics = (m["NMSE"], m["AIC"], m["BIC"], m["KS_Stat"]), x = collect(Float64, x), n = length(x))
end

"""
    long_gpd(gpd_row, Fi)

The generalised Pareto of the CWE peak tensions of the long runs over their threshold, as
stored by `StatsERGEEs` (`gpd_row` from `read_gpd_distr(<ERGEEsStats_<case>.db>, "Fi_moor")`),
in the form of [`gpd_summary`](@ref), without refitting: the long-run reference since
2026-12-18 (methodology.md §5.3). `Fi` are the normalised peaks it was fitted to (all CWEs of
`CleanDsets_<case>.db`, `read_cwe_peaks`, for the empirical curves).
"""
function long_gpd(r, Fi::AbstractVector{<:Real})
    dist = GeneralizedPareto(r.u, r.sigma, r.xi)
    return (dist = dist, pars = (r.xi, r.sigma, r.u),
            quants = (median(dist), quantile(dist, 0.01), Float64(r.p99th)),
            metrics = (r.NMSE, r.AIC, r.BIC, r.KS_stat), x = collect(Float64, Fi), n = Int(r.n))
end

"""
    set_stats(lin; Fthr, nmin = 10)

Statistics of one set of trains from its 1st-order response table `lin` (`DataFrame` with
`Fi_nrm`, `E_nrm`, `Smax_nrm`, `Smax_JS`, `wdot`, as `read_hgresp` or `set_responses` give it)
and the normalised threshold of the long runs `Fthr` = F̅ⁱ₉₉ₜₕ = threshold/Fᵢʳᵉᶠ − 1:
- power law F̅ᵢ = aE̅₁ᵇ fitted in log-log (trains with F̅ᵢ > 0), the spread σ_log of its
  residuals, and the energy threshold E̅₉₉ₜₕ = (Fthr/a)^(1/b);
- counts: trains with E̅₁ ≥ E̅₉₉ₜₕ (`gt_E1_99th`), with F̅ᵢ ≥ Fthr (`gt_F99th`), false positives
  (E̅₁ ≥ E̅₉₉ₜₕ but F̅ᵢ ≤ Fthr), false negatives (E̅₁ ≤ E̅₉₉ₜₕ but F̅ᵢ ≥ Fthr), and trains with
  E̅₁ ≥ E̅₉₉ₜₕ and Sₘₐₓ ≤ 0.5 (`qualified`);
- breaking: trains with Sₘₐₓ ≤ 0.3 and ≤ 0.5 (below spilling and plunging), and the same for
  ẇ/g;
- `gev`: GEV of all F̅ᵢ (`gev_summary`); `gev_f99`: GEV of the F̅ᵢ ≥ Fthr with the IQR outliers
  removed (post-hoc screening), `nothing` with fewer than `nmin` such trains; `gpd_f99` (since
  2026-12-18): the generalised Pareto of the F̅ᵢ ≥ Fthr over Fthr, all of them ([`gpd_summary`](@ref)),
  the fit that compares with the long runs' (`long_gpd`), `nothing` with fewer than `nmin`.
"""
function set_stats(lin::AbstractDataFrame; Fthr::Real, nmin::Int = 10)
    Fi, E1 = Float64.(lin.Fi_nrm), Float64.(lin.E_nrm)
    S1 = Float64.(lin.Smax_nrm .* lin.Smax_JS)
    w1 = Float64.(lin.wdot) ./ g

    ok = Fi .> 0
    EF = pfit(log.(E1[ok]), log.(Fi[ok]), 1)
    a, b = exp(EF[0]), EF[1]
    σ_log = std(log.(Fi[ok]) .- EF.(log.(E1[ok])))
    Ethr = (Fthr/a)^(1/b)

    aboveE, aboveF = E1 .≥ Ethr, Fi .≥ Fthr
    counts = (gt_E1_99th = count(aboveE), gt_F99th = count(aboveF),
              false_pos = count(Fi[aboveE] .≤ Fthr), false_neg = count(Fi[E1 .≤ Ethr] .≥ Fthr),
              qualified = count(aboveE .& (S1 .≤ 0.5)))
    breaking = (SB_Smax = count(S1 .≤ 0.3), PB_Smax = count(S1 .≤ 0.5),
                SB_wdot = count(w1 .≤ 0.3), PB_wdot = count(w1 .≤ 0.5))

    gev = gev_summary(Fi)
    gev_f99 = count(aboveF) ≥ nmin ? gev_summary(remove_outliers_iqr(Fi[aboveF])[1]) : nothing
    gpd_f99 = count(aboveF) ≥ nmin ? gpd_summary(Fi[aboveF], Fthr) : nothing
    return (a = a, b = b, σ_log = σ_log, Ethr = Ethr, Fthr = Float64(Fthr), counts = counts,
            breaking = breaking, gev = gev, gev_f99 = gev_f99, gpd_f99 = gpd_f99, N = length(Fi))
end

#############################################################################################
# Wave metrics against the response
"""
    WAVE_METRICS

The wave metrics correlated with the response (`wave_metrics`, `metric_correlations`; table
`resp_correlations` of `<Set>_post.db`), all of the 1st-order elevation: `E_nrm`, `Smax`
(absolute), `Hmax_nrm`, `H13_nrm`, `GF_siweh`, and from the GEEs of the train `Gmax`, `s_min`
(`gee_metrics`).
"""
const WAVE_METRICS = ("E_nrm", "Smax", "Hmax_nrm", "H13_nrm", "GF_siweh", "Gmax", "s_min")

"""
    gee_metrics(A, T, tᶜ; nt = 4000)

Two measures of the overlap of the GEEs of one train, in the normalised units of the GEE
parameters (A̅ = A/Hₛ, T̅_d, t̅ᶜ_d; `methodology.md` §5.15):
- `Gmax`: the peak of their summed envelope, maxₜ Σₙ A̅ₙ exp(−((t − t̅ᶜₙ)/T̅ₙ)²), on a grid of
  `nt` points over the GEEs ± 3 widths, refined by a parabola through the grid maximum and its
  neighbours;
- `s_min`: the smallest s = Δt̅ᶜ/(T̅_a + T̅_b) of the GEEs consecutive in time (`NaN` with one
  GEE). ERGEEs cannot resolve pairs much below s ≈ 0.8.
Returns `(Gmax, s_min)`; `(NaN, NaN)` without GEEs.
"""
function gee_metrics(A::AbstractVector{<:Real}, T::AbstractVector{<:Real}, tᶜ::AbstractVector{<:Real}; nt::Int = 4000)
    N = length(A)
    N == length(T) == length(tᶜ) || throw(ArgumentError("A, T, tᶜ differ in length"))
    N == 0 && return (Gmax = NaN, s_min = NaN)
    G(t) = sum(A[n] * exp(-((t - tᶜ[n])/T[n])^2) for n ∈ 1:N)
    tg = range(minimum(tᶜ) - 3maximum(T), maximum(tᶜ) + 3maximum(T); length = nt)
    Gg = G.(tg)
    Gmax, k = findmax(Gg)
    if 1 < k < nt   # parabola through the maximum and its neighbours
        y₋, y₊ = Gg[k-1], Gg[k+1]
        den = y₋ - 2Gmax + y₊
        den < 0 && (Gmax = max(Gmax, G(tg[k] + step(tg) * (y₋ - y₊)/(2den))))
    end
    p = sortperm(tᶜ)
    s = [(tᶜ[p[j+1]] - tᶜ[p[j]]) / (T[p[j]] + T[p[j+1]]) for j ∈ 1:N-1]
    return (Gmax = Gmax, s_min = isempty(s) ? NaN : minimum(s))
end

"""
    wave_metrics(lin; gees = nothing)

The wave metrics (`WAVE_METRICS`) of the trains of a set, one row per row of the 1st-order
response table `lin` (`read_hgresp`, `set_responses`, or `params_lin` of the CWEs brought to its
columns): `E_nrm`, `Smax` = `Smax_nrm`·`Smax_JS`, `Hmax_nrm`, `H13_nrm`, `GF_siweh` where `lin`
has them (a column it lacks is left out: `GF_siweh` in tables written before 2026-12-16), and
`Gmax`, `s_min` from `gees`, a vector of `(A, T, tᶜ)` per row (`gee_metrics`; `nothing` for a
row without GEEs, or for no `gees` at all). Returns a `DataFrame` of `Float64` (`NaN` where a
value is missing).
"""
function wave_metrics(lin::AbstractDataFrame; gees = nothing)
    f(x) = ismissing(x) ? NaN : Float64(x)
    cols = names(lin)
    M = DataFrame()
    "E_nrm" ∈ cols && (M.E_nrm = f.(lin.E_nrm))
    "Smax_nrm" ∈ cols && "Smax_JS" ∈ cols && (M.Smax = f.(lin.Smax_nrm) .* f.(lin.Smax_JS))
    for c ∈ ("Hmax_nrm", "H13_nrm", "GF_siweh")
        c ∈ cols && (M[!, c] = f.(lin[!, c]))
    end
    if gees !== nothing
        length(gees) == nrow(lin) || throw(ArgumentError("gees has $(length(gees)) entries for $(nrow(lin)) trains"))
        gm = [g === nothing ? (Gmax = NaN, s_min = NaN) : gee_metrics(g...) for g ∈ gees]
        M.Gmax, M.s_min = getfield.(gm, :Gmax), getfield.(gm, :s_min)
    end
    return M
end

"""
    metric_correlations(Fi, M)

Pearson and Spearman correlation of each column of `M` (`wave_metrics`) with the response `Fi`,
over the rows where both are finite. Returns a `DataFrame` with `metric`, `n`, `pearson`,
`spearman`, one row per column of `M` with at least 3 such rows, in the order of
`WAVE_METRICS` (other columns after them).
"""
function metric_correlations(Fi::AbstractVector, M::AbstractDataFrame)
    nrow(M) == length(Fi) || throw(ArgumentError("Fi has $(length(Fi)) values for $(nrow(M)) rows"))
    F = [ismissing(x) ? NaN : Float64(x) for x ∈ Fi]
    order = vcat([c for c ∈ WAVE_METRICS if c ∈ names(M)], [c for c ∈ names(M) if c ∉ WAVE_METRICS])
    out = DataFrame(metric = String[], n = Int[], pearson = Float64[], spearman = Float64[])
    for c ∈ order
        x = Float64.(M[!, c])
        ok = isfinite.(x) .& isfinite.(F)
        count(ok) ≥ 3 || continue
        push!(out, (c, count(ok), cor(x[ok], F[ok]), corspearman(x[ok], F[ok])))
    end
    return out
end

#############################################################################################
# Figures
"""
    set_figures(nln, lin, st; case_id, nw = nothing, long = nothing)

Quick-look figures of one set: box plots, the response against the wave parameters, the power
law with the regions of the energy screening, breaking indicators, the GEV fits of the set and
the comparison with the CWE peaks of the long runs (`cmpr_figures`), each family against itself:
with `long_gev` (`long_gev`; or a GEV given as `long`) the set's GEV of all trains
(`<case>_cmpr_*`), with `long` a GPD (`long_gpd`, since 2026-12-18) the set's GPD of its trains
over the threshold (`gpd_f99`; `<case>_cmpr_gpd_*`). `nln`, `lin` are
the response tables, `st` from `set_stats`, `nw` the `newwave` row (a `DataFrameRow` or named
tuple with `Fi_nrm`, `Hmax_nrm`) for the markers. Returns a vector of `name => figure`.
"""
function set_figures(nln, lin, st; case_id::AbstractString, nw = nothing, long = nothing, long_gev = nothing)
    figs = Pair{String,Any}[]
    Fi = lin.Fi_nrm
    E1, S1, w1 = lin.E_nrm, lin.Smax_nrm .* lin.Smax_JS, lin.wdot ./ g
    Snl, wnl = nln.Smax_nrm .* nln.Smax_JS, nln.wdot ./ g
    Fhi = maximum(Fi)
    sc(x, y; kw...) = plot(x, y; st = :scatter, ms = 2, mc = :red, lab = false, kw...)

    # Box plots, with the NewWave
    box_F = boxplot(Fi, ylab = L"\overline{F}^i", lab = false, palette = [cb[11]; cb[8]], leg = :bottomright)
    box_H = boxplot(lin.Hmax_nrm, ylab = L"\overline{H}_{max}", lab = false, palette = [cb[11]; cb[8]], leg = :bottomright)
    if nw !== nothing
        ismissing(nw.Fi_nrm) || scatter!(box_F, [1], [nw.Fi_nrm], m = :diamond, ms = 5, lab = "NewWave")
        scatter!(box_H, [1], [nw.Hmax_nrm], m = :diamond, ms = 5, lab = "NewWave")
    end
    push!(figs, "$(case_id)_boxplots" => plot(box_F, box_H, layout = (1, 2)))

    # Response against the energy: nonlinear, and the 1st order with the power law
    push!(figs, "$(case_id)_scatter_EF" => sc(nln.E_nrm, Fi, xlab = L"\overline{E}", ylab = L"\overline{F}^i"))
    Es = sort(E1)
    Fp = st.a .* Es .^ st.b
    p = sc(E1, Fi, xlab = L"\overline{E}_1", ylab = L"\overline{F}^i", legend = :outerright, size = (800, 500))
    plot!(p, Es, Fp, lw = 2, lc = :black, ribbon = (Fp .- Fp .* exp(-st.σ_log), Fp .* exp(st.σ_log) .- Fp),
          fillalpha = 0.3, fillcolor = :gray,
          lab = L"\overline{F}^i = %$(round(st.a, digits=3))\,\overline{E}_1^{%$(round(st.b, digits=3))}")
    vline!(p, [st.Ethr], lw = 0.5, ls = :dash, lc = :gold, lab = L"\overline{E}_{99th} = %$(round(st.Ethr, digits=3))")
    hline!(p, [st.Fthr], lw = 0.5, ls = :dash, lc = :green, lab = L"\overline{F}^i_{99th} = %$(round(st.Fthr, digits=3))")
    plot!(p, [st.Ethr, maximum(E1)], [st.Fthr, st.Fthr], fillrange = 0, fillalpha = 0.1, fillcolor = :green, lc = :transparent, lab = "False positives")
    plot!(p, [0, st.Ethr], [Fhi, Fhi], fillrange = st.Fthr, fillalpha = 0.1, fillcolor = :gold, lc = :transparent, lab = "False negatives")
    plot!(p, [0, st.Ethr], [st.Fthr, st.Fthr], fillrange = 0, fillalpha = 0.1, fillcolor = :red, lc = :transparent, lab = "Rejected")
    push!(figs, "$(case_id)_scatter_EF1" => p)
    push!(figs, "$(case_id)_scatter_EF2m" => sc(nln.E2m, Fi, xlab = L"\overline{E}_{2^-}", ylab = L"\overline{F}^i"))
    push!(figs, "$(case_id)_scatter_EF2p" => sc(nln.E2p, Fi, xlab = L"\overline{E}_{2^+}", ylab = L"\overline{F}^i"))
    push!(figs, "$(case_id)_scatter_PF" => sc(nln.P_nrm, Fi, xlab = L"\overline{P}", ylab = L"\overline{F}^i"))
    push!(figs, "$(case_id)_scatter_P1F" => sc(lin.P_nrm, Fi, xlab = L"\overline{P}_1", ylab = L"\overline{F}^i"))

    # Energy against the largest wave, with the bound E ≤ H₁/₃²/16
    p = sc(lin.Hmax_nrm, E1 .* lin.E_JS, xlab = L"\overline{H}_{max}", ylab = L"E_1~[m^2]")
    H13 = sort(lin.H13_nrm .* lin.Hs_ref)
    plot!(p, sort(lin.H13_nrm), H13 .^ 2 ./ 16, lc = cb[8], lw = 2, lab = L"E_{1,max} = H_{1/3}^2/16")
    push!(figs, "$(case_id)_HmaxE" => p)

    # Breaking indicators: steepness and vertical acceleration (SB spilling, PB plunging)
    for (nm, xn, x1, xl) ∈ (("Smax", Snl, S1, L"S_{max}"), ("acc", wnl, w1, L"\dot{w}/g"))
        p = plot(xn, Fi, st = :scatter, ms = 2, mc = :red, lab = "NLN", xlab = xl, ylab = L"\overline{F}^i")
        scatter!(p, x1, Fi, m = :diamond, ms = 2, mc = :green, lab = "1st order")
        plot!(p, [0.3, 0.5], [Fhi, Fhi], fillrange = 0, fillalpha = 0.1, fillcolor = :gray, lc = :transparent, lab = "SB")
        plot!(p, [0.5, max(0.5, maximum(xn))], [Fhi, Fhi], fillrange = 0, fillalpha = 0.2, fillcolor = :gray, lc = :transparent, lab = "PB")
        push!(figs, "$(case_id)_$(nm)" => p)
        push!(figs, "$(case_id)_$(nm)_ratio" => sc(xn ./ x1, Fi, xlab = "$(nm): NLN / 1st order", ylab = L"\overline{F}^i"))
    end

    # GEV fits of the set
    for (nm, G) ∈ (("Fmax_hist", st.gev), ("Fmax_hist_F99", st.gev_f99))
        G === nothing && continue
        plot!(G.hplt, title = "PDF", xlab = L"\overline{F}^i", ylab = L"f(\overline{F}^i)")
        vline!(G.hplt, [st.Fthr], lab = L"\overline{F}^i_{99th}", ls = :dash, lc = :red)
        plot!(G.CCDFplt, title = "Exceedance probability", xlab = L"\overline{F}^i", ylab = L"P_{exc}")
        push!(figs, "$(case_id)_$(nm)" => plot(G.hplt, G.QQplt, G.CCDFplt, layout = @layout [a; b c]))
    end

    # Comparison with the CWE peaks of the long runs, each family against itself: the set's GEV
    # of all trains against the long runs' GEV (`<case>_cmpr_*`), and the set's GPD of the trains
    # over the threshold against the long runs' GPD, both conditional on the exceedance
    # (`<case>_cmpr_gpd_*`; since 2026-12-18)
    isgpd(D) = D !== nothing && D.dist isa GeneralizedPareto
    lgev = long_gev !== nothing ? long_gev : (long !== nothing && !isgpd(long) ? long : nothing)
    lgpd = isgpd(long) ? long : nothing
    lgev === nothing || append!(figs, cmpr_figures(lgev, st.gev, st.Fthr; name = "$(case_id)_cmpr", fam = "GEV"))
    lgpd === nothing || st.gpd_f99 === nothing ||
        append!(figs, cmpr_figures(lgpd, st.gpd_f99, st.Fthr; name = "$(case_id)_cmpr_gpd", fam = "GPD",
                                   setlab = L"Set~(\overline{F}^i \geq \overline{F}^i_{99th})"))
    return figs
end

"""
    cmpr_figures(L, S, Fthr; name, fam, setlab = "Set")

The figures comparing a fit of the set `S` with the same family fitted to the CWE peaks of the
long runs `L` (each with `dist`, `quants` (median first) and the sample `x`): histograms with
both densities, the densities with the medians and the threshold `Fthr`, the quantile plots and
the exceedance probabilities (empirical and fitted), and the four together. Returns
`name_hist`, `name_pdfs`, `name_quants`, `name_exceed`, `name_multi` as `name => figure`.
"""
function cmpr_figures(L, S, Fthr::Real; name::AbstractString, fam::AbstractString, setlab = "Set")
    xr = range(min(minimum(S.x), minimum(L.x)), max(maximum(S.x), maximum(L.x)) * 1.2, length = 512)
    h = plot(title = "Histograms", xlab = L"\overline{F}^i", ylab = L"f(\overline{F}^i)", palette = [cb[11]; cb[8]])
    histogram!(h, L.x, normalize = :pdf, lab = "Long", alpha = 0.5)
    histogram!(h, S.x, normalize = :pdf, lab = setlab, alpha = 0.5)
    plot!(h, xr, pdf.(L.dist, xr), lw = 2, lab = "$fam long")
    plot!(h, xr, pdf.(S.dist, xr), lw = 2, ls = :dot, lab = "$fam set")
    pd = plot(title = "PDF ($fam)", xlab = L"\overline{F}^i", ylab = L"f(\overline{F}^i)", palette = [cb[11]; cb[8]; cb[4]])
    plot!(pd, xr, pdf.(L.dist, xr), lw = 2, lab = "Long")
    plot!(pd, xr, pdf.(S.dist, xr), lw = 2, lab = setlab)
    vline!(pd, [Fthr], ls = :dashdot, lab = L"\overline{F}^i_{99th}")
    vline!(pd, [L.quants[1]], ls = :dash, lab = L"Q_{2,long}")
    vline!(pd, [S.quants[1]], ls = :dash, lab = L"Q_{2,set}")
    qq = plot(xlab = L"Q(p)", ylab = L"\hat{Q}(p)", title = "Quantiles ($fam)", palette = [cb[11]; cb[8]; cb[5]], leg = :topleft)
    for (lab, D) ∈ (("Long", L), (setlab, S))
        pe = (1:length(D.x)) ./ (length(D.x) + 1)
        plot!(qq, quantile.(D.dist, pe), sort(D.x), lw = 2, lab = lab)
    end
    plot!(qq, collect(xr), collect(xr), lw = 1, ls = :dash, lab = L"45^{\circ}")
    ex = plot(title = "Exceedance probability", xlab = L"\overline{F}^i", ylab = L"P_{exc}", palette = [cb[11]; cb[8]],
              yscale = :log10, ylim = (1e-4, 1), legend = :bottomleft, legend_column = 2)
    for (lab, D) ∈ (("Long", L), (setlab, S))
        n = length(D.x)
        plot!(ex, sort(D.x), 1 .- (1:n) ./ (n + 1), lw = 2, ls = :dot, lab = "$lab (emp)")
    end
    plot!(ex, xr, ccdf.(L.dist, xr), lw = 2, lab = "Long ($fam)")
    plot!(ex, xr, ccdf.(S.dist, xr), lw = 2, lab = "Set ($fam)")
    return ["$(name)_hist" => h, "$(name)_pdfs" => pd, "$(name)_quants" => qq, "$(name)_exceed" => ex,
            "$(name)_multi" => plot(h, qq, pd, ex, layout = (2, 2), size = (1000, 800))]
end

"""
    train_figure(cont, JP; Fref, fcut, resp_col = 8)

Figure of one train (an OpenFAST output `cont`): the elevations, the spectrum against the
equivalent JONSWAP, the normalised tension and the decomposition of the elevation spectrum
into 1st and 2nd order.
"""
function train_figure(cont::AbstractMatrix, JP::Tuple; Fref::Real, fcut::Real, resp_col::Int = 8)
    t = Vector{Float64}(cont[:, 1])
    η, η¹ = Vector{Float64}(cont[:, 5]), Vector{Float64}(cont[:, 6])
    fₚ = 1/JP[2]
    _, _, _, pS = spectral_parameters(η, t, JP; η¹ = η¹)
    plot!(pS, title = "Train spectrum")
    pη = plot(t, [η η¹], lw = [1.5 1], lab = ["NLN" "1st order"], ylab = L"\eta~[m]", title = "Surface elevation",
              legend = :topleft, palette = [cb[11]; cb[8]])
    pF = plot(t, cont[:, resp_col] ./ Fref .- 1, lw = 1.5, lab = false, xlab = L"t~[s]", ylab = L"\overline{F}^i",
              title = "Fairlead tension", palette = [cb[11]])
    pD = plot(xlab = L"q = f/f_p", ylab = L"A(f)~[m]", title = "Elevation decomposition", palette = [cb[11]; cb[8]; cb[4]],
              yscale = :log10, xlim = (0, fcut/fₚ), ylim = (1e-6, 10), minorgrid = true)
    for (x, lab, lw) ∈ ((η, "NLN", 3), (η¹, "1st order", 1.5), (η .- η¹, "2nd order", 1.5))
        S = spectral_analysis(x, t; window = :hann)
        plot!(pD, S.freq ./ fₚ, S.asp, lw = lw, lab = lab)
    end
    return plot(pη, pS, pF, pD, layout = (2, 2), size = (1000, 800))
end

end # module
