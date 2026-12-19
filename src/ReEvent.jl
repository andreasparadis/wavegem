module ReEvent
# Reconstruction of one critical wave event (CWE) as a hyper-group of focused wave groups
# (ReFoGWs), from its ERGEEs regression. Load once with `include("ReEvent.jl")` and call
# `ReEvent.reevent_event` per event; the batch driver is BatchReEvent.jl. The module reads no
# globals, files or databases: the caller passes the event, the GEEs and the settings.

using Plots, LaTeXStrings, LinearAlgebra
using FFTW, DSP, BSplineKit
using Statistics: std, var, mean
import ColorSchemes.darkrainbow

include("func/text_process.jl"); include("func/signal_processing.jl")
include("func/peak_detect.jl");  include("func/runge_kutta.jl")
include("func/gausgress.jl")

const cb = darkrainbow

export reevent_event, recon_stats

"""
    recon_stats(η, ηᵣ, t)

Errors of the reconstruction `ηᵣ` of the elevation `η`, both sampled at `t` (the band of the
CWE): in time, `t_NMSE` = mean((η − ηᵣ)²)/var(η), the maximum normalised cross-correlation
`t_CCR` and the cosine similarity `t_CS`; the same three for the one-sided amplitude spectra
(`s_NMSE`, `s_CCR`, `s_CS`), with the means over the spectral bins. Returns a named tuple.

CCR is the maximum over lags of the cross-correlation of the mean-removed signals, divided by
the norms of the mean-removed signals: the Pearson correlation at zero lag, so CCR ≤ 1, with 1
for identical signals (or one a positive multiple of the other, plus a constant).
"""
function recon_stats(η::AbstractVector, ηᵣ::AbstractVector, t::AbstractVector)
    L = length(t)
    _, mag_η, _ = one_side_asp(η, t)
    _, mag, _ = one_side_asp(ηᵣ, t)
    Lₛ = length(mag)
    cs(a, b) = dot(a, b) / (sqrt(sum(abs2, a)) * sqrt(sum(abs2, b)))
    function ccr(a, b)
        a₀, b₀ = a .- mean(a), b .- mean(b)
        return maximum(xcorr(a₀, b₀)) / sqrt(sum(abs2, a₀) * sum(abs2, b₀))
    end
    return (t_NMSE = sum(abs2, η .- ηᵣ) / L / var(η), t_CCR = ccr(η, ηᵣ), t_CS = cs(η, ηᵣ),
            s_NMSE = sum(abs2, mag_η .- mag) / Lₛ / var(mag_η), s_CCR = ccr(mag_η, mag),
            s_CS = cs(mag_η, mag))
end

"""
    reevent_event(tᵢ, ηᵢ, band, gees; fₛ, fcut, out_dir = "", fsave = false, fdisp = false)

Rebuild one CWE from its GEEs as the sum of their focused wave groups, with all GEEs
(ReFoGWs) and with the 1st-pass GEEs only (ReFoGWs_P1), on a hyper-group record for OpenFAST.

Arguments:
- `tᵢ`, `ηᵢ`: time [s] and 1st-order elevation [m] of the stored window of the CWE
  (`time_histories` of `CWEs_<case>.db`), time relative to the response peak;
- `band`: `(t_lb, t_ub)`, the limits of the CWE (the frequency band) on that axis;
- `gees`: the GEEs in physical units, a table with columns `pass`, `t_c` [s], `T` [s],
  `A` [m], `omega_n` [rad/s], `phi_n` [rad]: the columns of `gee_pars_dim` in `ERGEEs_<case>.db`.

Keywords: `fₛ` the sampling frequency of the record [Hz] (`WAVEGEM.fₛ`), `fcut` the cut-off
frequency [Hz] (spectrum plots); `fsave` saves the figures to `out_dir`, `fdisp` displays
them.

The record lasts Tₑ = `nextpow(2, tᵢ[end] − tᵢ[1])`, with the window centred in it (zeros
outside, the spline of `ηᵢ` vanishes there), sampled at `fₛ`; its time `t` is on the axis of
`tᵢ` (subtract `t[1]` for a record from 0, as in the `.Elev` files). Each FWG is built as in
ERGEEs (`fcsd_wg` on the spectrum of its Gaussian-windowed carrier). The errors are computed
over the band only (see [`recon_stats`](@ref)).

Returns a named tuple: `t`, `η` (the resampled CWE), `ηᵣ` (ReFoGWs), `η₁ₚ` (ReFoGWs_P1),
`stats`, `stats₁ₚ` (errors of each, over the band), and the one-sided spectra of the whole
record: `fr`, `mag_η`, `ϕ_η`, `mag`, `ϕ`, `mag₁ₚ`, `ϕ₁ₚ` (for the `.fronts` files).
"""
function reevent_event(tᵢ::AbstractVector, ηᵢ::AbstractVector, band, gees;
                       fₛ::Real, fcut::Real, out_dir::AbstractString = "",
                       fsave::Bool = false, fdisp::Bool = false)
    t_lb, t_ub = band
    (tᵢ[1] ≤ t_lb < t_ub ≤ tᵢ[end]) || throw(ArgumentError(
        "band = $(band) must lie inside the window $(tᵢ[1]) … $(tᵢ[end]) s"))
    gees.pass isa AbstractVector || throw(ArgumentError("gees must have a column `pass`"))
    any(==(1), gees.pass) || throw(ArgumentError("no 1st-pass GEE"))

    # Hyper-group record: power-of-2 duration, the window centred (record_grid, also used by
    # StateSnapshots.jl to place the start of the runs in the long run)
    t = record_grid(tᵢ[1], tᵢ[end], fₛ)
    Nₜ = length(t)

    # Re-sampled CWE (zero outside the window)
    itp = interpolate(collect(Float64, tᵢ), collect(Float64, ηᵢ), BSplineOrder(4))
    η = itp.(t)

    # Focused wave groups: all GEEs (ReFoGWs) and the 1st pass only (ReFoGWs_P1)
    ηᵣ = zeros(Float64, Nₜ)
    η₁ₚ = zeros(Float64, Nₜ)
    plt_gn = plot(title="Gaussian Elementary Envelopes (GEEs)", ylab = "A [m]", palette=:darkrainbow)
    pltEWG = plot(title="Focused Wave Groups (FWGs)", xlab = "t [s]", ylab = "η [m]", palette=:darkrainbow)
    for n ∈ eachindex(gees.pass)
        A, tᶜ, T = gees.A[n], gees.t_c[n], gees.T[n]
        gₙ = gauss_envelope(t, A, tᶜ, T)
        FR, MAG, _ = one_side_asp(real(gₙ .* exp.(-1im * gees.omega_n[n] * t)), t)
        ηₙ, _ = fcsd_wg(FR, MAG, t, A, tᶜ, gees.phi_n[n])
        ηᵣ .+= ηₙ
        gees.pass[n] == 1 && (η₁ₚ .+= ηₙ)
        plot!(plt_gn, t, gₙ, lab = L"g_{%$(n)}", lw=2, legend=:outerright, legendcolumns=1)
        plot!(pltEWG, t, ηₙ, lab = L"\eta_{%$(n)}", lw=2, legend=:outerright, legendcolumns=1)
    end

    # Errors over the band
    ib = findall(x -> t_lb ≤ x ≤ t_ub, t)
    stats = recon_stats(η[ib], ηᵣ[ib], t[ib])
    stats₁ₚ = recon_stats(η[ib], η₁ₚ[ib], t[ib])

    # Spectra of the whole record (.fronts files)
    fr, mag_η, ϕ_η, _ = one_side_asp(η, t)
    _, mag, ϕ, _ = one_side_asp(ηᵣ, t)
    _, mag₁ₚ, ϕ₁ₚ, _ = one_side_asp(η₁ₚ, t)

    # Figures
    if fsave || fdisp
        p₁ = gees.pass .== 1
        G = gauss_fun(t, gees.A, gees.t_c, gees.T)
        G₁ₚ = gauss_fun(t, gees.A[p₁], gees.t_c[p₁], gees.T[p₁])
        plot!(plt_gn, t, G, lab="G(t)", lw=2, lc=:gray)
        plt_GEEs = plot(plt_gn, pltEWG, layout=@layout [a;b])

        plt_eta = plot(title="Reconstruction of Critical Wave Event (CWE)", xlab="t [s]", ylab=L"\eta ~[m]", palette=[cb[4];cb[11];cb[8]])
        plot!(t, η, lab = L"\eta(t)", lw=3)
        plot!(t, ηᵣ, lab = L"\sum \eta_n", lw=2)
        plot!(t, η₁ₚ, lab = L"\eta_{1p}", lw=1.5, line=:dot)
        plot!(t, G, lab=L"G", line=:dash)
        plot!(t, G₁ₚ, lab=L"G_{1p}", line=:dash)
        vline!([t_lb, t_ub], lc=:gray, ls=:dash, lab=:false)
        plt_spec = plot(xlab = "f [Hz]", ylab = "A [m]", palette=[cb[4];cb[11];cb[8];cb[1]], legend=:topright)
        plot!(fr, mag_η, lab = L"S_{ev}", lw=3)
        plot!(fr, mag, lab = L"S_G(f)", lw=2)
        plot!(fr, mag₁ₚ, lab = L"S_G^{1p}(f)", lw=1.5, line=:dot)
        plot!(xlim=(0, fcut))
        plt_recon = plot(plt_eta, plt_spec, layout=@layout [a;b])

        plt_passes = plot(xlab="t [s]", ylab="A [m]", palette=[cb[8];cb[11];cb[4]])
        plot!(plt_passes, t, G, lab="G(t)", lw=2)
        plot!(plt_passes, gees.t_c[p₁], gees.A[p₁], seriestype=:scatter, lab="1st pass")
        plot!(plt_passes, gees.t_c[.!p₁], gees.A[.!p₁], seriestype=:scatter, lab="2nd pass")

        figs = (passes = plt_passes, GEEs = plt_GEEs, reconstruction = plt_recon)
        fdisp && foreach(display, figs)
        if fsave
            mkpath(out_dir)
            for (name, p) ∈ pairs(figs)
                savefig(p, joinpath(out_dir, "$(name).svg"))
            end
        end
    end

    return (; t, η, ηᵣ, η₁ₚ, stats, stats₁ₚ, fr, mag_η, ϕ_η, mag, ϕ, mag₁ₚ, ϕ₁ₚ)
end

end
