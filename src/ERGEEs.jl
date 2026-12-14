module ERGEEs
# Envelope Regression into Gaussian Elementary Envelopes (ERGEEs) of one critical wave event.
# Load once with `include("ERGEEs.jl")` and call `ERGEEs.ergees_event` per event; the batch
# driver is BatchERGEEs.jl. The module reads no globals, files or databases: the caller
# passes the event, the sea-state parameters and the settings (see WAVEGEM.jl, ERGEEs section).

# Load necessary modules
using Plots, LaTeXStrings, LinearAlgebra, DelimitedFiles
using FFTW.AbstractFFTs,  DSP, BSplineKit
using Statistics: std, mean, var
using Polynomials
import Polynomials: fit as polyfit
import ColorSchemes.darkrainbow

# Include necessary scripts for functions
include("func/text_process.jl"); include("func/signal_processing.jl")
include("func/peak_detect.jl");  include("func/runge_kutta.jl")
include("func/gausgress.jl");  include("func/directories.jl")
include("func/wave_theory.jl");  include("func/jonswap.jl")

# Plots backend: GR; quick-look figures saved as .svg (publication figures are made separately
# with PGFPlotsX from the stored data). Figures are built only if they are saved or displayed.
gr()
default(
    size = (630, 540),
    titlefontsize = 11,
    guidefontsize = 11,
    tickfontsize = 10,
    legendfontsize = 10,
    legendposition =:topright,
    fontfamily = "Computer Modern"
)
const cb = darkrainbow

export ergees_event, ergees_norm

"""
    ergees_event(tᵢ, ηᵢ, Tₚ, out_dir; inp, fcut, band, fsave=true, fdisp=false)

Regress the envelope of one critical wave event (CWE) onto Gaussian elementary envelopes
(GEEs) in two passes (Runge–Kutta in fictitious time, `gausgress.jl`), find the carrier
frequency and phase of each focused wave group (FWG), and rebuild the event as their sum
(ReFoGWs, for the figures).

Arguments:
- `tᵢ`, `ηᵢ`: time [s] and 1st-order surface elevation [m] of the stored window, e.g. from
  `read_lin_elev` on `CWEs_<case>.db`. The time must be relative to the extreme response
  (t = 0 at the response peak, as `Events.jl` stores it), so `tᵢ[1] < 0 < tᵢ[end]`; it is used
  as given, and all times in the results are on this axis.
- `Tₚ`: peak period [s] of the case's reference sea state (`read_sea_state(<OFastResp>,
  "Wave1Elev1")`); used only for the time axis of figures (t/Tₚ).
- `out_dir`: folder for the figures (created if `fsave`), e.g.
  `CWEs/MaxFair/EV_<run>_<id>/ERGEEs`.

Keywords:
- `inp`: `(fcˡᵖ, std_fac, MinPeakDist, ϵ, Nτ, dτ, Tlb, Tub)` = `WAVEGEM.ergees_inp(cs)`: envelope
  low-pass cut-off [Hz], peak threshold factor on std(η), minimum peak distance [s], and the
  Runge–Kutta accuracy, maximum iterations, step and bounds of T [s].
- `fcut` (required): cut-off frequency [Hz] (`cs.fcut`, from `WAVEGEM.case`). Sets `Tcut = 1/fcut`, the
  minimum width of a GEE kept by the regression, and the spectrum plot limits.
- `band` (required): `(t_lb, t_ub)`, the limits of the CWE (the frequency band, `t_lb`, `t_ub`
  of `time_histories`) on the axis of `tᵢ`.
- `fsave`: save the figures (GR, `.svg`); `fdisp`: display them. With both false (batch runs)
  no figure is built.

The window beyond the band is padding. The Hilbert transform and the low-pass filters of the
envelope and of the 1st-pass remainder run from the first to the last up-crossing of the
window, so their edge effects fall outside the band. Everything that defines the CWE's
parameters is confined to the band: the envelope peaks of both passes, the regression (its
least-squares objective), NMSEᵤ and the linear fit of the Hilbert angle (ω̃, ϕ̃). The carrier
frequency ω̃ₙ and phase ϕ̃ₙ of each FWG are found on the whole analysed window, where its
Gaussian window extends. Throws an `ArgumentError` if the band holds no envelope peak.

Returns a named tuple, not normalised (see [`ergees_norm`](@ref)): `Lᵢₜₑᵣ` and `L²ᵢₜₑᵣ`
(Runge–Kutta iterations of the 1st and 2nd pass; 0 if there is no 2nd pass); `NMSEᵤ`, the NMSE
of the envelope fit with all GEEs, and `NMSEᵤ₁ₚ`, with the 1st-pass GEEs only (as fitted
jointly with the 2nd pass; equal to `NMSEᵤ` without a 2nd pass), both over the band; the GEE
parameters `tᶜ`, `T`, `A` [s, s, m], carrier frequencies `ω̃ₙ` [rad/s], phases `ϕ̃ₙ` [rad] and
the regression pass of each GEE `pass` (1 or 2); the event's carrier frequency `ω̃` [rad/s]
and phase `ϕ̃` [rad] (in [−π, π)) from the linear fit of the Hilbert angle. The GEEs are
ordered by pass, then by decreasing initial amplitude (the peak detection order).
"""
function ergees_event(tᵢ::AbstractVector, ηᵢ::AbstractVector, Tₚ::Real,
                      out_dir::AbstractString; inp, fcut::Real, band,
                      fsave::Bool=true, fdisp::Bool=false)
    #############################################################################################
    # Inputs
    Tcut = 1/fcut   # GEEs with width T ≤ Tcut are discarded in the regression
    fcˡᵖ, std_fac, MinPeakDist, ϵ, Nτ, dτ, Tlb, Tub = inp
    t_lb, t_ub = band
    fplt = fsave || fdisp   # build the figures only if they are saved or displayed
    if fsave
        mkpath(out_dir)
    end

    #############################################################################################
    # Pre-processing of wave event
    ## Time relative to the extreme response (t = 0 at the response peak, inside the event).
    ## Time from 0 at the start of the window (CWEs databases written before 2026-12-10) fails here.
    if !(tᵢ[1] < 0 < tᵢ[end])
        error("Event time must be relative to the extreme response (tᵢ[1] < 0 < tᵢ[end]); " *
              "got $(tᵢ[1]) … $(tᵢ[end]) s. Regenerate the CWEs database with Events.jl.")
    end
    t_lb < t_ub || throw(ArgumentError("band = $(band): t_lb must be below t_ub"))
    tᵢ = collect(Float64, tᵢ)
    ηᵢ = collect(Float64, ηᵢ)  # Surface elevation

    # Analysed window: from the 1st to the last up-crossing of the surface elevation
    iDᵤ = findall(diff(sign.(ηᵢ)) .== 2) # Up-crossings of surface elevation
    istart, iend = iDᵤ[1], iDᵤ[end]
    t = tᵢ[istart:iend]
    η = ηᵢ[istart:iend]
    M = length(t)
    dt = (t[end]-t[1])/(M-1)

    # The CWE (band) inside the analysed window
    i₁, i₂ = findfirst(≥(t_lb), t), findlast(≤(t_ub), t)
    (i₁ === nothing || i₂ === nothing || i₂ - i₁ < 2) && throw(ArgumentError(
        "band = $(band) does not lie inside the analysed window $(t[1]) … $(t[end]) s"))
    ib = i₁:i₂
    tb = t[ib]

    ## Event spectral analysis and peak frequency
    fr_η, mag_η, ϕ_η,_ = one_side_asp(η, t)

    #############################################################################################
    # Original Envelope
    ## Hilbert transform and envelope of surface elevation (whole analysed window)
    uᵢ, θ, ωᴴ, ω̅ᵢₙₛₜ,_ = inst_freq_extra(η,t)

    ## Low-pass filtering of envelope
    fₛˡᵖ = round(1/dt)
    Ntaps = nextpow(2,fₛˡᵖ/fcˡᵖ)   # No of taps
    u = low_pass_filter(uᵢ,fcˡᵖ,fₛˡᵖ,Ntaps)
    ub = u[ib]   # envelope of the CWE

    if fplt
        plt_upass = plot(xlab=L"t~[s]", ylab=L"[m]", palette=[cb[11];cb[4];cb[4];cb[8];cb[8];cb[1];cb[1]])
        plot!(plt_upass, t, u, lw=2, lab=L"u_{flt}")
        vline!(plt_upass, [t_lb, t_ub], lc=:gray, ls=:dash, lab=:false)
    end

    Ø = Array{Float64}(undef,0)

    #############################################################################################
    # 1st PASS (peaks and fit inside the band)
    ## Peak detection based on 2nd derivative of signal (the "true" argument sorts in descending order based on A)
    MinPeakVal = std_fac*std(η[ib])
    A, tᶜ, i⁺,_, uₜₜ = peaks_max_ext(ub, tb, MinPeakVal, MinPeakDist, true)
    isempty(A) && throw(ArgumentError("No envelope peak inside the band $(band)"))

    ## Initial condition for T based on ∂ₜ²g(tᶜ) = ∂ₜ²u(tᶜ)
    T = sqrt.(2*A./abs.(uₜₜ[i⁺]))

    ## Perform the least squares fitting of the envelope
    T₁ₚ, A₁ₚ, tᶜ₁ₚ, i⁺₁ₚ, _, Lᵢₜₑᵣ, pltCONV = regress_gauss_fun(tb,ub,A,tᶜ,T,i⁺,Nτ,dτ,Tlb,Tub,ϵ; Tcut, fplot = fplt)

    # Sum of Gaussians on the whole window (no GEE kept: zero)
    Gsum(tv, a, c, w) = isempty(a) ? zeros(Float64, length(tv)) : gauss_fun(tv, a, c, w)
    G₁ₚ = Gsum(t, A₁ₚ, tᶜ₁ₚ, T₁ₚ) # Resulting regression
    fplt && plot!(plt_upass, t, G₁ₚ, lw=2, lab=L"G_{1p}")

    # Remainder envelope, filtered on the whole window
    u₁ₚ = low_pass_filter(u.-G₁ₚ,0.5*fcˡᵖ,fₛˡᵖ,Ntaps)
    fplt && plot!(plt_upass, t, u₁ₚ, ls=:dot, lw=2, lab=L"u-G_{1p}")

    #############################################################################################
    # 2nd PASS (peaks of the remainder inside the band)
    ## Check if a 2nd pass is needed
    A₂ₚ, T₂ₚ, tᶜ₂ₚ, i⁺₂ₚ = [Ø[:] for _ = 1:4]
    L²ᵢₜₑᵣ = 0
    L, _ = maxima(u₁ₚ[ib], tb, minimum(ub))    # 2nd pass MinPeakValue = minimum(u) in the band

    if L > 0
        ## Peak detection based on 2nd derivative of signal (the "true" argument sorts in descending order based on A)
        A₂ₚ, tᶜ₂ₚ, i⁺₂ₚ, _, uₜₜ = peaks_max_ext(u₁ₚ[ib], tb, minimum(ub), MinPeakDist, true)

        ## Initial condition for T based on ∂ₜ²g(tᶜ) = ∂ₜ²u(tᶜ)
        T₂ₚ = sqrt.(2*A₂ₚ ./ abs.(uₜₜ[i⁺₂ₚ]))

        G₂ₚ = Gsum(t, A₂ₚ, tᶜ₂ₚ, T₂ₚ) # Initial 2nd-pass Gaussians
        fplt && plot!(plt_upass, t, G₂ₚ, lw=2, lab=L"G_{2p}")

        A = vcat(A₁ₚ, A₂ₚ)
        T = vcat(T₁ₚ,T₂ₚ)
        tᶜ = vcat(tᶜ₁ₚ,tᶜ₂ₚ)
        i⁺ = vcat(i⁺₁ₚ,i⁺₂ₚ)

        ## Perform the least squares fitting of the envelope (both passes, inside the band)
        Tₒ, Aₒ, tᶜₒ, _, _, L²ᵢₜₑᵣ, pltCONV, kₒ = regress_gauss_fun(tb,ub,A,tᶜ,T,i⁺,Nτ,dτ,Tlb,Tub,ϵ; Tcut, fplot = fplt)
        ## Pass of each kept GEE: the joint fit may drop GEEs of either pass (T ≤ Tcut)
        pass = vcat(fill(1, length(A₁ₚ)), fill(2, length(A₂ₚ)))[kₒ]
    else
        Tₒ, Aₒ, tᶜₒ = T₁ₚ[:], A₁ₚ[:], tᶜ₁ₚ[:]
        pass = fill(1, length(Tₒ))
    end
    G = Gsum(t, Aₒ, tᶜₒ, Tₒ)      # all GEEs
    p₁ = pass .== 1
    Gᵖ¹ = Gsum(t, Aₒ[p₁], tᶜₒ[p₁], Tₒ[p₁])   # 1st-pass GEEs only (joint fit)

    ## Fit errors over the band
    NMSEᵤ = sum((ub .- G[ib]).^2) / length(ib) / var(ub)
    NMSEᵤ₁ₚ = sum((ub .- Gᵖ¹[ib]).^2) / length(ib) / var(ub)
    println("NMSEᵤ: $(NMSEᵤ), 1st pass only: $(NMSEᵤ₁ₚ)")

    #############################################################################################
    # Calculate phase information for the focused wave groups
    lenT = length(Tₒ)
    ϕ̃ₙ = zeros(Float64, lenT)
    plt_ϕ_conv = fplt ? plot(palette=:darkrainbow) : nothing

    ϕlb = -π
    ϕub = π
    dτ2 = 1e-0
    τ2 = zeros(Float64,1000)
    [τ2[i] = (i-1)*dτ2 for i ∈ 2:1000]

    for n ∈ 1:lenT
        ϕ₀ = 0
        # Maximisation of Cosine Similarity
        opt_fun(τ2, ϕ₀) = dCSdϕ(ϕ₀, τ2, dτ2, t, η, Aₒ[n], tᶜₒ[n], Tₒ[n])

        ## Solve optimization problem
        println("$n: Starting phase angle optimisation.")
        ϕₒₚₜ = RK4_1V(τ2,ϕ₀,opt_fun,ϕlb,ϕub,1e-3)
        ϕ̃ₙ[n] = ϕₒₚₜ[1]

        fplt && plot!(plt_ϕ_conv, ϕₒₚₜ[2], xlab = "Iteration",  ylab = L"\mathrm{\tilde{\phi}_n^i ~[rad]}", lab = latexstring(raw"\tilde{\phi}"*"_{$(n)}"),
                lw=2, legend=:outerright, legendcolumns=1)
    end

    #############################################################################################
    # Linear fit of Hilbert angle, inside the band
    θᵘ = unwrap(θ)
    th_fit = polyfit(tb, θᵘ[ib], 1)
    ω̃ = th_fit.coeffs[2]  # slope
    ϕ̃ = th_fit.coeffs[1]  # intercept

    ηᴴ = G.*real.(exp.(1im*(ω̃*t.+ϕ̃)))

    #############################################################################################
    # Propagation of individual EWGs
    ηᵣ = zeros(Float64, M)  # Reconstructed surface elevation
    ω̃ₙ = zeros(Float64, lenT)

    if fplt
        plt_gn = plot(xlab = "t [s]", ylab = "A [m]", palette=:darkrainbow)
        plot!(t, [u real(G)], lab = [L"u(t)" L"G(t)"], lw=[2 2], ls=[:solid :dot], lc=[:grey :grey])
        plot!(tᶜ, A, seriestype=:scatter, ms=3, mc=:red, lab="Peaks")

        pltEWG = plot(xlab = "t [s]", ylab = "η [m]", palette=:darkrainbow)
        pltSPEC = plot(xlab = "f [Hz]", ylab = "A [m]", xlim=(0,fcut), palette=:darkrainbow)
        plt_IWG = plot(title="Isolation of Wave Groups", xlab = "t [s]", ylab = "η [m]", palette=:darkrainbow)
    end

    for n ∈ 1:lenT
        # Propagated Focused WGs
        gₙ = gauss_envelope(t, 1, tᶜₒ[n], Tₒ[n])
        ηᶜⁿ = gₙ.*η
        FR, MAG, ang, df,_ = one_side_asp(ηᶜⁿ,t)
        ω̃ₙ[n] = 2π*peak_freq(FR, MAG)   # Interpolated peak (as in dCSdϕ)
        ηᶜ = exp.(-1im * ω̃ₙ[n] * t)
        gₙ = gauss_envelope(t, Aₒ[n], tᶜₒ[n], Tₒ[n])
        FR, MAG, ang, df,_ = one_side_asp(real(gₙ.*ηᶜ),t)
        ηₙ, η̂ = fcsd_wg(FR, MAG, t, Aₒ[n], tᶜₒ[n], ϕ̃ₙ[n])

        ηᵣ[:] = ηᵣ[:] .+ ηₙ

        if fplt
            plot!(plt_gn, t, gₙ, lab = latexstring("g_{$(n)}"), lw=1.5, legend=:outerright, legendcolumns=1)
            plot!(pltEWG, t, ηₙ, lab = latexstring(raw"\eta"*"_{$(n)}"), lw=2, legend=:outerright, legendcolumns=1)
            plot!(pltSPEC, FR, MAG, lab = latexstring("g_{$(n)}"), lw=2, legend=:outerright, legendcolumns=1)
            plot!(plt_IWG,t,ηᶜⁿ, lw=2, lab = latexstring(raw"\eta"*"_{$(n)}"))
        end
    end

    ϕ̃ = mod(ϕ̃ + π, 2π) - π   # event phase in [−π, π) (returned)

    #############################################################################################
    # PLOTS (only if saved or displayed)
    if fplt
        # Spectral analysis of reconstructed surface elevation
        FRᵣ, Sᵣ, ϕᵣ, _ = one_side_asp(ηᵣ, t)

        plot!(plt_IWG,t,η, lc=:gray, ls=:dot, lw=2, lab=L"\eta")
        if fdisp
            display(plt_IWG)
        end

        t̅ = t ./ Tₚ   # figure axis

        # Signal and initial envelope
        plt_sigenv = plot(xlab=L"t~[s]", ylab=L"[m]", palette=[cb[11];cb[4]])
        plot!(t, [η uᵢ], lab=[L"η(t)" L"u(t)"], lw=[2 3])

        plt_etaH = plot(xlab=L"t~[s]", ylab=L"\eta ~[m]", palette=[cb[11];cb[8];cb[4]])
        plot!(t,η, lab = L"\eta(t)",lw=3)
        plot!(t, ηᵣ, lab = L"\sum \eta_n", lw=2)
        plot!(t, ηᴴ, lab = L"\eta^H", lw=2)

        plt_ang_un = plot(xlab=L"t/T_p", ylab=L"\angle ~[rad]", palette=[cb[11];cb[4];cb[8]])
        plot!(plt_ang_un, t̅, θᵘ, lab=L"\theta (t)", lw=2)
        plot!(plt_ang_un, t̅, ω̃*t .+ ϕ̃, lab=L"\tilde{\theta} (t)", lw=2)

        # Filtered vs initial envelope
        plt_env = plot(xlab=L"t~[s]", ylab=L"[m]", palette=[cb[4];cb[8]])
        plot!(t, [uᵢ u], lab=[L"u(t)" L"u_{flt}(t)"], lw=[3 2])

        # Gaussian approximation against envelope and scatter plot of peaks; the band dashed
        plt_G = plot(xlab = L"t~[s]", ylab = L"[m]", palette=[cb[4];cb[8];cb[11];cb[1]], legend=:outertop, legendcolumns=4)
        plot!(t, [u G], lab = [L"u_{flt}(t)" L"G(t)"], lw=[2 2])
        plot!(tᶜ₁ₚ, A₁ₚ, seriestype=:scatter, ms=3, lab = "Pass 1")
        if L > 0
            plot!(tᶜ₂ₚ, A₂ₚ, seriestype=:scatter, ms=3, lab = "Pass 2")
        end
        vline!(plt_G, [t_lb, t_ub], lc=:gray, ls=:dash, lab=:false)

        # Plot original and reconstructed signals
        plt_eta1 = plot(xlab=L"t~[s]", ylab=L"\eta ~[m]", palette=[cb[11];cb[8]])
        plot!(t,η, lab = L"\eta(t)",lw=2)
        plot!(t, ηᵣ, lab = L"\sum \eta_n", lw=2)

        # Spectra of resulting signals
        plt_spec = plot(palette=[cb[11];cb[4];cb[8];cb[1]], legend=:topright)
        plot!(fr_η, mag_η, xlab = "f [Hz]", ylab = L"A [m^2 s]", lab = L"\mathrm{S(\eta)}", lw=2)
        plot!(FRᵣ, Sᵣ, xlab = "f [Hz]", ylab = L"A [m]", lab = L"\mathrm{S(\sum \eta_n)}", lw=2, line=:dot)
        plot!(xlim=(0,fcut))

        # Plot GEE parameters
        plt_pars_TA = plot(xlab = L"\mathrm{T_{opt}~[s]}", ylab = L"\mathrm{A~[m]}")
        plot!(Tₒ, Aₒ, seriestype=:scatter, ms=5, mc=:red, lab=:false)

        plt_pars_Tomn = plot(xlab = L"\mathrm{T_{opt}~[s]}", ylab = L"\mathrm{2\pi/\tilde{\omega}_n~[s]}")
        plot!(Tₒ, 2π./ω̃ₙ, seriestype=:scatter, ms=5, mc=:red, lab=:false)
        plot!(Tₒ, 2π/ω̃*ones(Float64,lenT), ls=:dot, lab=:false)

        plt_pars_beta = plot(xlab = L"\mathrm{t~[s]}", ylab = L"\mathrm{\tilde{\phi}~[rad]}")
        plot!(tᶜₒ,ϕ̃ₙ, seriestype=:scatter, ms=5, mc=:red, lab=:false)
        plot!(tᶜₒ, ϕ̃*ones(Float64,lenT), ls=:dot, lab=:false)

        plot!(pltCONV,xlim=(1e1,1e5))

        # Display plots
        PlotsToSave = [plt_gn pltEWG plt_eta1 pltCONV plt_ϕ_conv]
        PlotNames = ["gees" "FWGs" "new_sig_comp" "Tn_conv" "phi_conv"]
        SecondaryPlots = [plt_sigenv plt_upass plt_G plt_env plt_etaH pltSPEC plt_spec plt_ang_un plt_pars_TA plt_pars_Tomn plt_pars_beta]

        if fdisp
            for i ∈ PlotsToSave
                display(i)
            end
        end

        # Save figures
        if fsave
            for i ∈ 1:length(PlotsToSave)
                savefig(PlotsToSave[i],joinpath(out_dir,"$(PlotNames[i]).svg"))
            end

            plt_a = plot(t̅, [η uᵢ], lab=[L"η(\overline{t})" L"u(\overline{t})"], lw=[2 3], xlab="", ylab=L"[m]", palette=[cb[11];cb[4]])
            plt_b = plot(t̅, ωᴴ, xlab="", ylab=L"\omega_{\mathcal{H}} ~[rad/s]", lw=2, lab=:false, ylim=(0, maximum(ωᴴ)))

            plt_d = plot(plt_gn, xlab="", leg=:false)
            plt_e = plot(pltEWG, xlab="", leg=:false)
            plt_f = plot(t̅, η, xlab=L"t/T_p", ylab=L"\eta ~[m]", lab=L"\eta(t)", palette=[cb[11];cb[8]], lw=2)
            plot!(t̅, ηᵣ, lab = L"\sum \eta_n", lw=2)

            plt_not1 = plot(plt_a, plt_b, plt_f, layout=@layout [a;b;c])
            savefig(plt_not1,joinpath(out_dir,"notation_1.svg"))
            plt_not2 = plot(plt_d, plt_e, plt_f, layout=@layout [a;b;c])
            savefig(plt_not2,joinpath(out_dir,"notation_2.svg"))
        end
    end

    return (; Lᵢₜₑᵣ, L²ᵢₜₑᵣ, NMSEᵤ, NMSEᵤ₁ₚ, tᶜ = tᶜₒ, T = Tₒ, A = Aₒ, ω̃ₙ, ϕ̃ₙ, pass, ω̃, ϕ̃)
end

"""
    ergees_norm(res; Hₛ, Tₚ, g, T₀ᵉᵛ, T₀ᵍ, ΔTₑᵥ)

Normalised parameters of one event from the results `res` of [`ergees_event`](@ref), as
stored in `ERGEEs_<case>.db` (`init_ergees_db`). `Hₛ`, `Tₚ`: the case's reference sea state
(Hm0, Tp of `Wave1Elev1`); `g` [m/s²]; `T₀ᵉᵛ`, `T₀ᵍ`: the natural periods of the FOWT that
normalise the event and the GEEs, chosen by the CET (`cet_periods` in `func/cet.jl`;
MaxFair: surge and pitch); `ΔTₑᵥ`: the CWE duration (the band, `t_ub − t_lb`).

With ωₚ = 2π/Tₚ and ϵₛₛ = 2πHₛ/(gTₚ²), returns `(cwe, gee)`:
- `cwe`, one event: `Om` = ω̃/ωₚ, `phi_tld` = ϕ̃, `DelT_norm` = ΔTₑᵥ/(ϵₛₛT₀ᵉᵛ),
  `N_1p`, `N_2p` = N/(ΔTₑᵥ/T₀ᵉᵛ) with N the GEEs of the pass, `maxA` = max A/Hₛ of the 1st
  pass (`missing` without 1st-pass GEEs), `NMSE_u`, `NMSE_u_1p`, `N_iter_1p`, `N_iter_2p`;
- `gee`, one entry per GEE in the order of `res`: `pass`, `n` (1, 2, … within the pass),
  `A` = A/Hₛ, `T` = T/Tₚ, `T_d` = T/T₀ᵍ, `t_c` = tᶜ/Tₚ, `t_c_d` = tᶜ/T₀ᵍ, `Om_n` = ω̃ₙ/ωₚ,
  `phi_n` = ϕ̃ₙ.
"""
function ergees_norm(res; Hₛ::Real, Tₚ::Real, g::Real, T₀ᵉᵛ::Real, T₀ᵍ::Real, ΔTₑᵥ::Real)
    ωₚ = 2π/Tₚ
    ϵₛₛ = 2π*Hₛ/(g*Tₚ^2)
    p₁ = res.pass .== 1
    Nₑᵥ = ΔTₑᵥ/T₀ᵉᵛ
    cwe = (Om = res.ω̃/ωₚ, phi_tld = res.ϕ̃, DelT_norm = ΔTₑᵥ/(ϵₛₛ*T₀ᵉᵛ),
           N_1p = count(p₁)/Nₑᵥ, N_2p = count(.!p₁)/Nₑᵥ,
           maxA = any(p₁) ? maximum(res.A[p₁])/Hₛ : missing,
           NMSE_u = res.NMSEᵤ, NMSE_u_1p = res.NMSEᵤ₁ₚ,
           N_iter_1p = res.Lᵢₜₑᵣ, N_iter_2p = res.L²ᵢₜₑᵣ)
    n = [count(==(res.pass[k]), view(res.pass, 1:k)) for k ∈ eachindex(res.pass)]
    gee = (pass = collect(res.pass), n = n, A = res.A ./ Hₛ, T = res.T ./ Tₚ, T_d = res.T ./ T₀ᵍ,
           t_c = res.tᶜ ./ Tₚ, t_c_d = res.tᶜ ./ T₀ᵍ, Om_n = res.ω̃ₙ ./ ωₚ, phi_n = collect(res.ϕ̃ₙ))
    return cwe, gee
end

end
