# Functions related to OpenFAST results post-processing

"""
    seastate_band(Tₑ, fcut)

First-order wave band `(WvLowCOff, WvHiCOff)` [rad/s] of SeaState: `2π/Tₑ` and `2π·fcut`, from
the return period `Tₑ` [s] and the generation cut-off frequency `fcut` [Hz]. The calibration
runs use Tₑ = 32 s and fcut = 17/32 Hz, which give 0.19635 and 3.33794 rad/s, the values in
the ofpipe templates (`~/OpenFAST_Simulations/<FOWT>/Template/SeaState.dat`, rounded to 5
decimals there). ofpipe does not set these two values for `full` runs, so the template must
match; `echo_check` stops if it does not.
"""
seastate_band(Tₑ::Real, fcut::Real) = (2π / Tₑ, 2π * fcut)
function moor_tens_proc(t,Surge,Heave,Pitch,FAIRTEN)      
    dt = t[2]-t[1]

    # Low-pass filters
    ## FAIRTEN
    fₛˡᵖ = round(1/dt)
    fcˡᵖ = fₛˡᵖ/256
    Ntaps = nextpow(2,fₛˡᵖ/fcˡᵖ)   # No of taps
    FT2f = low_pass_filter(FAIRTEN,fcˡᵖ,fₛˡᵖ,Ntaps)

    ## Surge
    Surf = low_pass_filter(Surge,fcˡᵖ,fₛˡᵖ,Ntaps)

    ## Heave
    fcˡᵖ = fₛˡᵖ/64
    Ntaps = nextpow(2,fₛˡᵖ/fcˡᵖ)   # No of taps
    Heaf = low_pass_filter(Heave,fcˡᵖ,fₛˡᵖ,Ntaps)

    ### Filter check plot - Surge
    # plot(t,Surge)
    # plot!(t,Surf)
    # plot!(xlim=(0,1000))

    # FAIRTEN spectral analysis
    freq, mag_FAIR2, ang_FAIR2,_ = one_side_asp(FAIRTEN.-rms(FAIRTEN),t)
    _, mag_FT2, ang_FT2,_ = one_side_asp(FT2f.-rms(FT2f),t)

    ## FAIRTEN spectrum plot
    # plot(freq,mag_FAIR2)
    # plot!(freq, mag_FT2)
    # plot!(xlim=(0,0.5))

    # Calculate and plot the moving average - Surge vs FAIRTEN
    ## Sort `Surge` and `FAIRTEN`
    sorted_indices = sortperm(Surge)
    Ss = Surge[sorted_indices]
    F2s = FAIRTEN[sorted_indices]
    ## Moving average (ma)
    ma_window = 100
    Ss_ma, i_Ss = moving_average(Ss, ma_window)
    F2s_ma, i_F2s = moving_average(F2s, ma_window)
    ### MA Interpolation
    FS_poly = pfit(Ss_ma, F2s_ma,4)
    FS_coefs = round.(FS_poly[:]*1000)./1000
    FS_eval = FS_poly.(sort(Surge))
    ## Response max/min envelopes
    n_bins=40
    bin_centers, max_envelope, min_envelope = resp_envelopes(Surge, FAIRTEN, n_bins)
    ## Plot 
    plt_FS = plot(xlab="Surge [m]", ylab=L"F_{moor}"*"[kN]", palette=[cb[4];cb[11];cb[8]])
    plot!(Surge,FAIRTEN, lc=:gray, lw=0.5, lab="Dynamic", lineopacity=0.5)
    plot!(sort(Surge), FS_eval, lw=2, lab="Mov. aver. interpolation")
    # plot!(sort(Surge),sort(FAIRTEN), lw=2, lab="Sorted")
    # plot!(Surf, FT2f)
    # plot!(sort(Surf),sort(FT2f), lw=2, lab="Quasi-static")
    plot!(bin_centers, max_envelope, label="Max Envelope", linewidth=2)
    plot!(bin_centers, min_envelope, label="Min Envelope", linewidth=2)

    # Calculate and plot the moving average - Heave vs FAIRTEN
    ## Sort `Heave` and `FAIRTEN`
    sorted_indices = sortperm(Heave)
    Heas = Heave[sorted_indices]
    F2s = FAIRTEN[sorted_indices]
    ## Moving average (ma)
    ma_window = 100
    Heas_ma, i_Ss = moving_average(Heas, ma_window)
    F2s_ma, i_F2s = moving_average(F2s, ma_window)
    ### MA Interpolation
    FH_poly = pfit(Heas_ma, F2s_ma,4)
    FH_coefs = round.(FH_poly[:]*1000)./1000
    FH_eval = FH_poly.(sort(Heave))
    ## Response max/min envelopes
    n_bins=40
    bin_centers, max_envelope, min_envelope = resp_envelopes(Heave, FAIRTEN, n_bins)
    ## Plot
    plt_FH = plot(xlab="Heave [m]", palette=[cb[4];cb[11];cb[8]])
    plot!(Heave,FAIRTEN, lc=:gray, lw=0.5, lab="Dynamic", lineopacity=0.5)
    plot!(sort(Heave), FH_eval, lw=2, lab="Mov. aver. interpolation")
    # plot!(sort(Heave),sort(FAIRTEN), lw=2, lab="Sorted")
    # plot!(Heaf, FT2f)
    # plot!(sort(Heaf),sort(FT2f), lw=2, lab="Quasi-static")
    plot!(bin_centers, max_envelope, label="Max Envelope", linewidth=2)
    plot!(bin_centers, min_envelope, label="Min Envelope", linewidth=2)

    # Calculate and plot the moving average - Fairled Displacement vs FAIRTEN
    R = 41.216
    θ₀ = atan(-5.3412,-40.868)
    u = R*(cos.(θ₀.+Pitch*π/180).-cos(θ₀))
    w = R*(sin.(θ₀.+Pitch*π/180).-sin(θ₀))
    FairDisp = sqrt.((Surge .+ u).^2 .+ (Heave .+ w).^2)

    ## Sort Fairlead Displacement and `FAIRTEN`
    sorted_indices = sortperm(FairDisp)
    Disps = FairDisp[sorted_indices]
    F2s = FAIRTEN[sorted_indices]
    ## Moving average (ma)
    ma_window = 100
    Disps_ma, i_Ss = moving_average(Disps, ma_window)
    F2s_ma, i_F2s = moving_average(F2s, ma_window)
    ### MA Interpolation
    FD_poly = pfit(Disps_ma, F2s_ma,4)
    FD_coefs = round.(FD_poly[:]*1000)./1000
    FD_eval = FD_poly.(sort(FairDisp))
    ## Response max/min envelopes
    n_bins=25
    bin_centers, max_envelope, min_envelope = resp_envelopes(FairDisp, FAIRTEN, n_bins)
    ## Plot
    plt_FD = plot(xlab="Fairlead displacement [m]", ylab=L"F_{moor}"*"[kN]", title="Mooring line tension - Fairlead displacement" , palette=[cb[4];cb[11];cb[8]])
    plot!(FairDisp,FAIRTEN, lc=:gray, lw=0.5, lab="Dynamic", lineopacity=0.5)
    plot!(sort(FairDisp), FD_eval, lw=2, lab="Mov. aver. interpolation")
    plot!(bin_centers, max_envelope, label="Max Envelope", linewidth=2)
    plot!(bin_centers, min_envelope, label="Min Envelope", linewidth=2)

    return plt_FD, plt_FH, plt_FS, FD_poly, FH_poly, FS_poly
end

function resp_envelopes(x, y, n_bins)
    # Compute the max/min envelopes of `y` binned by `x`
    # x: The input data to bin
    # y: The data to compute envelopes for

    # Create bins spanning the range of `x`
    bins = range(minimum(x), maximum(x), length=n_bins)

    # Initialize output arrays
    max_envelope = Float64[]
    min_envelope = Float64[]
    bin_centers = Float64[]

    # Iterate over each bin (except the last edge)
    for bin in bins[1:end-1]
        # Mask for values in the current bin
        bin_mask = (x .>= bin) .& (x .< bin + step(bins))
        if any(bin_mask)
            # Compute bin center
            push!(bin_centers, mean([bin, bin + step(bins)]))
            # Compute max/min of `y` in the bin
            push!(max_envelope, maximum(y[bin_mask]))
            push!(min_envelope, minimum(y[bin_mask]))
        end
    end

    return bin_centers, max_envelope, min_envelope
end

"""
    extreme_event_process(HG_fcount, res_path, fname_prefix, fname_suffix, whichFOWT, Fᵢʳᵉᶠ,
                          spec_nln, spec_lin, max_heights, tensions, break_crit)

Process the OpenFAST outputs of a set of wave trains (e.g. DHGs), files
`<res_path>/<fname_prefix><i><fname_suffix>` for i = 1 … `HG_fcount`, and fill the given
arrays row by row:
- `tensions[i, :]`: time and value of the peak fairlead tension (FAIRTEN2, or FAIRTEN1 for
  `whichFOWT = 4`) and its normalised value Fₘₐₓ/Fᵢʳᵉᶠ − 1;
- `max_heights[i, :]`: time of the highest wave, and the highest wave of the nonlinear
  (`Wave1Elev`) and 1st-order (`Wave1Elev1`) elevations divided by Hₛᴿ;
- `spec_nln[i]`, `spec_lin[i]`: normalised spectral parameters (`spec_pars_NW_norm`,
  against the reference NewWave) of the two elevations;
- `break_crit[i, :]`: maximum vertical acceleration and maximum local envelope steepness of
  the two elevations (breaking indicators);
- `enrg_2nd[i, :]`: energy of the 2nd-order difference- and sum-frequency parts, relative to
  the 1st-order energy (split at the 1st-order peak frequency).

Uses the globals `Hₛᴿ`, `JP` and `enrg_2nd` (the last is filled but not passed in).

Returns `max_heights, tensions, spec_nln, spec_lin, break_crit, enrg_2nd`.
"""
function extreme_event_process(HG_fcount, res_path, fname_prefix, fname_suffix, whichFOWT, Fᵢʳᵉᶠ, spec_nln, spec_lin, max_heights, tensions, break_crit)
    for i ∈ 1:HG_fcount
        # Open and read files
        OFASTout = joinpath(res_path, fname_prefix * "$i" * fname_suffix)   # OpenFAST output file / DHG
        cont = parse_fxw(OFASTout, 5)

        #############################################################################################
        # Assign Variables
        t, Surge, Heave, Pitch, Wave1Elev, Wave1Elev1, FAIRTEN1, FAIRTEN2 = [cont[:,i] for i = 1:8]
        Nₜ = length(t)       
        dt = t[2]-t[1]

        #############################################################################################
        # Spectral Analysis of Wave Events 
        # ----------------------------------------------------#
        # Response variable
        # ----------------------------------------------------#
        RespVar = FAIRTEN2[:]    
        if whichFOWT == 4 
            RespVar = FAIRTEN1[:] 
        end

        # Maximum response value
        Fₘₐₓ = findmax(RespVar)[1]
        tₘₐₓ = t[findmax(RespVar)[2]]    # Peak time
        F̅ᵢ = Fₘₐₓ/Fᵢʳᵉᶠ[whichFOWT]-1     # Normalisation
        tensions[i,:] = [tₘₐₓ Fₘₐₓ F̅ᵢ]

        # ----------------------------------------------------#
        # Nonlinear surface elevation
        # ----------------------------------------------------#
        ## Maximum wave height
        _, _, Hₘₐₓ, _, tᴴₘₐₓ,_ = max_wave_height(Wave1Elev,t)
        H̅ⁿˡⁿₘₐₓ = Hₘₐₓ ./ Hₛᴿ

        ## Vertical acceleration
        _, acc_nln = derivatives(Wave1Elev,t)
        ẇₙₗₙ = maximum(acc_nln)

        ## Wave Spectra
        spec_nln[i], abs_quants, _ = spec_pars_NW_norm(Wave1Elev, t, JP; η¹ = Wave1Elev1)

        # Maximum local envelope steepness
        Sⁿˡⁿₘₐₓ = abs_quants[5]

        # ----------------------------------------------------#
        # 1st-order surface elevation
        # ----------------------------------------------------#
        ## Maximum wave height
        _, _, H¹ₘₐₓ, _ = max_wave_height(Wave1Elev1,t)
        H̅¹ₘₐₓ = H¹ₘₐₓ ./ Hₛᴿ
        max_heights[i,:] = [tᴴₘₐₓ H̅ⁿˡⁿₘₐₓ H̅¹ₘₐₓ]
        
        ## Vertical acceleration
        _, acc_lin = derivatives(Wave1Elev1,t)
        ẇ₁ = maximum(acc_lin)

        ## Wave Spectra - 1st order
        spec_lin[i], abs_quants_1, _ = spec_pars_NW_norm(Wave1Elev1, t, JP)

        # Maximum local envelope steepness
        S¹ₘₐₓ = abs_quants_1[5]

        break_crit[i,:] = [ẇₙₗₙ ẇ₁ Sⁿˡⁿₘₐₓ S¹ₘₐₓ]

        # ----------------------------------------------------#
        # 2nd-order surface elevation
        # ----------------------------------------------------#
        # For the decomposition to 1st and 2nd order waves
        spec1 = spectral_analysis(Wave1Elev1, t; window=:hann)
        m₀₁ = sum(spec1.psd) * spec1.df * (t[end] - t[1])

        ## Wave Spectra - 2nd order, Energy of 2nd minus and plus components
        spec2 = spectral_analysis(Wave1Elev .- Wave1Elev1, t; window=:hann)
        jₚ = findfirst(x -> x>spec1.fp, spec2.freq)
        m₀ₘ = sum(spec2.psd[1:jₚ]) * spec2.df * (t[end] - t[1])
        m₀ₚ = sum(spec2.psd[jₚ+1:end]) * spec2.df * (t[end] - t[1])

        E̅₂ₘ = m₀ₘ/m₀₁
        E̅₂ₚ = m₀ₚ/m₀₁

        enrg_2nd[i,:] = [E̅₂ₘ E̅₂ₚ]
    end

    return max_heights, tensions, spec_nln, spec_lin, break_crit, enrg_2nd
end
"""
    resp_channel_stats(cont)

Statistics of every response channel of an OpenFAST output `cont` (column 1 time, then one
column per channel, as `outD_` with its `dataHdr`), over the whole record: one row per
channel, with the mean, standard deviation, median, rms, skewness, excess kurtosis and maximum,
rounded to 3 decimals. These are the rows of `resp_stats` in `OFastResp_<case>.db`
(`add_respstats`), and of `PostOpenFast.jl`'s `RespStats` file.

StatsBase's `kurtosis` is the excess kurtosis (0 for a Gaussian record). Before 2026-12-11
`PostOpenFast.jl` subtracted 3 again: `RespStats` files and `resp_stats` rows written before
then hold excess kurtosis − 3.
"""
function resp_channel_stats(cont)
    S = zeros(Float64, size(cont, 2) - 1, 7)
    for i ∈ 2:size(cont, 2)
        x = cont[:, i]
        S[i-1, :] = [mean(x), std(x), median(x), rms(x), skewness(x), kurtosis(x), maximum(x)]
    end
    return round.(S .* 1e3) ./ 1e3
end
