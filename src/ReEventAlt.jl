# Load necessary modules
using Plots, LaTeXStrings, LinearAlgebra, DelimitedFiles, Printf
using FFTW, DSP, Statistics, BSplineKit
using CurveFit: linear_fit
import ColorSchemes.darkrainbow

gr(fontfamily = "Computer Modern", titlefont = (11, "New Century Schoolbook Bold"))
cb = darkrainbow

# Include necessary scripts for functions
include("func/text_process.jl"); include("func/signal_processing.jl")
include("func/peak_detect.jl");  include("func/runge_kutta.jl")
include("func/fugees.jl");  include("func/directories.jl")
include("func/wave_theory.jl");  include("func/jonswap.jl")
include("func/event_proc.jl")

#############################################################################################
# INPUT
const ρ, g, d::Float64 = 1025.0, 9.81, 100.0  # density [kg/m³], gravity [m/s²], depth [m]
const T₀ₛ, T₀ₚ, T₀ₕ::Float64 = 102.388, 26.253, 17.354 # FOWT eigenfrequencies (surge, pitch, heave)
const pdir::String = "SE" # Parent directory in library folder
const phi_id::Int8 = 0    # Phase shift for decomposition: 0, 1, 2 , 3 == rand(), +π/2, +π, +3π/2
const prb_id::Int8 = 4    # ID No of probe from OW3D simulations
const γ::Float64 = 3.3  # JONSWAP peakedness
const fcut::Float64 = 0.53125 # Cut-off frequency

flong = true # Long simulation? Set true or false
frec = true
CET = 1 
prop = 0

cases = [5.0 8.0; 6.0 8.0; 6.0 10.0; 7.0 10.0; 8.0 10.0; 7.0 12.0; 8.0 12.0]
# cases = [7.0 12.0]
Nc = size(cases)[1]

if CET == 1        # Fairlead tension critical event
    case_str = "MaxFair"
elseif CET == 2    # Pitch critical event
    case_str = "MaxPitch"
elseif CET == 3    # CoM extreme displacement event 
    case_str = "MaxCoM"
else                # Response to extreme wave event
    case_str = "MaxWave"
end

#############################################################################################
for i ∈ 1:Nc
    global Hₛ = cases[i,1]
    global Tₚ = cases[i,2]

    for run_id ∈ 1:20
        GlobPaths = paths(pdir, run_id, phi_id, prb_id, flong)
        case_id, _, rundir = GlobPaths[2:4]
        Decpath, _, DecFigs, postOFpath, _, OFASTpath = GlobPaths[9:end]

        ReEvpath = joinpath(Decpath,"ReEvent") 
        fid_ss = joinpath(Decpath,"eta_nln") # Path to truncated full nln sea-state
        OFASTout = joinpath(postOFpath,"outD_")   # OpenFAST output file
        f_tinst = joinpath(postOFpath,case_str*"_tinsts_1ptile")   # OpenFAST events timestamps

        if !isdir(ReEvpath)
            mkdir(ReEvpath)
        end

        cont_OF = parse_fxw(OFASTout, 5)
        FAIRTEN2 = cont_OF[:,8]

        cont_tinst = parse_fxw(f_tinst, 0)                        # Read timestamps file
        tinst = cont_tinst[:,1]                                   # Vector of time instances
        Nₑᵥ = length(tinst)

        cont_nln = parse_fxw(fid_ss, 0)
        tₙₗₙ = cont_nln[:,1]
        ηₙₗₙ = cont_nln[:,2]
        dtₙₗₙ = round((tₙₗₙ[2] - tₙₗₙ[1])*1000)/1000
        nₜ = length(tₙₗₙ)

        cont_lin = parse_fxw(joinpath(Decpath,"eta_lin"), 0)     # 1st order component
        ηₗᵢₙ = cont_lin[:,2]

        ## Instantaneous frequency of the 1st order component and its mean (CWE boundaries)
        u, θ, ωᴴ, _, ω̄ = instant_freq(ηₗᵢₙ,tₙₗₙ)

        for evID ∈ 1:Nₑᵥ
            evdir = joinpath(case_str,"EV$evID")
            Eventpath = joinpath(Decpath,evdir)
            GRrespath = joinpath(Eventpath,"ERGEEs")
            fid = joinpath(Eventpath,"event_lin") # Event filename of 1st order elevation
            fid_pEWG = joinpath(GRrespath,"EWG_norm_pars")
            fid_pG = joinpath(GRrespath,"G_pars")

            # Read event 1st order elevation
            cont = parse_fxw(fid, 0)
            tᵢ = (cont[:,1] .- cont[1,1])   # Event time vector
            ηᵢ = cont[:,2]      # Surface elevation
            uᵢ, θᵢ, ωᴴᵢ,_ = instant_freq(ηᵢ,tᵢ)

            th_fit = linear_fit(tᵢ,unwrap(θᵢ))
            ωth = th_fit[2]    
            phith = th_fit[1]

            # Shift zero time at critical peak
            lb, ub = cwe_bounds(ωᴴ, ω̄, Int(floor(tinst[evID]/dtₙₗₙ)+1))

            ## Extend event by one up- and one down-crossing prior to lb and after ub
            while sign(ηₙₗₙ[lb-1])-sign(ηₙₗₙ[lb]) ≠ -2 && lb > 2
                lb -= 1
            end
            while sign(ηₙₗₙ[lb-1])-sign(ηₙₗₙ[lb]) ≠ 2 && lb > 2
                lb -= 1
            end

            while sign(ηₙₗₙ[ub+1])-sign(ηₙₗₙ[ub]) ≠ 2 && ub < (nₜ-1)
                ub += 1
            end
            while sign(ηₙₗₙ[ub+1])-sign(ηₙₗₙ[ub]) ≠ -2 && ub < (nₜ-1)
                ub += 1
            end

            tₑᵥ = tₙₗₙ[lb:ub] .- tₙₗₙ[lb]
            ηₑᵥ = ηₙₗₙ[lb:ub]
            FT2ₑᵥ = FAIRTEN2[lb:ub]
            FT2ₑᵥ⁺, i⁺ = findmax(FT2ₑᵥ);   tₘ⁺ = tₑᵥ[i⁺]
            H, tᴴ, _ = max_wave_height(ηₑᵥ,tₑᵥ)
                        
            tdist = tₘ⁺ .- tᴴ
            tdist_min, i_match = findmin(abs.(tdist))
            t₀ = tᴴ[i_match]

            # Highest peak
            ηHP = findmax(ηᵢ)[1]   
            iHP = findmax(ηᵢ)[2]
            tHP = tᵢ[iHP]

            tᶜₛ = t₀-tHP
            println("tᶜʳ-tᴴᴾ=", tᶜₛ)
            tᵢ = tᵢ .- t₀

            Tₑ = nextpow(2,tᵢ[end]-tᵢ[1])    # Maximum period / Return period
            tₑ = Tₑ    # [s] Simulation duration
            Nₛ = Int(tₑ/2)  # No of frequency components
            df = 1/tₑ       # Frequency resolution
            # fₛ = (Nₛ-1)/tₑ  # [Hz] Sampling frequency
            fₛ = 2^3  # [Hz] Sampling frequency

            # Read parameters of Gaussian Regression of wave event
            cont = parse_fxw(fid_pEWG, 1)   # Read EWGs parameters
            t̅ᶜ, T̅ₒ, A̅ₒ, β̃ = cont[:,1], cont[:,2], cont[:,3], cont[:,4]
            lenT = length(t̅ᶜ)

            cont = parse_fxw(fid_pG, 1)     # Read event and GR parameters
            Hₛᴿ, Tₚᴿ, Ω = cont[1:3]
            t̅ᶜ .-= tᶜₛ/Tₚᴿ   # Shift temporal locations of GEEs

            # Read event parameters from file
            fpar = joinpath(Eventpath,"ev_pars")
            cont = parse_fxw(fpar, 1)  
            T₂₋, ΔT = cont[4], cont[5]

            #############################################################################################
            # Propagation of individual EWGs
            ## Sampling frequency fs>=2*fcut=fnyq
            ωcut = 2π*fcut #  [rad/s] Cut-off frequency for JONSWAP spectrum
            Tᵢ = 1/fcut    # [s]
            dt = 1/fₛ
            Nₜ = Int64(round(tₑ/dt))

            ## Initialize vectors
            t = zeros(Float64,Nₜ)
            [t[i] = (i-1)*dt for i ∈ 1:Nₜ]
            t = t .- (Tₑ - (tᵢ[end]-tᵢ[1]))/2 .- t₀ 

            # Re-sampling event
            itp_ηᵢ = interpolate(tᵢ, ηᵢ, BSplineOrder(4))
            η = itp_ηᵢ.(t)

            itp_uᵢ = interpolate(tᵢ, uᵢ, BSplineOrder(4))
            uₑᵥ = itp_uᵢ.(t)

            ## Generate surface elevation
            TOT = zeros(ComplexF64, Nₜ)  # Total surface elevation
            Nₛ₂ = Int(nextpow(2,Nₜ)/2)
            SP_TOT = zeros(Float64, Nₛ₂) # Total spectrum of propagated Gaussian EWGs

            plt_gn = plot(palette=:darkrainbow)
            pltEWG = plot(palette=:darkrainbow)
            pltSPEC = plot(palette=:darkrainbow)

            for n ∈ 1:lenT
                # Propagated EWG
                gₙ, ηᶜ, ηₙ, FR, MAG = recon(prop, A̅ₒ[n], t̅ᶜ[n], T̅ₒ[n], β̃[n], Hₛᴿ, Tₚᴿ, Ω, t)

                TOT[:] = TOT[:] .+ real.(ηₙ)
                SP_TOT[:] = SP_TOT[:] .+ MAG

                plot!(plt_gn, t, gₙ, xlab = "t [s]", ylab = "A [m]", lab = "g$(n)", lw=2, legend=:outerbottom, legendcolumns=min(lenT,8))
                plot!(pltEWG, t, real(ηₙ), xlab = "t [s]", ylab = "η [m]", lab = "η$(n)", lw=2, legend=:outerbottom, legendcolumns=min(lenT,8))
                plot!(pltSPEC, FR, MAG, xlab = L"f [Hz]", ylab = L"A [m]", lab = "g$(n)", lw=2, legend=:outerbottom, legendcolumns=min(lenT,8))
                plot!(pltSPEC, xlim=(0,fcut))                       
            end

            G = gauss_fun(t, A̅ₒ*Hₛᴿ, t̅ᶜ*Tₚᴿ, T̅ₒ*Tₚᴿ)
            ηᴳ = real(TOT)

            # fr_η, mag_η, ϕ_η, df_η, _ = one_side_asp(ηᵢ, tᵢ)
            freq, mag_η, ϕ_η, df_η, _ = one_side_asp(η, t)
            _, mag, ϕ, df, _ = one_side_asp(ηᴳ, t)

            # Focused Wave (SFWG)
            Sfcsd = 1/2 / df .* SP_TOT.^2
            A₀ = A̅ₒ[1]*Hₛᴿ

            ηfcsd = fcsd_wg(freq, Sfcsd, t, A₀, 0, 0)
            _, mag_fcsd, pfi, _ = one_side_asp(ηfcsd, t)

            # Statistical measures
            ## Mean Square Errors
            MSEᵤ = sum((uₑᵥ.-G).^2) / Nₜ
            NMSEᵤ = MSEᵤ/var(uₑᵥ)
            MSEₜ = sum((η.-ηᴳ).^2) / Nₜ 
            NMSEₜ = MSEₜ/var(η)
            MSEₛ = sum((mag_η.-mag).^2) / Nₛ₂
            NMSEₛ = MSEₛ/var(mag_η)
            ## Cross-correlation
            CCRₜ = maximum(xcorr(η, ηᴳ)/ (std(η) * std(ηᴳ) * Nₜ))
            CCRₛ = maximum(xcorr(mag_η, mag)/ (std(mag_η) * std(mag) * Nₛ₂))
            ## Cosine Similarity
            Na = sqrt(sum(η.^2));   Nb = sqrt(sum(ηᴳ.^2))
            CSₜ = dot(η, ηᴳ) / (Na*Nb) 
            Na = sqrt(sum(mag_η.^2));   Nb = sqrt(sum(mag.^2))
            CSₛ = dot(mag_η, mag) / (Na*Nb) 

            println("NMSEᵤ = $NMSEᵤ")
            println("NMSEₜ = $NMSEₜ")
            println("CCRₜ = $CCRₜ")
            println("CSₜ = $CSₜ")
            println("NMSEₛ = $NMSEₛ")
            println("CCRₛ = $CCRₛ")
            println("CSₛ = $CSₛ")

            # Plot original and reconstructed signals
            plt_eta = plot(xlab=L"t~[s]", ylab=L"\eta ~[m]", palette=[cb[8];cb[11]]) 
            # plot!(tᵢ,ηᵢ, lab = L"\eta(t)",lw=2)
            plot!(t,η, lab = L"\eta(t)",lw=2)
            plot!(t, ηᴳ, lab = L"\eta^{\prime}_G (t)", lw=2, line=:dot)
            plot!(t,uₑᵥ, lab=L"u", line=:dash)
            plot!(t,G, lab=L"u_G", line=:dash)
            # plot!(xlim=(tᵢ[1]-tₑ/50,tᵢ[end]+tₑ/50))
            # plot!(xlim=(-100,100))

            plt_fcsd = plot(xlab=L"t~[s]", ylab=L"\eta ~[m]", palette=[cb[8];cb[11];cb[4];cb[1];cb[6]]) 
            plot!(t,η, lab = L"\eta(t)",lw=2)
            plot!(t, ηfcsd, lab = L"\eta_{fcsd}", lw=2, line=:dot)

            # Spectra of resulting signals
            plt_spec = plot(xlab = L"f~[Hz]", ylab = L"S~ [m]", palette=[cb[8];cb[11];cb[4];cb[1]], legend=:topright)
            plot!(freq, mag_η,  lab = L"S_{ev}", lw=2)
            plot!(freq, mag, lab = L"S_G(f)", lw=2, line=:dot)
            plot!(freq, SP_TOT, lab = L"S(f)", lw=2, line=:dashdot)
            plot!(xlim=(0,fcut))

            display(plt_gn)
            display(pltEWG)
            display(pltSPEC)
            display(plt_eta)
            display(plt_fcsd)
            display(plt_spec)

            if frec 
                if !isdir(joinpath(ReEvpath,case_str))
                    mkdir(joinpath(ReEvpath,case_str))
                    mkdir(joinpath(ReEvpath,evdir))
                elseif !isdir(joinpath(ReEvpath,evdir))
                    mkdir(joinpath(ReEvpath,evdir))
                end

                fid = joinpath(ReEvpath,evdir,"reconstruction")
                savefig(plt_eta, fid*".svg");  savefig(plt_eta, fid*".png")
                fid = joinpath(ReEvpath,evdir,"focused_wave")
                savefig(plt_fcsd, fid*".svg");  savefig(plt_fcsd, fid*".png")
                fid = joinpath(ReEvpath,evdir,"spectra")
                savefig(plt_spec, fid*".svg");  savefig(plt_spec, fid*".png")
                
                fid = joinpath(ReEvpath,evdir,"elem_envs")
                savefig(plt_gn, fid*".svg");  savefig(plt_gn, fid*".png")
                
                fid = joinpath(ReEvpath,evdir,"EWGs")
                savefig(pltEWG, fid*".svg");  savefig(pltEWG, fid*".png")

                fid = joinpath(ReEvpath,evdir,"event.Elev")
                open(fid, "w")
                writedlm(fid, [t.+t₀ η], '\t')

                fid = joinpath(ReEvpath,evdir,"recon_stats")
                headSt = ["NMSEᵤ" "NMSEₜ" "CCRₜ" "CSₜ" "NMSEₛ" "CCRₛ" "CSₛ"]
                rowSt = round.([NMSEᵤ NMSEₜ CCRₜ CSₜ NMSEₛ CCRₛ CSₛ]*1e3)./1e3 
                # rowSt = [@sprintf("%.3e", num) for num in rowSt]
                open(fid, "w")
                writedlm(fid, [headSt; rowSt], '\t')

                suffix = "resamp_FR.fronts"
                fid = joinpath(ReEvpath,evdir,suffix)
                open(fid, "w")
                head0 = [suffix "" "" ""]
                head1 = ["f" "a" "angle" "phase"]
                head2 = ["Hz" "m" "rad" "rad"]
                wcont = [head0; head1; head2; freq mag_η zeros(Float64,Nₛ₂) ϕ_η]
                writedlm(fid, wcont, '\t')

                fid = joinpath(ReEvpath,evdir,"theta_fit")
                headSt = ["Ω" "ϕ̃"]
                rowSt = round.([ωth/(2π/Tₚᴿ) phith]*1e3)./1e3 
                open(fid, "w")
                writedlm(fid, [headSt; rowSt], '\t')

                # OpenFAST elevation input files
                OFElev = joinpath(OFASTpath,"ExtElev","$(case_id)","$(run_id)")

                if !isdir(joinpath(OFElev,case_str))
                    mkdir(joinpath(OFElev,case_str))
                    mkdir(joinpath(OFElev,evdir))
                elseif !isdir(joinpath(OFElev,evdir))
                    mkdir(joinpath(OFElev,evdir))
                end
                
                fid = joinpath(OFElev,evdir,"event.Elev")
                open(fid, "w")
                writedlm(fid, [t.+(Tₑ-tᵢ[end]-t₀) η], '\t')

                fid = joinpath(OFElev,evdir,"ReFoGWs.Elev")
                open(fid, "w")
                writedlm(fid, [t.+(Tₑ-tᵢ[end]-t₀) ηᴳ], '\t')

                suffix = "ReFoGWs_FR.fronts"
                fid = joinpath(ReEvpath,evdir,suffix)
                open(fid, "w")
                head0 = [suffix "" "" ""]
                head1 = ["f" "a" "angle" "phase"]
                head2 = ["Hz" "m" "rad" "rad"]
                wcont = [head0; head1; head2; freq mag zeros(Float64,Nₛ₂) ϕ]
                writedlm(fid, wcont, '\t')

                fid = joinpath(ReEvpath,evdir,"GEEs_norm_pars")
                # head = ["t̅ᶜ [-]" "T̅ₒ [-]" "A̅ₒ [-]" "βᵢ [rad]"]
                head = ["t̅ᶜ [-]" "T̅ₒ [-]" "A̅ₒ [-]" "β̃ [rad]"]
                open(fid, "w")
                row = [t̅ᶜ T̅ₒ A̅ₒ β̃ ]
                writedlm(fid, [head; row], '\t')
            end
        end
    end
end