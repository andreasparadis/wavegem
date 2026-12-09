# Load necessary modules
using Plots, LaTeXStrings, LinearAlgebra, DelimitedFiles, Printf
using FFTW, DSP, Statistics, BSplineKit, PGFPlotsX
using SQLite, DataFrames
import ColorSchemes.darkrainbow

# gr(fontfamily = "Computer Modern", titlefont = (11, "New Century Schoolbook Bold"))

push!(PGFPlotsX.CUSTOM_PREAMBLE, "\\usepackage{amsmath}")
pgfplotsx()
# Global defaults for PGFPlotsX
default(
    size = (630, 540),
    titlefontsize = 11,
    guidefontsize = 11,
    tickfontsize = 11,
    legendfontsize = 10,
    legend_position = :topright,
    fontfamily = "serif"
)

# Include necessary scripts for functions
include("func/text_process.jl"); include("func/signal_processing.jl")
include("func/gausgress.jl");  include("func/directories.jl")
include("func/wave_theory.jl");  include("func/jonswap.jl")
include("func/event_proc.jl");  include("func/SQLiteQueries.jl")
include("func/peak_detect.jl")

#############################################################################################
# INPUT
const ρ, g, d, Ldom::Float64 = 1025.0, 9.81, 100.0, 2000.0  # density [kg/m³], gravity [m/s²], depth [m], domain length [m]
const T₀ₛ, T₀ₚ, T₀ₕ::Float64 = 102.388, 26.253, 17.354 # FOWT eigenfrequencies (surge, pitch, heave)
const pdir::String = "SE" # Parent directory in library folder
const phi_id::Int8 = 0    # Phase shift for decomposition: 0, 1, 2 , 3 == rand(), +π/2, +π, +3π/2
const prb_id::Int8 = 4    # ID No of probe from OW3D simulations
const γ::Float64 = 3.3  # JONSWAP peakedness
const fcut::Float64 = 17/32 # Cut-off frequency
const CET::Int = 1        # Type of CWE (Fairlead, Pitch, etc.) 
whichFOWT::Int8 = 1   # 1: OC4 semi-sub, 2: Mikes, 3: NREL OC4 semi-sub, 4: IEA Semi-sub
FOWTs = ("1_OC4Semi","2_Mikes","3_OC4Semi_OG","4_IEA_UMaineSemi")
FOWTs_Elev = ("OC4Semi","Mikes","OC4Semi_OG","IEA_UMaineSemi")
cb = darkrainbow

flong = true # Long simulation? Set true or false
fplots = false      # Display plots
fsvfgs = false    # Save plots (choose format below)
frec = true        # Write to database and output txt files
fig_fmt = ".pdf"    # Format for figures to be saved

# cases = [5.0 8.0; 6.0 8.0; 6.0 10.0; 7.0 10.0; 8.0 10.0; 7.0 12.0; 8.0 12.0]
cases = [5.0 8.0]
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

libpath::String = joinpath(pwd(),"library","SE") 
dstr = "d" * string(Int(d)) * "m" 

#############################################################################################
for i ∈ 1:Nc
    global Hₛ = cases[i,1]
    global Tₚ = cases[i,2]

    case_id = js_case(Hₛ, Tₚ, γ, flong) # Case of JONSWAP realisation
    case_label = "Hs$(Int(Hₛ))_Tp$(Int(Tₚ))"
    db_path = joinpath(libpath,case_id,dstr,"0",FOWTs[whichFOWT],"V02","ReEvent_$(case_label).db")
    init_reevent_db(db_path)

    CaseEv = 0

    for run_id ∈ 1:20
        GlobPaths = paths(pdir, run_id, phi_id, prb_id, flong, whichFOWT, Hₛ, Tₚ, Ldom)
        rundir = GlobPaths[4]
        Decpath, _, DecFigs, postOFpath, _, OFASTpath = GlobPaths[9:end]
        println(Decpath)
        println(postOFpath)
        println(OFASTpath)

        ReEvpath = joinpath(Decpath,"ReEvent_V02") 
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
        Finst = cont_tinst[:,2]                                   # Vector of corresponding force
        Nₑᵥ = length(tinst)
        CaseEv += Nₑᵥ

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
            GRrespath = joinpath(Eventpath,"ERGEEs_V02")
            fid = joinpath(Eventpath,"event_lin") # Event filename of 1st order elevation
            fid_pEWG = joinpath(GRrespath,"GEE_norm_pars")
            fid_pG = joinpath(GRrespath,"G_pars")
            CWE_Plots = Array{Any}(undef,0)
            fig_names = Array{String}(undef,0)

            # Global event ID
            glob_evID = CaseEv - Nₑᵥ + evID

            # Read event 1st order elevation
            cont = parse_fxw(fid, 0)
            tᵢ = (cont[:,1] .- cont[1,1])   # Event time vector
            ηᵢ = cont[:,2]      # Surface elevation
            uᵢ, θᵢ, ωᴴᵢ,_ = instant_freq(ηᵢ,tᵢ)

            # Shift zero time at critical peak
            lb, ub = cwe_bounds(ωᴴ, ω̄, Int(floor(tinst[evID]/dtₙₗₙ)+1))

            # Define truncated vector in correspondence with the ERGEEs_V02 module
            lbₜ = lb
            ubₜ = ub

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
            t̅ᶜ, T̅, A̅, Ωₙ, ϕ̃ₙ = cont[:,1], cont[:,2], cont[:,3], cont[:,4], cont[:,5]
            Nᴳᴱᴱ = length(t̅ᶜ)

            cont = parse_fxw(fid_pG, 1)     # Read event and GR parameters
            Hₛᴿ, Tₚᴿ, Ω, ϕ̃ = cont[1:4]
            t̅ᶜ .-= tᶜₛ/Tₚᴿ   # Shift temporal locations of GEEs
            A = A̅ * Hₛᴿ
            T = T̅ * Tₚᴿ
            tᶜ = t̅ᶜ * Tₚᴿ
            ωₚᴿ = 2π/Tₚᴿ
            ω̃ₙ = Ωₙ * ωₚᴿ

            # Read event parameters from file
            fpar = joinpath(Eventpath,"ev_pars")
            cont = parse_fxw(fpar, 1)  
            Hₛᵉᵛ, Tₚᵉᵛ, T₂₋, ΔTₑᵥ = cont[2:5]

            # Alternative non-dimensionalisations
            ϵₛₛ = Hₛᴿ / Tₚᴿ^2 * 2π/g  # Effective steepness
            ΔT̅ₑᵥ = ΔTₑᵥ / (ϵₛₛ*T₀ₛ)
            T̅₂₋ = T₂₋ / Tₚᴿ
            t̅ᶜᵣ = tᶜ ./ T₀ₚ
            t̅ᶜₑ = tᶜ ./ nextpow(2,ΔTₑᵥ)
            T̅ᵣ = T ./ T₀ₚ
            T̅ₑ = T ./ nextpow(2,ΔTₑᵥ)
            N̅ᴳᴱᴱ = Nᴳᴱᴱ / (ΔTₑᵥ/T₀ₛ)
            maxA̅ = maximum(A̅)

            # Peak instance intervals
            Δt̅ᶜ = diff(sort(t̅ᶜ))
            Δt̅ᶜᵣ = diff(sort(t̅ᶜᵣ))
            Δt̅ᶜₑ = diff(sort(t̅ᶜₑ))

            # Find maxima to allow identification of 1st and 2nd pass peaks
            fₛˡᵖ = round(1/(tᵢ[2]-tᵢ[1]))
            fcˡᵖ = 0.5*fcut
            Ntaps = nextpow(2,fₛˡᵖ/fcˡᵖ)   # No of taps
            uᶠˡᵗ = low_pass_filter(uᵢ, fcˡᵖ,fₛˡᵖ,Ntaps)
            MinPeakVal = 0
            MinPeakDist = 4/fcut
            a₁ₚ, t₁ₚ, _ = peaks_max_ext(uᶠˡᵗ,tᵢ, MinPeakVal, MinPeakDist, true)
            t̅₁ₚ = t₁ₚ./Tₚᴿ

            # Distinguish between 1st and 2nd pass GEEs
            Nᴳᴱᴱ₁ₚ = 0
            for i ∈ 1:Nᴳᴱᴱ
                tmp_var = round.(abs.(t̅ᶜ[i].-t̅₁ₚ) .*100)./100
                # println(tmp_var)
                imat = findall(x -> x<=0.125, tmp_var)
                if length(imat) == 1
                    Nᴳᴱᴱ₁ₚ += 1
                elseif length(imat) > 1
                    println("Something's wrong. Check the peak margin.")
                end
            end
            # Assign 1st pass parameters
            t̅ᶜ₁ₚ, t̅ᶜᵣ₁ₚ, t̅ᶜₑ₁ₚ = t̅ᶜ[1:Nᴳᴱᴱ₁ₚ], t̅ᶜᵣ[1:Nᴳᴱᴱ₁ₚ], t̅ᶜₑ[1:Nᴳᴱᴱ₁ₚ]
            T̅₁ₚ, T̅ᵣ₁ₚ, T̅ₑ₁ₚ = T̅[1:Nᴳᴱᴱ₁ₚ], T̅ᵣ[1:Nᴳᴱᴱ₁ₚ], T̅ₑ[1:Nᴳᴱᴱ₁ₚ]
            A̅₁ₚ, Ωₙ₁ₚ, ϕ̃ₙ₁ₚ = A̅[1:Nᴳᴱᴱ₁ₚ], Ωₙ[1:Nᴳᴱᴱ₁ₚ], ϕ̃ₙ[1:Nᴳᴱᴱ₁ₚ]
            N̅ᴳᴱᴱ₁ₚ = Nᴳᴱᴱ₁ₚ / (ΔTₑᵥ/T₀ₛ)

            # 1st pass peak instances intervals
            Δt̅ᶜ₁ₚ = diff(sort(t̅ᶜ₁ₚ))
            Δt̅ᶜᵣ₁ₚ = diff(sort(t̅ᶜᵣ₁ₚ))
            Δt̅ᶜₑ₁ₚ = diff(sort(t̅ᶜₑ₁ₚ))

            # Assign 2nd pass parameters
            t̅ᶜ₂ₚ, t̅ᶜᵣ₂ₚ, t̅ᶜₑ₂ₚ = t̅ᶜ[Nᴳᴱᴱ₁ₚ+1:end], t̅ᶜᵣ[Nᴳᴱᴱ₁ₚ+1:end], t̅ᶜₑ[Nᴳᴱᴱ₁ₚ+1:end]
            T̅₂ₚ, T̅ᵣ₂ₚ, T̅ₑ₂ₚ = T̅[Nᴳᴱᴱ₁ₚ+1:end], T̅ᵣ[Nᴳᴱᴱ₁ₚ+1:end], T̅ₑ[Nᴳᴱᴱ₁ₚ+1:end]
            A̅₂ₚ, Ωₙ₂ₚ, ϕ̃ₙ₂ₚ = A̅[Nᴳᴱᴱ₁ₚ+1:end], Ωₙ[Nᴳᴱᴱ₁ₚ+1:end], ϕ̃ₙ[Nᴳᴱᴱ₁ₚ+1:end]

            # 2nd pass peak instances intervals
            Δt̅ᶜ₂ₚ = diff(sort(t̅ᶜ₂ₚ))
            Δt̅ᶜᵣ₂ₚ = diff(sort(t̅ᶜᵣ₂ₚ))
            Δt̅ᶜₑ₂ₚ = diff(sort(t̅ᶜₑ₂ₚ))

            plt_passes = plot(xlab=L"\mathrm{\overline{t}~[s]}", ylab="A [m]", palette=[cb[8];cb[11];cb[4]])
            plot!(plt_passes, tᵢ./Tₚᴿ,uᶠˡᵗ,lab="Envelope", lw=2)
            plot!(plt_passes, t̅ᶜ₁ₚ,A̅₁ₚ.*Hₛᴿ, seriestype=:scatter, lab="1st pass")
            plot!(plt_passes, t̅ᶜ₂ₚ,A̅₂ₚ.*Hₛᴿ, seriestype=:scatter, lab="2nd pass")
            push!(CWE_Plots,plt_passes);    push!(fig_names,"passes")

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
            ηᵣ = zeros(Float64, Nₜ)  # Total surface elevation
            η₁ₚ = zeros(Float64, Nₜ)  # Total surface elevation
            Nₛ₂ = Int(nextpow(2,Nₜ)/2)

            plt_gn = plot(title="Gaussian Elementary Envelopes (GEEs)", ylab = "A [m]", palette=:darkrainbow)
            pltEWG = plot(title="Focused Wave Groups (FWGs)", xlab = "t [s]", ylab = "η [m]", palette=:darkrainbow)
            pltSPEC = plot(title="Amplitude spectra of FWGs",palette=:darkrainbow)
            
            for n ∈ 1:Nᴳᴱᴱ
                # Propagated Focused WGs
                gₙ = gauss_envelope(t, A[n], tᶜ[n], T[n])
                ηᶜⁿ = gₙ.*η
                ηᶜ = exp.(-1im * ω̃ₙ[n] * t)
                FR, MAG, ang, df,_ = one_side_asp(real(gₙ.*ηᶜ),t)
                ηₙ, η̂ = fcsd_wg(FR, MAG, t, A[n], tᶜ[n], ϕ̃ₙ[n])
                
                ηᵣ[:] = ηᵣ[:] .+ ηₙ

                if n == Nᴳᴱᴱ₁ₚ
                    η₁ₚ = ηᵣ[:]
                end

                plot!(plt_gn, t, gₙ, lab = L"g_{%$(n)}", lw=2, legend=:outerright, legendcolumns=1)
                plot!(pltEWG, t, ηₙ, lab = L"\eta_{%$(n)}", lw=2, legend=:outerright, legendcolumns=1)
                plot!(pltSPEC, FR, MAG, xlab = "f [Hz]", ylab = "A [m]", lab = L"g_{%$(n)}", lw=2, legend=:outerright, legendcolumns=1)
                plot!(pltSPEC, xlim=(0,fcut))                       
            end

            G = gauss_fun(t, A̅*Hₛᴿ, t̅ᶜ*Tₚᴿ, T̅*Tₚᴿ)
            G₁ₚ = gauss_fun(t, A̅₁ₚ*Hₛᴿ, t̅ᶜ₁ₚ*Tₚᴿ, T̅₁ₚ*Tₚᴿ)

            plot!(plt_gn, t, G, lab="G(t)", lw=2, lc=:gray)
            plt_GEEs = plot(plt_gn, pltEWG, layout=@layout [a;b])
            push!(CWE_Plots,plt_GEEs);    push!(fig_names,"GEEs")

            # fr_η, mag_η, ϕ_η, df_η, _ = one_side_asp(ηᵢ, tᵢ)

            # Statistical measures
            ## Truncate time related vectors to correctly calculate statistical measures
            uₑᵥ_tr = uₑᵥ[lbₜ-lb+1:end-(ub-ubₜ)]
            G_tr = G[lbₜ-lb+1:end-(ub-ubₜ)]
            G₁ₚ_tr = G₁ₚ[lbₜ-lb+1:end-(ub-ubₜ)]
            t_tr = t[lbₜ-lb+1:end-(ub-ubₜ)]
            η_tr = η[lbₜ-lb+1:end-(ub-ubₜ)]
            ηᵣ_tr = ηᵣ[lbₜ-lb+1:end-(ub-ubₜ)]
            η₁ₚ_tr = η₁ₚ[lbₜ-lb+1:end-(ub-ubₜ)]
            L_tr = length(uₑᵥ_tr)

            freq, mag_η, ϕ_η, df_η, _ = one_side_asp(η_tr, t_tr)
            _, mag, ϕ, df, _ = one_side_asp(ηᵣ_tr, t_tr)
            _, mag₁ₚ, ϕ₁ₚ, _, _ = one_side_asp(η₁ₚ_tr, t_tr)

            ## Mean Square Errors
            MSEᵤ = sum((uₑᵥ_tr .- G_tr).^2) / L_tr
            NMSEᵤ = MSEᵤ/var(uₑᵥ)
            MSEₜ = sum((η_tr .- ηᵣ_tr).^2) / L_tr 
            NMSEₜ = MSEₜ/var(η_tr)
            MSEₛ = sum((mag_η.-mag).^2) / Nₛ₂
            NMSEₛ = MSEₛ/var(mag_η)
            ## Cross-correlation
            CCRₜ = maximum(xcorr(η_tr, ηᵣ_tr)/ (std(η_tr) * std(ηᵣ_tr) * L_tr))
            CCRₛ = maximum(xcorr(mag_η, mag)/ (std(mag_η) * std(mag) * Nₛ₂))
            ## Cosine Similarity
            Na = sqrt(sum(η_tr.^2));   Nb = sqrt(sum(ηᵣ_tr.^2))
            CSₜ = dot(η_tr, ηᵣ_tr) / (Na*Nb) 
            Na = sqrt(sum(mag_η.^2));   Nb = sqrt(sum(mag.^2))
            CSₛ = dot(mag_η, mag) / (Na*Nb) 
            
            ## 1st pass statistical measures
            MSEᵤ = sum((uₑᵥ_tr .- G₁ₚ_tr).^2) / L_tr
            NMSEᵤ₁ₚ = MSEᵤ/var(uₑᵥ)
            MSEₜ = sum((η_tr .- η₁ₚ_tr).^2) / L_tr 
            NMSEₜ₁ₚ = MSEₜ/var(η₁ₚ_tr)
            MSEₛ = sum((mag_η.-mag₁ₚ).^2) / Nₛ₂
            NMSEₛ₁ₚ = MSEₛ/var(mag_η)
            ## Cross-correlation
            CCRₜ₁ₚ = maximum(xcorr(η_tr, η₁ₚ_tr)/ (std(η_tr) * std(η₁ₚ_tr) * L_tr))
            CCRₛ₁ₚ = maximum(xcorr(mag_η, mag₁ₚ)/ (std(mag_η) * std(mag₁ₚ) * Nₛ₂))
            ## Cosine Similarity
            Na = sqrt(sum(η_tr.^2));   Nb = sqrt(sum(η₁ₚ_tr.^2))
            CSₜ₁ₚ = dot(η_tr, η₁ₚ_tr) / (Na*Nb) 
            Na = sqrt(sum(mag_η.^2));   Nb = sqrt(sum(mag₁ₚ.^2))
            CSₛ₁ₚ = dot(mag_η, mag₁ₚ) / (Na*Nb) 

            # Plot original and reconstructed signals
            plt_eta = plot(title="Reconstruction of Critical Wave Event (CWE)", xlab="t [s]", ylab=L"\eta ~[m]", palette=[cb[4];cb[11];cb[8]]) 
            # plot!(tᵢ,ηᵢ, lab = L"\eta(t)",lw=2)
            plot!(t,η, lab = L"\eta(t)",lw=3)
            plot!(t, ηᵣ, lab = L"\sum \eta_n", lw=2)
            plot!(t, η₁ₚ, lab = L"\eta_{1p}", lw=1.5, line=:dot)
            plot!(t,uₑᵥ, lab=L"u", line=:dash)
            plot!(t,G, lab=L"G", line=:dash)
            plot!(t,G₁ₚ, lab=L"G_{1p}", line=:dash)
            # plot!(xlim=(tᵢ[1]-tₑ/50,tᵢ[end]+tₑ/50))
            # plot!(xlim=(-100,100))

            # Spectra of resulting signals
            plt_spec = plot(xlab = "f [Hz]", ylab = "S [m]", palette=[cb[4];cb[11];cb[8];cb[1]], legend=:topright)
            plot!(freq, mag_η,  lab = L"S_{ev}", lw=3)
            plot!(freq, mag, lab = L"S_G(f)", lw=2)
            plot!(freq, mag₁ₚ, lab = L"S_G^{1p}(f)", lw=1.5, line=:dot)
            plot!(xlim=(0,fcut))

            plt_recon = plot(plt_eta, plt_spec, layout=@layout [a;b])
            push!(CWE_Plots,plt_recon);    push!(fig_names,"reconstruction")

            if fplots
                for i ∈ CWE_Plots
                    display(i)
                end
            end

            if fsvfgs || frec
                if !isdir(joinpath(ReEvpath,case_str))
                    mkdir(joinpath(ReEvpath,case_str))
                    mkdir(joinpath(ReEvpath,evdir))
                elseif !isdir(joinpath(ReEvpath,evdir))
                    mkdir(joinpath(ReEvpath,evdir))
                end
            end

            if fsvfgs
                for i ∈ eachindex(CWE_Plots)
                    savefig(CWE_Plots[i],joinpath(ReEvpath,evdir,fig_names[i]*fig_fmt))
                end
            end

            if frec 
                fid = joinpath(ReEvpath,evdir,"event.Elev")
                open(fid, "w")
                writedlm(fid, [(t.+ (Tₑ - (tᵢ[end]-tᵢ[1]))/2 .+ t₀) η], '\t')
                 
                freq, mag_η, ϕ_η, df_η, _ = one_side_asp(η, t)
                _, mag, ϕ, df, _ = one_side_asp(ηᵣ, t)
                
                suffix = "resamp_FR.fronts"
                fid = joinpath(ReEvpath,evdir,suffix)
                open(fid, "w")
                head0 = [suffix "" "" ""]
                head1 = ["f" "a" "angle" "phase"]
                head2 = ["Hz" "m" "rad" "rad"]
                wcont = [head0; head1; head2; freq mag_η zeros(Float64,Nₛ₂) ϕ_η]
                writedlm(fid, wcont, '\t')

                # OpenFAST elevation input files
                OFElev = joinpath(OFASTpath,"ExtElev","$(case_id)",dstr,"$(run_id)",FOWTs_Elev[whichFOWT])

                if !isdir(joinpath(OFElev,case_str))
                    mkdir(joinpath(OFElev,case_str))
                    mkdir(joinpath(OFElev,evdir))
                elseif !isdir(joinpath(OFElev,evdir))
                    mkdir(joinpath(OFElev,evdir))
                end
                
                # CWE
                fid = joinpath(OFElev,evdir,"event.Elev")
                open(fid, "w")
                writedlm(fid, [(t.+ (Tₑ - (tᵢ[end]-tᵢ[1]))/2 .+ t₀) η], '\t')
                # HG
                fid = joinpath(OFElev,evdir,"ReFoGWs.Elev")
                open(fid, "w")
                writedlm(fid, [(t.+ (Tₑ - (tᵢ[end]-tᵢ[1]))/2 .+ t₀) ηᵣ], '\t')
                # HG-P1
                fid = joinpath(OFElev,evdir,"ReFoGWs_P1.Elev")
                open(fid, "w")
                writedlm(fid, [(t.+ (Tₑ - (tᵢ[end]-tᵢ[1]))/2 .+ t₀) η₁ₚ], '\t')

                # HG spectrum (front)
                suffix = "ReFoGWs_FR.fronts"
                fid = joinpath(ReEvpath,evdir,suffix)
                open(fid, "w")
                head0 = [suffix "" "" ""]
                head1 = ["f" "a" "angle" "phase"]
                head2 = ["Hz" "m" "rad" "rad"]
                wcont = [head0; head1; head2; freq mag zeros(Float64,Nₛ₂) ϕ]
                writedlm(fid, wcont, '\t')

                # HG-P1 spectrum (front)
                suffix = "ReFoGWs_P1_FR.fronts"
                fid = joinpath(ReEvpath,evdir,suffix)
                open(fid, "w")
                head0 = [suffix "" "" ""]
                head1 = ["f" "a" "angle" "phase"]
                head2 = ["Hz" "m" "rad" "rad"]
                wcont = [head0; head1; head2; freq mag zeros(Float64,Nₛ₂) ϕ]
                writedlm(fid, wcont, '\t')

                # Write SQLite tables
                # Insert MaxFair_99th
                pars_max_fair = [Hₛᴿ; Tₚᴿ; ϵₛₛ; tinst[evID]; Finst[evID]]
                add_maxfair_99th(db_path, run_id, evID, glob_evID, pars_max_fair)

                # Insert ev_pars
                pars_event = [ΔT̅ₑᵥ; N̅ᴳᴱᴱ; N̅ᴳᴱᴱ₁ₚ; Ω; ϕ̃; maxA̅; Hₛᵉᵛ/Hₛᴿ; Tₚᵉᵛ/Tₚᴿ; T̅₂₋]
                add_ev_pars(db_path, run_id, evID, glob_evID, pars_event)

                # Insert recon_stats
                stats = [NMSEᵤ; NMSEₜ; CCRₜ; CSₜ; NMSEₛ; CCRₛ; CSₛ]
                add_recon_stats(db_path, "recon_stats", run_id, evID, glob_evID, stats)
                stats = [NMSEᵤ₁ₚ; NMSEₜ₁ₚ; CCRₜ₁ₚ; CSₜ₁ₚ; NMSEₛ₁ₚ; CCRₛ₁ₚ; CSₛ₁ₚ]
                add_recon_stats(db_path, "recon_stats_1p", run_id, evID, glob_evID, stats)

                # Insert GEE_norm_pars
                pars_gees = [t̅ᶜ t̅ᶜᵣ t̅ᶜₑ T̅ T̅ᵣ T̅ₑ A̅ Ωₙ ϕ̃ₙ]
                add_gee_norm_pars(db_path, "GEE_norm_pars", run_id, evID, glob_evID, pars_gees)
                pars_gees = [t̅ᶜ₁ₚ t̅ᶜᵣ₁ₚ t̅ᶜₑ₁ₚ T̅₁ₚ T̅ᵣ₁ₚ T̅ₑ₁ₚ A̅₁ₚ Ωₙ₁ₚ ϕ̃ₙ₁ₚ]
                add_gee_norm_pars(db_path, "GEE_1p_norm_pars", run_id, evID, glob_evID, pars_gees)
                pars_gees = [t̅ᶜ₂ₚ t̅ᶜᵣ₂ₚ t̅ᶜₑ₂ₚ T̅₂ₚ T̅ᵣ₂ₚ T̅ₑ₂ₚ A̅₂ₚ Ωₙ₂ₚ ϕ̃ₙ₂ₚ]
                add_gee_norm_pars(db_path, "GEE_2p_norm_pars", run_id, evID, glob_evID, pars_gees)

                # Insert peak instance intervals
                pars_intervals = [Δt̅ᶜ Δt̅ᶜᵣ Δt̅ᶜₑ]
                add_peak_intervals(db_path, "peak_intervals",run_id, evID, glob_evID, pars_intervals)
                pars_intervals = [Δt̅ᶜ₁ₚ Δt̅ᶜᵣ₁ₚ Δt̅ᶜₑ₁ₚ]
                add_peak_intervals(db_path, "peak_interv_1p",run_id, evID, glob_evID, pars_intervals)
                pars_intervals = [Δt̅ᶜ₂ₚ Δt̅ᶜᵣ₂ₚ Δt̅ᶜₑ₂ₚ]
                add_peak_intervals(db_path, "peak_interv_2p",run_id, evID, glob_evID, pars_intervals)
            end
        end
    end
end