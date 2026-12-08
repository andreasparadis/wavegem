# Load necessary modules
using Plots, LaTeXStrings, LinearAlgebra, DelimitedFiles
using FFTW, DSP, Statistics, BSplineKit, StatsBase, Distributions, Copulas, Optim
using StatsPlots, ContinuousWavelets
import ColorSchemes.darkrainbow

gr(fontfamily = "Computer Modern", titlefont = (11, "New Century Schoolbook Bold"))
cb = darkrainbow

# Include necessary scripts for functions
include("func/text_process.jl"); include("func/signal_processing.jl")
include("func/peak_detect.jl");  include("func/runge_kutta.jl")
include("func/fugees.jl");       include("func/directories.jl")
include("func/wave_theory.jl");  include("func/jonswap.jl")
include("func/stat_process.jl"); include("func/event_proc.jl")

#############################################################################################
# INPUT
const ρ, g, d, Ldom::Float64 = 1025.0, 9.81, 100.0, 2000.0  # density [kg/m³], gravity [m/s²], depth [m], domain length [m]
const T₀ₛ, T₀ₚ, T₀ₕ::Float64 = 102.338, 26.253, 17.354 # FOWT eigenfrequencies (surge, pitch, heave)
const pdir::String = "SE" # Parent directory in library folder
const phi_id::Int8 = 0    # Phase shift for decomposition: 0, 1, 2 , 3 == rand(), +π/2, +π, +3π/2
const prb_id::Int8 = 4    # ID No of probe from OW3D simulations
const γ::Float64 = 3.3  # JONSWAP peakedness
const fcut::Float64 = 0.53125 # Cut-off frequency
whichFOWT::Int8 = 1   # 1: OC4 semi-sub, 2: Mikes, 3: NREL OC4 semi-sub, 4: IEA Semi-sub
FOWTs = ("1_OC4Semi","2_Mikes","3_OC4Semi_OG","4_IEA_UMaineSemi")

flong = true # Long simulation? Set true or false
fplot = false # Show event plots?
frplot = true # Show run plots?

libpath = joinpath(pwd(),"library")

cases = [7.0 12.0]
# cases = [5.0 8.0; 6.0 8.0; 6.0 10.0; 7.0 10.0; 8.0 10.0; 7.0 12.0; 8.0 12.0]
Nc = size(cases)[1]

# Define wavelet and scales
c = wavelet(Morlet(π), β=2)
fc = 0.8125
# Define frequency range of interest (in Hz)
f_min = 0.0312
f_max = fcut/2
# Calculate corresponding scales
Δt = 0.125*2
a_min = floor(fc / (f_max * Δt))
a_max = floor(fc / (f_min * Δt))

# Generate scales (e.g., linearly spaced)
# scl = range(a_min, a_max, length=2^10)
# scl = range(a_min, a_max, step=2)  # Adjust step as needed
# scl = exp10.(range(log10(a_min), log10(a_max), length=100))

#############################################################################################
# Initialisation
## Initialise certain plots 
plt_H = plot(xlab="Event", ylab=L"\overline{H}", seriestype=:scatter, leg=:false, title="Normalised Max Wave Heights", 
    palette=[cb[11];cb[9];cb[7];cb[5];cb[3];cb[1]])
plt_HF = plot(xlab="H [m]", ylab="F [kN]", seriestype=:scatter, leg=:false, title="Wave Heights vs Fairlead tension", 
    palette=[cb[11];cb[11];cb[9];cb[9];cb[7];cb[7];cb[5];cb[5];cb[3];cb[3];cb[1];cb[1]])
plt_FX = plot(xlab="F [kN]", ylab=L"\angle X - \angle \eta", seriestype=:scatter, leg=:false, title="Fairlead tension vs Surge motion phase", 
    palette=[cb[11];cb[11];cb[9];cb[9];cb[7];cb[7];cb[5];cb[5];cb[3];cb[3];cb[1];cb[1]], 
    yticks=(-2π:π/2:2π, ["-2π", "-3π/2", "-π", "-π/2", "0", "π/2", "π", "3π/2", "2π"]), ylim=(-π, π))
plt_FẊ = plot(xlab="F [kN]", ylab=L"\angle \dot{X} - \angle \eta", seriestype=:scatter, leg=:false, title="Fairlead tension vs Surge velocity phase", 
    palette=[cb[11];cb[11];cb[9];cb[9];cb[7];cb[7];cb[5];cb[5];cb[3];cb[3];cb[1];cb[1]],
    yticks=(-2π:π/2:2π, ["-2π", "-3π/2", "-π", "-π/2", "0", "π/2", "π", "3π/2", "2π"]), ylim=(-π, π))
plt_FẌ = plot(xlab="F [kN]", ylab=L"\angle \ddot{X} - \angle \eta", seriestype=:scatter, leg=:false, title="Fairlead tension vs Surge acceleration phase", 
    palette=[cb[11];cb[11];cb[9];cb[9];cb[7];cb[7];cb[5];cb[5];cb[3];cb[3];cb[1];cb[1]],
    yticks=(-2π:π/2:2π, ["-2π", "-3π/2", "-π", "-π/2", "0", "π/2", "π", "3π/2", "2π"]), ylim=(-π, π))
plt_FXᶠ = plot(xlab="F [kN]", ylab=L"\angle X - \angle F_{moor}", seriestype=:scatter, leg=:false, title="Fairlead tension vs Surge motion phase", 
    palette=[cb[11];cb[11];cb[9];cb[9];cb[7];cb[7];cb[5];cb[5];cb[3];cb[3];cb[1];cb[1]], 
    yticks=(-2π:π/2:2π, ["-2π", "-3π/2", "-π", "-π/2", "0", "π/2", "π", "3π/2", "2π"]), ylim=(-π, π))
plt_FẊᶠ = plot(xlab="F [kN]", ylab=L"\angle \dot{X} - \angle F_{moor}", seriestype=:scatter, leg=:false, title="Fairlead tension vs Surge velocity phase", 
    palette=[cb[11];cb[11];cb[9];cb[9];cb[7];cb[7];cb[5];cb[5];cb[3];cb[3];cb[1];cb[1]],
    yticks=(-2π:π/2:2π, ["-2π", "-3π/2", "-π", "-π/2", "0", "π/2", "π", "3π/2", "2π"]), ylim=(-π, π))
plt_FẌᶠ = plot(xlab="F [kN]", ylab=L"\angle \ddot{X} - \angle F_{moor}", seriestype=:scatter, leg=:false, title="Fairlead tension vs Surge acceleration phase", 
    palette=[cb[11];cb[11];cb[9];cb[9];cb[7];cb[7];cb[5];cb[5];cb[3];cb[3];cb[1];cb[1]],
    yticks=(-2π:π/2:2π, ["-2π", "-3π/2", "-π", "-π/2", "0", "π/2", "π", "3π/2", "2π"]), ylim=(-π, π))

TotEv = 0   # Total number of events
∅ = Array{Any}(undef,0)
∅ᶠ = Array{Float64}(undef,0)
H_mism, A_mism, HA_mism = [∅[:] for _ = 1:3]
all_H̅ₘₐₓ, all_Hᶜʳ, all_H̅ᶜʳ, all_Fₘₐₓ, all_Δθˢⁿ, all_Δθᵛⁿ, all_Δθᵃⁿ, all_Δθˢᶠ, all_Δθᵛᶠ, all_Δθᵃᶠ = [∅ᶠ[:] for _ = 1:10]
all_θₖ, all_θˢₖ, all_θᵛₖ, all_θᵃₖ, all_θᶠₖ = [∅ᶠ[:] for _ = 1:5]
Hout = Array{String}(undef,0)

#############################################################################################
# Loop through all cases, runs and events
for i ∈ 1:Nc
    global Hₛ = cases[i,1]
    global Tₚ = cases[i,2]

    # Initialisation
    Hᶜʳ, H̅ᶜʳ, Hₘₐₓ, H̅ₘₐₓ, Fₘₐₓ, Δθˢⁿ, Δθᵛⁿ, Δθᵃⁿ, Δθˢᶠ, Δθᵛᶠ, Δθᵃᶠ = [∅ᶠ[:] for _ = 1:11]
    θₖ, θˢₖ, θᵛₖ, θᵃₖ, θᶠₖ = [∅ᶠ[:] for _ = 1:5]
    cwe_psd_mags = zeros(Float64,2^15)
    cwe2_psd_mags = zeros(Float64,2^15)
    cwe_ang = zeros(Float64,2^15)
    cwe2_ang = zeros(Float64,2^15)
    CaseEv = 0

    plt_case_psds = plot(title="1st-order component", ylab=L"A~[m]",palette=[cb[11];cb[4];cb[8]], xlim=(0,fcut/2))
    plt_case_psds_2 = plot(title=L"2nd^{-}"*"-order component",xlab="f [Hz]", ylab=L"A~[m]",palette=[cb[11];cb[4];cb[8]], xlim=(0,fcut/2))
    # plt_case_psds = plot(ylab=L"PSD~[\frac{m^2}{Hz}]",palette=[cb[11];cb[4];cb[8]], xlim=(0,fcut))
    # plt_case_psds_2 = plot(xlab="f [Hz]", ylab=L"PSD~[\frac{m^2}{Hz}]",palette=[cb[11];cb[4];cb[8]], xlim=(0,fcut))
    plt_case_ang = plot(ylab=L"\phi~[rad]",palette=[cb[11];cb[4];cb[8]], xlim=(0,fcut/2), ylim=(-150,50))
    plt_case_ang_2 = plot(xlab="f [Hz]", ylab=L"\phi~[rad]",palette=[cb[11];cb[4];cb[8]], xlim=(0,fcut/2), ylim=(-150,50))

    # for run_id ∈ 1:20
    for run_id ∈ 5:5
        RunPlots, run_plt_names = ∅[:], ∅[:]

        GlobPaths = paths(pdir, run_id, phi_id, prb_id, flong, whichFOWT, Ldom, d)
        global casedir = GlobPaths[3]
        case_id, _, rundir = GlobPaths[2:4]
        Decpath, _, DecFigs, postOFpath, _, OFASTpath = GlobPaths[9:end]
        case_str = "MaxFair"

        OFASTout = joinpath(postOFpath,"outD_")   # OpenFAST output file
        cont_OF = parse_fxw(OFASTout, 5)
        Surge = cont_OF[:,2]
        FAIRTEN2 = cont_OF[:,8]
        Ẋ, Ẍ = derivatives(cont_OF[:,2],cont_OF[:,1])

        fid_ss = joinpath(Decpath,"eta_nln") # Path to truncated full nln sea-state
        cont1 = parse_fxw(fid_ss, 0)
        tOG = cont1[:,1]
        A̅00 = cont1[:,2]
        dt = round((tOG[2]-tOG[1])*1000)/1000  # time step
        nₜ = length(tOG)
        Hₛᵃ = 4*std(A̅00)

        fid_ss_lin = joinpath(Decpath,"eta_lin") # Path to truncated linear component
        cont_lin = parse_fxw(fid_ss_lin, 0)
        ηₗᵢₙ = cont_lin[:,2]

        FRₗᵢₙ, PSDₗᵢₙ, ϕₗᵢₙ, _, _, Nₛₛ, _ = one_side_asp(ηₗᵢₙ,tOG)
        # FRₗᵢₙ, PSDₗᵢₙ, ϕₗᵢₙ, _, _, Nₛₛ, _, Eₗᵢₙ = one_side_psd(ηₗᵢₙ,tOG)
        plt_psd = plot(xlab="f [Hz]", ylab=L"A~[m]",palette=[cb[11];cb[4];cb[8]], xlim=(0,fcut))
        plot!(plt_psd, FRₗᵢₙ, PSDₗᵢₙ, lab="sea-state - 1st order", lw=2, lc=:red)
        
        # Instantaneous frequency, Event Identification & Statistics
        u, θ, ωᴴ, _ = instant_freq(A̅00,tOG)
        # Instantaneous frequency of the 1st order component and its mean (CWE boundaries)
        _, _, ωᴴˡ, _, ω̄ˡ = instant_freq(ηₗᵢₙ,tOG)
        # θ = mod2pi.(θ)
        θ = mod.(θ .+ π, 2π) .- π
        𝓗 = hilbert(FAIRTEN2.-mean(FAIRTEN2));  uᶠ = abs.(𝓗);   θᶠ = angle.(𝓗)
        𝓗 = hilbert(Surge.-mean(Surge));  uˢ = abs.(𝓗);   θˢ = angle.(𝓗)
        𝓗 = hilbert(Ẋ);  θᵛ = angle.(𝓗)
        𝓗 = hilbert(Ẍ);  θᵃ = angle.(𝓗)

        f_tinst = joinpath(postOFpath,case_str*"_tinsts_1ptile")   # OpenFAST events timestamps
        cont = parse_fxw(f_tinst, 0)                        # Read timestamps file
        tinst = cont[:,1]                                   # Vector of time instances
        Nₑᵥ = size(cont)[1]
        println("Number of identified events: ", Nₑᵥ)
        CaseEv += Nₑᵥ
        t_match = Array{Float64}(undef,0)

        # for evID ∈ 1:Nₑᵥ
        for evID ∈ 1:1
            EvPlots = Array{Any}(undef,0)
            plt_img_names = Array{Any}(undef,0)

            FOWT_dir = joinpath(rundir,"CWEs",FOWTs[whichFOWT])
            evdir = joinpath(FOWT_dir,case_str,"EV$evID") # Output directory
            println(evdir)

            fid_ev = joinpath(evdir,"event_lin") # File name
            cont = parse_fxw(fid_ev, 0)
            t = cont[:,1]
            η = cont[:,2]
            _ = instant_freq(η,t)

            # display(plot(t,η))
            nₑᵥ = length(η)
            η_pad = [η;zeros(Float64,nₜ-nₑᵥ)]
            scale_factor =sqrt(nextpow(2,nₜ)/nextpow(2,nₑᵥ))

            FRᵉᵛₗᵢₙ, PSDᵉᵛₗᵢₙ, ϕᵉᵛₗᵢₙ, _, _, Nₛᵉ, _ = one_side_asp(η_pad,tOG)
            # FRᵉᵛₗᵢₙ, PSDᵉᵛₗᵢₙ, ϕᵉᵛₗᵢₙ, _, _, Nₛᵉ, _, Eᵉᵛₗᵢₙ = one_side_psd(η_pad,tOG)
            # FRᵉᵛₗᵢₙ, PSDᵉᵛₗᵢₙ, ϕᵉᵛₗᵢₙ, _, _, Nₛᵉ, _, Eᵉᵛₗᵢₙ = one_side_psd(η,t)
            plot!(plt_psd, FRᵉᵛₗᵢₙ, PSDᵉᵛₗᵢₙ * scale_factor, lab=:false, lw=1, lc=:gray, ls=:dot)
            plot!(plt_case_psds, FRᵉᵛₗᵢₙ, PSDᵉᵛₗᵢₙ * scale_factor, lab=:false, lw=1, lc=:gray, ls=:dot)
            plot!(plt_case_ang, FRᵉᵛₗᵢₙ, unwrap(ϕᵉᵛₗᵢₙ), lab=:false, lw=1, lc=:gray, ls=:dot)

            cwe_psd_mags .+= PSDᵉᵛₗᵢₙ * scale_factor
            cwe_ang .+= unwrap(ϕᵉᵛₗᵢₙ)

            # 2nd minus component
            fid_ev_2nd = joinpath(evdir,"eta_2nd-") # File name
            cont = parse_fxw(fid_ev_2nd, 0)
            η2 = cont[:,2]

            η2_pad = [η2;zeros(Float64,nₜ-nₑᵥ)]

            _, PSDᵉᵛ2, ϕᵉᵛ2, _, _, _, _ = one_side_asp(η2_pad,tOG)
            # _, PSDᵉᵛ2, ϕᵉᵛ2, _, _, _, _, Eᵉᵛ2 = one_side_psd(η2_pad,tOG)
            plot!(plt_case_psds_2, FRᵉᵛₗᵢₙ, PSDᵉᵛ2 * scale_factor, lab=:false, lw=1, lc=:gray, ls=:dot)
            plot!(plt_case_ang_2, FRᵉᵛₗᵢₙ, unwrap(ϕᵉᵛ2), lab=:false, lw=1, lc=:gray, ls=:dot)

            cwe2_psd_mags .+= PSDᵉᵛ2 * scale_factor
            cwe2_ang .+= unwrap(ϕᵉᵛ2)

            # Event limits
            lb, ub = cwe_bounds(ωᴴˡ, ω̄ˡ, Int(floor(tinst[evID]/dt)+1))
            lb -= 1
            ub += 1

            # Isolate the event time histories from the full simulations
            tₑᵥ, ηₑᵥ, uₑᵥ, FT2ₑᵥ, Sₑᵥ = tOG[lb:ub], A̅00[lb:ub], u[lb:ub], FAIRTEN2[lb:ub], Surge[lb:ub]
            
            # Find maximum values & their positions
            ηₑᵥ⁺, i⁺ = findmax(ηₑᵥ);       tₙ⁺ = tₑᵥ[i⁺]
            FT2ₑᵥ⁺, i⁺ = findmax(FT2ₑᵥ);   tₘ⁺ = tₑᵥ[i⁺]
            ## Store phase differences at max tension instance
            push!(θₖ,θ[i⁺]);     push!(θˢₖ,θˢ[i⁺]);  push!(θᵛₖ,θᵛ[i⁺]);    push!(θᵃₖ,θᵃ[i⁺]);  push!(θᶠₖ,θᶠ[i⁺]) 
            push!(Δθˢⁿ,θˢ[i⁺]-θ[i⁺]);  push!(Δθᵛⁿ,θᵛ[i⁺]-θ[i⁺]);  push!(Δθᵃⁿ,θᵃ[i⁺]-θ[i⁺])
            push!(Δθˢᶠ,θˢ[i⁺]-θᶠ[i⁺]);  push!(Δθᵛᶠ,θᵛ[i⁺]-θᶠ[i⁺]);  push!(Δθᵃᶠ,θᵃ[i⁺]-θᶠ[i⁺])
            Sₑᵥ⁺, i⁺ = findmax(abs.(Sₑᵥ));       tₛ⁺ = tₑᵥ[i⁺]
            uₑᵥ⁺, i⁺ = findmax(uₑᵥ);       tᵤ⁺ = tₑᵥ[i⁺]

            # Normalise time histories to their maximum value for illustration purposes
            η̅ₑᵥ = ηₑᵥ ./ ηₑᵥ⁺
            u̅ₑᵥ = uₑᵥ ./ uₑᵥ⁺
            S̅ₑᵥ = (Sₑᵥ .- mean(Sₑᵥ)) ./ (Sₑᵥ⁺ - mean(Sₑᵥ))
            F̅T2ₑᵥ = (FT2ₑᵥ .- mean(FT2ₑᵥ)) ./ (FT2ₑᵥ⁺ - mean(FT2ₑᵥ))

            # Wave heights
            H, tᴴ, H⁺, t⁻ₘₐₓ, t⁺ₘₐₓ, η⁻ₘₐₓ, η⁺ₘₐₓ, i⁻ₘₐₓ, i⁺ₘₐₓ, iᵈ, _ = max_wave_height(η̅ₑᵥ,tₑᵥ)
            
            tdist = tₘ⁺ .- tᴴ
            tdist_min, i_match = findmin(abs.(tdist))
            push!(t_match,tᴴ[i_match])
            push!(Hᶜʳ, H[i_match]*ηₑᵥ⁺)
            push!(H̅ᶜʳ, H[i_match]*ηₑᵥ⁺/Hₛᵃ)
            push!(Hₘₐₓ,H⁺*ηₑᵥ⁺)
            push!(H̅ₘₐₓ,H⁺*ηₑᵥ⁺/Hₛᵃ)
            push!(Fₘₐₓ,FT2ₑᵥ⁺)

            # Perform checks
            dstr = "d" * string(d) * "m"
            EvLab = joinpath(case_id,dstr,"$run_id","EV$evID")
            ## Wave height outliers
            if H⁺*ηₑᵥ⁺/Hₛᵃ < 1
                push!(Hout,EvLab)
            end

            ## Check instance of max tension and identify mismatches
            ### Does max tension correspond to the maximum wave height?
            if (tₘ⁺- t⁺ₘₐₓ) > Tₚ || (tₘ⁺- t⁺ₘₐₓ) < 0
                push!(H_mism,EvLab)
            end
            ### Does max tension correspond to the highest peak (amplitude) of elevation?
            if (tₘ⁺- tₙ⁺) > Tₚ || (tₘ⁺- tₙ⁺) < 0
                push!(A_mism,EvLab)
            end
            ### Does max tension correspond to either max wave height or max amplitude?
            if ((tₘ⁺- t⁺ₘₐₓ) > Tₚ || (tₘ⁺- t⁺ₘₐₓ) < 0) && ((tₘ⁺- tₙ⁺) > Tₚ || (tₘ⁺- tₙ⁺) < 0)
                push!(HA_mism,EvLab)
            end

            # Plot Response
            plt_resp1 = plot(title="Elevation vs Surge ($EvLab)", ylab="Normalised value",
                legendposition=:outertop, legendcolumns=3, palette=[cb[11];cb[8];cb[4];cb[11];cb[1];cb[11]], ylim=(-1.25, 1.25))
            plot!(plt_resp1, tₑᵥ,η̅ₑᵥ, lab=L"\overline{\eta}", lw=2)
            plot!(plt_resp1, tₑᵥ,u̅ₑᵥ, lab=L"\overline{u}", ls=:dot)
            plot!(plt_resp1, tₑᵥ,S̅ₑᵥ, lab=L"\overline{X}", lw=2)
            plot!(plt_resp1, [tₙ⁺; tₙ⁺], [-1; 1], lab=:false, ls=:dash)
            plot!(plt_resp1, [tₘ⁺; tₘ⁺], [-1; 1], lab=:false, ls=:dash)
            plot!(plt_resp1, [t⁻ₘₐₓ; t⁺ₘₐₓ], [η⁻ₘₐₓ; η⁺ₘₐₓ], seriestype=:scatter, ms=2, lab=:false)
            # plot!(plt_resp1, [tᴴ[i_match]; tᴴ[i_match]], [-1; 1], lab=:false, ls=:dash)
            annotate!([tₙ⁺], [0], text(L"\eta^{max}", :center, 7))
            annotate!([tₘ⁺], [0], text(L"F_{moor}^{max}", :center, 7))
            annotate!([t⁺ₘₐₓ], [1.15], text(L"H^{max}="*"$(round(H⁺*ηₑᵥ⁺*10)/10) m", :center, 7))
            annotate!([tᴴ[i_match]], [-1.1], text(L"H^{cr}="*"$(round(H[i_match]*ηₑᵥ⁺*10)/10) m", :center, 7))

            plt_resp2 = plot(title="Elevation vs FairTen ($EvLab)", ylab="Normalised value",
                legendposition=:outertop, legendcolumns=3, palette=[cb[11];cb[8];cb[4];cb[11];cb[4]], ylim=(-1.25, 1.25))
            plot!(plt_resp2, tₑᵥ,η̅ₑᵥ, lab=L"\overline{\eta}", lw=2)
            plot!(plt_resp2, tₑᵥ,u̅ₑᵥ, lab=L"\overline{u}")
            plot!(plt_resp2, tₑᵥ,F̅T2ₑᵥ, lab=L"\overline{F}_{moor}", lw=2)
            # plot!(plt_resp2, [tₙ⁺; tₙ⁺], [-1; 1], lab=:false, ls=:dash)
            plot!(plt_resp2, [t⁻ₘₐₓ; t⁺ₘₐₓ], [η⁻ₘₐₓ; η⁺ₘₐₓ], seriestype=:scatter, ms=2, lab=:false)
            plot!(plt_resp2, [tₘ⁺], [1], seriestype=:scatter, ms=2, lab=:false)
            annotate!([tₘ⁺], [1.15], text(L"F_{moor}^{max}="*"$(round(FT2ₑᵥ⁺)) kN", :center, 7))
            annotate!([tᴴ[i_match]], [-1.1], text(L"H^{cr}="*"$(round(H[i_match]*ηₑᵥ⁺*10)/10) m", :center, 7))
            annotate!([t⁺ₘₐₓ], [0], text(L"H^{max}", :center, 7))

            plt_resp3 = plot(title="Surge vs FairTen ($EvLab)", ylab="Normalised value", 
                legendposition=:outertop, legendcolumns=2, palette=[cb[11];cb[4];cb[11];cb[4]], ylim=(-1.25, 1.25))
            plot!(plt_resp3, tₑᵥ,S̅ₑᵥ, lab=L"\overline{X}", lw=2)
            plot!(plt_resp3, tₑᵥ,F̅T2ₑᵥ, lab=L"\overline{F}_{moor}", lw=2)
            plot!(plt_resp3, [tₛ⁺], [1], seriestype=:scatter, ms=2, lab=:false)
            plot!(plt_resp3, [tₘ⁺; tₘ⁺], [-1; 1], lab=:false, ls=:dash)
            annotate!([tₛ⁺], [1.15], text(L"X^{max}="*"$(round(Sₑᵥ⁺*10)/10) m", :center, 7))
            annotate!([tₘ⁺], [-1.1], text(L"F_{moor}^{max}", :center, 7))

            plt_ang1 = plot(xlab="t [s]",ylab="angle [rad]", palette=[cb[11];cb[4];cb[8];cb[11];cb[4]], legendposition=:outertop, legendcolumns=3,
                yticks=(-2π:π/2:2π, ["-2π", "-3π/2", "-π", "-π/2", "0", "π/2", "π", "3π/2", "2π"]), ylim=(-2π, 2π))
            plot!(plt_ang1, tₑᵥ,θ[lb:ub], lab=L"\theta_{\eta}")
            plot!(plt_ang1, tₑᵥ,θˢ[lb:ub], lab=L"\theta_{X}")
            plot!(plt_ang1, tₑᵥ,θ[lb:ub] .- θˢ[lb:ub], lab=L"\Delta \theta", lw=2)
            plot!(plt_ang1, [tₙ⁺; tₙ⁺], [-2π; 2π], lab=:false, ls=:dash)
            plot!(plt_ang1, [tₛ⁺; tₛ⁺], [-2π; 2π], lab=:false, ls=:dash)
            annotate!([tₙ⁺], [2π], text(L"\eta^{max}", :center, 7))
            annotate!([tₛ⁺], [2π], text(L"X^{max}", :center, 7))

            plt_ang2 = plot(xlab="t [s]",ylab="angle [rad]", palette=[cb[11];cb[4];cb[8];cb[11];cb[4]], legendposition=:outertop, legendcolumns=3,
                yticks=(-2π:π/2:2π, ["-2π", "-3π/2", "-π", "-π/2", "0", "π/2", "π", "3π/2", "2π"]), ylim=(-2π, 2π))
            plot!(plt_ang2, tₑᵥ,θ[lb:ub], lab=L"\theta_{\eta}")
            plot!(plt_ang2, tₑᵥ,θᶠ[lb:ub], lab=L"\theta_{F}")
            plot!(plt_ang2, tₑᵥ,θ[lb:ub] .- θᶠ[lb:ub], lab=L"\Delta \theta", lw=2)
            plot!(plt_ang2, [tₙ⁺; tₙ⁺], [-2π; 2π], lab=:false, ls=:dash)
            plot!(plt_ang2, [tₘ⁺; tₘ⁺], [-2π; 2π], lab=:false, ls=:dash)
            annotate!([tₙ⁺], [2π], text(L"\eta^{max}", :center, 7))
            annotate!([tₘ⁺], [2π], text(L"F_{moor}^{max}", :center, 7))

            plt_ang3 = plot(xlab="t [s]",ylab="angle [rad]", palette=[cb[11];cb[4];cb[8];cb[11];cb[4]], legendposition=:outertop, legendcolumns=3,
                yticks=(-2π:π/2:2π, ["-2π", "-3π/2", "-π", "-π/2", "0", "π/2", "π", "3π/2", "2π"]), ylim=(-2π, 2π))
            plot!(plt_ang3, tₑᵥ,θˢ[lb:ub], lab=L"\theta_{X}")
            plot!(plt_ang3, tₑᵥ,θᶠ[lb:ub], lab=L"\theta_{F}")
            plot!(plt_ang3, tₑᵥ,θˢ[lb:ub] .- θᶠ[lb:ub], lab=L"\Delta \theta", lw=2)
            plot!(plt_ang3, [tₛ⁺; tₛ⁺], [-2π; 2π], lab=:false, ls=:dash)
            plot!(plt_ang3, [tₘ⁺; tₘ⁺], [-2π; 2π], lab=:false, ls=:dash)
            annotate!([tₛ⁺], [2π], text(L"\X^{max}", :right, 7))
            annotate!([tₘ⁺], [2π], text(L"F_{moor}^{max}", :left, 7))

            plt_ηX = plot(plt_resp1, plt_ang1, layout=@layout[a;b])
            push!(EvPlots, plt_ηX);     push!(plt_img_names,"eta-X")
            plt_ηF = plot(plt_resp2, plt_ang2, layout=@layout[a;b])
            push!(EvPlots, plt_ηF);     push!(plt_img_names,"eta-F")
            plt_XF = plot(plt_resp3, plt_ang3, layout=@layout[a;b])
            push!(EvPlots, plt_XF);     push!(plt_img_names,"X-F")

            plt_resp4 = plot(title="Response comparison ($EvLab)", ylab="Normalised value",
                legendposition=:outertop, legendcolumns=3, palette=[cb[11];cb[8];cb[4]], ylim=(-1.25, 1.25))
            plot!(plt_resp4, tₑᵥ,η̅ₑᵥ, lab=L"\overline{\eta}", lw=2)
            plot!(plt_resp4, tₑᵥ,S̅ₑᵥ, lab=L"\overline{X}", lw=2)
            plot!(plt_resp4, tₑᵥ,F̅T2ₑᵥ, lab=L"\overline{F}_{moor}", lw=2)
            plot!(plt_resp4, [t⁻ₘₐₓ; t⁺ₘₐₓ], [η⁻ₘₐₓ; η⁺ₘₐₓ], seriestype=:scatter, ms=2, lab=:false)
            annotate!([tᴴ[i_match]], [-1.1], text(L"H^{cr}="*"$(round(H[i_match]*ηₑᵥ⁺*10)/10) m", :center, 7))
            annotate!([tₘ⁺], [1.15], text(L"F_{moor}^{max}="*"$(round(FT2ₑᵥ⁺)) kN", :center, 7))

            push!(EvPlots, plt_resp4);      push!(plt_img_names,"resp_comp")

            # Frequency response
            FR, Mₙ, ϕₙ, _ = one_side_asp(η̅ₑᵥ, tₑᵥ)
            _, Mₛ, ϕₛ, _ = one_side_asp(S̅ₑᵥ, tₑᵥ)
            _, Mₘ, ϕₘ, _ = one_side_asp(F̅T2ₑᵥ, tₑᵥ)

            plt_sp = plot(xlab="f [Hz]", ylab="Magnitude",palette=[cb[11];cb[4];cb[8]], xlim=(0,2*f_max))
            plot!(plt_sp, FR, Mₙ, lw=2, lab=L"S(\overline{\eta})")
            plot!(plt_sp, FR, Mₛ, lw=2, lab=L"S(\overline{X})")
            plot!(plt_sp, FR, Mₘ, lw=2, lab=L"S(\overline{F}_{moor})")

            plt_phase = plot(xlab="f [Hz]", ylab="angle [rad]",palette=[cb[11];cb[4];cb[8]], xlim=(0,2*f_max),
                 yticks=(-2π:π/2:2π, ["-2π", "-3π/2", "-π", "-π/2", "0", "π/2", "π", "3π/2", "2π"]), ylim=(-π, π))
            plot!(plt_phase, FR, ϕₙ, lw=2, lab=L"S(\overline{\eta})")
            plot!(plt_phase, FR, ϕₛ, lw=2, lab=L"S(\overline{X})")
            plot!(plt_phase, FR, ϕₘ, lw=2, lab=L"S(\overline{F}_{moor})")

            plt_fft = plot(plt_sp, plt_phase, layout=@layout[a;b])
            push!(EvPlots, plt_fft);    push!(plt_img_names,"fft")

            # Wavelet transform
            ## Perform CWT
            ηcwt = zeros(Float64,nextpow(2,length(η̅ₑᵥ)))
            ηcwt[1:length(η̅ₑᵥ)] = η̅ₑᵥ[:]
            cwt_result = cwt(η̅ₑᵥ, c)
            amplitude = abs.(cwt_result)
            power = amplitude.^2

            ## Convert scales to frequencies
            # scl = range(a_min, a_max, length=size(power)[2])
            scl = exp10.(range(log10(a_min), log10(a_max), length=size(power)[2]))
            freqs = sort(fc ./ (scl * dt))
            # freqs = getMeanFreq(computeWavelets(ub-lb+1, c)[1])
            # freqs[1] = 0

            ## Compute time-localized energy
            power = power./scl'
            # power_sort = power[:, sortperm(freqs)]
            energy = dropdims(sum(power, dims=2), dims=2)

            # Plot wavelet power spectrum
            # hmap_wlet = heatmap(tₑᵥ, sortperm(freqs), log.(power_sort'),
            # hmap_wlet = heatmap(tₑᵥ, freqs, log.(power'),
                    # xlabel="t [s]", ylabel="f [Hz]", 
                    # title="Wavelet Power Spectrum",
                    # c=:jet, colorbar_title="Power")

            hmap_wlet = heatmap(tₑᵥ, freqs, amplitude',
                    xlabel="t [s]", ylabel="f [Hz]", 
                    title="Wavelet Amplitude Spectrum",
                    c=:jet, colorbar_title="Amplitude")

            # Plot time-localized energy
            plt_wlet_energy = plot(xlabel="t [s]", title="Time-Localized Energy", palette=[cb[11];cb[4];cb[8];cb[1]]) 
            plot!(plt_wlet_energy, tₑᵥ, energy./maximum(energy),  lab=L"\frac{E}{E_{max}}", lw=2)
            plot!(plt_wlet_energy, tₑᵥ, u̅ₑᵥ.^2, lab=L"\overline{u}^2", lw=2)
            plot!(plt_wlet_energy, [tₙ⁺; tₙ⁺], [0; 1], lab=L"\eta^{max}", ls=:dash)
            plot!(plt_wlet_energy, [tₘ⁺; tₘ⁺], [0; 1], lab=L"F_{moor}^{max}", ls=:dash)

            plt_wlet= plot(hmap_wlet, plt_wlet_energy, layout=@layout[a;b])
            push!(EvPlots, plt_wlet);   push!(plt_img_names,"wavelet")

            global TotEv += 1
            dirpath = joinpath(postOFpath,case_str,"EV$evID")
            if !isdir(dirpath)
                mkdir(dirpath)
            end

            if fplot
                for k ∈ 1:length(EvPlots)
                    display(EvPlots[k])
                end
            end
            for k ∈ 1:length(EvPlots)
                savefig(EvPlots[k],joinpath(dirpath,"$(plt_img_names[k]).png"))
                savefig(EvPlots[k],joinpath(dirpath,"$(plt_img_names[k]).svg"))
            end
        end
        
        push!(RunPlots, plt_psd);   push!(run_plt_names,"psd_comp")

        if frplot
            for k ∈ 1:length(RunPlots)
                display(RunPlots[k])
            end
        end
        for k ∈ 1:length(RunPlots)
            savefig(RunPlots[k],joinpath(postOFpath,case_str,"$(run_plt_names[k]).png"))
            savefig(RunPlots[k],joinpath(postOFpath,case_str,"$(run_plt_names[k]).svg"))
        end
    end

    # Mean spectral plot
    fsp = range(0.0,4.0,2^15)
    plot!(plt_case_psds, fsp, cwe_psd_mags./CaseEv, lab="Mean", lw=2, lc=:red)
    plot!(plt_case_psds_2, fsp, cwe2_psd_mags./CaseEv, lab="Mean", lw=2, lc=:red)
    plot!(plt_case_ang, fsp, cwe_ang./CaseEv, lab="Mean", lw=2, lc=:red)
    plot!(plt_case_ang_2, fsp, cwe2_ang./CaseEv, lab="Mean", lw=2, lc=:red)

    # JONSWAP peak spectral amplitude
    dfⱼ = fsp[2]-fsp[1]
    Ncut = Int(round((fcut - fsp[2])/dfⱼ + 1))
    fⱼ,Sⱼ = spectrum(Hₛ,Tₚ,3.3,1/fcut,1/fsp[2],Ncut) # Generate JONSWAP spectrum
    η̂ = sqrt.(2*Sⱼ*dfⱼ)
    plot!(plt_case_psds, fⱼ,η̂, lab="JONSWAP", lw=2, lc=:yellow)

    plt_psds_comp = plot(plt_case_psds, plt_case_ang, plt_case_psds_2, plt_case_ang_2, layout=@layout[a b;c d])
    display(plt_psds_comp)
    savefig(plt_psds_comp,joinpath(libpath,"SE","TotStats","mean_spectral.png"))
    savefig(plt_psds_comp,joinpath(libpath,"SE","TotStats","mean_spectral.svg"))

    # Store total statistics
    global all_H̅ₘₐₓ = vcat(all_H̅ₘₐₓ,H̅ₘₐₓ)
    global all_Hᶜʳ = vcat(all_Hᶜʳ,Hᶜʳ)
    global all_H̅ᶜʳ = vcat(all_H̅ᶜʳ,H̅ᶜʳ)
    global all_Fₘₐₓ = vcat(all_Fₘₐₓ,Fₘₐₓ)
    global all_Δθˢⁿ = vcat(all_Δθˢⁿ,Δθˢⁿ)
    global all_Δθᵛⁿ = vcat(all_Δθᵛⁿ,Δθᵛⁿ)
    global all_Δθᵃⁿ = vcat(all_Δθᵃⁿ,Δθᵃⁿ)
    global all_Δθˢᶠ = vcat(all_Δθˢᶠ,Δθˢᶠ)
    global all_Δθᵛᶠ = vcat(all_Δθᵛᶠ,Δθᵛᶠ)
    global all_Δθᵃᶠ = vcat(all_Δθᵃᶠ,Δθᵃᶠ)
    global all_θₖ = vcat(all_θₖ,θₖ)
    global all_θˢₖ = vcat(all_θˢₖ,θˢₖ)
    global all_θᵛₖ = vcat(all_θᵛₖ,θᵛₖ)
    global all_θᵃₖ = vcat(all_θᵃₖ,θᵃₖ)
    global all_θᶠₖ = vcat(all_θᶠₖ,θᶠₖ)

    # Write output
    chead = ["Fₘₒₒᵣ [kN]" "Hᶜʳ [m]" "Hᵐᵃˣ [m]" "X" "Ẋ" "Ẍ"]   # Column header
    case_stats = [Fₘₐₓ Hᶜʳ Hₘₐₓ Δθˢⁿ Δθᵛⁿ Δθᵃⁿ]

    fid = joinpath(casedir,"IO_corr")
    if !@isdefined(f_chead)
        open(fid, "w")
        writedlm(fid, [chead; round.(1000*case_stats)./1000])
    else
        open(fid, "a")
        writedlm(fid, round.(1000*case_stats)./1000, '\t')
    end

    f_chead = true

    plot!(plt_H, range(TotEv-CaseEv+1,TotEv,step=1), H̅ₘₐₓ, seriestype=:scatter)
    annotate!([TotEv-CaseEv+1], [0.75], text("Case $i", :left, 8))
    
    # plot!(plt_HF, Hₘₐₓ, Fₘₐₓ, seriestype=:scatter)
    plot!(plt_HF, Hᶜʳ, Fₘₐₓ, seriestype=:scatter)
    plot!(plt_HF, [2.5], [1600-i*50], seriestype=:scatter, markershapes=:rect)
    annotate!([3], [1600-i*50], text("Case $i", :left, 8))

    plot!(plt_FX, Fₘₐₓ, Δθˢⁿ, seriestype=:scatter)
    plot!(plt_FX, [780], [π/2-(i-1)*π/8], seriestype=:scatter, markershapes=:rect)
    annotate!([800], [π/2-(i-1)*π/8], text("Case $i", :left, 8))

    plot!(plt_FẊ, Fₘₐₓ, Δθᵛⁿ, seriestype=:scatter)
    plot!(plt_FẊ, [780], [π/2-(i-1)*π/8], seriestype=:scatter, markershapes=:rect)
    annotate!([800], [π/2-(i-1)*π/8], text("Case $i", :left, 8))

    plot!(plt_FẌ, Fₘₐₓ, Δθᵃⁿ, seriestype=:scatter)
    plot!(plt_FẌ, [780], [π/2-(i-1)*π/8], seriestype=:scatter, markershapes=:rect)
    annotate!([800], [π/2-(i-1)*π/8], text("Case $i", :left, 8))

    plot!(plt_FXᶠ, Fₘₐₓ, Δθˢᶠ, seriestype=:scatter)
    plot!(plt_FXᶠ, [780], [π/2-(i-1)*π/8], seriestype=:scatter, markershapes=:rect)
    annotate!([800], [π/2-(i-1)*π/8], text("Case $i", :left, 8))

    plot!(plt_FẊᶠ, Fₘₐₓ, Δθᵛᶠ, seriestype=:scatter)
    plot!(plt_FẊᶠ, [780], [π/2-(i-1)*π/8], seriestype=:scatter, markershapes=:rect)
    annotate!([800], [π/2-(i-1)*π/8], text("Case $i", :left, 8))

    plot!(plt_FẌᶠ, Fₘₐₓ, Δθᵃᶠ, seriestype=:scatter)
    plot!(plt_FẌᶠ, [780], [π/2-(i-1)*π/8], seriestype=:scatter, markershapes=:rect)
    annotate!([800], [π/2-(i-1)*π/8], text("Case $i", :left, 8))
end

cvar = cov(all_H̅ᶜʳ, all_Fₘₐₓ)
sigA = std(all_H̅ᶜʳ)
sigB = std(all_Fₘₐₓ)
# cvar = cov(all_H̅ₘₐₓ, all_Fₘₐₓ)
# sigA = std(all_H̅ₘₐₓ)
# sigB = std(all_Fₘₐₓ)
## Pearson correlation coefficient
rho = cvar ./ (sigA * sigB)

#############################################################################################
# Summarising plots
TotStatsPath = joinpath(libpath,"SE","TotStats")

hst_plt = histogram(all_H̅ₘₐₓ, normalize=:pdf, palette=[cb[8]],
    lab="μ=$(round(mean(all_H̅ₘₐₓ)*1e3)/1e3), σ=$(round(std(all_H̅ₘₐₓ)*1e3)/1e3), med=$(round(median(all_H̅ₘₐₓ)*1e3)/1e3)", legendposition=:topleft)
plot!(hst_plt, title=L"\mathbf{P(\overline{H}_{max}})", xlab=L"\overline{H}_{max}", ylab="P")
display(hst_plt)
savefig(hst_plt,joinpath(TotStatsPath,"Hmax_Dist.png"))
savefig(hst_plt,joinpath(TotStatsPath,"Hmax_Dist.svg"))

hst_plt = histogram(all_H̅ᶜʳ, normalize=:pdf, palette=[cb[8]],
    lab="μ=$(round(mean(all_H̅ᶜʳ)*1e3)/1e3), σ=$(round(std(all_H̅ᶜʳ)*1e3)/1e3), med=$(round(median(all_H̅ᶜʳ)*1e3)/1e3)", legendposition=:topleft)
plot!(hst_plt, title=L"\mathbf{P(\overline{H}_{cr}})", xlab=L"\overline{H}_{cr}", ylab="P")
display(hst_plt)
savefig(hst_plt,joinpath(TotStatsPath,"Hcr_Dist.png"))
savefig(hst_plt,joinpath(TotStatsPath,"Hcr_Dist.svg"))

# Statistics of phase angle differences
datasets = [all_Δθˢⁿ all_Δθˢᶠ all_Δθᵃⁿ all_Δθˢᶠ all_Δθᵛᶠ all_Δθᵃᶠ]
phase_stats = sample_stats_multi(datasets)
phase_stats = round.(phase_stats*1e3)./1e3
phase_stats[:,1] = round.(phase_stats[:,1]./π * 1e3)./1e3
phase_stats[:,3] = round.(phase_stats[:,3]./π * 1e3)./1e3

hst_plt = histogram(all_Δθˢⁿ, normalize=:pdf, palette=[cb[8]],
    lab="μ=$(phase_stats[1,1])π, σ=$(phase_stats[1,2]), med=$(phase_stats[1,3])π", legendposition=:topleft)
plot!(hst_plt, title=L"\mathbf{P(\angle X - \angle \eta)}", xlab=L"\angle X - \angle \eta", ylab="P",
xticks=(-2π:π/2:2π, ["-2π", "-3π/2", "-π", "-π/2", "0", "π/2", "π", "3π/2", "2π"]))
display(hst_plt)
savefig(hst_plt,joinpath(TotStatsPath,"Xang_Dist.png"))
savefig(hst_plt,joinpath(TotStatsPath,"Xang_Dist.svg"))

hst_plt = histogram(all_Δθᵛⁿ, normalize=:pdf, palette=[cb[8]],
    lab="μ=$(phase_stats[2,1])π, σ=$(phase_stats[2,2]), med=$(phase_stats[2,3])π", legendposition=:topleft)
plot!(hst_plt, title=L"\mathbf{P(\angle \dot{X} - \angle \eta)}", xlab=L"\angle \dot{X} - \angle \eta", ylab="P",
xticks=(-2π:π/2:2π, ["-2π", "-3π/2", "-π", "-π/2", "0", "π/2", "π", "3π/2", "2π"]))
display(hst_plt)
savefig(hst_plt,joinpath(TotStatsPath,"Xdotang_Dist.png"))
savefig(hst_plt,joinpath(TotStatsPath,"Xdotang_Dist.svg"))

hst_plt = histogram(all_Δθᵃⁿ, normalize=:pdf, palette=[cb[8]],
    lab="μ=$(phase_stats[3,1])π, σ=$(phase_stats[3,2]), med=$(phase_stats[3,3])π", legendposition=:topleft)
plot!(hst_plt, title=L"\mathbf{P(\angle \ddot{X} - \angle \eta)}", xlab=L"\angle \ddot{X} - \angle \eta", ylab="P",
xticks=(-2π:π/2:2π, ["-2π", "-3π/2", "-π", "-π/2", "0", "π/2", "π", "3π/2", "2π"]))
display(hst_plt)
savefig(hst_plt,joinpath(TotStatsPath,"Xddotang_Dist.png"))
savefig(hst_plt,joinpath(TotStatsPath,"Xddotang_Dist.svg"))

hst_plt = histogram(all_Δθˢᶠ, normalize=:pdf, palette=[cb[8]],
    lab="μ=$(phase_stats[4,1])π, σ=$(phase_stats[4,2]), med=$(phase_stats[4,3])π", legendposition=:topleft)
plot!(hst_plt, title=L"\mathbf{P(\angle X - \angle F_{moor}^{max})}", xlab=L"\angle X - \angle F_{moor}^{max}", ylab="P",
xticks=(-2π:π/2:2π, ["-2π", "-3π/2", "-π", "-π/2", "0", "π/2", "π", "3π/2", "2π"]))
display(hst_plt)
savefig(hst_plt,joinpath(TotStatsPath,"XFang_Dist.png"))
savefig(hst_plt,joinpath(TotStatsPath,"XFang_Dist.svg"))

hst_plt = histogram(all_Δθᵛᶠ, normalize=:pdf, palette=[cb[8]],
    lab="μ=$(phase_stats[5,1])π, σ=$(phase_stats[5,2]), med=$(phase_stats[5,3])π", legendposition=:topleft)
plot!(hst_plt, title=L"\mathbf{P(\angle \dot{X} - \angle F_{moor}^{max})}", xlab=L"\angle \dot{X} - \angle F_{moor}^{max}", ylab="P",
xticks=(-2π:π/2:2π, ["-2π", "-3π/2", "-π", "-π/2", "0", "π/2", "π", "3π/2", "2π"]))
display(hst_plt)
savefig(hst_plt,joinpath(TotStatsPath,"XFdotang_Dist.png"))
savefig(hst_plt,joinpath(TotStatsPath,"XFdotang_Dist.svg"))

hst_plt = histogram(all_Δθᵃᶠ, normalize=:pdf, palette=[cb[8]],
    lab="μ=$(phase_stats[6,1])π, σ=$(phase_stats[6,2]), med=$(phase_stats[6,3])π", legendposition=:topleft)
plot!(hst_plt, title=L"\mathbf{P(\angle \ddot{X} - \angle F_{moor}^{max})}", xlab=L"\angle \ddot{X} - \angle F_{moor}^{max}", ylab="P",
xticks=(-2π:π/2:2π, ["-2π", "-3π/2", "-π", "-π/2", "0", "π/2", "π", "3π/2", "2π"]))
display(hst_plt)
savefig(hst_plt,joinpath(TotStatsPath,"XFddotang_Dist.png"))
savefig(hst_plt,joinpath(TotStatsPath,"XFddotang_Dist.svg"))

# Statistics of phase angles
datasets = [all_θₖ all_θᶠₖ all_θˢₖ all_θᵛₖ all_θᵃₖ]
phase_stats = sample_stats_multi(datasets)
phase_stats = round.(phase_stats*1e3)./1e3
phase_stats[:,1] = round.(phase_stats[:,1]./π * 1e3)./1e3
phase_stats[:,3] = round.(phase_stats[:,3]./π * 1e3)./1e3

hst_plt = histogram(all_θₖ, normalize=:pdf, palette=[cb[8]],
    lab="μ=$(phase_stats[1,1])π, σ=$(phase_stats[1,2]), med=$(phase_stats[1,3])π", legendposition=:topleft)
plot!(hst_plt, title=L"\mathbf{P(\angle \eta)}", xlab=L"\angle \eta", ylab="P",
xticks=(-π:π/4:π, ["-π", "-3π/4", "-π/2", "-π/4", "0", "π/4", "π/2", "3π/4", "π"]))
display(hst_plt)
savefig(hst_plt,joinpath(TotStatsPath,"eta_ang_Dist.png"))
savefig(hst_plt,joinpath(TotStatsPath,"eta_ang_Dist.svg"))

hst_plt = histogram(all_θᶠₖ, normalize=:pdf, palette=[cb[8]],
    lab="μ=$(phase_stats[2,1])π, σ=$(phase_stats[2,2]), med=$(phase_stats[2,3])π", legendposition=:topleft)
plot!(hst_plt, title=L"\mathbf{P(\angle F_{moor}^{max})}", xlab=L"\angle F_{moor}^{max}", ylab="P",
xticks=(-π:π/4:π, ["-π", "-3π/4", "-π/2", "-π/4", "0", "π/4", "π/2", "3π/4", "π"]))
display(hst_plt)
savefig(hst_plt,joinpath(TotStatsPath,"F_ang_Dist.png"))
savefig(hst_plt,joinpath(TotStatsPath,"F_ang_Dist.svg"))

hst_plt = histogram(all_θˢₖ, normalize=:pdf, palette=[cb[8]],
    lab="μ=$(phase_stats[3,1])π, σ=$(phase_stats[3,2]), med=$(phase_stats[3,3])π", legendposition=:topleft)
plot!(hst_plt, title=L"\mathbf{P(\angle X)}", xlab=L"\angle X", ylab="P",
xticks=(-π:π/4:π, ["-π", "-3π/4", "-π/2", "-π/4", "0", "π/4", "π/2", "3π/4", "π"]))
display(hst_plt)
savefig(hst_plt,joinpath(TotStatsPath,"Surge_ang_Dist.png"))
savefig(hst_plt,joinpath(TotStatsPath,"Surge_ang_Dist.svg"))

hst_plt = histogram(all_θᵛₖ, normalize=:pdf, palette=[cb[8]],
    lab="μ=$(phase_stats[4,1])π, σ=$(phase_stats[4,2]), med=$(phase_stats[4,3])π", legendposition=:topleft)
plot!(hst_plt, title=L"\mathbf{P(\angle \dot{X})}", xlab=L"\angle \dot{X}", ylab="P",
xticks=(-π:π/4:π, ["-π", "-3π/4", "-π/2", "-π/4", "0", "π/4", "π/2", "3π/4", "π"]))
display(hst_plt)
savefig(hst_plt,joinpath(TotStatsPath,"Svel_ang_Dist.png"))
savefig(hst_plt,joinpath(TotStatsPath,"Svel_ang_Dist.svg"))

hst_plt = histogram(all_θᵃₖ, normalize=:pdf, palette=[cb[8]],
    lab="μ=$(phase_stats[5,1])π, σ=$(phase_stats[5,2]), med=$(phase_stats[5,3])π", legendposition=:topleft)
plot!(hst_plt, title=L"\mathbf{P(\angle \ddot{X})}", xlab=L"\angle \ddot{X}", ylab="P",
xticks=(-π:π/4:π, ["-π", "-3π/4", "-π/2", "-π/4", "0", "π/4", "π/2", "3π/4", "π"]))
display(hst_plt)
savefig(hst_plt,joinpath(TotStatsPath,"XFdotang_Dist.png"))
savefig(hst_plt,joinpath(TotStatsPath,"XFdotang_Dist.svg"))

# Mooring tension, wave heights and phase difference scatter plots & heatmaps
display(plt_H)
savefig(plt_H,joinpath(TotStatsPath,"MaxWaveHeights.png"))
savefig(plt_H,joinpath(TotStatsPath,"MaxWaveHeights.svg"))

display(plt_HF)
savefig(plt_HF,joinpath(TotStatsPath,"Hcr_Fmoor.png"))
savefig(plt_HF,joinpath(TotStatsPath,"Hcr_Fmoor.svg"))

display(plt_FX)
savefig(plt_FX,joinpath(TotStatsPath,"Xang_Fmoor.png"))
savefig(plt_FX,joinpath(TotStatsPath,"Xang_Fmoor.svg"))

display(plt_FẊ)
savefig(plt_FẊ,joinpath(TotStatsPath,"Xdotang_Fmoor.png"))
savefig(plt_FẊ,joinpath(TotStatsPath,"Xdotang_Fmoor.svg"))

display(plt_FẌ)
savefig(plt_FẌ,joinpath(TotStatsPath,"Xddotang_Fmoor.png"))
savefig(plt_FẌ,joinpath(TotStatsPath,"Xddotang_Fmoor.svg"))

display(plt_FXᶠ)
savefig(plt_FXᶠ,joinpath(TotStatsPath,"XFang_Fmoor.png"))
savefig(plt_FXᶠ,joinpath(TotStatsPath,"XFang_Fmoor.svg"))

display(plt_FẊᶠ)
savefig(plt_FẊᶠ,joinpath(TotStatsPath,"XFdotang_Fmoor.png"))
savefig(plt_FẊᶠ,joinpath(TotStatsPath,"XFdotang_Fmoor.svg"))

display(plt_FẌᶠ)
savefig(plt_FẌᶠ,joinpath(TotStatsPath,"XFddotang_Fmoor.png"))
savefig(plt_FẌᶠ,joinpath(TotStatsPath,"XFddotang_Fmoor.svg"))

# Heatmaps
hplt_HF, P₁₂, e₁, e₂, W¹² = joint_pdf_hmap(all_Hᶜʳ, all_Fₘₐₓ, 1)
plot!(hplt_HF, xlab = L"H_{cr}~[m]", ylab = L"F_{moor}^{max}~[kN]", title=L"P(H_{cr},F_{moor}^{max})")
display(hplt_HF)
savefig(hplt_HF,joinpath(TotStatsPath,"Hcr_Fmoor_hmap.png"))
savefig(hplt_HF,joinpath(TotStatsPath,"Hcr_Fmoor_hmap.svg"))

hplt_XF, P₁₂, e₁, e₂, W¹² = joint_pdf_hmap(all_Δθˢᶠ, all_Fₘₐₓ, 1)
plot!(hplt_XF, xlab = L"\angle X - \angle F_{moor}^{max}", ylab = L"F_{moor}^{max}~[kN]", title=L"P(\angle X - \angle F_{moor}^{max},F_{moor}^{max})",
    xticks=(-π:π/4:π, ["-π", "-3π/4", "-π/2", "-π/4", "0", "π/4", "π/2", "3π/4", "π"]), xlim=(-π,π))
display(hplt_XF)
savefig(hplt_XF,joinpath(TotStatsPath,"hmap_XFang_Fmoor.png"))
savefig(hplt_XF,joinpath(TotStatsPath,"hmap_XFang_Fmoor.svg"))

hplt_ẊF, P₁₂, e₁, e₂, W¹² = joint_pdf_hmap(all_Δθᵛᶠ, all_Fₘₐₓ, 1)
plot!(hplt_ẊF, xlab = L"\angle \dot{X} - \angle F_{moor}^{max}", ylab = L"F_{moor}^{max}~[kN]", title=L"P(\angle \dot{X} - \angle F_{moor}^{max},F_{moor}^{max})",
    xticks=(-π:π/4:π, ["-π", "-3π/4", "-π/2", "-π/4", "0", "π/4", "π/2", "3π/4", "π"]), xlim=(-π,π))
display(hplt_ẊF)
savefig(hplt_ẊF,joinpath(TotStatsPath,"hmap_XdotFang_Fmoor.png"))
savefig(hplt_ẊF,joinpath(TotStatsPath,"hmap_XdotFang_Fmoor.svg"))

hplt_ẌF, P₁₂, e₁, e₂, W¹² = joint_pdf_hmap(all_Δθᵃᶠ, all_Fₘₐₓ, 1)
plot!(hplt_ẌF, xlab = L"\angle \ddot{X} - \angle F_{moor}^{max}", ylab = L"F_{moor}^{max}~[kN]", title=L"P(\angle \ddot{X} - \angle F_{moor}^{max},F_{moor}^{max})",
    xticks=(-π:π/4:π, ["-π", "-3π/4", "-π/2", "-π/4", "0", "π/4", "π/2", "3π/4", "π"]), xlim=(-π,π))
display(hplt_ẌF)
savefig(hplt_ẌF,joinpath(TotStatsPath,"hmap_XddotFang_Fmoor.png"))
savefig(hplt_ẌF,joinpath(TotStatsPath,"hmap_XddotFang_Fmoor.svg"))

# Write LOG file
fid_log = joinpath(TotStatsPath,"LOG_TemporalProcess")
open(fid_log, "w")
writedlm(fid_log, ["Total Number of Events: $(TotEv)";
    "H outliers"; Hout; 
    "$(round(length(H_mism)/TotEv*1000)/10)% mismatched with H at: "; H_mism;
    "$(round(length(A_mism)/TotEv*1000)/10)% mismatched with Amp at: "; A_mism;
    "$(round(length(HA_mism)/TotEv*1000)/10)% mismatched with H and Amp at: "; HA_mism;
    ])
