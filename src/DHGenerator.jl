# Force the GR/GKS background framework to be strictly single-threaded
# ENV["GKS_NUM_THREADS"] = "1"
# ENV["GKS_ENCODING"] = "utf-8"
#############################################################################################
# MAIN SCRIPT
using LinearAlgebra, DelimitedFiles, Plots, LaTeXStrings
using FFTW, DSP, SpecialFunctions
using StatsBase, Statistics, Distributions
using SQLite, DataFrames
import ColorSchemes.darkrainbow

include("DHGen_IO.jl")
import .DHGen_IO
include("DHGFunctions.jl")

gr()   
default(
    fontfamily = "Computer Modern", 
    titlefont = font(11, "New Century Schoolbook Bold") # Use the font() helper for size/family
)
cb = darkrainbow

#############################################################################################   
# Import global variables from input file (DHGen_IO)
Nᴰᴴᴳ, Tₑ, fₛ = DHGen_IO.MainPars
fcase, wout, fplot, fsane, mpv = DHGen_IO.Flags
Hₛ, Tₚ, γ, fᶜᵘᵗ, fᵐⁱⁿ, d, g, ρ = DHGen_IO.SeaStatePars
T₀ₛ, T₀ₚ, Fᵢʳᵉᶠ, F̅ⁱ₉₉ₜₕ, E̅₉₉ₜₕ = DHGen_IO.StructPars
parent, child, gchild1, db_path = DHGen_IO.Paths
ΔT̅ₑᵥ_mpv, N̅_mpv, t̅ᶜᵣ_mpv, A̅_mpv, T̅_mpv = DHGen_IO.mpvPars
Δtᶜᵣ_Fit, A̅_Fit, T̅ᵣ_Fit, Ωₙ_Fit, ϕₙ_Fit, t̅ᶜᵣ_Fit, t̅ᵈᵒᵐᵣ_Fit = DHGen_IO.FitDists
Gₖ, Fₖ, Gₗ, Fₗ = DHGen_IO.Atᶜᵣ
μ_coefs, λ_coefs = DHGen_IO.TᵣA
κ_coefs, θ_coefs = DHGen_IO.ΩₙA

Tᶜᵘᵗ = 1/fᶜᵘᵗ  # Cut-off frequency
ωₚ = 2π/Tₚ       # Peak wave frequency [rad/s]
fₚ = 1/Tₚ       # Peak wave frequency [Hz]
JP = (Hₛ, Tₚ, γ, Tᶜᵘᵗ, Tₑ, d, g) # JONSWAP parameters

#############################################################################################
### Make directories if they don't exist
if !isdir(parent)
    mkdir(parent)
    mkdir(child)
    mkdir(gchild1)
elseif !isdir(child)
    mkdir(child)
    mkdir(gchild1)
elseif !isdir(gchild1)
    mkdir(gchild1)
end

# Open the connection and initialise the database
db = SQLite.DB(db_path)
# Initialize the database and table (only needed once per case)
initialize_database(db)

#############################################################################################
# 1: Effective steepness
ϵₛₛ = Hₛ/Tₚ^2 * 2π/g 
# 2: Determine number of Gaussian Elementary Envelopes
ΔTₑᵥᴴ = nextpow(2,ΔT̅ₑᵥ_mpv*(ϵₛₛ*T₀ₛ))
ΔTₑᵥᴴ = max(ΔTₑᵥᴴ,128)  # Default to 128 to accomodate OpenFast simulations
ΔT̅ₑᵥᴴ =  ΔTₑᵥᴴ / (ϵₛₛ*T₀ₛ)
NoGEEs = Int(floor(N̅_mpv * ΔT̅ₑᵥᴴ * ϵₛₛ) + 1)
if mod(NoGEEs,2) == 0
    NoGEEs -= 1
end

## Time vector (non-dimensional)
pow2 = log(nextpow(2,ΔT̅ₑᵥ_mpv*(ϵₛₛ*T₀ₛ)))/log(2) + 1 # Power of 2
pow2 = max(pow2,8)  # Default to 8 to accomodate OpenFast simulations
ΔTₑᵥ = 2^pow2     # Event duration [s]
t̅ₑ = ΔTₑᵥ/T₀ₚ     # Normalised event duration

dt = 1/fₛ          # Time step
Nₜ = Int(ΔTₑᵥ/dt) + 1    # No of time steps

t = zeros(Float64,Nₜ)   # Initialise non-dimensional time vector
[t[i] = (i-1)*dt-ΔTₑᵥ/2 for i ∈ 1:Nₜ] # Non-dimensional time vector
t̅ = t./T₀ₚ   # Dimensional time vector

#############################################################################################
iter = 0
while iter < Nᴰᴴᴳ
    global iter
    # Initialise variables
    plt_img_names = Array{String}(undef,0)
    AllPlots = Array{Any}(undef,0)

    # Sampling of A,T and tᶜ parameters for NoGEEs number of GEEs

    ## 3: Define vector t̅ᶜᵣ of temporal locations
    ### Position of dominant FWG (central GEE)
    t̅ᶜᵣ_dom = rand(t̅ᵈᵒᵐᵣ_Fit) # Randomly (default)
    if mpv
        t̅ᶜᵣ_dom = t̅ᶜᵣ_mpv  # Based on most propable value (mpv)
    end

    t̅ᶜᵣ, Δtᶜᵣ = tcr_cond_samp(t̅ᶜᵣ_dom, Δtᶜᵣ_Fit, NoGEEs)
    tᶜ = t̅ᶜᵣ.*T₀ₚ   # Dimensionalise based on given T₀ₚ

    ## 4: Conditional sampling for A̅ based on t̅ᶜᵣ values
    A̅, κₐ, λₐ = A_cond_samp(t̅ᶜᵣ, Gₖ, Fₖ, Gₗ, Fₗ, NoGEEs, mpv)
    A = A̅.*Hₛ  # Dimensionalise based on given Hₛ

    ## 5: Conditional sampling for T̅ᵣ based on A̅ values
    T̅ᵣ, μₜᵣ, σₜᵣ = Tr_cond_samp(A̅, μ_coefs, λ_coefs, NoGEEs, mpv)
    T = T̅ᵣ.*T₀ₚ # Dimensionalise based on given T₀ₚ

    ## 6: Conditional sampling for Ωₙ
    Ωₙ, μₒₘ, σₒₘ = Omn_cond_samp(T̅ᵣ, κ_coefs, θ_coefs, NoGEEs, mpv)
    ω̃ₙ = Ωₙ*ωₚ  # Dimensionalise based on given Tₚ

    #############################################################################################
    # Generation of DHG
    G = gauss_fun(t, A, tᶜ, T)  # Gaussian envelope
    
    # 6: Event-level parameters
    # Sampling of ϕₙ
    t̅ₙ = mod.(tᶜ./Tₚ .+ 1/2, 1) .- 1/2  # Map time t̅ᶜ ∈ [-0.5,0.5] (≡ [-Tₚ/2, Tₚ/2])
    ϕₙ = -π*erf.(exp(1)*t̅ₙ)

    # 7: Synthesis of DHG
    ## Initialise variables
    Nₛ₂ = Int(nextpow(2,Nₜ)/2)
    ηᴳ = zeros(Float64, Nₜ)  # HyperGroup surface elevation

    ## Initialise plots
    plt_gn = plot(title="Gaussian Elementary  Envelopes (GEEs)", xlab="t [s]", ylab="A [m]", palette=:darkrainbow)
    plot!(t, G, lab = L"G(t)", lw=2, lc=:grey)
    plot!(tᶜ, A, seriestype=:scatter, ms=3, mc=:red, lab="Peaks")
    pltFWG = plot(title="Focused Wave Groups", xlab="t [s]", ylab="η [m]", palette=:darkrainbow)
    pltSPEC = plot(title="Amplitude Spectra", xlab="f [Hz]", ylab="A [m]", xlim=(0,fᶜᵘᵗ), palette=:darkrainbow)

    for n ∈ 1:NoGEEs
        gₙ = gauss_envelope(t, A[n], tᶜ[n], T[n])    # Elementary Gaussian Envelope
        ηᶜ = exp.(-1im * ω̃ₙ[n] * t)                 # Carrier signal
        ηᵍₙ = real(gₙ.*ηᶜ)                         # Amplitude modulated signal
        FR, MAG, ang, df,_ = one_side_asp(ηᵍₙ,t)   # FFT: Amplitude spectrum & phase
        ηₙ, η̂ = fcsd_wg(FR, MAG, t, A[n], tᶜ[n], ϕₙ[n]) # Focused Wave Group

        # Zeroing small values left & right of FWG to avoid issues with OpenFast
        for i ∈ 1:Nₜ
            if abs(ηₙ[i]) < 1e-6
                ηₙ[i] = 0
            end
        end

        ηᴳ[:] = ηᴳ[:] .+ ηₙ

        plot!(plt_gn, t, gₙ, lab = latexstring("g_{$(n)}"), lw=1.5, legend=:outerright, legendcolumns=1)
        # plot!(plt_gn, t, ηₙ, lab = latexstring(raw"\eta"*"_{$(n)}"), lw=2, legend=:outerright, legendcolumns=1)
        plot!(pltFWG, t, ηₙ, lab = latexstring(raw"\eta"*"_{$(n)}"), lw=2, legend=:outerright, legendcolumns=1)
        plot!(pltSPEC, FR, MAG, lab = latexstring("g_{$(n)}"), lw=2, legend=:outerright, legendcolumns=1)                    
    end

    # 8: Spectral Analysis
    spec = spectral_analysis(ηᴳ, t; window=:none)
    ## Normalise to corresponding NewWave
    norm_quants, abs_quants, _, _, plt_DHGS = spec_pars_NW_norm(spec, ηᴳ, t, JP)
    plot!(plt_DHGS, xlim=(0, fᶜᵘᵗ/fₚ))
    H̅₁₃, T̅ₚ, ϵ̅¹³ₛₛ, E̅, S̅, C̅ₛ = norm_quants
    H₁₃, _, ϵ¹³ₛₛ, _, Sₘₐₓ, _, _ = abs_quants

    # 9: DHG pass or reject conditions
    E̅_cond = E̅ ≥ E̅₉₉ₜₕ     # Normalised spectral energy condition (E/Eᴺᵂ ≥ E̅(F > F₉₉ₜₕ))
    S̅_cond = S̅ ≤ 1         # Normalised maximum envelope local steepness condition (Sₘₐₓ<Sᴺᵂₘₐₓ)

    if E̅_cond && S̅_cond
        iter += 1
    
        uᴳ, u̇ᴳ = derivatives(ηᴳ,t)
        wₘₐₓ = maximum(u̇ᴳ)./g

        plt_etaG = plot(t, ηᴳ, title="Hyper-Group", ylab=L"\eta ~[m]", 
            lw=2, lab=L"\eta(t),~S_{max}=%$(round(Sₘₐₓ, digits=3))", palette=[cb[11]])
        plt_udotG = plot(t, u̇ᴳ./g,xlab="t [s]", ylab=L"\ddot{\eta}~[g]", 
            lw=2, lab=L"\ddot{\eta}~(t),~\ddot{\eta}_{max}=%$(round(wₘₐₓ, digits=3))", palette=[cb[11]])
        plt_DHG = plot(plt_etaG, plt_udotG, layout=@layout [a;b])

        push!(AllPlots,plt_gn);    push!(plt_img_names,"GEEs")
        push!(AllPlots,pltFWG);    push!(plt_img_names,"GFWGs")
        push!(AllPlots,pltSPEC);   push!(plt_img_names,"Gspectra")
        push!(AllPlots,plt_DHGS);    push!(plt_img_names,"HG_spectrum")
        push!(AllPlots,plt_DHG);    push!(plt_img_names,"HyperGroup")

        println("DHG $iter has been generated, consisting in $NoGEEs number of FWGs.")
    end

    #############################################################################################
    # WRITE OUTPUT
    if wout && E̅_cond && S̅_cond
        # List all files in the directory
        files_ExtElev = readdir(gchild1)
        # Filter files that start with "DWE_" and count them
        HG_fcount = count(file -> startswith(file, "HG_"), files_ExtElev)
        # Write the HyperGroup file
        fid = joinpath(gchild1,"HG_$(HG_fcount+1).Elev")
        open(fid, "w")
        writedlm(fid, [t.+t[end] ηᴳ], '\t')

        
        println("Writing into database $db_path ...")
        # Generate a unique run_id for this run (e.g., sequential integer)
        run_count = SQLite.DBInterface.execute(db, """
        SELECT COUNT(DISTINCT run_id) 
        FROM time_histories
        """) |> first |> first
        run_id = Int(run_count+1)
        
        # Add the time history as rows
        add_time_history(db, t, ηᴳ, run_id)
        # Add the GEE parameters
        gee_pars = round.([t̅ᶜᵣ T̅ᵣ A̅ Ωₙ ϕₙ]*1e3)./1e3
        add_gee_pars(db, run_id, gee_pars)

        println("Time history and parameters added to db for run: $run_id")
    end

    #############################################################################################
    if fsane && E̅_cond && S̅_cond
        # SANITY CHECKS (not necessary for the implementation)
        ## Sanity check 1: Interpolating functions of A̅ Weibull distributions
        Nₛₘₚ = 2^16
        # samp_rand = rand(t̅ᶜᵣ_Fit,2^13)
        # t_samp = samp_rand*t̅ₑ
        t_samp = rand(t̅ᶜᵣ_Fit,Nₛₘₚ)
        A_samp, κ_val, λ_val = A_cond_samp(t_samp, Gₖ, Fₖ, Gₗ, Fₗ, Nₛₘₚ, mpv)
        
        plt_kw = plot(title="A̅ Distributions: Weibull shape parameter", xlab=L"\overline{t}_d", ylab=L"\kappa", palette=[cb[11];cb[8]], xlim=(-t̅ₑ/2,t̅ₑ/2))
        plot!(plt_kw, t_samp, κ_val, lab=L"\kappa (\overline{t}_d)", lw=2, seriestype=:line)
        plot!(plt_kw, t̅ᶜᵣ, κₐ, seriestype=:scatter, lab="sampled")

        plt_λw = plot(title="A̅ Distributions: Weibull scale parameter", xlab=L"\overline{t}_d", ylab=L"\lambda", palette=[cb[11];cb[8]], xlim=(-t̅ₑ/2,t̅ₑ/2))
        plot!(plt_λw, t_samp, λ_val, lab=L"\lambda (\overline{t}_d)", lw=2, seriestype=:line)
        plot!(plt_λw, t̅ᶜᵣ, λₐ, seriestype=:scatter, lab="sampled")

        plt_sc_A = plot(plt_kw, plt_λw, layout=@layout [a;b])
        push!(AllPlots,plt_sc_A);    push!(plt_img_names,"Weib_interp_pars")

        # Check that samples make sense relative to the joint probability distribution
        hmap_smooth1,_ = joint_pdf_hmap(t_samp, A_samp, 1)
        plot!(hmap_smooth1, xlab = L"\overline{t}_d", ylab = L"\overline{A}", title=L"\mathrm{Theoretical}~-~P(\overline{t}_d,\overline{A})", xlim=(-t̅ₑ,t̅ₑ))
        plot!(hmap_smooth1, t̅ᶜᵣ, A̅, seriestype=:scatter, lab="Sampled", color=:green)
        push!(AllPlots,hmap_smooth1);    push!(plt_img_names,"hmap_tdA_smooth")

        ## Sanity check 2: Interpolating functions of T̅ᵣ InverseGaussian distributions
        A_samp = rand(A̅_Fit, Nₛₘₚ)
        T_samp, μ_val, σ_val = Tr_cond_samp(A_samp, μ_coefs, λ_coefs, Nₛₘₚ, mpv)

        plt_μLN = plot(title=L"\mathbf{\overline{T}_d}"*"Distributions: InverseGaussian shape parameter", 
                    xlab=L"\overline{A}", ylab=L"\mu", palette=[cb[11];cb[8]], xlim=(0,1.2))
        plot!(plt_μLN, A_samp, μ_val, lw=2, lab=L"\mu (\overline{A})", seriestype=:line)
        plot!(plt_μLN, A̅, μₜᵣ, seriestype=:scatter, lab="sampled")

        plt_σLN = plot(title=L"\mathbf{\overline{T}_d}"*"Distributions: InverseGaussian scale parameter", 
                    xlab=L"\overline{A}", ylab=L"\lambda", palette=[cb[11];cb[8]], xlim=(0,1.2))
        plot!(plt_σLN, A_samp, σ_val, lw=2, lab=L"\lambda (\overline{A})", seriestype=:line)
        plot!(plt_σLN, A̅, σₜᵣ, seriestype=:scatter, lab="sampled")

        plt_sc_Td = plot(plt_μLN, plt_σLN, layout=@layout [a;b])
        push!(AllPlots,plt_sc_Td);    push!(plt_img_names,"Td_poly_pars")

        # Check that samples make sense relative to the joint probability distribution
        hmap_smooth2,_ = joint_pdf_hmap(A_samp, T_samp, 1)
        plot!(hmap_smooth2, xlab = L"\overline{A}", ylab = L"\overline{T}_d", title=L"\mathrm{Theoretical}~-~P(\overline{A},\overline{T}_d)", xlim=(0,1.2), ylim=(Tᶜᵘᵗ/T₀ₚ, Tₑ/2/T₀ₚ))
        plot!(hmap_smooth2, A̅, T̅ᵣ, seriestype=:scatter, lab="Sampled", color=:green)
        push!(AllPlots,hmap_smooth2);    push!(plt_img_names,"hmap_ATd_smooth")

        ## Sanity check 3: Interpolating functions of Ωₙ Gamma distributions
        Ωₙ_samp, Π₁_val, Π₂_val = Omn_cond_samp(T_samp, κ_coefs, θ_coefs, Nₛₘₚ, mpv)

        plt_Π₁ = plot(title=L"\mathbf{\Omega_n}"*"Distributions: Gamma shape parameter", xlab=L"\overline{T}_d", ylab=L"\kappa", palette=[cb[11];cb[8]])
        plot!(plt_Π₁, T_samp, Π₁_val, lw=2, lab=L"\kappa (\overline{T}_d)", seriestype=:line, xlim=(Tᶜᵘᵗ/T₀ₚ, Tₑ/2/T₀ₚ))
        plot!(plt_Π₁, T̅ᵣ, μₒₘ, seriestype=:scatter, lab="sampled")

        plt_Π₂ = plot(title=L"\mathbf{\Omega_n}"*"Distributions: Gamma scale parameter", xlab=L"\overline{T}_d", ylab=L"\theta", palette=[cb[11];cb[8]])
        plot!(plt_Π₂, T_samp, Π₂_val, lw=2, lab=L"\theta (\overline{T}_d)", seriestype=:line, xlim=(Tᶜᵘᵗ/T₀ₚ, Tₑ/2/T₀ₚ))
        plot!(plt_Π₂, T̅ᵣ, σₒₘ, seriestype=:scatter, lab="sampled")

        plt_sc_Omn = plot(plt_Π₁, plt_Π₂, layout=@layout [a;b])
        push!(AllPlots,plt_sc_Omn);    push!(plt_img_names,"Omn_poly_pars")

        # Check that samples make sense relative to the joint probability distribution
        hmap_smooth_TΩₙ,_ = joint_pdf_hmap(T_samp, Ωₙ_samp, 1)
        plot!(hmap_smooth_TΩₙ, xlab = L"\overline{T}_d", ylab = L"\Omega_n", title=L"\mathrm{Theoretical}~-~P(\overline{T}_d,\Omega_n)", xlim=(Tᶜᵘᵗ/T₀ₚ,Tₑ/2/T₀ₚ), ylim=(0.6, 1.6))
        plot!(hmap_smooth_TΩₙ, T̅ᵣ, Ωₙ, seriestype=:scatter, lab="Sampled", color=:green)
        push!(AllPlots,hmap_smooth_TΩₙ);    push!(plt_img_names,"hmap_TdOmn_smooth")

        ## Sanity check 4: Phase angles
        plt_SC_ϕₙ = plot(xlab=L"\overline{t}=\frac{t}{T_p}", ylab=L"\phi_n", palette=[cb[11];cb[8]], xlim=(-1,1))
        plot!(plt_SC_ϕₙ, t./Tₚ, -π*erf.(exp(1)*t./Tₚ), lw=2, lab=L"-\pi ~\mathrm{erf}(e \overline{t})", seriestype=:line)
        plot!(plt_SC_ϕₙ, t̅ₙ, ϕₙ, seriestype=:scatter, lab=L"\overline{t}^c ~\mathrm{mod} ~1 \in [-0.5,0.5]")
        push!(AllPlots,plt_SC_ϕₙ);    push!(plt_img_names,"erf_phin")

        ## Sanity check 5: Peak Intervals
        val_rng = range(2*Tᶜᵘᵗ/T₀ₚ,1.5,Nₛₘₚ)
        Δtᶜᵣ_pdf = pdf.(Δtᶜᵣ_Fit, val_rng)
        plt_Δtᶜᵣ = plot(xlab=L"\Delta \overline{t}^c_d", ylab=L"P", palette=[cb[11];cb[8]])
        plot!(plt_Δtᶜᵣ, val_rng, Δtᶜᵣ_pdf, lw=2, lab=L"P(\Delta \overline{t}^c_d)", lt=:line)
        plot!(plt_Δtᶜᵣ, Δtᶜᵣ, pdf.(Δtᶜᵣ_Fit, Δtᶜᵣ), lt=:scatter, lab="sampled")

        push!(AllPlots,plt_Δtᶜᵣ);    push!(plt_img_names,"Dtcd_samples")
        println("Plots for the sampled parameters are presented as a sanity check.")
    end

    #############################################################################################
    # PLOTS
    if fplot && E̅_cond && S̅_cond
        for i ∈ eachindex(AllPlots)  
            display(AllPlots[i])
            savefig(AllPlots[i],joinpath(child,"$(plt_img_names[i]).png"))
            savefig(AllPlots[i],joinpath(child,"$(plt_img_names[i]).svg"))
        end
    end

    #############################################################################################
    # Turns on ONLY ONCE at the last DHG To compute overall stats
    if (iter == Nᴰᴴᴳ) && wout
        plt_HGS_mean, η̅ᴳ = write_stats(db, t, JP)

        # Write the mean DHG file
        fid = joinpath(gchild1,"DHG_mean.Elev")
        open(fid, "w")
        writedlm(fid, [t.+t[end] η̅ᴳ], '\t')

        display(plt_HGS_mean)
        savefig(plt_HGS_mean,joinpath(child,"HG_mean_spectrum.png"))
        savefig(plt_HGS_mean,joinpath(child,"HG_mean_spectrum.svg"))
    end
    println(" ")
end

close(db)