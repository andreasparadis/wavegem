# Force the GR/GKS background framework to be strictly single-threaded
# ENV["GKS_NUM_THREADS"] = "1"
# ENV["GKS_ENCODING"] = "utf-8"
#############################################################################################
# MAIN SCRIPT
using LinearAlgebra, DelimitedFiles, Plots, LaTeXStrings
using FFTW, DSP, SpecialFunctions
using StatsBase, Statistics, Distributions, Random
using SQLite, DataFrames, Optim
import ColorSchemes.darkrainbow

include("DHGen_IO.jl")
import .DHGen_IO
include("DHGFunctions.jl")
include("func/cond_model.jl")       # the conditional models: cond_samp, cond_params
include("func/phase_model.jl")      # the phase model: phase_samp, phase_mean
include("func/SQLiteQueries.jl")    # read_dhg_model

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
t̅ᵈᵒᵐᵣ_Fit = DHGen_IO.t̅ᵈᵒᵐᵣ_Fit

# The DHG parameter model (FitDHGModel.jl): conditional models, marginals, most probable values.
# Beyond the fitted range of a model its parameters are held at the edge (cond_samp, clamp).
DHGM = read_dhg_model(DHGen_IO.model_db)
m_At, m_TA, m_ΩT = DHGM.models["A_tcd"], DHGM.models["Td_A"], DHGM.models["Omn_Td"]
Δtᶜᵣ_Fit = DHGM.marginals["Dtcd"]    # shift (MinPeakDist/T₀ₚ) + Weibull
t̅ᶜᵣ_Fit = DHGM.marginals["tcd"]      # Student-t (sanity checks)
ΔT̅ₑᵥ_mpv, N̅_mpv, t̅ᶜᵣ_mpv = DHGM.mpv["DTev"], DHGM.mpv["N"], DHGM.mpv["tcd"]
tₗ = DHGM.mpv["tlag"] * T₀ₚ          # Lag of the elevation crest behind the response peak [s] (methodology.md §5.9)
m_ϕ = DHGM.phase                     # Phase model ϕₙ | u (methodology.md §5.10)
isnothing(m_ϕ) && error("$(DHGen_IO.model_db) has no phase model: rerun FitDHGModel.jl")
println("DHG model: $(DHGen_IO.model_db)")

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

    ## 4: Conditional sampling for A̅ based on t̅ᶜᵣ values (Weibull κ, λ)
    A̅, κₐ, λₐ = cond_samp(m_At, t̅ᶜᵣ; mode = mpv)
    A = A̅.*Hₛ  # Dimensionalise based on given Hₛ

    ## 5: Conditional sampling for T̅ᵣ based on A̅ values (InverseGaussian μ, λ), between the
    ## cut-off period and half the return period (truncated: the same as redrawing)
    T̅ᵣ, μₜᵣ, σₜᵣ = cond_samp(m_TA, A̅; mode = mpv, lims = (Tᶜᵘᵗ/T₀ₚ, Tₑ/2/T₀ₚ))
    T = T̅ᵣ.*T₀ₚ # Dimensionalise based on given T₀ₚ

    ## 6: Conditional sampling for Ωₙ (Gamma α, θ), given T̅ᵣ (and t̅ᶜᵣ if the model is
    ## conditioned on it, the direct variant; other models ignore x₃)
    Ωₙ, μₒₘ, σₒₘ = cond_samp(m_ΩT, T̅ᵣ; x₃ = t̅ᶜᵣ, mode = mpv)
    ω̃ₙ = Ωₙ*ωₚ  # Dimensionalise based on given Tₚ

    #############################################################################################
    # Generation of DHG
    G = gauss_fun(t, A, tᶜ, T)  # Gaussian envelope
    
    # 6: Event-level parameters
    # Sampling of ϕₙ (methodology.md §5.10): about the phase c − 2πΩ±u of one carrier through the
    # elevation crest, which leads the response peak (t = 0) by tₗ, with von Mises scatter whose
    # concentration κ(|u|) falls with the distance u = (tᶜ − tₗ)/Tₚ from the crest [periods].
    # Until 2026-12-15: −π erf(e·wrap(u)), the same for every DHG.
    uₙ = (tᶜ .- tₗ) ./ Tₚ
    ϕₙ = phase_samp(m_ϕ, uₙ)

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
        # Count the DHG files written so far (DHG_<n>.Elev; not DHG_mean.Elev)
        HG_fcount = count(file -> occursin(r"^DHG_\d+\.Elev$", file), files_ExtElev)
        # Write the DHG file (read by ofpipe dhg)
        fid = joinpath(gchild1,"DHG_$(HG_fcount+1).Elev")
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
        # The chain of the generator on Nₛₘₚ draws: t̅ᶜ_d from its marginal within the fitted range
        # of A̅ | t̅ᶜ_d, then A̅, T̅_d and Ωₙ from the models. The histograms span the fitted range of
        # each model and a window of the conditional variable, so that no extreme sample sets
        # the number of bins.
        Nₛₘₚ = 2^16
        A̅_win = (0.0, 1.2);  T̅ᵣ_win = (Tᶜᵘᵗ/T₀ₚ, Tₑ/2/T₀ₚ);  Ωₙ_win = (0.6, 1.6)
        t_samp = rand(truncated(t̅ᶜᵣ_Fit, m_At.range...), Nₛₘₚ)
        A_samp, κ_val, λ_val = cond_samp(m_At, t_samp)
        T_samp, μ_val, σ_val = cond_samp(m_TA, A_samp; lims = T̅ᵣ_win)
        Ωₙ_samp, Π₁_val, Π₂_val = cond_samp(m_ΩT, T_samp; x₃ = t_samp)
        line!(p, x, y, lab) = (i = sortperm(x); plot!(p, x[i], y[i], lw = 2, lab = lab))
        # The parameters of a model conditioned on t̅ᶜ_d as well scatter about a curve of T̅_d
        cloud!(p, x, y, lab) = uses_x3(m_ΩT) ? scatter!(p, x[1:2000], y[1:2000], ms = 1.5, msw = 0, alpha = 0.4, lab = lab) :
                                               line!(p, x, y, lab)

        ## Sanity check 1: Weibull parameters of A̅ | t̅ᶜ_d
        plt_kw = plot(title="A̅ Distributions: Weibull shape parameter", xlab=L"\overline{t}_d", ylab=L"\kappa", palette=[cb[11];cb[8]], xlim=(-t̅ₑ/2,t̅ₑ/2))
        line!(plt_kw, t_samp, κ_val, L"\kappa (\overline{t}_d)")
        plot!(plt_kw, t̅ᶜᵣ, κₐ, seriestype=:scatter, lab="sampled")

        plt_λw = plot(title="A̅ Distributions: Weibull scale parameter", xlab=L"\overline{t}_d", ylab=L"\lambda", palette=[cb[11];cb[8]], xlim=(-t̅ₑ/2,t̅ₑ/2))
        line!(plt_λw, t_samp, λ_val, L"\lambda (\overline{t}_d)")
        plot!(plt_λw, t̅ᶜᵣ, λₐ, seriestype=:scatter, lab="sampled")

        plt_sc_A = plot(plt_kw, plt_λw, layout=@layout [a;b])
        push!(AllPlots,plt_sc_A);    push!(plt_img_names,"Weib_interp_pars")

        # Check that samples make sense relative to the joint probability distribution
        hmap_smooth1,_ = joint_pdf_hmap(t_samp, A_samp, 1; lims = (m_At.range, A̅_win))
        plot!(hmap_smooth1, xlab = L"\overline{t}_d", ylab = L"\overline{A}", title=L"\mathrm{Theoretical}~-~P(\overline{t}_d,\overline{A})", xlim=(-t̅ₑ,t̅ₑ))
        plot!(hmap_smooth1, t̅ᶜᵣ, A̅, seriestype=:scatter, lab="Sampled", color=:green)
        push!(AllPlots,hmap_smooth1);    push!(plt_img_names,"hmap_tdA_smooth")

        ## Sanity check 2: InverseGaussian parameters of T̅_d | A̅
        plt_μLN = plot(title=L"\mathbf{\overline{T}_d}"*"Distributions: InverseGaussian mean", 
                    xlab=L"\overline{A}", ylab=L"\mu", palette=[cb[11];cb[8]], xlim=(0,1.2))
        line!(plt_μLN, A_samp, μ_val, L"\mu (\overline{A})")
        plot!(plt_μLN, A̅, μₜᵣ, seriestype=:scatter, lab="sampled")

        plt_σLN = plot(title=L"\mathbf{\overline{T}_d}"*"Distributions: InverseGaussian shape parameter", 
                    xlab=L"\overline{A}", ylab=L"\lambda", palette=[cb[11];cb[8]], xlim=(0,1.2))
        line!(plt_σLN, A_samp, σ_val, L"\lambda (\overline{A})")
        plot!(plt_σLN, A̅, σₜᵣ, seriestype=:scatter, lab="sampled")

        plt_sc_Td = plot(plt_μLN, plt_σLN, layout=@layout [a;b])
        push!(AllPlots,plt_sc_Td);    push!(plt_img_names,"Td_poly_pars")

        # Check that samples make sense relative to the joint probability distribution
        hmap_smooth2,_ = joint_pdf_hmap(A_samp, T_samp, 1; lims = (m_TA.range, T̅ᵣ_win))
        plot!(hmap_smooth2, xlab = L"\overline{A}", ylab = L"\overline{T}_d", title=L"\mathrm{Theoretical}~-~P(\overline{A},\overline{T}_d)", xlim=(0,1.2), ylim=(Tᶜᵘᵗ/T₀ₚ, Tₑ/2/T₀ₚ))
        plot!(hmap_smooth2, A̅, T̅ᵣ, seriestype=:scatter, lab="Sampled", color=:green)
        push!(AllPlots,hmap_smooth2);    push!(plt_img_names,"hmap_ATd_smooth")

        ## Sanity check 3: Gamma parameters of Ωₙ | T̅_d
        plt_Π₁ = plot(title=L"\mathbf{\Omega_n}"*"Distributions: Gamma shape parameter", xlab=L"\overline{T}_d", ylab=L"\alpha", palette=[cb[11];cb[8]])
        cloud!(plt_Π₁, T_samp, Π₁_val, L"\alpha (\overline{T}_d)")
        plot!(plt_Π₁, T̅ᵣ, μₒₘ, seriestype=:scatter, lab="sampled", xlim=(Tᶜᵘᵗ/T₀ₚ, Tₑ/2/T₀ₚ))

        plt_Π₂ = plot(title=L"\mathbf{\Omega_n}"*"Distributions: Gamma scale parameter", xlab=L"\overline{T}_d", ylab=L"\theta", palette=[cb[11];cb[8]])
        cloud!(plt_Π₂, T_samp, Π₂_val, L"\theta (\overline{T}_d)")
        plot!(plt_Π₂, T̅ᵣ, σₒₘ, seriestype=:scatter, lab="sampled", xlim=(Tᶜᵘᵗ/T₀ₚ, Tₑ/2/T₀ₚ))

        plt_sc_Omn = plot(plt_Π₁, plt_Π₂, layout=@layout [a;b])
        push!(AllPlots,plt_sc_Omn);    push!(plt_img_names,"Omn_poly_pars")

        # Check that samples make sense relative to the joint probability distribution
        hmap_smooth_TΩₙ,_ = joint_pdf_hmap(T_samp, Ωₙ_samp, 1; lims = (m_ΩT.range, Ωₙ_win))
        plot!(hmap_smooth_TΩₙ, xlab = L"\overline{T}_d", ylab = L"\Omega_n", title=L"\mathrm{Theoretical}~-~P(\overline{T}_d,\Omega_n)", xlim=(Tᶜᵘᵗ/T₀ₚ,Tₑ/2/T₀ₚ), ylim=(0.6, 1.6))
        plot!(hmap_smooth_TΩₙ, T̅ᵣ, Ωₙ, seriestype=:scatter, lab="Sampled", color=:green)
        push!(AllPlots,hmap_smooth_TΩₙ);    push!(plt_img_names,"hmap_TdOmn_smooth")
        if uses_x3(m_ΩT)   # Ωₙ | (T̅_d, t̅ᶜ_d): the joint distribution with t̅ᶜ_d as well
            hmap_smooth_tΩₙ,_ = joint_pdf_hmap(t_samp, Ωₙ_samp, 1; lims = (m_At.range, Ωₙ_win))
            plot!(hmap_smooth_tΩₙ, xlab = L"\overline{t}^c_d", ylab = L"\Omega_n", title=L"\mathrm{Theoretical}~-~P(\overline{t}^c_d,\Omega_n)", xlim=(-t̅ₑ,t̅ₑ), ylim=(0.6, 1.6))
            plot!(hmap_smooth_tΩₙ, t̅ᶜᵣ, Ωₙ, seriestype=:scatter, lab="Sampled", color=:green)
            push!(AllPlots,hmap_smooth_tΩₙ);    push!(plt_img_names,"hmap_tdOmn_smooth")
        end

        ## Sanity check 4: Phase angles
        t̅ₗ = tₗ/Tₚ     # Crest lag in Tₚ
        plt_SC_ϕₙ = plot(xlab=L"\overline{t}=\frac{t}{T_p}", ylab=L"\phi_n", palette=[cb[11];cb[8]], xlim=(-3,3), ylim=(-π,π))
        t̅ₘ = range(-3, 3, length=3001)
        ϕₘ = phase_mean.(Ref(m_ϕ), t̅ₘ .- t̅ₗ)
        ϕₘ[[false; abs.(diff(ϕₘ)) .> π]] .= NaN    # break the wrapped mean line at its jumps
        plot!(plt_SC_ϕₙ, t̅ₘ, ϕₘ, lw=2, seriestype=:line,
              lab=latexstring("\\mathrm{model~mean}~c-2\\pi\\Omega_\\pm u,~u=\\overline{t}-\\overline{t}_l,~\\overline{t}_l=", round(t̅ₗ, digits=3)))
        plot!(plt_SC_ϕₙ, uₙ .+ t̅ₗ, ϕₙ, seriestype=:scatter, lab="sampled")
        push!(AllPlots,plt_SC_ϕₙ);    push!(plt_img_names,"phase_phin")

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