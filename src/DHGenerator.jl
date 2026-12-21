# Force the GR/GKS background framework to be strictly single-threaded
# ENV["GKS_NUM_THREADS"] = "1"
# ENV["GKS_ENCODING"] = "utf-8"
#############################################################################################
# MAIN SCRIPT
using LinearAlgebra, DelimitedFiles, Plots, LaTeXStrings
using FFTW, DSP, SpecialFunctions
using StatsBase, Statistics, Distributions, Random
using SQLite, DataFrames
import ColorSchemes.darkrainbow

# Self-contained: DHGFunctions.jl holds every function the generator needs, copies of src/func
# among them (the conditional and phase models, read_dhg_model, spectral_parameters, …)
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
wout, fplot, fsane, mpv, fscreen, fofpipe = DHGen_IO.Flags
ρ, g = DHGen_IO.ρ, DHGen_IO.g
Sₘₐₓˡⁱᵐ = DHGen_IO.Sₘₐₓˡⁱᵐ
resolve_pairs = DHGen_IO.resolve_pairs   # GEEs tested for resolution in gee_place: :all, :central
interval_model = DHGen_IO.interval_model # The interval of gee_place: :s (s·(T̅_d,i + T̅_d,i+1)) or :dtcd
interval_model ∈ (:s, :dtcd) || error("interval_model = :$interval_model: :s or :dtcd")

# The case (DHGen_IO.data_role): a calibration case (CalibrationData.db), a validation pair
# (ValidationData.db) or a custom case (CustomData.db, by hand), all of the schema of
# init_calibdata_db: the reference sea state of the long runs, cut-off, wave count, energy
# thresholds and the FOWT
data_db = DHGen_IO.data_db()
C = read_calibration_data(data_db, DHGen_IO.case_id; source = DHGen_IO.e99_source)
C.fowt == DHGen_IO.fowt || error("$data_db is of the FOWT $(C.fowt), while DHGen_IO.fowt = $(DHGen_IO.fowt)")
Hₛ, Tₚ, γ, fᶜᵘᵗ, d = C.Hs, C.Tp, C.gamma, C.fcut, C.depth
T₀ₛ, T₀ₚ = C.T0s, C.T0p
E̅₉₉ₜₕ = C.E1_norm_99th          # nothing if the database has no power law of e99_source
case_label = C.case_label
case_code = C.case_id
Nw = C.Nw
Hrem = something(C.Hrem, Hₛ * sqrt(log(Nw)/2))   # NULL in a custom case: from Nw
isnothing(C.Te) || C.Te == Tₑ || @warn "Tₑ = $Tₑ s, while the case was simulated with Tₑ = $(C.Te) s"
println("$(titlecase(String(DHGen_IO.data_role))) case $(C.case_id) ($case_label, $(C.fowt), d = $d m): ",
        "Hₛ = $Hₛ m, Tₚ = $Tₚ s, γ = $γ, fᶜᵘᵗ = $fᶜᵘᵗ Hz")
if fscreen
    isnothing(E̅₉₉ₜₕ) && error("No energy threshold of '$(DHGen_IO.e99_source)' for $(DHGen_IO.case_id) in $data_db")
    println("Energy screening: E̅ ≥ E̅₉₉ₜₕ = $E̅₉₉ₜₕ")
else
    E̅₉₉ₜₕ = 0.0
end
println("Energy condition (default): E̅ > 1, the spectral energy of the equivalent JONSWAP of the case")
println("Wave height condition: Hmax ≤ Hrem = $(round(Hrem, digits = 3)) m = $(round(Hrem/Hₛ, digits = 3)) Hₛ, ",
        "the Rayleigh most probable maximum of $Nw waves")
println("Resolution test (two envelope maxima): ",
        resolve_pairs === :all ? "every adjacent pair of GEEs" : "the central GEE and its two neighbours",
        " (resolve_pairs = :$resolve_pairs)")
println("Interval of adjacent GEEs: ", interval_model === :s ? "s·(T̅_d,i + T̅_d,i+1), s from its marginal (fixed point)" :
        "Δt̅ᶜ_d from its marginal", " (interval_model = :$interval_model)")
parent, child, gchild1, db_path = DHGen_IO.case_paths(case_label)
ofp_dir = DHGen_IO.ofpipe_dir(case_code, d)   # where ofpipe reads the DHG_<n>.Elev files (fofpipe)

# The DHG parameter model (FitDHGModel.jl): conditional models, marginals, most probable values.
# Beyond the fitted range of a model its parameters are held at the edge (cond_samp, clamp).
DHGM = read_dhg_model(DHGen_IO.model_db)
m_At, m_TA, m_ΩT = DHGM.models["A_tcd"], DHGM.models["Td_A"], DHGM.models["Omn_Td"]
Δtᶜᵣ_Fit = DHGM.marginals["Dtcd"]    # shift (MinPeakDist/T₀ₚ) + Weibull (with :s, the provisional interval)
if interval_model === :s
    haskey(DHGM.marginals, "s") || error("$(DHGen_IO.model_db) has no s: rerun BatchStatsERGEEs.jl and FitDHGModel.jl")
    s_Fit = DHGM.marginals["s"]      # 1/√2 + Gamma (methodology.md §5.15)
else
    s_Fit = nothing
end
t̅ᶜᵣ_Fit = DHGM.marginals["tcd"]      # Student-t (sanity checks)
haskey(DHGM.marginals, "tcd_dom") || error("$(DHGen_IO.model_db) has no tcd_dom: rerun FitDHGModel.jl")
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
### The folders of the set (DHGen_IO.set_folder), and the database, only if something is written
### (a dry run leaves library/DHGs untouched)
println("Set: $(DHGen_IO.set_folder()) ($parent)")
wout && mkpath(gchild1)
fplot && mkpath(child)
# Open the connection and initialise the database (the tables are created once per case)
db = wout ? SQLite.DB(db_path) : nothing
wout && initialize_database(db)

# ofpipe's folder must hold the same DHGs as gchild1, since both are numbered from the count in gchild1
ndhg(dir) = isdir(dir) ? count(f -> occursin(r"^DHG_\d+\.Elev$", f), readdir(dir)) : 0
if wout && fofpipe
    mkpath(ofp_dir)
    ndhg(ofp_dir) == ndhg(gchild1) || error("$ofp_dir holds $(ndhg(ofp_dir)) DHG_<n>.Elev files and ",
        "$gchild1 $(ndhg(gchild1)): archive one of them, or set fofpipe = false")
    println("The .Elev files are also written to $ofp_dir (ofpipe)")
end

#############################################################################################
# 1: Effective steepness
ϵₛₛ = Hₛ/Tₚ^2 * 2π/g 
# 2: Number of GEEs, N = ⌊N̅·ΔT̅ₑᵥ·ϵₛₛ⌋ (N̅ = N/(ΔTₑᵥ/T₀ₛ), ΔT̅ₑᵥ = ΔTₑᵥ/(ϵₛₛT₀ₛ)), and the record:
#    the duration the GEEs take, T₀ₛ·N/N̅, to the next power of 2, at least 256 s (room for the
#    outer groups and a build-up from rest in OpenFAST). Methodology.md §5.15 (2026-12-17). Until
#    2026-12-16 the count came from the band nextpow2(ΔT̅ₑᵥ·ϵₛₛ·T₀ₛ) ≥ 128 s, made odd (7 or 15), and
#    the record was twice the band
NoGEEs = max(1, floor(Int, N̅_mpv * ΔT̅ₑᵥ_mpv * ϵₛₛ))

## Time vector (non-dimensional)
ΔTₑᵥ = max(nextpow(2, T₀ₛ * NoGEEs / N̅_mpv), 256)   # Record length [s]
t̅ₑ = ΔTₑᵥ/T₀ₚ     # Normalised event duration

dt = 1/fₛ          # Time step
Nₜ = Int(ΔTₑᵥ/dt) + 1    # No of time steps

t = zeros(Float64,Nₜ)   # Initialise non-dimensional time vector
[t[i] = (i-1)*dt-ΔTₑᵥ/2 for i ∈ 1:Nₜ] # Non-dimensional time vector
t̅ = t./T₀ₚ   # Dimensional time vector

# Location of the dominant group (Student-t, methodology.md §5.14), truncated to the realisation:
# its tails are heavy (ν near 1)
t̅ᵈᵒᵐᵣ_Fit = truncated(DHGM.marginals["tcd_dom"], -t̅ₑ/2, t̅ₑ/2)

#############################################################################################
iter = 0
# Candidates drawn, and those failing each condition (a candidate may fail more than one)
ncand, nrej_EJ, nrej_E99, nrej_S, nrej_H = 0, 0, 0, 0, 0
nrej_R, nredraw = 0, 0     # Candidates with a GEE unresolved after cap_redraw redraws; redraws
nrej_C = 0                 # Candidates with a GEE envelope cut by the record, |t̅ᶜ| + 2T̅_d > t̅ₑ/2
cap_redraw = 100           # Redraws of a GEE before its DHG is rejected (gee_place)
u_all, ϕ_all = Float64[], Float64[]   # (u, ϕₙ) of the GEEs of every DHG kept (sanity check 4)
while iter < Nᴰᴴᴳ
    global iter, ncand, nrej_EJ, nrej_E99, nrej_S, nrej_H, nrej_R, nrej_C, nredraw
    # Initialise variables
    plt_img_names = Array{String}(undef,0)
    AllPlots = Array{Any}(undef,0)

    # Sampling of A,T and tᶜ parameters for NoGEEs number of GEEs

    ## 3: Define vector t̅ᶜᵣ of temporal locations
    ### Position of dominant FWG (central GEE)
    t̅ᶜᵣ_dom = rand(t̅ᵈᵒᵐᵣ_Fit) # Randomly (default; tcd_dom of DHGModel.db)
    if mpv
        t̅ᶜᵣ_dom = t̅ᶜᵣ_mpv  # Based on most propable value (mpv)
    end

    ## 3–5: The GEEs one at a time, outward from the central one (gee_place): A̅ | t̅ᶜ_d (Weibull κ,
    ## λ) and T̅_d | A̅ (InverseGaussian μ, λ; between the cut-off period and half the return period,
    ## truncated: the same as redrawing) at their quantiles u_A, u_T (draw_AT), and the interval:
    ## with :s, s·(T̅_d,placed + T̅_d,new), s and the quantiles drawn once and the centre found by a
    ## fixed point (methodology.md §5.15, the interval through s, 2026-12-17); with :dtcd, from the
    ## marginal of Δt̅ᶜ_d. A new GEE is drawn whole again until the summed envelope with its placed
    ## neighbour has two maxima, as ERGEEs needs to tell them apart (§5.15, idea 7b); after
    ## `cap_redraw` failures the DHG is rejected. Until 2026-12-17 all the centres were drawn first
    ## (tcr_cond_samp), so nothing tied the widths to the spacing and unresolvable pairs gave the
    ## extreme envelope peaks.
    function draw_AT(c, u)
        dA = cond_dist(m_At, c)
        a = mpv ? mode(dA) : quantile(dA, u[1])
        dT = cond_dist(m_TA, a)
        w = mpv ? mode(dT) : quantile(truncated(dT, Tᶜᵘᵗ/T₀ₚ, Tₑ/2/T₀ₚ), u[2])
        return (a, w, params(dA)..., params(dT)...)
    end
    t̅ᶜᵣ, Δtᶜᵣ, P, nred, placed = gee_place(t̅ᶜᵣ_dom, Δtᶜᵣ_Fit, NoGEEs, draw_AT; s_Fit, cap = cap_redraw,
                                           resolve = resolve_pairs)
    nredraw += nred
    if !placed
        ncand += 1;  nrej_R += 1
        continue
    end
    A̅, T̅ᵣ, κₐ, λₐ, μₜᵣ, σₜᵣ = (getindex.(P, k) for k in 1:6)
    ## The record: a DHG with a GEE whose envelope (±2T̅_d) the record cuts is rejected and counted
    ## (methodology.md §5.15, the author's decision of 2026-12-17)
    if any(abs.(t̅ᶜᵣ) .+ 2 .* T̅ᵣ .> t̅ₑ/2)
        ncand += 1;  nrej_C += 1
        continue
    end
    tᶜ = t̅ᶜᵣ.*T₀ₚ   # Dimensionalise based on given T₀ₚ
    A = A̅.*Hₛ       # Dimensionalise based on given Hₛ
    T = T̅ᵣ.*T₀ₚ     # Dimensionalise based on given T₀ₚ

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
    ## Normalise by the equivalent JONSWAP of the case (as PostOFastCalibration; until
    ## 2026-12-15 by a NewWave, spec_pars_NW_norm)
    norm_quants, abs_quants, _, plt_DHGS = spectral_parameters(ηᴳ, t, JP)
    plot!(plt_DHGS, xlim=(0, fᶜᵘᵗ/fₚ))
    H̅₁₃, T̅ₚ, ϵ̅¹³ₛₛ, E̅, S̅, C̅ₛ, _ = norm_quants
    H₁₃, _, ϵ¹³ₛₛ, _, Sₘₐₓ, _, _, _ = abs_quants

    # 9: DHG pass or reject conditions
    ## Energy (methodology.md §5.13): always above the spectral energy of the equivalent JONSWAP,
    ## E̅ = E/Eᴶ > 1 (Eᴶ = Hₛ²/16, E_JS of CalibrationData.db), the unscreened set; with fscreen also
    ## E̅ ≥ E̅₉₉ₜₕ, the threshold of a power law or of the custom case (the stricter one decides)
    E̅ᴶ_cond = E̅ > 1
    E̅₉₉_cond = E̅ ≥ E̅₉₉ₜₕ      # E̅₉₉ₜₕ = 0 without screening
    E̅_cond = E̅ᴶ_cond && E̅₉₉_cond
    S̅_cond = Sₘₐₓ ≤ Sₘₐₓˡⁱᵐ   # Maximum local envelope steepness condition (absolute)
    ## Wave height (methodology.md §5.13): the largest zero down-crossing wave at most the Rayleigh
    ## most probable maximum of the waves of the long runs of the case
    Hₘₐₓ = max_wave_height(ηᴳ, t)[3]
    H_cond = Hₘₐₓ ≤ Hrem
    ncand += 1
    nrej_EJ += !E̅ᴶ_cond
    nrej_E99 += !E̅₉₉_cond
    nrej_S += !S̅_cond
    nrej_H += !H_cond
    keep = E̅_cond && S̅_cond && H_cond

    if keep
        iter += 1
        append!(u_all, uₙ);  append!(ϕ_all, ϕₙ)
    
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
    if wout && keep
        # List all files in the directory
        files_ExtElev = readdir(gchild1)
        # Count the DHG files written so far (DHG_<n>.Elev; not DHG_mean.Elev)
        HG_fcount = count(file -> occursin(r"^DHG_\d+\.Elev$", file), files_ExtElev)
        # Write the DHG file (read by ofpipe dhg)
        fid = joinpath(gchild1,"DHG_$(HG_fcount+1).Elev")
        open(fid, "w")
        writedlm(fid, [t.+t[end] ηᴳ], '\t')
        fofpipe && cp(fid, joinpath(ofp_dir, basename(fid)); force = true)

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
    if fsane && keep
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

        ## Sanity check 4 (the phases): after the loop, over all the DHGs kept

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
    if fplot && keep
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
        fofpipe && cp(fid, joinpath(ofp_dir, basename(fid)); force = true)

        display(plt_HGS_mean)
        savefig(plt_HGS_mean,joinpath(child,"HG_mean_spectrum.png"))
        savefig(plt_HGS_mean,joinpath(child,"HG_mean_spectrum.svg"))
    end
    println(" ")
end

#############################################################################################
# Sanity check 4: the phases of the GEEs of all the DHGs kept against the phase model
# (methodology.md §5.10), its mean c − 2πΩ±u and its 10–90 % band: the phases near the crest, and
# over the whole realisation their residual about the mean against the band.
# Until 2026-12-16 the phases of the last DHG only, over |t̅| ≤ 3, against the mean alone: far from
# the crest the phases scatter widely about the mean, so a few points looked off the model.
if fsane && !isempty(u_all)
    t̅ₗ = tₗ/Tₚ     # Crest lag in Tₚ
    t̅ₘ = range(t[1]/Tₚ, t[end]/Tₚ, length = 4001)   # t/Tₚ from the response peak
    uₘ = t̅ₘ .- t̅ₗ                                    # from the crest
    ϕₘ = phase_mean.(Ref(m_ϕ), uₘ)
    wₘ = phase_halfwidth.(Ref(m_ϕ), uₘ; p = 0.8)
    # (a) The phases near the crest, |t̅| ≤ 3, with the model's mean and band, wrapped into
    # (−π, π] and broken at the jumps
    brk(y) = (y = wrap_angle.(y); y[[false; abs.(diff(y)) .> π]] .= NaN; y)
    near = abs.(t̅ₘ) .≤ 3
    plt_a = plot(xlab=L"\overline{t}=t/T_p", ylab=L"\phi_n", xlim=(-3,3), ylim=(-π,π), legend=:outertop, legendcolumns=3)
    scatter!(plt_a, u_all .+ t̅ₗ, ϕ_all, ms=2, msw=0, alpha=0.6, mc=:black, lab="sampled ($iter DHGs)")
    plot!(plt_a, t̅ₘ[near], brk(ϕₘ[near]), lw=2, lc=cb[11],
          lab=latexstring("\\mathrm{model~mean}~c-2\\pi\\Omega_\\pm u,~u=\\overline{t}-\\overline{t}_l,~\\overline{t}_l=", round(t̅ₗ, digits=3)))
    plot!(plt_a, t̅ₘ[near], brk((ϕₘ .- wₘ)[near]), lw=1, ls=:dash, lc=cb[8], lab="10–90 %")
    plot!(plt_a, t̅ₘ[near], brk((ϕₘ .+ wₘ)[near]), lw=1, ls=:dash, lc=cb[8], lab=false)
    # (b) Over the whole realisation, the residual about the mean against the band: narrow near
    # the crest, widening towards ±0.8π where the phases are nearly uniform
    rᵩ = wrap_angle.(ϕ_all .- phase_mean.(Ref(m_ϕ), u_all))
    plt_b = plot(xlab=L"\overline{t}=t/T_p", ylab=L"\phi_n-\mathrm{mean}", xlim=extrema(t̅ₘ), ylim=(-π,π), legend=false)
    scatter!(plt_b, u_all .+ t̅ₗ, rᵩ, ms=2, msw=0, alpha=0.6, mc=:black)
    plot!(plt_b, t̅ₘ, wₘ, lw=1.5, ls=:dash, lc=cb[8]);  plot!(plt_b, t̅ₘ, -wₘ, lw=1.5, ls=:dash, lc=cb[8])
    hline!(plt_b, [0.0], lc=cb[11], lw=1.5)
    plt_SC_ϕₙ = plot(plt_a, plt_b, layout=@layout([a; b]), size=(900,700))
    inside = mean(abs.(rᵩ) .≤ phase_halfwidth.(Ref(m_ϕ), u_all; p = 0.8))
    println("Sanity check 4: $(round(100*inside, digits = 1)) % of the $(length(ϕ_all)) phases within the ",
            "10–90 % band of the phase model (80 % expected)")
    if fplot
        display(plt_SC_ϕₙ)
        savefig(plt_SC_ϕₙ, joinpath(child, "phase_phin.png"))
        savefig(plt_SC_ϕₙ, joinpath(child, "phase_phin.svg"))
    end
end

# Acceptance of the screening (a candidate may fail more than one condition)
println("Candidates drawn: $ncand, kept: $iter ($(round(100*iter/ncand, digits = 1)) %)")
println("  failing E̅ > 1 (JONSWAP): $nrej_EJ", fscreen ? ", E̅ ≥ E̅₉₉ₜₕ = $E̅₉₉ₜₕ: $nrej_E99" : "",
        ", Sₘₐₓ ≤ $Sₘₐₓˡⁱᵐ: $nrej_S, Hmax ≤ Hrem = $(round(Hrem, digits = 2)) m: $nrej_H",
        ", a GEE unresolved after $cap_redraw redraws: $nrej_R, a GEE envelope cut by the record: $nrej_C")
## GEEs tested per DHG: every one placed (:all), or the first on each side (:central)
Nₜₑₛₜ = resolve_pairs === :all ? NoGEEs - 1 : (cld(NoGEEs - 1, 2) > 0) + (fld(NoGEEs - 1, 2) > 0)
println("GEEs redrawn to resolve them from their neighbour ($resolve_pairs",
        interval_model === :s ? "; or the fixed point not converged" : "", "): $nredraw ",
        "($(round(nredraw/(ncand*max(Nₜₑₛₜ, 1)), digits = 2)) per tested GEE)")

wout && close(db)