# FUNCTIONS
function dispersion(T, d)
    # Linear dispersion relation ω² = g k tanh(k d), solved for k with Newton's method.
    # Returns the wavelength λ, the history of λ over the iterations, the final relative
    # change ϵ and the number of iterations i (same outputs as the earlier fixed-point version).
    # Newton converges monotonically from Eckart's initial guess for any T and d.
    g = 9.81
    ω = 2π / T

    # Infinite period (ω = 0): infinitely long wave
    if ω == 0
        return Inf, [Inf], 0.0, 0
    end

    # Eckart's approximation as initial guess
    k = ω^2 / g / sqrt(tanh(ω^2 * d / g))
    λ = [2π / k]

    ϵ = 1.0
    i = 0
    max_iter = 50
    while ϵ > 1e-12 && i < max_iter
        i += 1
        th = tanh(k * d)
        F = g * k * th - ω^2
        dF = g * th + g * k * d * (1 - th^2)
        k_next = k - F / dF
        ϵ = abs(k_next - k) / k
        k = k_next
        push!(λ, 2π / k)
    end

    return λ[end], λ, ϵ, i
end

function wave_qnts(T,d)
    f = 1/T
    ω = 2π/T
    λ₀ = g/(2*π) * T^2 # Deep water wavelength / Initial guess
    
    if d > λ₀/2
        λ = λ₀
        println("Deep water (T=$(round(T*100)/100) [s], λ=$(round(λ*100)/100) [m])")
    elseif d>λ₀/20 && d<=λ₀/2 
        λ,_ = dispersion(T,d)
        println("Intermediate water (T=$(round(T*100)/100) [s], λ=$(round(λ*100)/100) [m])")
    else
        λ,_ = dispersion(T,d)
        println("Shallow water (T=$(round(T*100)/100) [s], λ=$(round(λ*100)/100) [m])")
    end

    κ = 2π/λ
    υᶜ = ω/κ

    wave = Wave(f, T, ω, λ, κ, υᶜ)

    return wave
end

function one_side_asp(x,t)
    # FFT of time signal - Amplitude spectrum
    # x: vector of signal values
    # t: time vector
    L = length(x) # Length of the time signal
    T = (t[end]-t[1])/(L-1) # Sampling period of the signal
    fs = 1/T # Sampling frequency

    Nfft = nextpow(2,L)+1
    y = zeros(Float64,Nfft)
    y[1:L] = x[:]

    H = fft(real(y)) # FFT of the signal
    freq2 = fftfreq(Nfft,fs)  # frequency range
    P2 = abs.(H)/Nfft        # two sided spectrum
    ϕ₂ = angle.(H)

    # single sided spectrum 
    L1 = Int((Nfft-1)/2)
    f1 = range(0,fs/2,L1)
    f1 = collect(f1)
    df = (f1[end]-f1[1])/(L1-1)

    P1 = P2[1:L1]       # single sided spectrum 
    P1[2:end-1] = 2*P1[2:end-1] # f > 0 

    ϕ₁ = ϕ₂[1:L1]       

    return f1, P1, ϕ₁, df, T, Nfft, H
end

function jonswap(Hₛ,Tₚ,γ,Tᵢ,Tₑ,N)
    g::Float64 = 9.81
    S = zeros(Float64,N)

    if Tᵢ<=0
        print("\n -------------------- \n
        WARNING: The lowest wave period must be larger than 0.\n
        The value of Tᵢ was changed to Tᵢ=0.4 s\n")
        Tᵢ = Float64(Tᵢ)
        Tᵢ = 0.4
    end

    fₑ = 1/Tₑ;    ωᵢ = 2π/Tₑ
    fᵢ = 1/Tᵢ;    ωₑ = 2π/Tᵢ
    f = range(fₑ,fᵢ,N)
    ω = 2π*f

    ωₚ = 2π/Tₚ # Peak circular frequency
    fₚ = 1/Tₚ # Peak frequency
    υₚ = g/ωₚ # wave celerity at deep water

    α = ((Hₛ*ωₚ^2)/(2.227g))^2
    x̃ = (ωₚ/22)^-3
    U₁₉ = υₚ/1.14;  U₁₀ = U₁₉/1.026
    x = x̃*U₁₀^2/g
    # Moments
    m₀ = Hₛ^2/16 # m₀ = 0.31*α*g^2 / ωₚ^4
    m₋₁ = 5.655*ωₚ^-1 * m₀;     m₁ = 0.191*ωₚ * m₀
    m₂ = 0.043*ωₚ^2 * m₀;       m₃ = 0.013*ωₚ^3 * m₀

    T1 = 2π*m₀/m₁;  Tz = 2π*sqrt(m₀/m₂)

    A = α*g^2 / (2π)^4;     B = 5/4*fₚ^4

    for i ∈ 1:N
        if ω[i] < ωₚ
            σ = 0.07
            r = exp(-1/2*((f[i]-fₚ)/(σ * fₚ))^2)
        else
            σ = 0.09
            r = exp(-1/2*((f[i]-fₚ)/(σ * fₚ))^2)
        end

        S[i] = A/f[i]^5 * exp(-B/f[i]^4) * γ^r
    end

    return f,S
end

function fcsd_wg(fⱼ, Sⱼ, t, Aₒ, tᶜ, ξ)
    Nₛ = length(fⱼ)
    M = length(t)

    ωⱼ = 2π * fⱼ
    dfⱼ = abs(fⱼ[end]-fⱼ[1])/(Nₛ-1)
    η̂ = zeros(Float64,Nₛ)

    # Spectrum energy through integration == Variance m₀
    m₀ = sum(Sⱼ*dfⱼ)

    ηᶠʷᵍ = zeros(Float64,M)
    for n ∈ 1:Nₛ
        η̂[n] = Aₒ/m₀ * Sⱼ[n]*dfⱼ  
        for m ∈ 1:M
        ηᶠʷᵍ[m] = ηᶠʷᵍ[m] + η̂[n] * cos(-ωⱼ[n]*(t[m].- tᶜ) + ξ)
        end
    end

    return ηᶠʷᵍ
end

function EGE(t, a, tᶜ, T, n)
    g = a[n] * exp.(-((t.-tᶜ[n])/T[n]).^2)
    return g
end

function gauss_fun(t, a, tᶜ, T)
    N = length(tᶜ)
    G = sum(EGE(t, a, tᶜ, T, n) for n in 1:N)
    return G
end

function joint_pdf_hmap(x₁, x₂, fbin)
    # fbin: Bin flag = 0: sqrt, [1:∞]: Freedman-Diaconis rule
    n₁ = length(x₁)
    n₂ = length(x₂)

    x₁ᵘᵇ = maximum(x₁) 
    x₁ˡᵇ = minimum(x₁) 
    x₂ᵘᵇ = maximum(x₂) 
    x₂ˡᵇ = minimum(x₂) 

    if fbin == 0
        # Number of bins
        N₁ = Int(floor(sqrt(n₁))+1)
        N₂ = Int(floor(sqrt(n₂))+1)
    else 
        temp_sort = sort(x₁)
        if mod(n₁,2) == 0
            Q1 = median(temp_sort[1:Int(n₁/2)])
            Q3 = median(temp_sort[Int(n₁/2+1):end])
            IQR = Q3.-Q1
        else
            Q1 = median(temp_sort[1:Int((n₁-1)/2)])
            Q3 = median(temp_sort[Int((n₁+3)/2):end])
            IQR = Q3.-Q1
        end
        wᵇ = 2*IQR*n₁^(-1/3)
        N₁ = Int(floor((x₁ᵘᵇ-x₁ˡᵇ)/wᵇ)) + 1  

        temp_sort = sort(x₂)
        if mod(n₂,2) == 0
            Q1 = median(temp_sort[1:Int(n₂/2)])
            Q3 = median(temp_sort[Int(n₂/2+1):end])
            IQR = Q3.-Q1
        else
            Q1 = median(temp_sort[1:Int((n₂-1)/2)])
            Q3 = median(temp_sort[Int((n₂+3)/2):end])
            IQR = Q3.-Q1
        end
        wᵇ = 2*IQR*n₂^(-1/3)
        N₂ = Int(floor((x₂ᵘᵇ-x₂ˡᵇ)/wᵇ)) + 1 
    end

    x₁ᵇ = range(x₁ˡᵇ, x₁ᵘᵇ, length=N₁)
    x₂ᵇ = range(x₂ˡᵇ, x₂ᵘᵇ, length=N₂)

    hist = fit(Histogram, (x₁, x₂), (x₁ᵇ,x₂ᵇ), closed=:right)
    e₁ = hist.edges[1]
    e₂ = hist.edges[2]
    Wᴴ = hist.weights
    probabs = (Wᴴ / sum(Wᴴ))'
    hmap_x1x2 = contourf(e₁[1:end-1],e₂[1:end-1],probabs*100, color=:plasma, colorbar_title="P[%]",lw=0)

    return hmap_x1x2, probabs, e₁, e₂, Wᴴ
end

# Function to initialize an SQLite database and table for HyperGroups if they don't exist
function initialize_database(db_path::String)
    db = SQLite.DB(db_path)

    # Create the table if it doesn't exist
    SQLite.execute(db, """
    CREATE TABLE IF NOT EXISTS time_histories (
        run_name TEXT NOT NULL,
        amplitude REAL NOT NULL
    )
    """)

    close(db)
end

# Function to add a new time history as rows
function add_time_history(db_path::String, ηᴳ::Vector{Float64}, run_name::String)
    db = SQLite.DB(db_path)

    # Use a transaction for efficiency
    SQLite.transaction(db) do
        for η in ηᴳ
            SQLite.execute(db, """
            INSERT INTO time_histories (run_name, amplitude)
            VALUES (?, ?)
            """, [run_name, η])
        end
    end

    close(db)
end

function sanity_check_1(ηᴳ::Vector{Float64}, t::Vector{Float64}, Hₛⱼ::Float64, Tₚⱼ::Float64, Eⱼ::Float64, Steep_j::Float64, Nₛ₂::Int, d::Float64, g::Float64)
    # Sanity check 1: Energy of HyperGroup spectrum with equivalent JONSWAP spectrum
    fᴳ, Sₐᴳ, θᴳ, df = one_side_asp(ηᴳ, t)  # FFT of HyperGroup surface elevation
    Sᴳ = 0.5/df .* Sₐᴳ.^2              # Variance spectrum
    Eᴳ = sum(Sᴳ * df)                  # Spectral energy
    Hₛᴳ = 4 * std(ηᴳ)                  # Significant wave height of HyperGroup
    Tₚᴳ = 1 / fᴳ[argmax(Sᴳ)]            # Peak wave period of HyperGroup

    # Normalized quantities
    H̅ₛᴳ = Hₛᴳ / Hₛⱼ
    T̅ₚᴳ = Tₚᴳ / Tₚⱼ
    ϵₛₛᴳ = Hₛᴳ / Tₚᴳ^2 * 2π / g

    # Calculate κᴳ
    κᴳ = zeros(Float64, Nₛ₂)
    for i in 2:Nₛ₂
        wave_i = wave_qnts(1 / fᴳ[i], d)
        κᴳ[i] = wave_i.κ
    end
    Steep_G = sum(Sᴳ .* κᴳ)

    # Normalized energy and steepness
    E̅ᴳ = Eᴳ / Eⱼ
    S̅ᴳ = Steep_G / Steep_j

    # Return the computed statistics
    return H̅ₛᴳ, T̅ₚᴳ, ϵₛₛᴳ, E̅ᴳ, S̅ᴳ, fᴳ, Sᴳ
end

function write_stats(db_path::String, t::Vector{Float64}, Hₛⱼ::Float64, Tₚⱼ::Float64, Eⱼ::Float64, Steep_j::Float64, fⱼ::Vector{Float64}, Sⱼ::Vector{Float64}, fᶜᵘᵀ::Float64, Nₛ₂::Int)
    # Create or open the database
    db = SQLite.DB(db_path)

    # Create the stats table if it doesn't exist
    SQLite.execute(db, """
    CREATE TABLE IF NOT EXISTS stats (
        run_id INTEGER PRIMARY KEY AUTOINCREMENT,
        H̅ₛᴳ REAL,
        T̅ₚᴳ REAL,
        ϵₛₛᴳ REAL,
        E̅ᴳ REAL,
        S̅ᴳ REAL
    )
    """)

    # Initialize the plot
    # plt_HGS = plot(title="Spectral comparison - Hs=$Hₛⱼ, Tₚ=$Tₚⱼ", xlab=L"f [Hz]", ylab=L"S(f)~[m^2 s]", palette=[cb[11]; cb[4]; cb[8]], legend=:topright)

    # Query to count the number of distinct run_name values
    result = SQLite.DBInterface.execute(db, """
    SELECT COUNT(DISTINCT run_name) FROM time_histories
    """) |> first |> first
    println(result)
    # Extract the count from the result
    N = Int(result)

    # Initialize a list to store all spectra Sᴳ
    all_Sᴳ = Vector{Vector{Float64}}()

    # Initialize a variable to store the frequency vector fᴳ (same for all runs)
    fᴳ = Float64[]

    # Loop through each run
    for run_id in 1:N
        # Query the amplitude time history for the current run
        ηᴳ = SQLite.DBInterface.execute(db, """
        SELECT amplitude FROM time_histories WHERE run_name = ?
        ORDER BY rowid
        """, [string(run_id)]) |> (x -> [row[1] for row in x])

        # Call sanity_check_1 to perform calculations
        H̅ₛᴳ, T̅ₚᴳ, ϵₛₛᴳ, E̅ᴳ, S̅ᴳ, current_fᴳ, Sᴳ = sanity_check_1(ηᴳ, t, Hₛⱼ, Tₚⱼ, Eⱼ, Steep_j, Nₛ₂, d, g)

        # Store the frequency vector for the first run (same for all runs)
        if isempty(fᴳ)
            fᴳ = current_fᴳ
        end

        # Insert the calculated variables into the stats table
        SQLite.execute(db, """
        INSERT INTO stats (H̅ₛᴳ, T̅ₚᴳ, ϵₛₛᴳ, E̅ᴳ, S̅ᴳ)
        VALUES (?, ?, ?, ?, ?)
        """, [H̅ₛᴳ, T̅ₚᴳ, ϵₛₛᴳ, E̅ᴳ, S̅ᴳ])

        # Plot the spectrum for the current run
        plot!(plt_HGS, fᴳ, Sᴳ, lab=false, xlim=(0, fᶜᵘᵀ), lw=1, line=:dot, lc=:gray)

        # Store the current spectrum for later averaging
        push!(all_Sᴳ, Sᴳ)
    end

    # Calculate the mean spectrum (no interpolation needed)
    S_mean = mean(all_Sᴳ)
    # Plot the reference spectrum
    plot!(plt_HGS, fⱼ, Sⱼ, lab="JONSWAP: E=$(round(Eⱼ*1000)/1000), Steep=$(round(Steep_j*1000)/1000)", xlim=(0, fᶜᵘᵀ), lw=2)
    # Plot the mean spectrum in red
    plot!(plt_HGS, fᴳ, S_mean, lab="Mean DHG spectrum", lw=3)

    close(db)
    return plt_HGS
end

# Methods Definition
mutable struct Wave 
    f::Float64
    T::Float64
    ω::Float64
    λ::Float64
    κ::Float64
    υᶜ::Float64
end

#############################################################################################
#############################################################################################
# MAIN SCRIPT
using LinearAlgebra, DelimitedFiles, Plots, LaTeXStrings
using FFTW, DSP, StatsBase, Distributions
using SQLite, DataFrames
import ColorSchemes.darkrainbow

gr(fontfamily = "Computer Modern", titlefont = (11, "New Century Schoolbook Bold"))   
cb = darkrainbow

#############################################################################################
# Global Variables
## Input variables (change accordingly)
Hₛⱼ, Tₚⱼ, γ::Float64 = 7.0, 12.0, 3.3   # JONSWAP parameters
const T₀ₛ, T₀ₚ = 102.388, 26.253        # FOWT eigenperiods (surge, pitch)

## Methodological variables (do not change)
### Median values of normalised event duration and number of GEEs
const Δ̅Tₑᵥ⁵⁰, N̅⁵⁰ ::Float64 = 26.269, 7.421  
### Fitted distributions
Δtᶜᵣ_Fit = LogNormal(-0.666,0.414)  
Ω_Fit = LogNormal(0.078,0.088)
β̇_Fit = Normal(-50.005,9.945)
### Interpolating functions
#### P(A̅|t̅ᶜᵣ)
K, Tₖ, sₜₖ, sₖ = 2.7539110306787458, 0.3428662211092947, -0.15019989742854484, 2.6208583268843992
K₁ᶠ, K₂ᶠ = 0.13416639008714837, 0.09575141656181138
ω₁ᶠᵏ, ω₂ᶠᵏ = 3.6399909977645937, 2.599993569831853
ϕ₁ᶠᵏ, ϕ₂ᶠᵏ = 0.8949622946454264, 1.6237548653453386
Λ, Tₗ, sₜₗ, sₗ = 0.3512041803972425, 0.5556797376598914, -0.09108503172004574, 0.45199059020481575
Λ₁ᶠ, Λ₂ᶠ = 0.025915348437368244, 0.016777190386064372
ω₁ᶠˡ, ω₂ᶠˡ = 1.5599961418991115, 2.079994855865482
ϕ₁ᶠˡ, ϕ₂ᶠˡ = -6.556355894711729, -1.950396561242257
#### P(T̅ᵣ|A̅)
μ_poly = [-1.1105; -3.2350; 6.8349; -3.9622]
σ_poly = [0.8038; -1.6094; 2.4840; -1.3530]

## Standard variables
const ρ, g, d::Float64 = 1025.0, 9.81, 100.0  # Sea water density [kg/m³], Accel. of gravity [m/s²], depth [m]
const fₛ, Tₑ::Float64 = 2^3, 2^5    # Sampling frequency and return period
fᶜᵘᵗ = 1/Tₑ+1/2  # Cut-off frequency
Tᶜᵘᵗ = 1/fᶜᵘᵗ    # Cut-off period

# Flags (change accordingly)
fplot, wout, fstats = true, false, true  # Save plots (.png & .svg) , Write output info

## Paths (Change accordingly if needed)
case_id = "Hs$(Int(div(Hₛⱼ,1)))_Tp$(Int(div(Tₚⱼ,1)))"   # Label for the directory name
# libpath = joinpath(pwd()) # pwd() gives the location of the script. Use this if you don't have a "library folder"
libpath = joinpath(pwd(),"library") # pwd() gives the location of the script 
parent = joinpath(libpath,"HyperGroups")    # Parent directory
child = joinpath(parent, case_id)
gchild1 = joinpath(child,"ExtElev")
gchild2 = joinpath(child,"Stats")
# Path to the SQLite database
db_path = joinpath(libpath,"databases","DHG_"*case_id*".db")

#############################################################################################
### Make directories if they don't exist
if !isdir(parent)
    mkdir(parent)
    mkdir(child)
    mkdir(gchild1)
    mkdir(gchild2)
elseif !isdir(child)
    mkdir(child)
    mkdir(gchild1)
    mkdir(gchild2)
elseif !isdir(gchild1)
    mkdir(gchild1)
    mkdir(gchild2)
end

# Initialise variables
Ø = Array{Float64}(undef,0)
Øᵃⁿʸ = Array{Any}(undef,0)
plt_img_names = Array{String}(undef,0)
AllPlots = Øᵃⁿʸ[:]

#############################################################################################
# 1: Effective steepness
ϵₛₛ = Hₛⱼ/Tₚⱼ^2 * 2π/g 

# 2: Determine number of Gaussian Elementary Envelopes
ΔTₑᵥᴴ = nextpow(2,Δ̅Tₑᵥ⁵⁰*(ϵₛₛ*T₀ₛ)) / (ϵₛₛ*T₀ₛ)
NoGEEs = Int(floor(N̅⁵⁰ * ΔTₑᵥᴴ * ϵₛₛ) + 1)
if mod(NoGEEs,2) == 0
    NoGEEs -= 1
end

## Time vector (non-dimensional)
pow2 = log(nextpow(2,Δ̅Tₑᵥ⁵⁰*(ϵₛₛ*T₀ₛ)))/log(2) + 1 # Power of 2
ΔTₑᵥ = 2^pow2     # Event duration [s]
t̅ₑ = ΔTₑᵥ/T₀ₚ     # Normalised event duration

Nₜ::Int64 = 2^12    # No of time steps
t̅ = zeros(Float64,Nₜ)   # Initialise non-dimensional time vector
dt = t̅ₑ/(Nₜ-1)          # Time step
[t̅[i] = (i-1)*dt-t̅ₑ/2 for i ∈ 1:Nₜ] # Non-dimensional time vector
t = t̅*T₀ₚ   # Dimensional time vector

#############################################################################################
# Sampling of A,T and tᶜ parameters for NoGEEs number of GEEs
## Initialise variables
T̅ᵣ, A̅ = [Ø[:] for _ = 1:2]  

## 3: Define vector t̅ᶜᵣ of temporal locations
t̅ᶜᵣ = [rand(Δtᶜᵣ_Fit)]  # Random selection of first position
wΔ = rand(Δtᶜᵣ_Fit,NoGEEs-1)  # Random selection of intervals

for i ∈ 1:Int((NoGEEs-1)/2)
    Σₗ = t̅ᶜᵣ[1]-sum(wΔ[1:i])
    Σᵣ = t̅ᶜᵣ[1] + sum(wΔ[Int((NoGEEs-1)/2)+1:Int((NoGEEs-1)/2)+i])
    push!(t̅ᶜᵣ,Σₗ)
    push!(t̅ᶜᵣ,Σᵣ)
end

t̅ᶜᵣ = sort(t̅ᶜᵣ)
tᶜ = t̅ᶜᵣ.*T₀ₚ   # Dimensionalise based on given T₀ₚ

## 4: Conditional sampling for A̅ based on t̅ᶜᵣ values
for i ∈ 1:NoGEEs
    # Using interpolated Weibull parameters
    κ = K*exp(-((t̅ᶜᵣ[i]-sₜₖ)/Tₖ)^2) + sₖ + K₁ᶠ*cos(ω₁ᶠᵏ*t̅ᶜᵣ[i]-ϕ₁ᶠᵏ) + K₂ᶠ*cos(ω₁ᶠᵏ*t̅ᶜᵣ[i]-ϕ₂ᶠᵏ)
    λ = Λ*exp(-((t̅ᶜᵣ[i]-sₜₗ)/Tₗ)^2) + sₗ + Λ₁ᶠ*cos(ω₁ᶠˡ*t̅ᶜᵣ[i]-ϕ₁ᶠˡ) + Λ₂ᶠ*cos(ω₁ᶠˡ*t̅ᶜᵣ[i]-ϕ₂ᶠˡ)
    fitted_dist = Weibull(κ,λ)
    push!(A̅, rand(fitted_dist)) # Random A̅ value from Weibull(κ,λ)
end

A = A̅.*Hₛⱼ  # Dimensionalise based on given Hₛⱼ

## 5: Conditional sampling for T̅ᵣ based on A̅ values
for i ∈ 1:NoGEEs
    # Sampling from dataset by binning using interpolated LogNormal parameters
    μᴸᴺ = dot(μ_poly, [1; A̅[i]; A̅[i]^2; A̅[i]^3])
    σᴸᴺ = dot(σ_poly, [1; A̅[i]; A̅[i]^2; A̅[i]^3])
    # μᴸᴺ = μ_poly[1] + μ_poly[2]*A̅[i] + μ_poly[3]*A̅[i]^2 + μ_poly[4]*A̅[i]^3
    # σᴸᴺ = σ_poly[1] + σ_poly[2]*A̅[i] + σ_poly[3]*A̅[i]^2 + σ_poly[4]*A̅[i]^3
    fitted_dist = LogNormal(μᴸᴺ,σᴸᴺ)
    T̅ᵣⁱ = rand(fitted_dist)
    # Reject values less than the cut-off period
    while T̅ᵣⁱ < Tᶜᵘᵗ/T₀ₚ
        T̅ᵣⁱ = rand(fitted_dist)
    end
    push!(T̅ᵣ, T̅ᵣⁱ)
end

T = T̅ᵣ.*T₀ₚ # Dimensionalise based on given T₀ₚ

#############################################################################################
# Generation of DWE
# 6: Event-level parameters
Ω = rand(Ω_Fit) # Random sampling of omega
β̃ = rand(β̇_Fit)*t̅ᶜᵣ # Random sampling of β

# 7: Synthesis of DWE
## Initialise variables
Nₛ₂ = Int(nextpow(2,Nₜ)/2)
TOT = zeros(ComplexF64, Nₜ)  # Total surface elevation

## Initialise plots
plt_gn = plot(title="Gaussian Elementary  Envelopes (GEEs)", xlab="t [s]", ylab="A [m]", palette=:darkrainbow)
pltFWG = plot(title="Focused Wave Groups", xlab="t [s]", ylab="η [m]", palette=:darkrainbow)
pltSPEC = plot(title="Amplitude Spectra", xlab="f [Hz]", ylab="A [m]", palette=:darkrainbow)

for n ∈ 1:NoGEEs
    ωₚ = 2π/Tₚⱼ                                # Peak wave frequency [rad/s]
    gₙ = A[n] * exp.(-((t.-tᶜ[n])/T[n]).^2)    # Elementary Gaussian Envelope
    ηᶜ = exp.(-1im * Ω*ωₚ * t)                 # Carrier signal
    ηᵍₙ = real(gₙ.*ηᶜ)                         # Amplitude modulated signal
    FR, MAG, ang, df,_ = one_side_asp(ηᵍₙ,t)   # FFT: Amplitude spectrum & phase
    Sᵥ = 0.5/df .* MAG.^2                      # Variance spectrum
    ηₙ = fcsd_wg(FR, Sᵥ, t, A[n], tᶜ[n], β̃[n]) # Focuse Wave Group

    # Zero small values left & right of FWG to avoid issues with OpenFast
    for i ∈ 1:Nₜ
        if abs(ηₙ[i]) < 1e-6
            ηₙ[i] = 0
        end
    end

    TOT[:] = TOT[:] .+ real.(ηₙ)

    plot!(plt_gn, t, gₙ, lab = "g$(n)", lw=2, legend=:outerbottom, legendcolumns=min(NoGEEs,8))
    plot!(pltFWG, t, real(ηₙ), lab = "η$(n)", lw=2, legend=:outerbottom, legendcolumns=min(NoGEEs,8))
    plot!(pltSPEC, FR, MAG, lab = "g$(n)", lw=2, xlim=(0,fᶜᵘᵗ), legend=:outerbottom, legendcolumns=min(NoGEEs,8))                     
end

push!(AllPlots,plt_gn);    push!(plt_img_names,"GEEs")
push!(AllPlots,pltFWG);    push!(plt_img_names,"GFWGs")
push!(AllPlots,pltSPEC);   push!(plt_img_names,"Gspectra")

ηᴳ = real(TOT)  # HyperGroup surface elevation
plt_etaG = plot(t, ηᴳ, xlab="t [s]", ylab="η [m]", lw=2, lab="HyperGroup")
push!(AllPlots,plt_etaG);    push!(plt_img_names,"HyperGroup")

G = gauss_fun(t, A, tᶜ, T)  # Gaussian envelope
plt_Genv = plot(t, G, xlab = "t [s]", ylab = "[m]", lab = "G(t)", lw=2)
plot!(plt_Genv,tᶜ, A, seriestype=:scatter, ms=2, mc=:red, lab = "Peaks")
push!(AllPlots,plt_Genv);    push!(plt_img_names,"GaussEnv")

#############################################################################################
# SANITY CHECKS (not necessary for the implementation)
# Sanity check 1: Energy of HyperGroup spectrum with equivalent JONSWAP spectrum
## Equivalent JONSWAP spectrum
fⱼ,Sⱼ = jonswap(Hₛⱼ,Tₚⱼ,γ,1/8,t[end],Nₛ₂)
# fⱼ,Sⱼ = jonswap(Hₛᴳ,Tₚⱼ,γ,Tᶜᵘᵗ,Tₑ,Nₛ₂)  
dfⱼ = fⱼ[2]-fⱼ[1]
Eⱼ = sum(Sⱼ*dfⱼ)
# Eⱼ = Hₛᴳ^2 / 16 # Spectral energy
# Eⱼ = Hₛⱼ^2 / 16 # Spectral energy

κⱼ = zeros(Float64,Nₛ₂)
for i ∈ 2:Nₛ₂
    wave_i = wave_qnts(1/fⱼ[i],d)
    κⱼ[i] = wave_i.κ
end
Steep_j = sum(Sⱼ.*κⱼ)   # /sum(Sⱼ)

plt_HGS = plot(title="Spectral comparison - "*L"H_s"*"=$(Hₛⱼ) m, "*L"T_p"*"=$(Tₚⱼ) s", xlab = L"f [Hz]", ylab = L"S(f)~[m^2 s]", palette=[cb[11];cb[8];cb[4]])
if fstats
    plt_HGS = write_stats(db_path, t, Hₛⱼ, Tₚⱼ, Eⱼ, Steep_j, collect(fⱼ), Sⱼ, fᶜᵘᵗ, Nₛ₂)
else
    H̅ₛᴳ, T̅ₚᴳ, ϵₛₛᴳ, E̅ᴳ, S̅ᴳ, fᴳ, Sᴳ = sanity_check_1(ηᴳ, t, Hₛⱼ, Tₚⱼ, Eⱼ, Steep_j, Nₛ₂, d, g)

    plot!(plt_HGS, fᴳ, Sᴳ, lab = L"S_G:~H_s="*"$(round(H̅ₛᴳ*1000)/1000) , E=$(round(E̅ᴳ*1000)/1000) , Steep=$(round(S̅ᴳ*1000)/1000)", xlim=(0, fᶜᵘᵗ), lw=2)
    plot!(plt_HGS, fⱼ, Sⱼ, lab = "JONSWAP", xlim=(0, fᶜᵘᵗ), lw=2, ls=:dash)
end
push!(AllPlots,plt_HGS);    push!(plt_img_names,"HG_spectrum")

# Sanity check 2: Interpolating functions of A̅ Weibull distributions
t̅ᶜₑ_Fit = Normal(0.014, 0.311)  # temporal locations normalised with event duration (do not change)
samp_rand = rand(t̅ᶜₑ_Fit,2^15)
t_samp = samp_rand*t̅ₑ
A_samp, κ_val, λ_val = Ø[:], Ø[:], Ø[:]
for i ∈ 1:2^15
    κ = K*exp(-((t_samp[i]-sₜₖ)/Tₖ)^2) + sₖ + K₁ᶠ*cos(ω₁ᶠᵏ*t_samp[i]-ϕ₁ᶠᵏ) + K₂ᶠ*cos(ω₁ᶠᵏ*t_samp[i]-ϕ₂ᶠᵏ)
    λ = Λ*exp(-((t_samp[i]-sₜₗ)/Tₗ)^2) + sₗ + Λ₁ᶠ*cos(ω₁ᶠˡ*t_samp[i]-ϕ₁ᶠˡ) + Λ₂ᶠ*cos(ω₁ᶠˡ*t_samp[i]-ϕ₂ᶠˡ)
    fitted_dist = Weibull(κ,λ)
    push!(A_samp, rand(fitted_dist))
    push!(κ_val,κ) 
    push!(λ_val,λ)
end

plt_kw = plot(title="A̅ Distributions: Weibull shape parameter", xlab=L"\overline{t}_d", ylab=L"\kappa", palette=[cb[11]])
plot!(plt_kw, t_samp, κ_val, seriestype=:scatter, lab=L"\kappa (\overline{t}_d)", lw=2)
push!(AllPlots,plt_kw);    push!(plt_img_names,"k_Weib_interp")

plt_λw = plot(title="A̅ Distributions: Weibull scale parameter", xlab=L"\overline{t}_d", ylab=L"\lambda", palette=[cb[11]])
plot!(plt_λw, t_samp, λ_val, seriestype=:scatter, lab=L"\lambda (\overline{t}_d)", lw=2)
push!(AllPlots,plt_λw);    push!(plt_img_names,"lambda_Weib_interp")

# Check that samples make sense relative to the joint probability distribution
hmap_smooth1,_ = joint_pdf_hmap(t_samp, A_samp, 1)
plot!(hmap_smooth1, xlab = L"\overline{t}_d", ylab = L"\overline{A}", title=L"\mathrm{Smoothed}~-~P(\overline{t}_d,\overline{A})", xlim=(-t̅ₑ,t̅ₑ), ylim=(0,1))
plot!(hmap_smooth1, t̅ᶜᵣ, A̅, seriestype=:scatter, lab="Sampled", color=:green)
push!(AllPlots,hmap_smooth1);    push!(plt_img_names,"hmap_tdA_smooth")

# Sanity check 3: Interpolating functions of T̅ᵣ LogNormal distributions
A̅_Fit = Weibull(2.395, 0.508) # A̅ distribution (do not change)
T_samp, A_samp, μ_val, σ_val = Ø[:], Ø[:], Ø[:], Ø[:]
for i ∈ 1:2^15
    A = rand(A̅_Fit)
    μᴸᴺ = dot(μ_poly, [1; A; A^2; A^3])
    σᴸᴺ = dot(σ_poly, [1; A; A^2; A^3])
    # Ensure σ ≥ 0 for LogNormal distribution
    while σᴸᴺ < 0
        A = rand(A̅_Fit)
        μᴸᴺ = dot(μ_poly, [1; A; A^2; A^3])
        σᴸᴺ = dot(σ_poly, [1; A; A^2; A^3])
    end
    fitted_dist = LogNormal(μᴸᴺ,σᴸᴺ)
    push!(A_samp, A)
    push!(T_samp, rand(fitted_dist))
    push!(μ_val,μᴸᴺ) 
    push!(σ_val,σᴸᴺ)
end

plt_μLN = plot(title=L"\mathbf{\overline{T}_d}"*"Distributions: LogNormal shape parameter", xlab=L"\overline{A}", ylab=L"\mu", palette=[cb[11]])
plot!(plt_μLN, A_samp, μ_val, seriestype=:scatter, lw=2, lab=L"\mu (\overline{A})"*"=$(μ_poly[4])"*L"~x^3"*"+$(μ_poly[3])"*L"~x^2"*"$(μ_poly[2])"*L"~x"*"$(μ_poly[1])")
push!(AllPlots,plt_μLN);    push!(plt_img_names,"mu_Td_poly")

plt_σLN = plot(title=L"\mathbf{\overline{T}_d}"*"Distributions: LogNormal scale parameter", xlab=L"\overline{A}", ylab=L"\sigma", palette=[cb[11]])
plot!(plt_σLN, A_samp, σ_val, lw=2, seriestype=:scatter, lab=L"\sigma (\overline{A})"*"=$(σ_poly[4])"*L"~x^3"*"+$(σ_poly[3])"*L"~x^2"*"$(σ_poly[2])"*L"~x"*"+$(σ_poly[1])")
push!(AllPlots,plt_σLN);    push!(plt_img_names,"sigma_Td_poly")

# Check that samples make sense relative to the joint probability distribution
hmap_smooth2,_ = joint_pdf_hmap(A_samp, T_samp, 1)
plot!(hmap_smooth2, xlab = L"\overline{A}", ylab = L"\overline{T}_d", title=L"\mathrm{Smoothed}~-~P(\overline{A},\overline{T}_d)", xlim=(0,1), ylim=(0,0.6))
plot!(hmap_smooth2, A̅, T̅ᵣ, seriestype=:scatter, lab="Sampled", color=:green)
push!(AllPlots,hmap_smooth2);    push!(plt_img_names,"hmap_ATd_smooth")

#############################################################################################
# PLOTS
for i ∈ 1:length(AllPlots)
    display(AllPlots[i])
end

if fplot
    for i ∈ 1:length(AllPlots)  
        savefig(AllPlots[i],joinpath(child,"$(plt_img_names[i]).png"))
        savefig(AllPlots[i],joinpath(child,"$(plt_img_names[i]).svg"))
    end
end

#############################################################################################
# WRITE OUTPUT
if wout
    # List all files in the directory
    files_ExtElev = readdir(gchild1)
    # Filter files that start with "DWE_" and count them
    HG_fcount = count(file -> startswith(file, "HG_"), files_ExtElev)
    # Write the HyperGroup file
    fid = joinpath(gchild1,"HG_$(HG_fcount+1).Elev")
    open(fid, "w")
    writedlm(fid, [t.+t[end] ηᴳ], '\t')

    fid = joinpath(gchild2,"HG_$(HG_fcount+1)_parameters")
    head = ["t̅ᶜᵣ [-]" "T̅ᵣ [-]" "A̅ [-]" "β̃ [rad]" "" ""]
    head2 = ["Ω" "T̅ₚᴳ" "H̅ₛᴳ" "Eᴳ" "ϵₛₛᴳ" "ΔTₑᵥᴳ"]
    row = round.([t̅ᶜᵣ T̅ᵣ A̅ β̃]*1e3)./1e3
    ∅ₛ = ["" for _ ∈ 1:NoGEEs]
    empty_row = ["" for _ in 1:6]
    row = [row ∅ₛ ∅ₛ]
    row2 = round.([Ω T̅ₚᴳ H̅ₛᴳ E̅ᴳ ϵₛₛᴳ ΔTₑᵥᴴ]*1e3)./1e3
    open(fid, "w")
    writedlm(fid, [head; row; reshape(empty_row,1,:); head2; row2], '\t')

    # Initialize the database and table (only needed once per case)
    initialize_database(db_path)
    # Generate a unique run_name for this run (e.g., sequential integer)
    db = SQLite.DB(db_path)
    run_count = SQLite.DBInterface.execute(db, """
    SELECT COUNT(DISTINCT run_name) FROM time_histories
    """) |> first |> first
    run_name = string(run_count + 1)  # "1", "2", "3", etc.
    close(db)
    # Add the time history as rows
    add_time_history(db_path, ηᴳ, run_name)

    println("Time history added to the database as rows for run: $run_name")
end
