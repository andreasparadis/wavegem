module DHGen_IO
#############################################################################################

# DHGen_IO: Inputs & Outputs for DHG Generator

#############################################################################################
using StatsBase, Statistics, Distributions
#############################################################################################
# Input variables (change accordingly)
const Nᴰᴴᴳ::Int64 = 100    # Number of DHGs to generate
const Tₑ::Float64 = 2^5    # [s] Return period (Tₑ = 1/fᵐⁱⁿ)
const fₛ::Float64 = 2^3    # [Hz] Sampling frequency (fₛ = 1/dt)
const case_no::Int64 = 1   # Training case to validate (1,2,3,4,5,6,7)
Δf::Float64 = 2^(-1)       # [Hz] Frequency range (Δf = fᶜᵘᵗ-fᵐⁱⁿ)
fᵐⁱⁿ = 1/Tₑ                # Lower frequency bound

# Input tuple 1: Main parameters
MainPars = (Nᴰᴴᴳ, Tₑ, fₛ)

#############################################################################################
# Flags (Choose accordingly)
fcase = false    # Validation of training case? (If false, go to line 58 to redefine parameters)
wout = true     # Write output (database + .Elev)?
fplot = false   # Display & Save plots (.png & .svg)?
fsane = false   # Perform sanity checks?
mpv = false     # Use most probable value curves? (default: false -> random sampling)

# Input tuple 2: Flags
Flags = (fcase, wout, fplot, fsane, mpv)

#############################################################################################
# Training datasets - DeepCwind / OC4 Semi-sub FOWT !! DO NOT CHANGE !!
## Nominal JONSWAP parameters for case 1,2,3,4,5,6,7 (labels for case_id)
cases = ([5.0 8.0], [6.0 8.0], [6.0 10.0], [7.0 10.0], [8.0 10.0], [7.0 12.0], [8.0 12.0])  
## Actual Hₛ, Tₚ for case 1,2,3,4,5,6,7 (20-run medians)
actual = ([4.6285 7.992], [5.3375 7.93], [5.767 10.0575], [6.616 9.929], [7.438 9.966], [6.811 11.941], [7.732 11.787]) 
## 99th case threshold of line tension from exponential fit of long simulations
case_F₉₉ₜₕ =  (1.021e3, 1.145e3, 9.481e2, 1.057e3, 1.170e3, 1.084e3, 1.226e3) 
## Normalised spectral energy 99th threshold based on power law regressions
case_E̅₉₉ₜₕ = (1.565, 1.406, 1.594, 1.487, 1.333, 1.267, 1.243)

## Other parameters
const ρ, g::Float64 = 1025.0, 9.81  # Sea water density [kg/m³], Accel. of gravity [m/s²]
γ = 3.3                      # JONSWAP peakedness parameter
T₀ₛ, T₀ₚ = 102.388, 26.253   # FOWT eigenperiods (surge, pitch)
Fᵢʳᵉᶠ = 611.389              # Initial fairlead tension [kN]
d = 100.0                    # water depth [m]

#############################################################################################
## Assignments
Hₛⱼ, Tₚⱼ = cases[case_no]   
Hₛ, Tₚ = actual[case_no]
F₉₉ₜₕ = case_F₉₉ₜₕ[case_no]
E̅₉₉ₜₕ = case_E̅₉₉ₜₕ[case_no]

F̅ⁱ₉₉ₜₕ = F₉₉ₜₕ/Fᵢʳᵉᶠ.-1   # Normalised 99th threshold of sea-state case
case_id = "Hs$(Int(div(Hₛⱼ,1)))_Tp$(Int(div(Tₚⱼ,1)))"   # Label for the directory names

### -------- Custom Case ------- ###
## Redefine parameters if case not in the training dataset or different FOWT
if !fcase
    d = 100.0                    # water depth [m]
    Hₛⱼ, Tₚⱼ = 12.0, 16.0        # Nominal
    Hₛ, Tₚ = 12.075, 16.0         # Actual
    γ = exp(5.75-1.15*Tₚ/sqrt(Hₛ))  # JONSWAP peakedness parameter
    Δf = 5/Tₚⱼ - fᵐⁱⁿ            # [Hz] Frequency range (Δf = fᶜᵘᵗ-fᵐⁱⁿ)
    T₀ₛ, T₀ₚ = 102.388, 26.253   # FOWT eigenperiods (surge, pitch)
    Fᵢʳᵉᶠ = 611.389              # Initial fairlead tension [kN]
    F̅ⁱ₉₉ₜₕ = 1.000               # Normalised tension 99th threshold (if unknown set = 1.0)
    E̅₉₉ₜₕ = 0.0                  # Normalised spectral energy 99th threshold (if unknown set = 1.5) 
    case_id = "CC_Hs$(Int(div(Hₛⱼ,1)))_Tp$(Int(div(Tₚⱼ,1)))"   # Label 
    println("Custom Case: Hₛ=$(Hₛ), Tₚ=$(Tₚ)")
end
### ---------------------------- ###

#############################################################################################
# Return input variables to main script (DHGenerator)
fᶜᵘᵗ = fᵐⁱⁿ + Δf  # Cut-off frequency

# Input tuple 3: Sea-state parameters
SeaStatePars = (Hₛ, Tₚ, γ, fᶜᵘᵗ, fᵐⁱⁿ, d, g, ρ) 
# Input tuple 4: Structural parameters
StructPars = (T₀ₛ, T₀ₚ, Fᵢʳᵉᶠ, F̅ⁱ₉₉ₜₕ, E̅₉₉ₜₕ) 

#############################################################################################
## Paths (Change accordingly if needed)
libpath = joinpath(pwd(),"library") # pwd() gives the location of the script 
parent = joinpath(libpath,"DHGs","1_OC4Semi")    # Parent directory
child = joinpath(parent, case_id)
db_path = joinpath(parent,"DHG_"*case_id*".db") # Path to the SQLite database
if mpv
    child = joinpath(parent, case_id*"_MPV")
    db_path = joinpath(parent,"DHG_"*case_id*"_MPV.db")
end
gchild1 = joinpath(child,"ExtElev") # Directory of .Elev files for OpenFAST

# Input tuple 5: Paths
Paths = (parent, child, gchild1, db_path)

#############################################################################################
# DHG Stochastic Framework: Methodological variables (do not change)
## Input tuple 6: MPVs (Most Probable Values)
mpvPars = (20.056, 6.253, -0.124, 0.766, 0.281) # ΔT̅ₑᵥ_mpv, N̅_mpv, t̅ᶜᵣ_mpv, A̅_mpv, T̅_mpv

## Fitted distributions
Δtᶜᵣₛ_Fit = Weibull(1.472, 0.352)
Δtᶜᵣ_shift = 4/(fᶜᵘᵗ*T₀ₚ)  # (4Tᶜᵘᵗ/T₀ₚ)
Δtᶜᵣ_Fit = LocationScale(Δtᶜᵣ_shift, 1.0, Δtᶜᵣₛ_Fit) 
A̅_Fit = Weibull(2.595, 0.545) 
T̅ᵣ_Fit = InverseGaussian(0.25, 1.585)   
Ωₙ_Fit = Gamma(73.951, 0.014)
ϕₙ_Fit = Uniform(-3.14, 3.14)
t̅ᶜᵣ_Fit = LocationScale(0.181, 2.66, TDist(11.446))
t̅ᵈᵒᵐᵣ_Fit = Normal(-0.089, 0.162)

## Input tuple 7: Fitted distributions
FitDists = (Δtᶜᵣ_Fit, A̅_Fit, T̅ᵣ_Fit, Ωₙ_Fit, ϕₙ_Fit, t̅ᶜᵣ_Fit, t̅ᵈᵒᵐᵣ_Fit)

## Modelling of JPDs: Interpolating functions
### P(A̅|t̅ᶜᵣ)
#### κ(t̅ᶜᵣ) = Gaussian + Fourier
Gₖ = (-0.035301, 2.358174, 0.249078, 2.876221)          # (sₜₖ, K, Tₖ, sₖ) : Gaussian
Kₖ = (0.013290, 0.095673, 0.093429, 0.068357, 0.065671) # (K₀ᶠ, K₁ᶠ, K₂ᶠ, K₃ᶠ, K₄ᶠ)
ωₖ = (4.545188, 1.010042, 10.60544, 7.070293)           # (ω₁ᶠᵏ, ω₂ᶠᵏ, ω₃ᶠᵏ, ω₄ᶠᵏ)
ϕₖ = (2.259187, 0.88333, -2.833046, 2.00856)            # (ϕ₁ᶠᵏ, ϕ₂ᶠᵏ, ϕ₃ᶠᵏ, ϕ₄ᶠᵏ)
Fₖ = (Kₖ, ωₖ, ϕₖ)
#### λ(t̅ᶜᵣ) = Gaussian + Fourier
Gₗ = (-0.110024, 0.3397, 0.44834, 0.48287)              # (sₜₗ, Λ, Tₗ, sₗ) : Gaussian
Λₗ = (0.003048, 0.027992, 0.014299, 0.01424, 0.013545)  # (Λ₀ᶠ, Λ₁ᶠ, Λ₂ᶠ, Λ₃ᶠ, Λ₄ᶠ)
ωₗ = (1.515063, 2.020084, 2.525105, 1.010042)           # (ω₁ᶠˡ, ω₂ᶠˡ, ω₃ᶠˡ, ω₄ᶠˡ)
ϕₗ = (0.36958, 2.136794, 2.758452, -1.141837)           # (ϕ₁ᶠˡ, ϕ₂ᶠˡ, ϕ₃ᶠˡ, ϕ₄ᶠˡ)
Fₗ = (Λₗ, ωₗ, ϕₗ)   

### P(T̅ᵣ|A̅)
μ_coefs = (0.189827, 0.260667, -0.444704, 0.318665)
σ_coefs = (0.441772, 4.455963, -5.379526, 3.608241)

### P(Ωₙ|A̅)
κ_coefs = (55.826999, -144.677758, 1650.284418, -2512.648189)
θ_coefs = (0.03181, -0.12589, 0.221116, -0.093659)

# Input tuple 8: P(A̅|t̅ᶜᵣ)
Atᶜᵣ = (Gₖ, Fₖ, Gₗ, Fₗ)
# Input tuple 9: P(T̅ᵣ|A̅)
TᵣA = (μ_coefs, σ_coefs)
# Input tuple 10: P(Ωₙ|A̅)
ΩₙA = (κ_coefs, θ_coefs)
end