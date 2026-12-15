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
# DHG Stochastic Framework: the DHG parameter model
## Input tuple 6: the model database, written by FitDHGModel.jl (FOWT 1, 1st-pass GEEs): the
## conditional models A̅ | t̅ᶜ_d, T̅_d | A̅, Ωₙ | T̅_d (or Ωₙ | (T̅_d, t̅ᶜ_d)), the marginals of t̅ᶜ_d
## and Δt̅ᶜ_d and the most probable values (read_dhg_model). `model_variant`: the folder of the
## variant (`direct` or `binned`, methodology.md §5.12). Until 2026-12-15 their coefficients,
## fitted ranges, MPVs and marginals were hard-coded here, copied by hand from the log of DHGModel.jl.
model_variant = "direct"
model_db = joinpath(libpath, "SE", "TotStats", "1_OC4Semi", "FitDHGModel", "P1", model_variant, "DHGModel.db")

## Input tuple 7: the position of the dominant GEE, t̅ᶜ_d of the central GEE (not in the database:
## no stage fits it now; value of the earlier model)
t̅ᵈᵒᵐᵣ_Fit = Normal(-0.089, 0.162)
end