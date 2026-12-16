module DHGen_IO
#############################################################################################

# DHGen_IO: Inputs & Outputs for DHG Generator

#############################################################################################
using StatsBase, Statistics, Distributions
#############################################################################################
# Input variables (change accordingly)
const Nᴰᴴᴳ::Int64 = 200    # Number of DHGs to generate
const Tₑ::Float64 = 2^5    # [s] Return period (Tₑ = 1/fᵐⁱⁿ)
const fₛ::Float64 = 2^3    # [Hz] Sampling frequency (fₛ = 1/dt)

# Input tuple 1: Main parameters
MainPars = (Nᴰᴴᴳ, Tₑ, fₛ)

#############################################################################################
# Flags (Choose accordingly)
fcase = true    # A calibration case (from CalibrationData.db)? If false, the custom case below
wout = true     # Write output (database + .Elev)?
fplot = false   # Display & Save plots (.png & .svg)?
fsane = false   # Perform sanity checks?
mpv = false     # Use most probable value curves? (default: false -> random sampling)
fscreen = false # A-priori energy screening (the DHGs_E99 set): keep a DHG only if also E̅ ≥ E̅₉₉ₜₕ?
                # (E̅ > 1, the JONSWAP energy, applies always)
fofpipe = true  # With wout, also write the .Elev files where ofpipe reads them (ofpipe_dir)?

# Input tuple 2: Flags
Flags = (fcase, wout, fplot, fsane, mpv, fscreen, fofpipe)

#############################################################################################
# Screening of a generated DHG. Its parameters are normalised by the equivalent JONSWAP of the
# case (spectral_parameters, as PostOFastCalibration does; until 2026-12-15 by a NewWave):
# E̅ = H₁/₃²/Hₛ², Hₛ the reference Hm0. A DHG is kept only if E̅ > 1, above the spectral energy
# of the equivalent JONSWAP (fixed in DHGenerator, methodology.md §5.13: the unscreened set), and
# if Sₘₐₓ ≤ Sₘₐₓˡⁱᵐ:
Sₘₐₓˡⁱᵐ = 0.5       # Largest maximum local envelope steepness Sₘₐₓ = κu [-] (absolute); a rule
                    # of thumb against breaking, not a guarantee (methodology.md §5.13, §5.15)
## The energy threshold E̅₉₉ₜₕ (fscreen) of a calibration case is that of the power law
## F̅ᵢ = aE̅₁ᵇ of this set of input wave trains in CalibrationData.db ("refogws_p1", "refogws",
## "dhg"; the 1st-pass reconstructions until the DHG set exists)
e99_source = "refogws_p1"

#############################################################################################
# Calibration case (fcase = true): the code of the case (js_case: LAE, LAF, LCF, LCG, LCH, LEG,
# LEH). Its reference sea state (Hm0, Tp, γ of the JONSWAP fitted to the linear elevation of the
# long runs), cut-off, energy threshold and the FOWT are read from CalibrationData.db
# (CalibrationData.jl); until 2026-12-15 they were hard-coded here (20-run medians, γ = 3.3).
calib_case = "LEH"

#############################################################################################
# Custom case (fcase = false): a sea state or FOWT outside the calibration data
Hₛⱼ, Tₚⱼ = 12.0, 16.0           # Nominal (for the label)
CustomCase = (
    label = "CC_Hs$(Int(div(Hₛⱼ,1)))_Tp$(Int(div(Tₚⱼ,1)))",   # Label of the folders
    Hₛ = 12.075, Tₚ = 16.0,                  # Reference sea state [m], [s]
    γ = exp(5.75-1.15*16.0/sqrt(12.075)),    # JONSWAP peakedness parameter
    fᶜᵘᵗ = 5/Tₚⱼ,                            # [Hz] Cut-off frequency
    d = 100.0,                               # water depth [m]
    T₀ₛ = 102.388, T₀ₚ = 26.253,             # FOWT eigenperiods (surge, pitch) [s]
    E̅₉₉ₜₕ = 0.0,                             # Energy threshold (fscreen; ≤ 1: none beyond E̅ > 1)
    code = "LIL")                            # Case code of ofpipe's ExtElev/ (fofpipe)

## Other parameters
const ρ, g::Float64 = 1025.0, 9.81  # Sea water density [kg/m³], Accel. of gravity [m/s²]

#############################################################################################
## Paths (Change accordingly if needed)
libpath = joinpath(pwd(),"library") # pwd() gives the location of the script
parent = joinpath(libpath,"DHGs","1_OC4Semi")    # Parent directory

"""
    case_paths(label)

The folders of the DHGs of the case `label` (e.g. `Hs5_Tp8`): `(parent, child, gchild1,
db_path)`, the parent, the case folder (`<label>[_MPV]`, figures), its `ExtElev/` (the `.Elev`
files for OpenFAST) and the database `DHG_<label>[_MPV].db`.
"""
function case_paths(label::AbstractString)
    sfx = mpv ? "_MPV" : ""
    child = joinpath(parent, label*sfx)
    return parent, child, joinpath(child,"ExtElev"), joinpath(parent,"DHG_"*label*sfx*".db")
end

## ofpipe (fofpipe): it reads the DHGs from <ofpipe_root>/<case code>/d<depth>m/<ofpipe_wt>/DHG_<n>.Elev
## (`ofpipe dhg <case code> --wt N --set DHGs|DHGs_E99`). Outside the repository: set for the machine.
ofpipe_root = joinpath(homedir(), "OpenFAST_Simulations", "ExtElev")
ofpipe_wt = "OC4Semi"     # ofpipe's name of the FOWT in ExtElev/ (Turbine.ext_name of ofpipe/config.py)

"""
    ofpipe_dir(code, d)

The folder ofpipe reads the DHGs of the case `code` (e.g. `LEG`) in depth `d` [m] from.
"""
ofpipe_dir(code::AbstractString, d::Real) = joinpath(ofpipe_root, code, "d$(Int(d))m", ofpipe_wt)

## The calibration data (CalibrationData.jl; FOWT 1, pass 1)
calib_db = joinpath(libpath, "SE", "TotStats", "1_OC4Semi", "CalibrationData", "P1", "CalibrationData.db")

#############################################################################################
# DHG Stochastic Framework: the DHG parameter model
## The model database, written by FitDHGModel.jl (FOWT 1, 1st-pass GEEs): the
## conditional models A̅ | t̅ᶜ_d, T̅_d | A̅, Ωₙ | T̅_d (or Ωₙ | (T̅_d, t̅ᶜ_d)), the marginals of t̅ᶜ_d,
## Δt̅ᶜ_d and the location of the dominant GEE (tcd_dom) and the most probable values (read_dhg_model). `model_variant`: the folder of the
## variant (`direct` or `binned`, methodology.md §5.12). Until 2026-12-15 their coefficients,
## fitted ranges, MPVs and marginals were hard-coded here, copied by hand from the log of DHGModel.jl.
model_variant = "direct"
model_db = joinpath(libpath, "SE", "TotStats", "1_OC4Semi", "FitDHGModel", "P1", model_variant, "DHGModel.db")

## (Until 2026-12-15 also the location of the dominant GEE, t̅ᵈᵒᵐᵣ_Fit = Normal(−0.089, 0.162), of
## the first CleanDatasets.jl; now tcd_dom of DHGModel.db, methodology.md §5.14)
end
