module WAVEGEM
# ------------------- "Frontend" of the WAVEGEM post-processing suite" -------------------- #
# --------------------- Created by Andreas Paradeisiotis, 24/11/2023 ---------------------- #
# Settings shared by the scripts: constants and choices only, nothing that depends on the
# case or run (docs/plan.md, phase 3, item 0, step R1). What depends on the case comes from
# `case(Hₛ, Tₚ; run_id)` (func/case_setup.jl): batch scripts call it once per case; the
# single-run scripts include SingleRun.jl, which holds the selected case and run.

# Include Files Containing Necessary Functions
include("func/directories.jl")
include("func/calc_globals.jl")
include("func/jonswap.jl")
include("func/case_setup.jl")

#############################################################################################
# Declaration of Global Variables
fₛ, Tₑ::Float64 = 2^3, 2^5           # Sampling frequency and return period
# fₛ, Tₑ::Float64 = 10, 25           # Sampling frequency and return period (old simulations)
# Welch segment length [samples] for the PSDs of the sea states and decomposed components
# (BatchDecomposition: Tp, E, γ fit; BatchPostOFast: reference JONSWAP): 4096 = 512 s,
# df = 1/512 Hz. Both scripts used to compute it (10·fₛ·Tₑ and 15·fₛ·Tₑ, both 4096 here)
welch_nseg::Int = nextpow(2, 10*fₛ*Tₑ)
const ρ, g::Float64 = 1025.0, 9.81  # Sea water density [kg/m³], Accel. of gravity [m/s²]
γ₀::Float64 = 3.3                   # Nominal JONSWAP peakedness of the calibration cases
## For path definition
whichFOWT::Int8 = 1   # 1: OC4 semi-sub, 2: Mikes, 3: NREL OC4 semi-sub, 4: IEA Semi-sub
phi_id::Int8 = 0      # Phase shift for decomposition: 0, 1, 2 , 3 == rand(), +π/2, +π, +3π/2
prb_id::Int8 = 4      # ID No of probe from OW3D simulations
pdir::String = "SE"   # Parent directory in library folder ("SE", "WM", "rand_seas" etc.)

# Flags
flong = true    # Long simulation? Set true or false
fcoff = false    # Fixed cut-off frequency fcut = 1/Tₑ + 1/2? False means fcut = 5/Tₚ
fgamma = true  # γ from the DNV formula (always for d = 200 m)? False means γ₀
# Run group (docs/plan.md 4f): "" = the folders at the depth level (calibration chain),
# "validation" = <case>/<d>/validation/ (needs fcoff = false, fgamma = true). The OW3D output
# is read from the depth level in every group.
group = "validation"

#############################################################################################
## --------------------------------- FOWT models -----------------------------------------##
FOWTs = ("1_OC4Semi","2_Mikes","3_OC4Semi_OG","4_IEA_UMaineSemi")
FOWT_depths = (100.0, 100.0, 200.0, 200.0)   # [m] Water depth of each FOWT's cases
# [m] OW3D domain length of each depth's runs (RUN_INFO): 2000 m at d100m, 2500 m at d200m.
# Sets tstart = Ldom/2/υ⁻ of the decomposition record (decomp_lims)
domain_lengths = Dict(100.0 => 2000.0, 200.0 => 2500.0)
# Natural periods [s]: T₀ₛ (surge), T₀ₕ (heave), T₀ₚ (pitch)
FOWT_periods = ([102.388, 17.354, 26.253],
                [93.080, 17.065, 26.944],
                [112.191, 17.369, 26.127],
                [133.803, 20.673, 28.323])
Fᵢʳᵉᶠ = (611.389, NaN, 1108.576, 2417.5748)  # [kN] Initial (reference) fairlead tension

d::Float64 = FOWT_depths[whichFOWT]   # [m] Water depth
Ldom::Float64 = domain_lengths[d]     # [m] Domain length of the OW3D runs at this depth
FOWT = copy(FOWT_periods[whichFOWT])  # T₀ₛ, T₀ₕ, T₀ₚ of the selected FOWT
FOWT_mdl = FOWTs[whichFOWT]

## ----------------------------------- Cases ----------------------------------------------##
# Calibration cases (Hₛ [m], Tₚ [s]) of FOWT 1 at d = 100 m
cases = ([5.0 8.0], [6.0 8.0], [6.0 10.0], [7.0 10.0], [8.0 10.0], [7.0 12.0], [8.0 12.0])
# Validation pairs (Hₛ [m], Tₚ [s]) of each FOWT (plan.md R3, the validation chain), in the run
# group "validation" (ValidationData.jl, PostOFastValidation.jl). FOWT 1 on the 7 calibration
# cases is not a validation pair (it overlaps the calibration set); FOWT 2 has none.
validation_pairs = Dict(1 => ([6.0 12.0], [10.0 14.0], [12.0 16.0]),                # d100m: LEF, LGJ, LIL
                        3 => ([6.0 10.0], [6.0 12.0], [10.0 14.0], [12.0 16.0]),    # d200m: LCF, LEF, LGJ, LIL
                        4 => ([6.0 10.0], [6.0 12.0], [10.0 14.0], [12.0 16.0]))    # d200m: LCF, LEF, LGJ, LIL

#############################################################################################
# Settings passed to case_setup, and the case-dependent quantities of a case/run
SETTINGS = (g = g, ρ = ρ, Ldom = Ldom, d = d, fₛ = fₛ, Tₑ = Tₑ, γ₀ = γ₀, flong = flong,
            fcoff = fcoff, fgamma = fgamma, whichFOWT = whichFOWT, phi_id = phi_id,
            prb_id = prb_id, pdir = pdir, group = group)

"""
    case(Hₛ, Tₚ; run_id = 0)

`case_setup(Hₛ, Tₚ, SETTINGS; run_id)`: the case-dependent quantities (γ, fcut, Tᵢ, tₑ,
tstart, tend, case names, paths, …) of case (Hₛ, Tₚ) and run `run_id` with these settings.
"""
case(Hₛ, Tₚ; run_id = 0) = case_setup(Hₛ, Tₚ, SETTINGS; run_id = run_id)

#############################################################################################
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% MODULE-SPECIFIC INPUTS %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
## ------------------------------------- SeaState -----------------------------------------##
# Module flags: true or false
SSflags = (true, true)    # 1: Record run?, 2: Plot results?
Cr::Float64 = 0.625       # Courant number
Aid::Int8 = 0      # Amplitude coeffs - 0:ones(), 1:Normal, 2:Rayleigh, Other:abs(real(amp))
## ----------------------------------- Decomposition --------------------------------------##
# Module flags: true or false
Dflags = (true, true)    # 1: Record run?, 2: Plot results?
# Signal truncation: tstart, tend from case(…) (decomp_lims)
# Peak correlation
t_range = 20 # temporal range around peak [s]
NP = 5  # Number of peaks to process (== No of events)
DecSigs = ("eta0", "eta1", "eta2", "eta3") # Signal files for decomposition (~/Decomposition/)
## ----------------------------------------------------------------------------------------##
#############################################################################################
##------------------------------- Event Global Variables ----------------------------------##
CET::Int8 = 1  # Crit. event type = 1: MaxFair (fairlead tension), 2: MaxPitch, 3: MaxHeave (func/cet.jl)
## ----------------------------------------------------------------------------------------##

#############################################################################################

##--------------------------------------- Events ------------------------------------------##
# Module flags: true or false
Evflags = (false, false)    # 1: Record?, 2: Plot?
## ----------------------------------------------------------------------------------------##

##------------------------------------ PostOpenFast ---------------------------------------##
# Module flags: true or false
POFflags = (true,false)     # 1: Full simulation?, 2: Partial (event) simulation?
## ----------------------------------------------------------------------------------------##

##--------------------------------------- ERGEEs ------------------------------------------##
# Envelope peak detection
std_fac = 0 # MinPeakVal - std coeff (1.25: >η̅, 2: >Hₛ/2, 0: all)
# Runge-Kutta solution parameters
RK_ϵ = 1e-4        # Accuracy
RK_Nτ = Int(1e4)   # Max iterations
RK_dτ = 1e-1       # Step of fictitious time

"""
    ergees_inp(cs)

ERGEEs settings `(fcˡᵖ, std_fac, MinPeakDist, ϵ, Nτ, dτ, Tlb, Tub)` for the case `cs`
(from [`case`](@ref)): the envelope low-pass cut-off fcˡᵖ = fcut/2, the minimum peak distance
4Tᵢ, and the bounds of the GEE widths [0.1Tᵢ, Tₑ] depend on the case's cut-off.
"""
ergees_inp(cs) = (0.5*cs.fcut, std_fac, 4*cs.Tᵢ, RK_ϵ, RK_Nτ, RK_dτ, 0.1*cs.Tᵢ, 1*Tₑ)
## ----------------------------------------------------------------------------------------##

##---------------------------------------- ReEvent ----------------------------------------##
# The ReEvent module uses the event directory (evdir) specified in the ERGEEs module above.
ReEvflags = true    # Record?
Mprop::Int8 = 0     # Propagation method = 0:ReFoGWs, 1:DAM, 2:2AM, 3:a2AM
## ----------------------------------------------------------------------------------------##

##------------------------------------- Total statistics -----------------------------------##
# Statistics and models over all cases of a FOWT: TotStats/<FOWT>/<script>/, with P<fgee>
# where the passes are apart, figures in figures/ (func/directories.jl: totstats_dir, fig_dir).
# Both chains: e.g. TotStats/1_OC4Semi/PostOFastCalibration/, TotStats/3_OC4Semi_OG/PostOFastValidation/.
stats_path = joinpath(pwd(),"library","SE","TotStats")
## ----------------------------------------------------------------------------------------##

#############################################################################################
################################# END OF INPUTS #############################################
#############################################################################################
# Methods Definition
mutable struct Wave
    f::Float64
    T::Float64
    ω::Float64
    λ::Float64
    κ::Float64
    υᶜ::Float64
end

end
