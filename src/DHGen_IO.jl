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
wout = true    # Write output (database + .Elev)?
fplot = false   # Display & Save plots (.png & .svg)?
fsane = false   # Perform sanity checks?
mpv = false     # Use most probable value curves? (default: false -> random sampling)
fscreen = false # A-priori energy screening (the DHGs_E99 set): keep a DHG only if also E̅ ≥ E̅₉₉ₜₕ?
                # (E̅ > 1, the JONSWAP energy, applies always)
fofpipe = true  # With wout, also write the .Elev files where ofpipe reads them (ofpipe_dir)?

# Input tuple 2: Flags
Flags = (wout, fplot, fsane, mpv, fscreen, fofpipe)

#############################################################################################
# Screening of a generated DHG. Its parameters are normalised by the equivalent JONSWAP of the
# case (spectral_parameters, as PostOFastCalibration does; until 2026-12-15 by a NewWave):
# E̅ = H₁/₃²/Hₛ², Hₛ the reference Hm0. A DHG is kept only if E̅ > 1, above the spectral energy
# of the equivalent JONSWAP (fixed in DHGenerator, methodology.md §5.13: the unscreened set), and
# if Sₘₐₓ ≤ Sₘₐₓˡⁱᵐ:
Sₘₐₓˡⁱᵐ = 0.5       # Largest maximum local envelope steepness Sₘₐₓ = κu [-] (absolute); a rule
                    # of thumb against breaking, not a guarantee (methodology.md §5.13, §5.15)
## and if its largest zero down-crossing wave Hmax ≤ Hrem = Hₛ·√(ln Nw/2), the Rayleigh most
## probable maximum of the Nw waves of the long runs of the case (Hrem of the case data; computed
## from Nw when Hrem is NULL, as it may be in a custom case). In finite-bandwidth seas the Rayleigh overestimates the largest
## wave, so Hrem bounds the DHGs with a margin (methodology.md §5.13).
## The energy threshold E̅₉₉ₜₕ (fscreen) of the case is that of the power law F̅ᵢ = aE̅₁ᵇ of this
## set of input wave trains in energy_thresholds of the case data ("refogws_p1", "refogws", "dhg";
## the 1st-pass reconstructions until the DHG set exists; the validation pairs have none until
## their DHG sets are post-processed)
e99_source = "refogws_p1"

## The GEEs are placed outward from the central one, each redrawn until the pair with the GEE
## placed before it has two envelope maxima (gee_place; methodology.md §5.15, idea 7b). Which GEEs
## are tested: :all, every adjacent pair (decided by the author on 2026-12-17, §5.15), or :central,
## only the central GEE against its two neighbours (the variant central + both neighbours; the
## LEH and LAF :central sets of 2026-12-17)
resolve_pairs = :all
## The interval of a new GEE from the one placed before it (gee_place; methodology.md §5.15, the
## interval through s, decided by the author on 2026-12-17): :s, Δt̅ᶜ_d = s·(T̅_d,placed + T̅_d,new),
## s from its marginal in DHGModel.db (1/√2 + Gamma), the centre found by a fixed point with the
## quantiles of A̅, T̅_d and s held; or :dtcd, Δt̅ᶜ_d from its marginal (shift + Weibull), as before
interval_model = :s

#############################################################################################
# The case. Its reference sea state (Hm0, Tp, γ of the JONSWAP fitted to the linear elevation of
# the long runs), cut-off, wave count, energy thresholds and the FOWT are read from a database of
# the schema of init_calibdata_db (data_db), chosen by `data_role`:
#   :calibration  CalibrationData.db (CalibrationData.jl): the calibration cases of FOWT 1
#   :validation   ValidationData.db (ValidationData.jl): the validation pairs of the FOWT
#   :custom       CustomData.db, filled by hand (e.g. DB Browser for SQLite): any sea state or FOWT.
#                 Only what the generator uses must be given (init_calibdata_db): in `fowt`
#                 fowt, depth, T0s, T0p; in `cases` case_id, case_label, Hs, Tp, gamma, fcut, Nw
#                 (the waves the bound Hrem refers to, e.g. the duration of interest over the mean
#                 zero-crossing period, Tz ≈ 0.785Tₚ). Create the empty file with
#                   julia --project=. -e 'using SQLite, DataFrames; include("src/func/SQLiteQueries.jl");
#                     init_calibdata_db(joinpath(mkpath("library/SE/TotStats/<FOWT>/CustomData"), "CustomData.db"))'
# Until 2026-12-15 the calibration cases were hard-coded here, and until 2026-12-21 any other
# case was a hand-typed tuple (CustomCase, fcase = false).
data_role = :validation
## The FOWT, as its folder name (WAVEGEM.FOWTs): the database's `fowt` must match it. It names the
## folders of the case data, of the DHGs (fowt_dir) and ofpipe's FOWT (ofpipe_wt).
fowt = "4_IEA_UMaineSemi"
## The case in the database: the code of js_case (calibration: LAE, LAF, LCF, LCG, LCH, LEG, LEH;
## validation: LEF, LGJ, LIL with FOWT 1, LCF, LEF, LGJ, LIL with FOWTs 3 and 4), or the case_id
## of a custom case. It is also the case folder of ofpipe's ExtElev/ (fofpipe).
case_id = "LIL"

## Other parameters
const ρ, g::Float64 = 1025.0, 9.81  # Sea water density [kg/m³], Accel. of gravity [m/s²]

#############################################################################################
## Paths (Change accordingly if needed)
libpath = joinpath(pwd(),"library") # pwd() gives the location of the script
fowt_dir = joinpath(libpath,"DHGs",fowt)    # The DHGs of the FOWT, one folder per set

"""
    data_db()

The database of the case data of `data_role` for the FOWT `fowt` (schema of `init_calibdata_db`):
`library/SE/TotStats/<fowt>/CalibrationData/P1/CalibrationData.db`, `…/ValidationData/ValidationData.db`
or `…/CustomData/CustomData.db`.
"""
function data_db()
    root = joinpath(libpath, "SE", "TotStats", fowt)
    data_role === :calibration && return joinpath(root, "CalibrationData", "P1", "CalibrationData.db")
    data_role === :validation && return joinpath(root, "ValidationData", "ValidationData.db")
    data_role === :custom && return joinpath(root, "CustomData", "CustomData.db")
    error("data_role = :$data_role: :calibration, :validation or :custom")
end

"""
    set_folder()

The set of DHGs a run generates, which names its folders: `DHGs_E99` with the energy screening
(`fscreen`), `DHGs` without (the folder names of `PostOFastCalibration`, `HyperGroupsResponse.SET_INFO`).
"""
set_folder() = fscreen ? "DHGs_E99" : "DHGs"

"""
    case_paths(label)

The folders of the DHGs of the case `label` (e.g. `Hs5_Tp8`) in the set of the run
(`set_folder`): `(parent, child, gchild1, db_path)`, the set folder
`library/DHGs/<FOWT>/<set>/`, the case folder (`<label>[_MPV]`, figures), its `ExtElev/` (the
`.Elev` files for OpenFAST) and the database `DHG_<label>[_MPV].db`. A run adds to the DHGs
already there (the numbering continues). Until 2026-12-16 both sets shared `library/DHGs/<FOWT>/`.
"""
function case_paths(label::AbstractString)
    sfx = mpv ? "_MPV" : ""
    parent = joinpath(fowt_dir, set_folder())
    child = joinpath(parent, label*sfx)
    return parent, child, joinpath(child,"ExtElev"), joinpath(parent,"DHG_"*label*sfx*".db")
end

## ofpipe (fofpipe): it reads the DHGs from
## <ofpipe_root>/<case code>/d<depth>m/[<group>/]<ofpipe_wt>/<set>/DHG_<n>.Elev
## (`ofpipe dhg <case code> --wt N --set <set> [--group <group>]`, <set> = DHGs or DHGs_E99,
## set_folder; the group from data_role, ofpipe_group). Outside the repository: set for the machine.
ofpipe_root = joinpath(homedir(), "OpenFAST_Simulations", "ExtElev")
ofpipe_wt = replace(fowt, r"^\d+_" => "")   # ofpipe's name of the FOWT in ExtElev/ (Turbine.ext_name of
                                            # ofpipe/config.py): the folder name without its number

"""
    ofpipe_group()

The run group of the case's OpenFAST runs (`docs/plan.md` 4f; ofpipe's `--group`): `"validation"`
for `data_role = :validation`, `""` (the depth level) for `:calibration` and `:custom`.
"""
ofpipe_group() = data_role === :validation ? "validation" : ""

"""
    ofpipe_dir(code, d)

The folder ofpipe reads the DHGs of the case `code` (e.g. `LEG`) in depth `d` [m] from, in the
run group of `data_role` (`ofpipe_group`) and the set of the run (`set_folder`; ofpipe's `--set`):
`ExtElev/<code>/d<d>m/[<group>/]<ofpipe_wt>/<set>/`.
"""
function ofpipe_dir(code::AbstractString, d::Real)
    grp = ofpipe_group()
    base = joinpath(ofpipe_root, code, "d$(Int(d))m")
    return isempty(grp) ? joinpath(base, ofpipe_wt, set_folder()) : joinpath(base, grp, ofpipe_wt, set_folder())
end

#############################################################################################
# DHG Stochastic Framework: the DHG parameter model
## The model database, written by FitDHGModel.jl (FOWT 1, 1st-pass GEEs, whatever the FOWT and
## case the DHGs are generated for): the
## conditional models A̅ | t̅ᶜ_d, T̅_d | A̅, Ωₙ | T̅_d (or Ωₙ | (T̅_d, t̅ᶜ_d)), the marginals of t̅ᶜ_d,
## Δt̅ᶜ_d, s (interval_model = :s) and the location of the dominant GEE (tcd_dom) and the most probable values (read_dhg_model). `model_variant`: the folder of the
## variant (`direct` or `binned`, methodology.md §5.12). Until 2026-12-15 their coefficients,
## fitted ranges, MPVs and marginals were hard-coded here, copied by hand from the log of DHGModel.jl.
model_variant = "direct"
model_db = joinpath(libpath, "SE", "TotStats", "1_OC4Semi", "FitDHGModel", "P1", model_variant, "DHGModel.db")

## (Until 2026-12-15 also the location of the dominant GEE, t̅ᵈᵒᵐᵣ_Fit = Normal(−0.089, 0.162), of
## the first CleanDatasets.jl; now tcd_dom of DHGModel.db, methodology.md §5.14)
end
