# Load necessary modules
using Plots, LaTeXStrings, LinearAlgebra, DelimitedFiles
using FFTW, DSP, Statistics
using SQLite, DataFrames
import ColorSchemes.darkrainbow

gr(fontfamily = "Computer Modern", titlefont = (11, "New Century Schoolbook Bold"))
cb = darkrainbow

# Include necessary scripts for functions
include("func/text_process.jl"); include("func/signal_processing.jl")
include("func/gausgress.jl");  include("func/directories.jl")
include("func/wave_theory.jl");  include("func/jonswap.jl")
include("func/event_proc.jl");  include("func/SQLiteQueries.jl")
include("func/peak_detect.jl")

#############################################################################################
# INPUT
const ρ, g, d, Ldom::Float64 = 1025.0, 9.81, 100.0, 2000.0  # density [kg/m³], gravity [m/s²], depth [m], domain length [m]
const T₀ₛ, T₀ₚ, T₀ₕ::Float64 = 102.388, 26.253, 17.354 # FOWT eigenfrequencies (surge, pitch, heave)
const pdir::String = "SE" # Parent directory in library folder
const phi_id::Int8 = 0    # Phase shift for decomposition: 0, 1, 2 , 3 == rand(), +π/2, +π, +3π/2
const prb_id::Int8 = 4    # ID No of probe from OW3D simulations
const γ::Float64 = 3.3  # JONSWAP peakedness
const fcut::Float64 = 0.53125 # Cut-off frequency
whichFOWT::Int8 = 1   # 1: OC4 semi-sub, 2: Mikes, 3: NREL OC4 semi-sub, 4: IEA Semi-sub
FOWTs = ("1_OC4Semi","2_Mikes","3_OC4Semi_OG","4_IEA_UMaineSemi")

flong = true # Long simulation? Set true or false
CET = 1 

cases = [5.0 8.0; 6.0 8.0; 6.0 10.0; 7.0 10.0; 8.0 10.0; 7.0 12.0; 8.0 12.0]
# cases = [5.0 8.0]
Nc = size(cases)[1]

if CET == 1        # Fairlead tension critical event
    case_str = "MaxFair"
elseif CET == 2    # Pitch critical event
    case_str = "MaxPitch"
elseif CET == 3    # CoM extreme displacement event 
    case_str = "MaxCoM"
else                # Response to extreme wave event
    case_str = "MaxWave"
end

libpath::String = joinpath(pwd(),"library","SE") 

#############################################################################################
for i ∈ 1:Nc
    global Hₛ = cases[i,1]
    global Tₚ = cases[i,2]

    case_id = js_case(Hₛ, Tₚ, γ, flong) # Case of JONSWAP realisation
    case_label = "Hs$(Int(Hₛ))_Tp$(Int(Tₚ))"
    reevent_db_path = joinpath(libpath,case_id,"0",FOWTs[whichFOWT],"V02","ReEvent_$(case_label).db")    # ReEvent db path
    ofast_db_path = joinpath(libpath,case_id,"0",FOWTs[whichFOWT],"OFastResp_$(case_label).db")
    ExpDist_path = joinpath(libpath,case_id,"0",FOWTs[whichFOWT],"V01","FpeakExpDist")
    cont_ExpDist = parse_fxw(ExpDist_path, 1)

    init_ofastresp_db(ofast_db_path)
    
    ## OpenFast processed stats
    Hₛᴿ, Tₚᴿ, ϵₛₛ, tᶠ, FairTen = read_max_fair_99th(reevent_db_path)  # OpenFAST peak stats
    pstats = (case_id, median(Hₛᴿ), median(Tₚᴿ), median(ϵₛₛ), median(FairTen), length(tᶠ))
    add_proc_stats(ofast_db_path, pstats)

    for run_id ∈ 1:20
        # Paths
        GlobPaths = paths(pdir, run_id, phi_id, prb_id, flong, whichFOWT, Ldom, d)
        rundir = GlobPaths[4]
        Decpath, _, DecFigs, postOFpath, _, OFASTpath = GlobPaths[9:end]

        # Parse files
        ## OpenFast run response metrics
        fid_mfstat = joinpath(postOFpath,"RespStats")
        cont_rstats = parse_txt_flex(fid_mfstat, 1, 1) # Run stats = [μ σ med() rms() skew() kurt() max()]
        rs_head = ["PtfmSurge"; "PtfmHeave"; "PtfmPitch"; "Wave1Elev"; "Wave1Elv1"; "FAIRTEN1"; "FAIRTEN2"; "HydroFxi"; "HydroFzi"; "HydroMyi"; "PtfmTAxt"; "PtfmTAzt"]
        rstats = (rs_head, cont_rstats)

        add_respstats(ofast_db_path, case_id, run_id, rstats)

        exp_fit_stats = cont_ExpDist[run_id,:]
        add_peak_exp_dist(ofast_db_path, case_id, run_id, exp_fit_stats)
    end
end