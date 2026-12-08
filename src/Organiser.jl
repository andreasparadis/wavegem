# Load necessary modules
using Base.Filesystem
using Plots, LaTeXStrings, LinearAlgebra, DelimitedFiles
using FFTW, DSP, StatsBase, Distributions
import ColorSchemes.darkrainbow

gr(fontfamily = "Computer Modern", titlefont = (11, "New Century Schoolbook Bold"))
cb = darkrainbow

# Include necessary scripts for functions
include("func/text_process.jl"); include("func/signal_processing.jl")
include("func/fugees.jl");       include("func/directories.jl")
include("func/wave_theory.jl");  include("func/jonswap.jl")

#############################################################################################
# INPUT
const ρ, g, d::Float64 = 1025.0, 9.81, 100.0  # density [kg/m³], gravity [m/s²], depth [m]
const pdir::String = "SE" # Parent directory in library folder
const phi_id::Int8 = 0    # Phase shift for decomposition: 0, 1, 2 , 3 == rand(), +π/2, +π, +3π/2
const prb_id::Int8 = 4    # ID No of probe from OW3D simulations
const γ::Float64 = 3.3  # JONSWAP peakedness

flong = true # Long simulation? Set true or false

libpath = joinpath(pwd(),"library")
dest_path = joinpath(libpath,pdir,"All_SEs")

cases = [5.0 8.0; 6.0 8.0; 6.0 10.0; 7.0 10.0; 8.0 10.0; 7.0 12.0; 8.0 12.0]
Nc = size(cases)[1]

#############################################################################################
# Loop through all cases, runs and events
for i ∈ 1:Nc
    global Hₛ = cases[i,1]
    global Tₚ = cases[i,2]

    dest_NLN = joinpath(dest_path,"NLN")
    dest_LIN = joinpath(dest_path,"LIN")

    case_label = "$(i)_Hs$(Int(Hₛ))m_Tp$(Int(Tₚ))s"
    case_dest_dir_NLN = joinpath(dest_NLN, case_label)
    case_dest_dir_LIN = joinpath(dest_LIN, case_label)

    make_dirs(1, case_dest_dir_NLN)
    make_dirs(1, case_dest_dir_LIN)

    for run_id ∈ 1:20
        GlobPaths = paths(pdir, run_id, phi_id, prb_id, flong)
        global casedir = GlobPaths[3]
        case_id, _, rundir = GlobPaths[2:4]
        Decpath, _, DecFigs, postOFpath, _, OFASTpath = GlobPaths[9:end]
        case_str = "MaxFair"

        fid_ss = joinpath(Decpath,"eta_nln") # Path to truncated full nln sea-state
        fid_ss_lin = joinpath(Decpath,"eta_lin") # Path to truncated linear component

        dest_ss = joinpath(case_dest_dir_NLN,"RUN$run_id") # Path to truncated full nln sea-state
        dest_ss_lin = joinpath(case_dest_dir_LIN,"RUN$run_id") # Path to truncated linear component

        # Copy files from source to destination
        cp(fid_ss, dest_ss)
        cp(fid_ss_lin, dest_ss_lin)
    end
end