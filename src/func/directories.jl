function paths(pdir, run_id, phi_id, prb_id, flong, whichFOWT, Hₛ, Tₚ, Ldom)
    # Definition of necessary paths and formulation of requested directories and file paths
    # Inputs:
    #   pdir::String = Parent directory in library folder ("SE", "WM", "rand_seas" etc.)
    #   run_id::Int = Run identifier in each case 
    #   phi_id::Int = Phase shift for decomposition: 0, 1, 2 , 3 == rand(), -π/2, -π, -3π/2 
    #   prb_id::Int = ID No of probe from OW3D simulations (see var. probes below)
    #   flong::Boolean = Flag for long OW3D simulations

    # Outputs:
    #   phipath::String = Path to phase shifted realization for specified run under selected case
    #   Dpath::String = Path to Decomposition folder
    #   DecFigs::String = Path to Decomposition figures
    #   DecEvs::String = Path to events processed from Decomposition
    #   postOFpath::String = Path OpenFast postprocessing folder 
    #   postOW3Dpath::String = Path to OW3D postprocessing folder
    #############################################################################################
    ## Definition of absolute parent directory paths containg necessary data
    HOME::String = homedir()    # Path to home directory
    ProjPath::String = pwd()    # Project path
    HardDrive::String = joinpath("/run","media","data_storage")  # Path to secondary hard drive

    libpath::String = joinpath(ProjPath,"library")             # Path to project's library folder
    OW3Dpath::String = joinpath(HOME,"OW3D_Out","WAVEGEM")     # Path to OW3D simulation output folder
    # OFASTpath::String = joinpath(HardDrive,"ONISILOS","OFAST") # Path to OW3D simulation output folder
    OFASTpath::String = joinpath(HOME,"OpenFAST_Simulations") # Path to OW3D simulation output folder

    #############################################################################################
    FOWTs = ("1_OC4Semi","2_Mikes","3_OC4Semi_OG","4_IEA_UMaineSemi")
    valid_depths = Dict(1 => 100.0, 2 => 100.0, 3 => 200.0, 4 => 200.0)
    d = valid_depths[whichFOWT]

    # Depth directory name
    dstr = "d" * string(Int(d)) * "m" 
    # OW3D probes
    probes = ("x0", "x"*string(Int(ceil(0.05*Ldom, digits=-1))), "x"*string(Int(ceil(0.35*Ldom, digits=-1))), "x"*string(Int(ceil(0.5*Ldom, digits=-1))))

    #############################################################################################
    ## Automate library directory
    case_id = js_case(Hₛ, Tₚ, missing, flong) # Case of JONSWAP realisation (γ is not part of the name)
    head_case = "# JS_$(Hₛ)m_$(Tₚ)s_ϕ$phi_id"
    OW3Dprb = probes[prb_id]

    runstr::String = joinpath("$(pdir)","$(case_id)",dstr,"$(run_id)")
    casedir::String = joinpath(libpath,"$(pdir)","$(case_id)")
    rundir::String = joinpath(libpath, runstr)
    phipath::String = joinpath(libpath, runstr,"$(phi_id)")
    OW3Dcdir::String = joinpath(OW3Dpath,"$(pdir)","$(case_id)")
    OW3Drdir::String = joinpath(OW3Dpath, runstr)
    OW3Dphipath::String = joinpath(OW3Dpath, runstr, "$(phi_id)")
    Decpath::String = joinpath(libpath,runstr,"Decomposition")
    DecFigs::String = joinpath(Decpath,"Figures")
    DecEvs::String = joinpath(Decpath,"events")
    postOFpath::String = joinpath(phipath,"postOFAST",FOWTs[whichFOWT])
    postOW3Dpath::String = joinpath(phipath,"postOW3D","$(OW3Dprb)")

    # println("Paths:")
    # println("Processing the case: $case_id")
    # println("Case specifics: $head_case")
    # println("Run folder: $runstr")
    # println("Path to OW3D input folder: $OW3Dinp")
    # println("Case path in library folder: $phipath")
    # println("Case path in OW3D folder: $postOW3Dpath")
    # println("Case path in OFAST folder: $postOFpath")

    return runstr, case_id, casedir, rundir, phipath, OW3Dcdir, OW3Drdir, OW3Dphipath, 
            Decpath, DecEvs, DecFigs, postOFpath, postOW3Dpath, OFASTpath
end

function make_dirs(levels, folders...)
    # Creates necessary new directories
    if levels == 3
        parent = folders[1]
        child = folders[2]
        gchild = folders[3]

        if !isdir(parent)
            mkdir(parent)
            mkdir(child)
            mkdir(gchild)
        elseif !isdir(child)
            mkdir(child)
            mkdir(gchild)
        elseif !isdir(gchild)
            mkdir(gchild)
        else
            printstyled("WARNING: Folder '$(gchild)' already exists.\n", color=:yellow)
            println("Contained files may be overwritten.")
            println("Are you sure you want to proceed? (y/n)")
            # # flush ensures the print reaches the screen before the pause
            # flush(stdout)
            # uinp = lowercase(strip(readline(stdin)))
            
            # if uinp != "y"
            #     error("Script execution aborted by user.")
            # end
        end
    elseif levels == 2
        parent = folders[1]
        child = folders[2]

        if !isdir(parent)
            mkdir(parent)
            mkdir(child)
        elseif !isdir(child)
            mkdir(child)
        else
            printstyled("WARNING: Folder '$(child)' already exists.\n", color=:yellow)
            println("Contained files may be overwritten.")
            println("Are you sure you want to proceed? (y/n)")
            # uinp = readline()
            # flush(stdout)
            # uinp = lowercase(strip(readline(stdin)))
            
            # if uinp != "y"
            #     error("Script execution aborted by user.")
            # end
        end
    elseif levels == 1
        parent = folders[1]

        if !isdir(parent)
            mkdir(parent)
        else
            printstyled("WARNING: Folder '$(parent)' already exists.\n", color=:yellow)
            println("Contained files may be overwritten.")
            println("Are you sure you want to proceed? (y/n)")
            # flush(stdout)
            # uinp = lowercase(strip(readline(stdin)))
            
            # if uinp != "y"
            #     error("Script execution aborted by user.")
            # end
        end
    else
        println("Not applicable level of folders has been provided. Nothing will happen.")
    end
    
    return nothing
end

"""
    js_case(Hₛ, Tₚ, γ, flag)

Case identifier of a JONSWAP sea state, used as its folder name in `library/`.

For integer Hₛ from 1 to 12 m and integer Tₚ from 8 to 16 s the code has three letters:
an optional `L` (long simulation, when `flag` is true), then Tₚ (A = 8 s, B = 9 s, …) and
Hₛ (A = 1 m, B = 2 m, …). For example `js_case(5, 8, 3.3, true)` is `"LAE"` and
`js_case(7, 12, 3.3, true)` is `"LEG"`. Other values give `"JS_<100·Hₛ>m_<100·Tₚ>s"`,
e.g. `"JS_125m_850s"`, with a message. `γ` does not enter the name.
"""
function js_case(Hₛ, Tₚ, γ, flag)
    is_std_Hs = iszero(rem(Hₛ, 1)) && 1 <= Hₛ <= 12
    is_std_Tp = iszero(rem(Tₚ, 1)) && 8 <= Tₚ <= 16

    if is_std_Hs && is_std_Tp
        hs_char = 'A' + Int(Hₛ) - 1
        tp_char = 'A' + Int(Tₚ) - 8
        prefix = flag ? "L" : ""
        return "$(prefix)$(tp_char)$(hs_char)"
    else
        if !is_std_Hs
            println("Custom case of Hₛ.")
        else
            println("Custom case of JONSWAP realisation.")
        end

        # Safely convert to scaled integers (e.g., 1.25 -> 125, 12.5 -> 1250)
        hs_str = round(Int, round(Hₛ, digits=2) * 100)
        tp_str = round(Int, round(Tₚ, digits=2) * 100)

        return "JS_$(hs_str)m_$(tp_str)s"
    end
end

"""
    stage_dir(cs, fowt, stage; fgee = nothing)

Folder of the per-case outputs of a stage: `<case>/<d>/0/<FOWT>/<stage>`, or
`…/<stage>/P<fgee>` for the stages that treat the regression passes apart. `cs` is a case
from `WAVEGEM.case` (its `summ_dir`), `fowt` the FOWT folder name (`WAVEGEM.FOWT_mdl`),
`stage` the name of the script that writes there (e.g. `"CleanDatasets"`, `"StatsERGEEs"`,
`"HyperGroupsResponse"`). The folder is not created.
"""
stage_dir(cs, fowt::AbstractString, stage::AbstractString; fgee = nothing) =
    fgee === nothing ? joinpath(cs.summ_dir, fowt, stage) : joinpath(cs.summ_dir, fowt, stage, "P$(fgee)")

"""
    totstats_dir(stats_root, stage; fgee = nothing)

Folder of the statistics and models pooled over the calibration cases: `<stats_root>/<stage>`,
or `…/<stage>/P<fgee>`, with `stats_root` = `WAVEGEM.stats_path` (`library/SE/TotStats`) and
`stage` the name of the script that writes there (e.g. `"AggregateCleanDBs"`). Not created.
"""
totstats_dir(stats_root::AbstractString, stage::AbstractString; fgee = nothing) =
    fgee === nothing ? joinpath(stats_root, stage) : joinpath(stats_root, stage, "P$(fgee)")

"""
    clean_db_file(cs, fowt, fgee)

The per-case clean-data database of one pass: `<case>/<d>/0/<FOWT>/CleanDatasets/P<fgee>/
CleanDsets_<case_label>.db` (written by `BatchCleanDatasets.jl`).
"""
clean_db_file(cs, fowt::AbstractString, fgee::Integer) =
    joinpath(stage_dir(cs, fowt, "CleanDatasets"; fgee), "CleanDsets_$(cs.case_label).db")

"""
    hgresp_db_file(cs, fowt)

The per-case database of the OpenFAST responses to input wave trains (DHGs, NCDHGs, ReFoGWs,
ReFoGWs_P1, one table pair each): `<case>/<d>/0/<FOWT>/HyperGroupsResponse/
HyperGroupsResp_<case_label>.db` (`init_hypergroupsresp_db`).
"""
hgresp_db_file(cs, fowt::AbstractString) =
    joinpath(stage_dir(cs, fowt, "HyperGroupsResponse"), "HyperGroupsResp_$(cs.case_label).db")

function gather_outD(case_id::AbstractString; suffixes=["ReFoGWs"], runs=1:20,
                     pdir="SE", dstr="d100m", fowt="1_OC4Semi", outdir="HyperGroupsResponse", sub="MaxFair")
    # Copies the per-run "outD_EV<n>_<suffix>" files of a case into the summarising
    # directory of the case and renumbers them with a global event id.
    # Must be called from the project directory (library path = pwd()/library).
    # Source:      library/<pdir>/<case>/<dstr>/<run>/0/postOFAST/<fowt>/<sub>/
    # Destination: library/<pdir>/<case>/<dstr>/0/<fowt>/<outdir>/<sub>/<suffix>/
    # Inputs:
    #   case_id::String = Case directory name (e.g. "LAE")
    #   suffixes = Suffix or vector of suffixes to gather (e.g. "ReFoGWs"); each gets its own
    #              destination subfolder and its own global numbering
    #   runs = Run directories to loop through (default 1:20)
    # Output: Dict(suffix => total number of copied files)
    # A map file "EVmap.txt" (global_id run local_id) is written in each destination folder.

    script = raw"""
    set base $argv[1]; set suffix $argv[2]; set fowt $argv[3]; set outdir $argv[4]; set sub $argv[5]
    set runs $argv[6..-1]
    set dest $base/0/$fowt/$outdir/$sub/$suffix
    mkdir -p $dest; or exit 1
    set rx '^outD_EV(\d+)_'(string escape --style=regex -- $suffix)'$'
    set gid 0
    echo "# global_id run local_id" > $dest/EVmap.txt
    for run in $runs
        set src $base/$run/0/postOFAST/$fowt/$sub
        if not test -d $src
            echo "WARNING: missing $src (skipped)" >&2
            continue
        end
        # Local event ids of this run, sorted numerically (EV2 before EV10)
        set ids (for f in $src/outD_EV*_$suffix; string match -rg -- $rx (path basename $f); end | sort -n)
        for i in $ids
            set gid (math $gid + 1)
            cp -- $src/outD_EV{$i}_$suffix $dest/outD_EV{$gid}_$suffix; or exit 1
            echo "$gid $run $i" >> $dest/EVmap.txt
        end
        echo "Run $run: "(count $ids)" file(s)"
    end
    echo "Total: $gid file(s) -> $dest"
    """

    base = joinpath(pwd(), "library", pdir, case_id, dstr)
    isdir(base) || error("Case directory not found: $base")

    totals = Dict{String,Int}()
    for sfx in (suffixes isa AbstractString ? [suffixes] : suffixes)
        dest = joinpath(base, "0", fowt, outdir, sub, sfx)
        if isdir(dest) && any(startswith("outD_EV"), readdir(dest))
            printstyled("WARNING: '$dest' already contains outD files; they will be overwritten.\n", color=:yellow)
        end
        run(`fish -c $script -- $base $sfx $fowt $outdir $sub $(string.(collect(runs)))`)
        totals[sfx] = count(startswith("outD_EV"), readdir(dest))
    end

    return totals
end

"""
    read_evmap(path)

Read an `EVmap.txt` written by [`gather_outD`](@ref) (lines `global_id run local_id`, `#` for
comments). Returns a named tuple of `Int` vectors `(global_id, run_id, local_id)`, in file order
(`DataFrame(read_evmap(path))` for a table). Throws an `ArgumentError` if the file does not
exist.
"""
function read_evmap(path::AbstractString)
    isfile(path) || throw(ArgumentError("$path not found"))
    rows = [parse.(Int, split(l)) for l ∈ eachline(path) if !isempty(strip(l)) && !startswith(strip(l), "#")]
    all(length(r) == 3 for r ∈ rows) || error("$path: every line must hold `global_id run local_id`")
    return (global_id = getindex.(rows, 1), run_id = getindex.(rows, 2), local_id = getindex.(rows, 3))
end
