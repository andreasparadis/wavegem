function paths(pdir, run_id, phi_id, prb_id, flong, whichFOWT, Hₛ, Tₚ, Ldom; group = "")
    # Definition of necessary paths and formulation of requested directories and file paths
    # Inputs:
    #   pdir::String = Parent directory in library folder ("SE", "WM", "rand_seas" etc.)
    #   run_id::Int = Run identifier in each case
    #   phi_id::Int = Phase shift for decomposition: 0, 1, 2 , 3 == rand(), -π/2, -π, -3π/2
    #   prb_id::Int = ID No of probe from OW3D simulations (see var. probes below)
    #   flong::Boolean = Flag for long OW3D simulations
    #   group::String = Run group (docs/plan.md 4f): "" for the folders at the depth level
    #                   (calibration), e.g. "validation" for <case>/<d>/validation/

    # Outputs:
    #   phipath::String = Path to phase shifted realization for specified run under selected case
    #   Dpath::String = Path to Decomposition folder
    #   DecFigs::String = Path to Decomposition figures
    #   DecEvs::String = Path to events processed from Decomposition
    #   postOFpath::String = Path OpenFast postprocessing folder
    #   postOW3Dpath::String = Path to OW3D postprocessing folder
    # The sea state (OW3D output) is at the depth level for every group: runstr, casedir,
    # phipath, the OW3D folders, postOW3Dpath and Decpath (the decomposition's inputs
    # eta0–eta3). What depends on the settings is in the group: rundir (for run 0 the case
    # summary folder), DecFigs, DecEvs and postOFpath. With group = "" both are the same.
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
    grpstr::String = group_runstr(pdir, case_id, dstr, group, run_id)   # == runstr for group ""
    casedir::String = joinpath(libpath,"$(pdir)","$(case_id)")
    rundir::String = joinpath(libpath, grpstr)
    phipath::String = joinpath(libpath, runstr,"$(phi_id)")
    OW3Dcdir::String = joinpath(OW3Dpath,"$(pdir)","$(case_id)")
    OW3Drdir::String = joinpath(OW3Dpath, runstr)
    OW3Dphipath::String = joinpath(OW3Dpath, runstr, "$(phi_id)")
    Decpath::String = joinpath(libpath,runstr,"Decomposition")
    DecFigs::String = joinpath(libpath,grpstr,"Decomposition","Figures")
    DecEvs::String = joinpath(libpath,grpstr,"Decomposition","events")
    postOFpath::String = joinpath(libpath,grpstr,"$(phi_id)","postOFAST",FOWTs[whichFOWT])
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
    group_runstr(pdir, case_id, dstr, group, run_id)

Library path of a run folder of a run group, relative to `library/`:
`<pdir>/<case_id>/<dstr>/<group>/<run_id>`, or `<pdir>/<case_id>/<dstr>/<run_id>` for
`group = ""` (the folders at the depth level: the calibration chain and the OW3D output of
every group). Run 0 is the group's case summary folder (`docs/plan.md` 4f).
"""
group_runstr(pdir, case_id, dstr, group::AbstractString, run_id) =
    isempty(group) ? joinpath("$(pdir)", "$(case_id)", dstr, "$(run_id)") :
                     joinpath("$(pdir)", "$(case_id)", dstr, group, "$(run_id)")

"""
    extelev_run_dir(cs, run_id)

Folder of the OpenFAST inputs of run `run_id` of the case `cs` (from `WAVEGEM.case`) on the
ofpipe side: `~/OpenFAST_Simulations/ExtElev/<case_id>/<dstr>/[<group>/]<run_id>`, which holds
`Full.Elev` (`BatchDecomposition.jl`) and the per-event `.Elev` files (`BatchReEvent.jl`).
The group is `cs.group`. Not created.
"""
extelev_run_dir(cs, run_id) =
    joinpath(cs.paths[end], "ExtElev", group_runstr("", cs.case_id, cs.dstr, cs.group, run_id))

"""
    extelev_fowt_dir(cs, fowt)

Folder of the case-level OpenFAST inputs of FOWT `fowt` (e.g. `"1_OC4Semi"`) for the case `cs` on
the ofpipe side: `~/OpenFAST_Simulations/ExtElev/<case_id>/<dstr>/[<group>/]<ext_name>`, with
`ext_name` the FOWT name without its number (ofpipe's `Turbine.ext_name`, `DHGen_IO.ofpipe_wt`).
It holds `NewWave.Elev` (`case_newwave`, since 2026-12-21) and the DHG sets' sub-folders
(`DHGenerator`). Per FOWT because FOWTs that share a depth share the case folder while each
NewWave comes from its FOWT's long-run reference. Not created.
"""
extelev_fowt_dir(cs, fowt::AbstractString) =
    joinpath(dirname(extelev_run_dir(cs, 0)), replace(fowt, r"^\d+_" => ""))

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
    totstats_dir(stats_root, fowt, stage; fgee = nothing)

Folder of the statistics and models over all cases of a FOWT: `<stats_root>/<fowt>/<stage>`,
or `…/<stage>/P<fgee>`, with `stats_root` = `WAVEGEM.stats_path` (`library/SE/TotStats`),
`fowt` the FOWT folder name (`WAVEGEM.FOWT_mdl`, e.g. `"1_OC4Semi"`) and `stage` the name of
the script that writes there (e.g. `"AggregateCleanDBs"`). The script's figures go to its
`figures/` sub-folder (`fig_dir`). Not created.
"""
totstats_dir(stats_root::AbstractString, fowt::AbstractString, stage::AbstractString; fgee = nothing) =
    fgee === nothing ? joinpath(stats_root, fowt, stage) : joinpath(stats_root, fowt, stage, "P$(fgee)")

"""
    fig_dir(dir)

The `figures/` sub-folder of an output folder (`stage_dir`, `totstats_dir`), where a script
saves its figures next to its databases. Not created.
"""
fig_dir(dir::AbstractString) = joinpath(dir, "figures")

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
