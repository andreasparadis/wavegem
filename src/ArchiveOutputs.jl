# Archive the outputs that the decomposition / OpenFAST rerun replaces (docs/plan.md, phase 3,
# item 0, step B). Moves them, keeping the folder structure, to
#   library/<archdir>/SE/…            (from library/SE/…)
#   ~/OpenFAST_Simulations/<archdir>/… (from ~/OpenFAST_Simulations/…)
# with <archdir> the scope's archive folder (archive for calibration, archive_validation for
# validation). Nothing is copied or deleted: every move is a rename on the same file system, and
# the script stops if a source and its archive location are on different file systems. The
# calibration archive folders (library/archive, ~/OpenFAST_Simulations/archive) have since been
# moved to another disk and left as symlinks, so later scopes archive into their own folder
# beside them on the main disk, to be moved to the other disk by hand.
#
# Usage (from the repository root):
#   julia --project=. src/ArchiveOutputs.jl [scope]                 dry run: list every move, change nothing
#   julia --project=. src/ArchiveOutputs.jl [scope] run             move (asks for confirmation)
#   julia --project=. src/ArchiveOutputs.jl reverse <file>          move back the paths of a manifest
# scope: calibration (default) or validation (see `scopes` below).
#
# A run writes a manifest (library/<archdir>/manifest_<date-time>.tsv, one "source<TAB>archive"
# line per move, appended after each move), so an interrupted run can also be reversed.

using Dates

#############################################################################################
# Scopes. A scope has groups, each one depth with its cases, runs and FOWTs (library and out/
# folder name => ExtElev folder name), the TotStats paths it archives, and the archive folder
# it moves into (`archdir`, in library/ and ~/OpenFAST_Simulations/). The Decomposition
# outputs and Full.Elev of a run are shared by the FOWTs of its depth and moved once.
const scopes = Dict(
    # FOWT 1, the 7 calibration cases at d100m, runs 1–20 (archived 2026-12)
    "calibration" => (
        archdir = "archive",
        groups = [(dstr = "d100m", cases = ("LAE", "LAF", "LCF", "LCG", "LCH", "LEG", "LEH"),
                   runs = 1:20, fowts = ("1_OC4Semi" => "OC4Semi",))],
        totstats = [("TotStatsV02",), ("TotStats", "1_OC4Semi")]),
    # Validation sea states: N2–N4 with FOWT 1 at d100m, N1–N4 with FOWTs 3 and 4 at d200m
    # (LEF d200m has runs 1–10, the others 1–5). Only PostOFastValidation of TotStats: the
    # rest of TotStats/1_OC4Semi is the calibration chain.
    "validation" => (
        archdir = "archive_validation",
        groups = [(dstr = "d100m", cases = ("LEF", "LGJ", "LIL"),
                   runs = 1:10, fowts = ("1_OC4Semi" => "OC4Semi",)),
                  (dstr = "d200m", cases = ("LCF", "LEF", "LGJ", "LIL"),
                   runs = 1:10, fowts = ("3_OC4Semi_OG" => "OC4Semi_OG",
                                         "4_IEA_UMaineSemi" => "IEA_UMaineSemi"))],
        totstats = [("TotStats", F, "PostOFastValidation")
                    for F ∈ ("1_OC4Semi", "3_OC4Semi_OG", "4_IEA_UMaineSemi")]),
)
const keep_dec = ("eta0", "eta1", "eta2", "eta3")   # Decomposition inputs (from OW3D): stay

const libSE = joinpath(pwd(), "library", "SE")
const ofroot = joinpath(homedir(), "OpenFAST_Simulations")
manifest_dir(scope) = joinpath(pwd(), "library", scope.archdir)   # manifests of a scope's runs

#############################################################################################
"""
    archive_list(scope)

Return the vector of `(source, archive)` path pairs of `scope` (an entry of `scopes`), and the
list of sources that do not exist (skipped). Each pair moves a whole file or folder.
"""
function archive_list(scope)
    libarch = joinpath(pwd(), "library", scope.archdir, "SE")
    ofarch = joinpath(ofroot, scope.archdir)
    pairs = Tuple{String,String}[]
    missing_src = String[]
    add(root, arch, rel...) = begin
        src = joinpath(root, rel...)
        ispath(src) ? push!(pairs, (src, joinpath(arch, rel...))) : push!(missing_src, src)
    end

    # Statistics over all cases
    foreach(rel -> add(libSE, libarch, rel...), scope.totstats)

    for (; dstr, cases, runs, fowts) ∈ scope.groups, c ∈ cases
        for (FOWT, WT) ∈ fowts
            # Case level: OFastResp_*.db, CWEs/, V01/, V02/, figures, …
            add(libSE, libarch, c, dstr, "0", FOWT)
            # OpenFAST outputs: DHG runs (0/) and full-sea-state runs; DHG inputs
            add(ofroot, ofarch, "out", FOWT, c, "0")
            add(ofroot, ofarch, "ExtElev", c, dstr, WT)
        end

        for r ∈ runs
            rs = string(r)
            # Shared by the FOWTs of this depth
            # Decomposition outputs (everything except eta0–eta3)
            decdir = joinpath(libSE, c, dstr, rs, "Decomposition")
            if isdir(decdir)
                for item ∈ readdir(decdir)
                    item ∈ keep_dec || add(libSE, libarch, c, dstr, rs, "Decomposition", item)
                end
            else
                push!(missing_src, decdir)
            end
            add(ofroot, ofarch, "ExtElev", c, dstr, rs, "Full.Elev")

            for (FOWT, WT) ∈ fowts
                # OpenFAST outputs written to WAVEGEM (outD_, dataHdr, MaxFair/…)
                add(libSE, libarch, c, dstr, rs, "0", "postOFAST", FOWT)
                # OpenFAST run folder and event inputs
                add(ofroot, ofarch, "out", FOWT, c, rs)
                add(ofroot, ofarch, "ExtElev", c, dstr, rs, WT)
            end
        end
    end
    return pairs, missing_src
end

# Device of a path, or of its nearest existing ancestor (the archive folders may not exist yet)
function device_of(p)
    while !ispath(p)
        p = dirname(p)
    end
    return stat(p).device
end

"""
    check_pairs(pairs, from, to)

Stop with an error, before anything moves, if a destination (`to`) already exists, a source
(`from`) is missing, or the two are on different file systems.
"""
function check_pairs(pairs, from, to)
    problems = String[]
    for p ∈ pairs
        src, dst = p[from], p[to]
        ispath(src) || push!(problems, "missing: $src")
        ispath(dst) && push!(problems, "already exists: $dst")
        ispath(src) && device_of(src) != device_of(dst) &&
            push!(problems, "different file system: $src → $dst")
    end
    isempty(problems) || error("Nothing moved:\n  " * join(problems, "\n  "))
    return nothing
end

function summary(pairs, missing_src)
    println("Moves: $(length(pairs))")
    # Group by top folder and item name, so unexpected items are easy to spot
    groups = Dict{String,Int}()
    for (src, _) ∈ pairs
        key = startswith(src, libSE) ? "library/SE" : "OpenFAST_Simulations"
        key *= "  …/" * basename(src)
        occursin(r"/Decomposition/", src) && (key = "library/SE  …/Decomposition/" * basename(src))
        occursin(r"/out/[^/]+/[^/]+/\d+$", src) && (key = "OpenFAST_Simulations  out/<FOWT>/<case>/<run or 0>")
        groups[key] = get(groups, key, 0) + 1
    end
    for k ∈ sort(collect(keys(groups)))
        println("  ", lpad(groups[k], 4), "  ", k)
    end
    if !isempty(missing_src)
        println("Not found, skipped: $(length(missing_src))")
        foreach(m -> println("  ", m), missing_src)
    end
end

function move_all(pairs, manifest)
    mkpath(dirname(manifest))
    open(manifest, "a") do io
        for (src, dst) ∈ pairs
            mkpath(dirname(dst))
            mv(src, dst)
            println(io, src, '\t', dst)
            flush(io)
        end
    end
end

#############################################################################################
args = copy(ARGS)
scope_name = !isempty(args) && haskey(scopes, args[1]) ? popfirst!(args) : "calibration"
mode = isempty(args) ? "dry" : args[1]

if mode == "dry" || mode == "run"
    println("Scope: $scope_name")
    pairs, missing_src = archive_list(scopes[scope_name])
    check_pairs(pairs, 1, 2)
    if mode == "dry"
        foreach(p -> println(p[1], "  →  ", p[2]), pairs)
        summary(pairs, missing_src)
        println("\nDry run: nothing moved. Run with `run` to move.")
    else
        summary(pairs, missing_src)
        print("\nMove these $(length(pairs)) paths to the archive? Type yes: ")
        if readline() == "yes"
            manifest = joinpath(manifest_dir(scopes[scope_name]), "manifest_" * Dates.format(now(), "yyyymmdd_HHMMSS") * ".tsv")
            move_all(pairs, manifest)
            println("Moved $(length(pairs)) paths. Manifest: $manifest")
        else
            println("Nothing moved.")
        end
    end
elseif mode == "reverse"
    length(args) == 2 || error("Usage: julia --project=. src/ArchiveOutputs.jl reverse <manifest>")
    lines = filter(!isempty, readlines(args[2]))
    pairs = [Tuple(String.(split(l, '\t'))) for l ∈ lines]
    pairs = reverse(pairs)                      # undo in the opposite order
    check_pairs(pairs, 2, 1)                    # archive must exist, original place must be free
    print("Move $(length(pairs)) paths back from the archive? Type yes: ")
    if readline() == "yes"
        for (src, dst) ∈ pairs
            mkpath(dirname(src))
            mv(dst, src)
        end
        println("Moved $(length(pairs)) paths back.")
    else
        println("Nothing moved.")
    end
else
    error("Unknown mode '$mode': use [scope] dry (default), [scope] run or reverse <manifest>; " *
          "scopes: $(join(sort(collect(keys(scopes))), ", "))")
end
