# Archive the outputs that the decomposition / OpenFAST rerun replaces (docs/plan.md, phase 3,
# item 0, step B). Moves them, keeping the folder structure, to
#   library/archive/SE/…            (from library/SE/…)
#   ~/OpenFAST_Simulations/archive/… (from ~/OpenFAST_Simulations/…)
# Nothing is copied or deleted: every move is a rename on the same file system, and the script
# stops if a source and its archive location are on different file systems.
#
# Usage (from the repository root):
#   julia --project=. src/ArchiveOutputs.jl                 dry run: list every move, change nothing
#   julia --project=. src/ArchiveOutputs.jl run             move (asks for confirmation)
#   julia --project=. src/ArchiveOutputs.jl reverse <file>  move back the paths of a manifest
#
# A run writes a manifest (library/archive/manifest_<date-time>.tsv, one "source<TAB>archive"
# line per move, appended after each move), so an interrupted run can also be reversed.

using Dates

#############################################################################################
# Scope: FOWT 1, the 7 calibration cases at d100m, runs 1–20
const cases = ("LAE", "LAF", "LCF", "LCG", "LCH", "LEG", "LEH")
const runs = 1:20
const dstr = "d100m"
const FOWT = "1_OC4Semi"    # library and out/ folder name
const WT = "OC4Semi"        # ExtElev folder name
const keep_dec = ("eta0", "eta1", "eta2", "eta3")   # Decomposition inputs (from OW3D): stay

const libSE = joinpath(pwd(), "library", "SE")
const libarch = joinpath(pwd(), "library", "archive", "SE")
const ofroot = joinpath(homedir(), "OpenFAST_Simulations")
const ofarch = joinpath(ofroot, "archive")
const manifest_dir = joinpath(pwd(), "library", "archive")

#############################################################################################
"""
    archive_list()

Return the vector of `(source, archive)` path pairs in scope, and the list of sources that do
not exist (skipped). Each pair moves a whole file or folder.
"""
function archive_list()
    pairs = Tuple{String,String}[]
    missing_src = String[]
    add(root, arch, rel...) = begin
        src = joinpath(root, rel...)
        ispath(src) ? push!(pairs, (src, joinpath(arch, rel...))) : push!(missing_src, src)
    end

    # Statistics over all cases
    add(libSE, libarch, "TotStatsV02")
    add(libSE, libarch, "TotStats", FOWT)

    for c ∈ cases
        # Case level: OFastResp_*.db, CWEs/, V01/, V02/, figures, …
        add(libSE, libarch, c, dstr, "0", FOWT)
        # OpenFAST outputs: DHG runs (0/) and full-sea-state runs; DHG inputs
        add(ofroot, ofarch, "out", FOWT, c, "0")
        add(ofroot, ofarch, "ExtElev", c, dstr, WT)

        for r ∈ runs
            rs = string(r)
            # OpenFAST outputs written to WAVEGEM (outD_, dataHdr, MaxFair/…)
            add(libSE, libarch, c, dstr, rs, "0", "postOFAST", FOWT)
            # Decomposition outputs (everything except eta0–eta3)
            decdir = joinpath(libSE, c, dstr, rs, "Decomposition")
            if isdir(decdir)
                for item ∈ readdir(decdir)
                    item ∈ keep_dec || add(libSE, libarch, c, dstr, rs, "Decomposition", item)
                end
            else
                push!(missing_src, decdir)
            end
            # OpenFAST run folder and inputs (Full.Elev, event inputs)
            add(ofroot, ofarch, "out", FOWT, c, rs)
            add(ofroot, ofarch, "ExtElev", c, dstr, rs, "Full.Elev")
            add(ofroot, ofarch, "ExtElev", c, dstr, rs, WT)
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
        occursin(r"/out/[^/]+/[^/]+/\d+$", src) && (key = "OpenFAST_Simulations  out/$FOWT/<case>/<run or 0>")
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
mode = isempty(ARGS) ? "dry" : ARGS[1]

if mode == "dry" || mode == "run"
    pairs, missing_src = archive_list()
    check_pairs(pairs, 1, 2)
    if mode == "dry"
        foreach(p -> println(p[1], "  →  ", p[2]), pairs)
        summary(pairs, missing_src)
        println("\nDry run: nothing moved. Run with `run` to move.")
    else
        summary(pairs, missing_src)
        print("\nMove these $(length(pairs)) paths to the archive? Type yes: ")
        if readline() == "yes"
            manifest = joinpath(manifest_dir, "manifest_" * Dates.format(now(), "yyyymmdd_HHMMSS") * ".tsv")
            move_all(pairs, manifest)
            println("Moved $(length(pairs)) paths. Manifest: $manifest")
        else
            println("Nothing moved.")
        end
    end
elseif mode == "reverse"
    length(ARGS) == 2 || error("Usage: julia --project=. src/ArchiveOutputs.jl reverse <manifest>")
    lines = filter(!isempty, readlines(ARGS[2]))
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
    error("Unknown mode '$mode': use dry (default), run or reverse <manifest>")
end
