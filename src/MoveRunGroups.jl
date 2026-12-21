# Move the validation-only sea states into the run group `validation/` (docs/plan.md 4f,
# decisions.md "Run groups"). The OW3D output stays at the depth level; what depends on the
# settings moves into the group:
#   library/SE/<case>/<d>/0/                         → <case>/<d>/validation/0/   (Decomp_*.db, <FOWT>/)
#   library/SE/<case>/<d>/<run>/<phi>/postOFAST/     → <case>/<d>/validation/<run>/<phi>/postOFAST/
#   library/SE/<case>/<d>/<run>/Decomposition/<x>    → <case>/<d>/validation/<run>/Decomposition/<x>
#                                                       (all but eta0–eta3, the OW3D inputs)
#   library/SE/<case>/<d>/<run>/<other>              → <case>/<d>/validation/<run>/<other>
#                                                       (all but the phase folders 0–3 and RUN_INFO)
#   ~/OpenFAST_Simulations/ExtElev/<case>/<d>/<x>    → ExtElev/<case>/<d>/validation/<x>
#                                                       (Full.Elev run folders, event and DHG inputs)
#   ~/OpenFAST_Simulations/out/<FOWT>/<case>/<x>     → out/<FOWT>/<case>/validation/<x>
#                                                       (only the FOWTs of the depth: out/ has no depth
#                                                       level, and out/1_OC4Semi/LCF is calibration)
# Nothing is copied or deleted: every move is a rename on the same file system, checked before
# anything moves. The phase folders keep their OW3D files (eta_t, phi, u, Potential, postOW3D).
#
# Usage (from the repository root):
#   julia --project=. src/MoveRunGroups.jl                  dry run: list every move, change nothing
#   julia --project=. src/MoveRunGroups.jl run              move (asks for confirmation)
#   julia --project=. src/MoveRunGroups.jl reverse <file>   move back the paths of a manifest
#
# A run writes a manifest (library/run_groups/manifest_<date-time>.tsv, one "source<TAB>destination"
# line per move, appended after each move), so an interrupted run can also be reversed.
# Afterwards: set `group = "validation"` in WAVEGEM.jl for the validation pairs, and commit the
# tracked OFastResp_*.db (git shows them as renames once both sides are staged).

using Dates

#############################################################################################
const group = "validation"
# The validation-only sea states (docs/plan.md, "The validation chain"), by depth, with the
# FOWTs whose out/ folders move. The calibration sea states (d100m: LAE, LAF, LCF, LCG, LCH,
# LEG, LEH) are not touched.
const sea_states = [
    (dstr = "d100m", cases = ("LEF", "LGJ", "LIL"), fowts = ("1_OC4Semi",)),
    (dstr = "d200m", cases = ("LCF", "LEF", "LGJ", "LIL"), fowts = ("3_OC4Semi_OG", "4_IEA_UMaineSemi")),
]
# Run folders left where they are: extra runs pinned for a group of their own (plan.md 4f, `other/`)
const exclude_runs = Dict(("LIL", "d200m") => (100,))

const phase_dirs = ("0", "1", "2", "3")             # OW3D phase-shifted realisations: stay
const keep_run = ("RUN_INFO",)                       # OW3D run information: stays
const keep_dec = ("eta0", "eta1", "eta2", "eta3")    # Decomposition inputs (from OW3D): stay

const libSE = joinpath(pwd(), "library", "SE")
const ofroot = joinpath(homedir(), "OpenFAST_Simulations")
const manifest_dir = joinpath(pwd(), "library", "run_groups")

isnumeric_dir(p) = isdir(p) && occursin(r"^\d+$", basename(p))

#############################################################################################
"""
    move_list()

The `(source, destination)` pairs of the move, the run folders left out (`exclude_runs`) and the
paths that stay at the depth level, per sea state.
"""
function move_list()
    pairs = Tuple{String,String}[]
    excluded = String[]
    for (; dstr, cases, fowts) ∈ sea_states, c ∈ cases
        base = joinpath(libSE, c, dstr)
        isdir(base) || error("Not found: $base")
        grp = joinpath(base, group)
        add(src, dst) = push!(pairs, (src, dst))

        # Case summary folder (run 0): Decomp_<case>.db and the FOWT folders
        isdir(joinpath(base, "0")) && add(joinpath(base, "0"), joinpath(grp, "0"))

        # Run folders
        for run ∈ filter(isnumeric_dir, readdir(base; join = true))
            rs = basename(run)
            rs == "0" && continue
            if parse(Int, rs) ∈ get(exclude_runs, (c, dstr), ())
                push!(excluded, run); continue
            end
            for item ∈ readdir(run)
                src = joinpath(run, item)
                if item ∈ phase_dirs
                    pof = joinpath(src, "postOFAST")
                    isdir(pof) && add(pof, joinpath(grp, rs, item, "postOFAST"))
                elseif item == "Decomposition"
                    for x ∈ readdir(src)
                        x ∈ keep_dec || add(joinpath(src, x), joinpath(grp, rs, "Decomposition", x))
                    end
                elseif item ∉ keep_run
                    add(src, joinpath(grp, rs, item))      # e.g. an old per-run CWEs/
                end
            end
        end

        # OpenFAST inputs: everything under ExtElev/<case>/<d>/
        ext = joinpath(ofroot, "ExtElev", c, dstr)
        if isdir(ext)
            for x ∈ readdir(ext)
                x == group || add(joinpath(ext, x), joinpath(ext, group, x))
            end
        end

        # Raw OpenFAST outputs of the FOWTs of this depth: everything under out/<FOWT>/<case>/
        for F ∈ fowts
            out = joinpath(ofroot, "out", F, c)
            isdir(out) || continue
            for x ∈ readdir(out)
                x == group || add(joinpath(out, x), joinpath(out, group, x))
            end
        end
    end
    return pairs, excluded
end

# Device of a path, or of its nearest existing ancestor (the group folders do not exist yet)
function device_of(p)
    while !ispath(p)
        p = dirname(p)
    end
    return stat(p).device
end

"""
    check_pairs(pairs, from, to)

Stop with an error, before anything moves, if a destination (`to`) already exists, a source
(`from`) is missing, a path is moved twice, or the two are on different file systems.
"""
function check_pairs(pairs, from, to)
    problems = String[]
    srcs = [p[from] for p ∈ pairs]
    length(unique(srcs)) == length(srcs) || push!(problems, "a source is listed twice")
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

short(p) = replace(p, libSE * "/" => "SE/", ofroot * "/" => "OFS/")

# Counts by kind, with the run ids collapsed, so that an unexpected item stands out
function summary(pairs, excluded)
    kinds = Dict{String,Int}()
    for (src, _) ∈ pairs
        k = short(src)
        k = replace(k, r"^SE/[A-Z]+/d\d+m/" => "SE/<case>/<d>/", r"^OFS/ExtElev/[A-Z]+/d\d+m/" => "OFS/ExtElev/<case>/<d>/",
                       r"^OFS/out/([^/]+)/[A-Z]+/" => s"OFS/out/\1/<case>/")
        k = replace(k, r"/(\d+)(/|$)" => s"/<run>\2")
        kinds[k] = get(kinds, k, 0) + 1
    end
    println("\nMoves: $(length(pairs))   (SE = library/SE, OFS = ~/OpenFAST_Simulations)")
    for k ∈ sort(collect(keys(kinds)))
        println("  ", lpad(kinds[k], 4), "  ", k)
    end
    isempty(excluded) || println("Run folders left at the depth level (exclude_runs): ", join(short.(excluded), ", "))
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
    println("Run group: $group")
    pairs, excluded = move_list()
    check_pairs(pairs, 1, 2)
    if mode == "dry"
        foreach(p -> println(short(p[1]), "  →  ", short(p[2])), pairs)
        summary(pairs, excluded)
        println("\nDry run: nothing moved. Run with `run` to move.")
    else
        summary(pairs, excluded)
        print("\nMove these $(length(pairs)) paths into $(group)/? Type yes: ")
        if readline() == "yes"
            manifest = joinpath(manifest_dir, "manifest_" * Dates.format(now(), "yyyymmdd_HHMMSS") * ".tsv")
            move_all(pairs, manifest)
            println("Moved $(length(pairs)) paths. Manifest: $manifest")
            println("Next: group = \"$group\" in WAVEGEM.jl for the validation pairs; commit the moved OFastResp_*.db.")
        else
            println("Nothing moved.")
        end
    end
elseif mode == "reverse"
    length(ARGS) == 2 || error("Usage: julia --project=. src/MoveRunGroups.jl reverse <manifest>")
    lines = filter(!isempty, readlines(ARGS[2]))
    pairs = reverse([Tuple(String.(split(l, '\t'))) for l ∈ lines])   # undo in the opposite order
    check_pairs(pairs, 2, 1)                     # destination must exist, the original place be free
    print("Move $(length(pairs)) paths back to the depth level? Type yes: ")
    if readline() == "yes"
        for (src, dst) ∈ pairs
            mkpath(dirname(src))
            mv(dst, src)
        end
        println("Moved $(length(pairs)) paths back. (Empty $(group)/ folders are left; remove them by hand.)")
    else
        println("Nothing moved.")
    end
else
    error("Unknown mode '$mode': use dry (default), run or reverse <manifest>")
end
