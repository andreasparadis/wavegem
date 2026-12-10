# make.jl: builds the WAVEGEM documentation with Documenter.jl.
#
# Run from the repository root:
#     julia --project=docs docs/make.jl
# First time only:
#     julia --project=docs -e 'using Pkg; Pkg.instantiate()'
# Then open docs/build/index.html in a browser.
#
# How it works: the pages are assembled in a temporary folder, never in the repository.
#   - the hand-written pages in docs/src/ are copied as they are;
#   - docs/decisions.md and docs/issues.md are copied in as the "Decision log" and
#     "Known issues" pages;
#   - the function reference and the database tables are generated from the source files
#     by docs/generate.jl (the code is parsed, not loaded, so no project packages are needed);
#   - the library notes (library/directory_tree, FF_notation, acronyms) are included if present.
# Only docs/build/ is written, and it is git-ignored.

using Documenter

include(joinpath(@__DIR__, "generate.jl"))

const ROOT = normpath(joinpath(@__DIR__, ".."))
const STAGE = mktempdir()

# ------------------------------------------------------------------------------------------
# 1. Hand-written pages and the decision log
cp(joinpath(@__DIR__, "src"), STAGE; force = true)
mkpath(joinpath(STAGE, "api"))
for page in ("decisions.md", "issues.md")
    cp(joinpath(@__DIR__, page), joinpath(STAGE, page); force = true)
end

# ------------------------------------------------------------------------------------------
# 2. Function reference, one page per helper file
#    (file, blurb) in the order they appear in the navigation
const HELPERS = [
    ("src/func/wave_theory.jl", "Linear and second-order wave theory: dispersion, random seas, NewWave, wave groups, wave heights, groupiness (Goda, SIWEH) and spectral parameters of wave events."),
    ("src/func/jonswap.jl", "JONSWAP spectrum, DNV γ, spectrum on a given frequency grid and fitting γ to a measured spectrum."),
    ("src/func/signal_processing.jl", "Spectra (FFT, Welch PSD), filtering, Hilbert transform and instantaneous frequency, and the 3rd-order phase-shift decomposition."),
    ("src/func/event_proc.jl", "Critical wave event (CWE) identification: event windows, the instantaneous-frequency band (`in_freq_band`, `cwe_bounds`) and per-run decomposition."),
    ("src/func/peak_detect.jl", "Peak and maxima detection in time series."),
    ("src/func/fugees.jl", "Focused Gaussian elementary envelopes and wave groups (ERGEEs / ReFoGWs)."),
    ("src/func/gausgress.jl", "Envelope regression with Gaussian elementary envelopes."),
    ("src/func/cosgress.jl", "Envelope regression with cosine elementary envelopes (variant of `gausgress.jl`)."),
    ("src/func/runge_kutta.jl", "Runge–Kutta integrators used by the envelope regressions."),
    ("src/func/stat_process.jl", "Sample statistics, outlier removal, distribution fitting, copulas and plotting of distributions."),
    ("src/func/openfast.jl", "OpenFAST output processing: mooring tension, response envelopes, extreme events."),
    ("src/func/text_process.jl", "Reading and writing text files: fixed-width outputs, OceanWave3D input files."),
    ("src/func/directories.jl", "Library paths (`paths`), folder creation, case naming and file gathering."),
    ("src/func/calc_globals.jl", "Time limits derived from the global sea-state settings."),
    ("src/func/SQLiteQueries.jl", "**The database module in use** (included by the scripts): schemas (`init_*_db`), insert (`add_*`) and read (`read_*`) functions for every database."),
    ("src/func/SQLiteSchemas.jl", "Schemas split out of `SQLiteQueries.jl`. **Not included by any script at present**; may lag behind `SQLiteQueries.jl`."),
    ("src/func/SQLitePopulate.jl", "Insert functions split out of `SQLiteQueries.jl`, plus a generic `insert_rows`. **Not included by any script at present.**"),
    ("src/func/SQLiteQuery.jl", "Read functions split out of `SQLiteQueries.jl`, plus a generic `query_table`. **Not included by any script at present.**"),
    ("src/DHGFunctions.jl", "Functions of the Design Hyper-Group generator (`DHGenerator.jl`)."),
    ("src/DWGenerator.jl", "Function definitions at the top of the design-wave generator script."),
]

api_pages = Pair{String,String}[]
counts = Pair{String,Int}[]
for (rel, blurb) in HELPERS
    name = splitext(basename(rel))[1]
    page = joinpath("api", name * ".md")
    fns = open(joinpath(STAGE, page), "w") do io
        write_api_page(io, rel, joinpath(ROOT, rel), blurb)
    end
    push!(api_pages, basename(rel) => page)
    push!(counts, rel => length(fns))
end

open(joinpath(STAGE, "api", "index.md"), "w") do io
    println(io, """
    # Function reference

    Generated from the source on every build. Most functions have no docstring, so each
    entry shows the **comments** written above or at the start of the function, its
    **signature** and its **last `return` line**, quoted from the code, plus the file and line.
    A docstring, where there is one, is shown in full. To improve an entry, add a docstring
    or a comment above the function in the source and rebuild.

    | File | Functions | Contents |
    |---|---|---|""")
    for ((rel, blurb), (_, n)) in zip(HELPERS, counts)
        page = splitext(basename(rel))[1] * ".md"
        println(io, "| [`", rel, "`](", page, ") | ", n, " | ", blurb, " |")
    end
end

# ------------------------------------------------------------------------------------------
# 3. Database tables
open(joinpath(STAGE, "database.md"), "w") do io
    write_db_page(io, ROOT, ["src/func/SQLiteQueries.jl", "src/DHGFunctions.jl", "src/DWGenerator.jl"])
end

# ------------------------------------------------------------------------------------------
# 4. Library notes (local files; library/ is not in git, so they may be missing)
open(joinpath(STAGE, "library_notes.md"), "w") do io
    println(io, "# Library notes\n")
    println(io, "The plain-text notes kept in `library/`, included verbatim at build time.\n")
    for (f, title) in [("directory_tree", "Directory tree"), ("FF_notation", "File and folder notation"),
                       ("acronyms", "Acronyms"), ("databases/var_naming", "Database variable naming"),
                       ("OCW3D_output_filenames.txt", "OceanWave3D output files")]
        p = joinpath(ROOT, "library", f)
        if isfile(p)
            println(io, "## ", title, "\n\n*`library/", f, "`*\n\n```text\n", rstrip(read(p, String)), "\n```\n")
        end
    end
end

# ------------------------------------------------------------------------------------------
makedocs(
    sitename = "WAVEGEM",
    authors = "Andreas Paradeisiotis",
    root = @__DIR__,
    source = STAGE,
    build = joinpath(@__DIR__, "build"),
    remotes = nothing,
    checkdocs = :none,
    format = Documenter.HTML(prettyurls = false, repolink = nothing, size_threshold = 2^21, size_threshold_warn = 2^20),
    pages = [
        "Home" => "index.md",
        "Running the code" => "running.md",
        "Pipeline scripts" => "scripts.md",
        "Data layout" => "data.md",
        "Database tables" => "database.md",
        "Decision log" => "decisions.md",
        "Known issues" => "issues.md",
        "Function reference" => ["Overview" => "api/index.md", api_pages...],
        "Library notes" => "library_notes.md",
    ],
)

rm(STAGE; recursive = true, force = true)
println("\nDocumentation built: ", joinpath(@__DIR__, "build", "index.html"))
