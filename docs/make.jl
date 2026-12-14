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
#   - docs/methodology.md, docs/decisions.md and docs/issues.md are copied in as the
#     "Methodology", "Decision log" and "Known issues" pages;
#   - the function reference and the database tables are generated from the source files
#     by docs/generate.jl (the code is parsed, not loaded, so no project packages are needed);
#   - the library notes: library/README.md, plus library/databases/var_naming if present.
# Only docs/build/ is written, and it is git-ignored.

using Documenter

include(joinpath(@__DIR__, "generate.jl"))

const ROOT = normpath(joinpath(@__DIR__, ".."))
const STAGE = mktempdir()

# ------------------------------------------------------------------------------------------
# 1. Hand-written pages and the decision log
cp(joinpath(@__DIR__, "src"), STAGE; force = true)
mkpath(joinpath(STAGE, "api"))
for page in ("methodology.md", "decisions.md", "issues.md")
    cp(joinpath(@__DIR__, page), joinpath(STAGE, page); force = true)
end

# ------------------------------------------------------------------------------------------
# 2. Function reference, one page per helper file
#    (file, blurb) in the order they appear in the navigation
const HELPERS = [
    ("src/func/wave_theory.jl", "Linear and second-order wave theory: dispersion, random seas, NewWave, wave groups, wave heights, groupiness (Goda, SIWEH) and spectral parameters of wave events."),
    ("src/func/jonswap.jl", "JONSWAP spectrum, DNV γ, spectrum on a given frequency grid and fitting γ to a measured spectrum."),
    ("src/func/signal_processing.jl", "Spectra (FFT, Welch PSD), filtering, Hilbert transform and instantaneous frequency, and the 3rd-order phase-shift decomposition."),
    ("src/func/event_proc.jl", "Critical wave event (CWE) identification: event windows and the instantaneous-frequency band (`in_freq_band`, `cwe_bounds`)."),
    ("src/func/decomposition.jl", "Decomposition of one run (`truncate_record`, `decompose_run`) and what `BatchDecomposition.jl` stores of it: component spectra and parameters, γ fit, git state."),
    ("src/func/peak_detect.jl", "Peak and maxima detection in time series."),
    ("src/func/fugees.jl", "Focused Gaussian elementary envelopes and wave groups (ERGEEs / ReFoGWs)."),
    ("src/func/gausgress.jl", "Envelope regression with Gaussian elementary envelopes."),
    ("src/func/cosgress.jl", "Envelope regression with cosine elementary envelopes (variant of `gausgress.jl`)."),
    ("src/func/runge_kutta.jl", "Runge–Kutta integrators used by the envelope regressions."),
    ("src/func/stat_process.jl", "Sample statistics, outlier removal, distribution fitting, copulas and plotting of distributions."),
    ("src/func/openfast.jl", "OpenFAST output processing: mooring tension, response envelopes, channel statistics."),
    ("src/func/hgresp_io.jl", "Database and file I/O shared by `PostOFastCalibration.jl` and `PostOFastValidation.jl`: NewWave of a case, set responses, set statistics, figures."),
    ("src/func/text_process.jl", "Reading and writing text files: fixed-width outputs, OceanWave3D input files."),
    ("src/func/directories.jl", "Library paths (`paths`), folder creation, case naming and file gathering."),
    ("src/func/calc_globals.jl", "Time limits derived from the global sea-state settings."),
    ("src/func/SQLiteSchemas.jl", "Database schemas: the `init_*_db` functions that create the tables of each database. Loaded by the scripts through `include(\"func/SQLiteQueries.jl\")`, which includes the three SQLite files."),
    ("src/func/SQLitePopulate.jl", "Functions that write rows into the database tables (`add_*`), plus a generic `insert_rows`. Loaded through `SQLiteQueries.jl`."),
    ("src/func/SQLiteQuery.jl", "Functions that read the databases (`read_*`), plus a generic `query_table`. Loaded through `SQLiteQueries.jl`."),
    ("src/DHGFunctions.jl", "Functions of the Design Hyper-Group generator (`DHGenerator.jl`)."),
    ("src/HyperGroupsResponse.jl", "Stage module of the hyper-group responses: train response with JONSWAP normalisation, set statistics (power law, GEV, F99 truncation, breaking), NewWave reference and figures."),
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
    write_db_page(io, ROOT, ["src/func/SQLiteSchemas.jl", "src/func/SQLitePopulate.jl", "src/func/SQLiteQuery.jl", "src/DHGFunctions.jl"])
end

# ------------------------------------------------------------------------------------------
# 4. Library notes: library/README.md (tracked) and the database variable naming (local)
open(joinpath(STAGE, "library_notes.md"), "w") do io
    readme = joinpath(ROOT, "library", "README.md")
    if isfile(readme)
        text = read(readme, String)
        # Use the page title of the site; keep the rest of the file as it is
        println(io, replace(text, r"^# .*\n" => "# Library notes\n\n*From `library/README.md`.*\n"; count = 1))
    else
        println(io, "# Library notes\n\n`library/README.md` not found.\n")
    end
    p = joinpath(ROOT, "library", "databases", "var_naming")
    if isfile(p)
        println(io, "\n## Database variable naming\n\n*`library/databases/var_naming`*\n\n```text\n", rstrip(read(p, String)), "\n```\n")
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
        "Methodology" => "methodology.md",
        "Decision log" => "decisions.md",
        "Known issues" => "issues.md",
        "Function reference" => ["Overview" => "api/index.md", api_pages...],
        "Library notes" => "library_notes.md",
    ],
)

rm(STAGE; recursive = true, force = true)
println("\nDocumentation built: ", joinpath(@__DIR__, "build", "index.html"))
