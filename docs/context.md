# WAVEGEM

Julia research code for the WAVEGEM project: generating Design Hyper-Groups (DHGs) to 
predict extreme loads on floating offshore wind turbine (FOWT) support structures. 
Pipeline: JONSWAP sea states → OceanWave3D (OW3D) simulations →
OpenFAST (OFAST) responses → decomposition / critical-event identification → statistics →
probabilistic DHG generation.

## How the code is run
- This is a **collection of scripts**, not a package with a public API. Scripts are run from
  the Julia REPL **with the repo root as working directory**: `julia --project=.` then
  `include("src/<Script>.jl")`. Paths are built from `pwd()`, so running from elsewhere breaks.
- Inputs (sea-state parameters, flags, run/phase/probe IDs) are **globals edited at the top of
  each script**, or in an input module (e.g. `src/DHGen_IO.jl` for `src/DHGenerator.jl`).
  `src/WAVEGEM.jl` is the "frontend" holding shared globals; it is not a proper module entry point.
- Shared helpers live in `src/func/` and are pulled in with `include(...)`:
  `directories.jl` (`paths`, `make_dirs`, case naming), `wave_theory.jl`, `jonswap.jl`,
  `signal_processing.jl`, `stat_process.jl`, `event_proc.jl`, `openfast.jl`, `SQLite*.jl`.
- `Revise` is a dependency; prefer `includet` when iterating on helper files.

## Tests
- `test/` holds **standalone exploratory scripts**, not a test suite (there is no `runtests.jl`
  and no CI). Don't assume `] test` works. Verify changes by running the relevant script.

## Data layout (`library/`)
- Folder hierarchy: `library/<pdir>/<case>/<run_id>/<phi_id>/{postOW3D,postOFAST}` plus
  `<run_id>/Decomposition/{Figures,events/<evid>}`. See `library/directory_tree`.
- Case codes (e.g. `LAF`): naming explained in `library/FF_notation`.
- `phi_id` 0–3 = phase shifts (0 = original/random, then successive π/2 shifts);
  `prb_id` selects the OW3D probe position.
- Acronyms (ERGEEs, ReFoGWs, CWE, …): `library/acronyms`.
- SQLite databases: schema/docs in `library/databases/` (`CreateTables.sql`,
  `var_naming` maps math symbols ↔ ASCII column names). Helpers in `src/func/SQLite*.jl`.
- **Git tracks only `library/SE/**` code/input files and `*.db`**; everything else in
  `library/` is ignored (large simulation output). Never commit simulation output or figures there.

## Conventions
- Physics notation uses **Unicode identifiers** (`Hₛ`, `Tₚ`, `γ`, `ρ`, `fᶜᵘᵗ`, `Nᴰᴴᴳ`, …).
  Keep using them in code; use the ASCII names from `var_naming` only for database columns.
- SI units throughout; comments note units in `[brackets]`.
- Plotting: `Plots.jl` with the GR backend, Computer Modern fonts, `ColorSchemes.darkrainbow`;
  `PGFPlotsX` for publication figures.
- Files with `_V02` suffixes are newer revisions of the same stage; check which one is in use
  before editing.

## Known issues
- Bugs and loose ends are logged in `docs/issues.md` (file:line, function, what is wrong,
  effect, date found). When you notice one while working on something else, add it there
  instead of fixing it unasked. Remove an entry once it is fixed.

## Documentation
- Documenter.jl site: `julia --project=docs docs/make.jl` from the repo root, output in
  `docs/build/` (git-ignored). Hand-written pages are in `docs/src/`; the function reference and
  database tables are generated from the source by `docs/generate.jl`, which parses the code
  without loading it. Describe a function with a docstring or a comment directly above it.
  When adding, renaming or retiring a script, update `docs/src/scripts.md`.

## Decision log
- Architectural and methodological decisions (and why) are recorded in `docs/decisions.md`.
  Read it before changing a pipeline stage; add an entry when a new decision is made.
