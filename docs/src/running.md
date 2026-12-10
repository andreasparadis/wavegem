# Running the code

## Scripts, not a package

The code in `src/` is a **collection of scripts** plus helper files, not a Julia package with
a public API. Run a script from the Julia REPL, **with the repository root as the working
directory**, using the project environment:

```julia
# shell:  julia --project=.
include("src/SeaState.jl")
```

Paths are built from `pwd()` (see [`paths`](api/directories.md)), so running from any other
folder breaks them.

## Configuration

There are no configuration files. Each script sets its inputs as **globals at the top of the
file**: sea-state parameters, flags, and run, phase and probe identifiers. Edit them there
before running.

- `src/WAVEGEM.jl` is the shared "frontend". It holds the global settings used by many
  scripts (Hₛ, Tₚ, γ, sampling frequency fₛ, return period Tₑ, water depth d, domain length,
  `whichFOWT`, `run_id`, `phi_id`, `prb_id`, the parent folder `pdir`, and the `flong` and
  `fcoff` flags) and computes the derived time limits and paths. Scripts include it with
  `include("WAVEGEM.jl")`.
- `src/DHGen_IO.jl` holds the inputs of the DHG generator (`src/DHGenerator.jl`).

Common identifiers:

| Global | Meaning |
|---|---|
| `pdir` | Parent folder in `library/` (`"SE"`, `"WM"`, `"rand_seas"`, …) |
| `run_id` | Run of a case (1–20) |
| `phi_id` | Phase shift for the decomposition: 0, 1, 2, 3 = original, +π/2, +π, +3π/2 |
| `prb_id` | OceanWave3D probe |
| `whichFOWT` | 1: OC4 semi-sub, 2: Mikes, 3: NREL OC4 semi-sub, 4: IEA UMaine semi-sub |
| `flong` | Long (3-hour) simulation |
| `fcoff` | Fixed cut-off frequency (`true`) or one that depends on fₚ |

## Helper files

Functions live in `src/func/` and are pulled into a script with `include(...)`, for example
`include("func/wave_theory.jl")`. The helper files do not load packages themselves: the
calling script must `using` what they need (SQLite, DataFrames, FFTW, DSP, …). The project
environment (`Project.toml`, `Manifest.toml`) has all of them.

`Revise` is in the environment: `includet("src/func/wave_theory.jl")` keeps a helper file's
functions up to date while you edit it.

## Tests

Run the test suite from the repository root:

```bash
julia --project=. test/runtests.jl
```

It takes about 30 s and needs no simulation data: it uses synthetic input and temporary
databases. It covers the database layer (all schemas, writers and readers), case names, time
limits, the JONSWAP spectrum, dispersion, focused groups and NewWave, the Gaussian envelope
regression and the differentiation and integration helpers. Known bugs listed in
`docs/issues.md` are marked `@test_broken`. The former exploratory scripts are kept locally
in `sandbox/`, which git ignores.

## Conventions

- Physical quantities use **Unicode names** (`Hₛ`, `Tₚ`, `γ`, `ρ`, `fᶜᵘᵗ`, `Nᴰᴴᴳ`, …).
  Database columns use ASCII names instead (see [Library notes](library_notes.md)).
- SI units throughout; comments give units in `[brackets]`.
- Plotting uses `Plots.jl` with the GR backend, Computer Modern fonts and
  `ColorSchemes.darkrainbow`; `PGFPlotsX` for publication figures.
- Files ending in `_V02` are newer versions of the same stage.
- `if … end` blocks rather than the ternary `cond ? a : b`.
