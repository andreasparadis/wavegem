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

- `src/WAVEGEM.jl` is the shared "frontend" of settings that do not depend on the case:
  physics and domain (ρ, g, Ldom), sampling frequency fₛ, return period Tₑ, nominal γ₀,
  `whichFOWT` and the FOWT table (depth, natural periods, Fᵢʳᵉᶠ), `phi_id`, `prb_id`, the
  parent folder `pdir`, the `flong`, `fcoff`, `fgamma` flags, the calibration `cases`, and the
  per-stage flags and solver settings. Scripts include it with `include("WAVEGEM.jl")`.
- What depends on the case (γ, fcut, Tᵢ, tₑ, the decomposition record tstart–tend, case
  names, paths) comes from `WAVEGEM.case(Hₛ, Tₚ; run_id)` (`src/func/case_setup.jl`). Batch
  scripts call it once per case.
- `src/SingleRun.jl` is the frontend of the single-run scripts (`SeaState`, `Decomposition`,
  `ExtremeWaveStats`, `PostOpenFast`, and for now `Events`): set the case
  (Hₛ, Tₚ), `run_id` and `evID` there. It calls `WAVEGEM.case` and gives the scripts the
  same names they used to read from `WAVEGEM.jl` (`GlobInp0`, `GlobInp1`, `GlobPaths`,
  `tstart`, `tend`, `SeaStateInp`, `ERGEEsInp`, …). Include it after `WAVEGEM.jl`.
- `src/DHGen_IO.jl` holds the inputs of the DHG generator (`src/DHGenerator.jl`); the model
  it samples comes from `DHGModel.db` (`src/FitDHGModel.jl`), of the variant `model_variant`
  (`direct` or `binned`, the folder `FitDHGModel/P<fgee>/<variant>/`).

Common identifiers:

| Global | Meaning |
|---|---|
| `pdir` | Parent folder in `library/` (`"SE"`, `"WM"`, `"rand_seas"`, …) |
| `run_id` | Run of a case (1–20) |
| `phi_id` | Phase shift for the decomposition: 0, 1, 2, 3 = original, +π/2, +π, +3π/2 |
| `prb_id` | OceanWave3D probe |
| `whichFOWT` | 1: OC4 semi-sub, 2: Mikes, 3: NREL OC4 semi-sub, 4: IEA UMaine semi-sub |
| `flong` | Long (3-hour) simulation |
| `fcoff` | Fixed cut-off frequency 1/Tₑ + 1/2 (`true`) or 5/Tₚ |
| `fgamma` | γ from the DNV formula (`true`; always at d = 200 m) or the nominal γ₀ |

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
