# WAVEGEM

**Wave-Group Generation Methodology for the Prediction of Extreme Loads on Offshore Floating
Support Structures.**

WAVEGEM is a Julia research code that identifies the wave groups responsible for extreme
responses of floating offshore wind turbine (FOWT) support structures, and turns them into
**Design Hyper-Groups (DHGs)**: short, deterministic wave inputs that reproduce extreme
responses (e.g. mooring line tension) at a fraction of the cost of long random-sea simulations.

## The pipeline

1. **Sea states.** Random JONSWAP surface elevations are generated for each case
   (Hₛ, Tₚ, γ), 20 runs per case.
2. **Wave propagation.** The elevations are propagated with OceanWave3D (OW3D); the
   elevations at the probes are post-processed.
3. **Structural response.** OpenFAST (OFAST) simulates the FOWT (e.g. the OC4 semi-submersible)
   in those waves. Extreme responses (fairlead tension peaks) are identified.
4. **Decomposition and critical wave events.** A 3rd-order phase-shift decomposition separates
   the linear (1st-order) and nonlinear elevations. The Critical Wave Event (CWE) behind each
   extreme response is cut out using the instantaneous frequency of the linear elevation.
5. **Event reconstruction.** Each CWE is reconstructed by envelope regression with Gaussian
   elementary envelopes (ERGEEs) and focused Gaussian wave groups (ReFoGWs).
6. **Statistics.** Distributions of the CWE and envelope parameters are fitted across all
   cases and stored in SQLite databases.
7. **DHG generation and validation.** Synthetic DHGs are sampled from those distributions,
   simulated again, and their responses compared with the long simulations.

## Where to start

- [Running the code](running.md): how scripts are run and configured.
- [Pipeline scripts](scripts.md): what each script in `src/` does, grouped by stage.
- [Data layout](data.md): the `library/` folder hierarchy and case naming.
- [Database tables](database.md): every SQLite table the code creates.
- [Decision log](decisions.md): methodological and coding decisions, and why they were made.
- [Known issues](issues.md): bugs and loose ends found in the code, to revisit.
- [Function reference](api/index.md): every function in the helper files.

## Building this documentation

From the repository root:

```bash
julia --project=docs -e 'using Pkg; Pkg.instantiate()'   # first time only
julia --project=docs docs/make.jl
```

Then open `docs/build/index.html`. The function reference and database pages are generated
from the source on every build, so rebuild after changing the code.

## Acknowledgement

This project has received funding from the European Union's Horizon 2020 research and
innovation programme under the Marie Skłodowska-Curie Grant Agreement No 101034403
(ONISILOS, University of Cyprus).
