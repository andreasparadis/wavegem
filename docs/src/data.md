# Data layout

All simulation data, results and databases live under `library/`. Only part of it is in git:
the code and input files and the `*.db` databases under `library/SE/`. Everything else
(simulation output, figures) is too large and stays local.

## Folder hierarchy

```text
library/<pdir>/<case>/<run_id>/<phi_id>/postOW3D/<probe>/     OceanWave3D elevations
library/<pdir>/<case>/<run_id>/<phi_id>/postOFAST/            OpenFAST outputs
library/<pdir>/<case>/<run_id>/Decomposition/                 decomposed elevations (eta0–3, eta_nln, eta_lin)
library/<pdir>/<case>/<run_id>/Decomposition/events/<evid>/   one folder per critical wave event
```

In the current cases a depth folder sits between case and run, and per-case summaries are
kept in run `0`, e.g.:

```text
library/SE/LAE/d100m/<run>/0/postOFAST/1_OC4Semi/MaxFair/
library/SE/LAE/d100m/0/1_OC4Semi/OFastResp_Hs5_Tp8.db
```

[`paths`](api/directories.md) builds these paths from the global identifiers.

## Parent folders (`pdir`)

| Folder | Contents |
|---|---|
| `SE` | Surface elevation from a Julia random sea state (JONSWAP realisation), the main data set |
| `WM` | Wavemaker signal input |
| `JS` | JONSWAP input to OceanWave3D |
| `rand_seas`, `linear` | Random and linear seas |
| `DHGs` | Design Hyper-Groups, per FOWT model (`1_OC4Semi`, `2_Mikes`, `3_OC4Semi_OG`, `4_IEA_UMaineSemi`) |
| `HyperGroups` | Hyper-group runs |
| `UCL`, `DS_Strath` | Experimental data sets |
| `databases` | Database documentation: `CreateTables.sql`, flowchart, `var_naming` |

## Case names

A case is one sea state (Hₛ, Tₚ, γ), named by `js_case` (in `src/func/directories.jl`):
`L` for a long (3-hour) simulation, then a letter for Tₚ (A = 8 s, B = 9 s, … I = 16 s) and a
letter for Hₛ (A = 1 m, B = 2 m, … L = 12 m). Non-integer values give names like
`JS_125m_850s`. The seven main cases are:

| Case | Hₛ [m] | Tₚ [s] |
|---|---|---|
| LAE | 5 | 8 |
| LAF | 6 | 8 |
| LCF | 6 | 10 |
| LCG | 7 | 10 |
| LCH | 8 | 10 |
| LEG | 7 | 12 |
| LEH | 8 | 12 |

Further cases (e.g. `LGJ`: Hₛ = 10 m, Tₚ = 14 s; `LIL`: Hₛ = 12 m, Tₚ = 16 s) also have 200 m depth
runs (`d200m`). `library/README.md` (see [Library notes](library_notes.md)) describes the same rule, the
folder levels and the OW3D files.

## Databases

Paths below are relative to `library/SE/<case>/d100m/0/<FOWT>/` (the per-case summary folder)
unless they start with `library/`.

| Database | Where | Contents |
|---|---|---|
| `OFastResp_Hs<H>_Tp<T>.db` | case folder, written by `BatchPostOFast.jl` | Long full-sea-state runs: sea-state features (`inp_sea_state`), response statistics (`resp_stats`), thresholds and peak fits (`thres_peaks_dist`), extremes of each CET (`resp_extremes`, `ext_resp_stats`). Files from before 2026-12-13 also hold the DHG responses; variants `_ReFoGWs`, `_NCDHGs`, `_E15` are old input-set files |
| `HyperGroupsResp_Hs<H>_Tp<T>.db` | `HyperGroupsResponse/`, written by `PostOFastCalibration.jl`, `PostOFastValidation.jl` | Responses to input wave trains, a table pair (`_nln_resp`, `_lin_resp`) per set: `dhg_*` (unscreened DHGs), `dhg_e99_*` (a-priori energy screening) keyed by `(case_id, dhg_id)`; `refogws_*`, `refogws_p1_*` and `cwe_iso_*` (the exact CWEs run from rest, since 2026-12-19) keyed by the event `(run_id, local_id)`; peak tension and its time, wave parameters normalised by the equivalent JONSWAP of the case. `newwave`: the NewWave of the case and its response. `state_snapshots` (since 2026-12-19, `StateSnapshots.jl`): surge, heave, pitch and their rates at the start and the response peak of each run of a set and of each CWE in its long run (the start there: the instant at which the runs of its window start from rest). One file per set in the case folder, `ncdhg_*` for the unscreened and `dhg_*` for the screened DHGs, NewWave normalisation, until 2026-12-14 |
| `CWEs_<case>.db` | written by `Events.jl` | Critical wave events of every CET (`CET` column in the keys): time histories with the CWE limits, skipped events, parameters of the nonlinear and linear elevations (`params_nln`, `params_lin`) |
| `ERGEEs_<case>.db` | `CWEs/<CET label>/`, written by `BatchERGEEs.jl` | Envelope regression of each CWE of one CET: event (`cwe_pars`) and GEE (`gee_pars`) parameters, normalised; the GEE parameters in physical units (`gee_pars_dim`); intervals between GEE centres (view `peak_intervals`) |
| `ReEvent_<case>.db` | `CWEs/<CET label>/`, written by `BatchReEvent.jl` | Reconstruction of each CWE of one CET: the hyper-group records (CWE, ReFoGWs, ReFoGWs_P1; `time_histories`) and their errors over the band (`recon_stats`) |
| `CleanDsets_*.db` | `CleanDatasets/P1`, `P2`, written by `BatchCleanDatasets.jl` | Data sets for the statistics (per pass): every event, GEE and interval with its key and a `kept` flag, the conditioning outcome per event (`event_flags`) and its settings (`conditioning`). In `V02/P1`, `P2` until 2026-12-14 |
| `ERGEEsStats_*.db` | `StatsERGEEs/P1`, `P2` (was `V02/P1`, `P2`) | Fitted distributions |
| `HG_Resp*.db` | `library/SE/<case>/d100m/<run>/0/postOFAST/<FOWT>/MaxFair/` | Hyper-group responses per run |
| `CleanDsets.db`, `ERGEEsStats.db`, `DHGModel.db`, `<Set>_post.db` | `library/SE/TotStats/<FOWT>/<script>/P<fgee>/` (`AggregateCleanDBs`, `StatsERGEEs`, `FitDHGModel`, `PostOFastCalibration`; figures in `figures/`); validation chain `TotStats/<FOWT>/PostOFastValidation/` | Combined over all cases (was `TotStatsV02/P<fgee>/`). `DHGModel.db` (`FitDHGModel.jl`, since 2026-12-15; in `FitDHGModel/P<fgee>/<variant>/`, `binned` or `direct`): the conditional models of the GEE parameters (`cond_models`, `cond_coefs`, `cond_bins`), the marginals of t̅ᶜ_d and Δt̅ᶜ_d, the most probable values and the crest lag `tlag` of the phase model the generator reads. `<Set>_post.db` (`DHGs`, `DHGs_E99`, `ReFoGWs`, `ReFoGWs_P1`): one row per case of the set's GEV fits (all trains, post-hoc screened), the long-run GEV, power law, breaking counts; `NCDHGs_post.db` until 2026-12-14 |
| `DHG_Hs<H>_Tp<T>.db` | `library/DHGs/<FOWT>/<set>/` (`DHGs`, `DHGs_E99`; in `library/DHGs/<FOWT>/` until 2026-12-16) | Generated Design Hyper-Groups |

The columns of every table are on the [Database tables](database.md) page.
