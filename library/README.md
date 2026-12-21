# WAVEGEM library

Notes on the data kept in `library/`: folder layout, case naming, the OceanWave3D (OW3D)
input and output files, and acronyms. Checked against the code on 2026-12-10. Git tracks only
this file and, under `library/SE/`, code/input files and `*.db` databases; the simulation
output is local.

## Folder layout

Built by `paths` in `src/func/directories.jl` (`libpath = <repo>/library`):

```text
library/
├── SE/                              wave type in OW3D (see "OW3D wave types")
│   ├── <case>/                      one JONSWAP sea state, e.g. LAE (see "Case names")
│   │   └── d<depth>m/               water depth: d100m, d200m
│   │       ├── <run>/               run number, 1, 2, … (the pipeline uses runs 1–20)
│   │       │   ├── <phi_id>/        phase shift: 0 = original, 1, 2, 3 = shifts of π/2, π, 3π/2
│   │       │   │   ├── postOW3D/<probe>/      OW3D time series at a probe (see "OW3D output files")
│   │       │   │   └── postOFAST/<FOWT>/      OpenFAST output and post-processing
│   │       │   └── Decomposition/   eta0–eta3, eta_nln, eta_lin, sim_pars, Full.Elev,
│   │       │                        Figures/, events/
│   │       ├── validation/          run group of the validation pairs (below)
│   │       └── 0/                   run "0" = summary folder of the case
│   │           └── <FOWT>/          OFastResp_<label>.db, CWEs/, one folder per stage:
│   │                                CleanDatasets/P<fgee>/, StatsERGEEs/P<fgee>/,
│   │                                HyperGroupsResponse/ (HyperGroupsResp_<label>.db,
│   │                                MaxFair/: NewWave.Elev, outD_NewWave, set folders
│   │                                DHGs/, DHGs_E99/ (outD_DHG<n>), ReFoGWs/, ReFoGWs_P1/
│   │                                (outD_EV<run>_<id>_<set>), written by ofpipe); old: V02/
│   │                                CWEs/: CWEs_<label>.db and <case_str>/EV_<run>_<id>/
│   │                                (event figures; <module>/ outputs, e.g. ERGEEs/)
│   └── TotStats/<FOWT>/<script>/[P<fgee>]/   databases combined over all cases, one folder
│                                    per FOWT and writing script, figures in figures/
│                                    (e.g. 1_OC4Semi/StatsERGEEs/P1/, 3_OC4Semi_OG/PostOFastValidation/)
├── databases/                       CreateTables.sql, var_naming
└── DHGs/<FOWT>/                     generated Design Hyper-Groups (DHG_<case>.db)
```

- **Run groups** (since 2026-12-21, `docs/plan.md` 4f, `docs/decisions.md` "Run groups"): a
  group is a folder `<case>/d<depth>m/<group>/` with its own `<run>/` folders and `0/` summary
  folder, laid out as above, for runs made with other settings than the calibration chain.
  The OW3D output stays at the depth level for every group (`<run>/<phi_id>/` with `postOW3D/`,
  `eta_t`, `phi`, `u`, `Potential`; `RUN_INFO`; `<run>/Decomposition/eta0`–`eta3`). In the
  group: `<group>/0/` (`Decomp_<label>.db`, `<FOWT>/`), `<group>/<run>/<phi_id>/postOFAST/<FOWT>/`,
  `<group>/<run>/Decomposition/Figures/`; outside the library `ExtElev/<case>/d<depth>m/<group>/`
  and `out/<FOWT>/<case>/<group>/`. The group is `group` of `src/WAVEGEM.jl` (`""` = the depth
  level) and ofpipe's `--group`. One group so far, `validation/`: the validation-only sea states
  (LEF, LGJ, LIL at d100m with FOWT 1; LCF, LEF, LGJ, LIL at d200m with FOWTs 3 and 4), moved
  by `src/MoveRunGroups.jl` (manifest in `library/run_groups/`). The calibration sea states stay
  at the depth level, and LIL d200m run 100 too.
- `<label>` is `Hs<Hₛ>_Tp<Tₚ>`, e.g. `OFastResp_Hs5_Tp8.db`.
- `<FOWT>`: `1_OC4Semi`, `2_Mikes`, `3_OC4Semi_OG`, `4_IEA_UMaineSemi` (`whichFOWT` = 1–4; FOWTs 3
  and 4 use 200 m depth).
- `<probe>`: `x0`, then 5 %, 35 % and 50 % of the domain length `Ldom`, rounded up to 10 m
  (`x100`, `x700`, `x1000` for `Ldom` = 2000 m). Selected by `prb_id` = 1–4.
- `P<fgee>`: which GEEs the statistics use: `P1` 1st pass only, `P2` 2nd pass only, `P12` all.
- The `<phi_id>` sign: `src/func/directories.jl` documents the shifts as −π/2, −π, −3π/2,
  `src/WAVEGEM.jl` as +π/2, +π, +3π/2.
- OW3D runs are written to `~/OW3D_Out/WAVEGEM/<same run path>` and OpenFAST runs to
  `~/OpenFAST_Simulations`, outside the repository.

## Case names

Given by `js_case(Hₛ, Tₚ, γ, flong)` in `src/func/directories.jl`:

```text
LEG
|||
|| '-> Hs letter
| '-> Tp letter
 '-> L = long (3-hour) simulation; omitted for short ones
```

| Letter | A | B | C | D | E | F | G | H | I | J | K | L |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Tₚ [s] | 8 | 9 | 10 | 11 | 12 | 13 | 14 | 15 | 16 | | | |
| Hₛ [m] | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 |

- Examples: `LAE` = Tₚ 8 s, Hₛ 5 m; `LEG` = Tₚ 12 s, Hₛ 7 m; `LIL` = Tₚ 16 s, Hₛ 12 m.
- γ is not part of the name: the existing cases use γ = 3.3, new cases the DNV γ (see
  `docs/decisions.md`).
- Non-integer Hₛ or Tₚ give `JS_<100·Hₛ>m_<100·Tₚ>s`, e.g. `JS_125m_850s`.
- Calibration cases: LAE, LAF, LCF, LCG, LCH, LEG, LEH.
- Superseded notation: the 2nd letter once encoded a Tₚ and γ pair (A: 8 s/3.3, B: 9 s/3.3,
  C: 10 s/3.3, D: 8 s/2, E: 8 s/5). Folders in use follow the table above.

## OW3D wave types (parent folders)

| Folder | Meaning |
|---|---|
| `SE` | Surface elevation from a Julia random sea state (JONSWAP realisation), fed to OW3D as a wave file |
| `JS` | JONSWAP generated by OW3D itself |
| `WM` | Wavemaker signal (u) |
| `rand_seas` | Random seas (named in `paths` as a possible parent folder) |

A `PM` (Pierson–Moskowitz) type was planned but has no folder. Other top-level folders
(`DS_Strath`, `HyperGroups`, `JFM`, `linear`, `Other`, `UCL`) are not described in these notes.

## OW3D input file (`OceanWave3D.inp`)

Written by `write_ow3d_inp` in `src/func/text_process.jl`; `read_ow3d_inp` prints a summary of
one. The files used have 23 lines; each line ends with a `#` comment naming its values.

| Line | Values |
|---|---|
| 1 | Header (e.g. `SE_JS_6.0m_12.0s`) |
| 2 | IC — IncWaveType — accel_tol_fact |
| 3 | Lx — Ly — Lz — Nx — Ny — Nz — GridX — GridY — GridZ — GhostGridX — GhostGridY — GhostGridZ (— optional bathymetry file) |
| 4 | alpha — beta — gamma — alphaprecond — betaprecond — gammaprecond |
| 5 | Nsteps — dt — time-integration scheme — CFL — RK4 extrapolation on/off |
| 6 | gravitational acceleration — water density |
| 7 | solver — GMRES preconditioning — coarsening strategy — GMRES max iterations — relative tolerance — maxit — cycle type — pre-smoothings — post-smoothings — MG max grids — DOF breakeven |
| 8 | Stream-function parameters: H — h — L — T — WAVELorPER — uEorS — EorS — nsteps — maxiter |
| 9 | StoreDataOnOff — formattype — iKinematics — nOutFiles |
| 10–14 | One output range per kinematics file (nOutFiles = 5): xbeg — xend — xstride — ybeg — yend — ystride — tbeg — tend — tstride |
| 15 | LinearONOFF — PressureTermONOFF |
| 16 | SG filter on/off — filter half width — poly order — sigma_filt(1) — sigma_filt(2) — sigma_filt(3) |
| 17 | relaxation zones on/off — transient (ramp) time — no. of zones — XorY — (unknown) |
| 18 | Wave generation zone: x1 — x2 — y1 — y2 — ftype — param — XorY — WavegenONOFF — XorYgen — degrees (IC rotation) |
| 19 | Wave absorption zone: same values as line 18 |
| 20 | PDampingOnOff — number of zones |
| 21 | Damping zone: x1 — x2 — y1 — y2 — gamma0 — Gamma0 — i_damperType |
| 22 | Curvilinear on/off |
| 23 | Wave type id — Tp — Hs — d — max(kh) — seed1 — seed2 — xgenwave — ygenwave — wave file (or γ) |

Settings written by `write_ow3d_inp`: IC = 0, IncWaveType = 2, fully nonlinear
(LinearONOFF = 1), no pressure term, SG filtering on, two relaxation zones of length λ⁺/2
(generation at the start of the domain, absorption at the end), no pressure damping,
Cartesian grid, wave type id 2 reading the wave file `wavein` (`eta` in the runs). Output ranges (lines 10–14): time
series at the four probes, and the whole free surface at the last time step.

### Values

**Line 2.**
- IC (initial conditions, `SetupInitialConditions.f90`): −1 read from `OceanWave3D.init`
  (not for curvilinear grids); 0 set by PressureTermOnOff (0 still water, 1 2D stationary
  Gaussian hump, 2 3D moving Gaussian hump, 3 3D moving tanh hump, 4 3D moving cos² ship-like
  shape); 1–17 built-in test cases (1 mildly nonlinear standing wave, deep water (Agnon &
  Glozman 1996); 2 shallow to deep water (3D); 3 Whalin (3D); 4 deep water, flat bottom, linear
  standing wave; 5 shallow water, flat bottom; 6 shallow to deep water; 7 flat bottom, depth from
  the SF wave; 8 linear standing wave (2D) in rotated curvilinear space; 9 Berkhoff (3D);
  10 SWENSE, flat bottom; 11 semicircular channel; 12 flat bottom, convergence check;
  13 as 8; 14 as 1 with SWENSE; 15 2D submerged bar; 16 Bredmose 2009 JFM setup;
  17 Vincent and Briggs (3D)).
- IncWaveType: 0 none; 1 stream function; 2 linear irregular waves (PM, JONSWAP or wave
  file); 3 wavemaker (flux condition on the western boundary).
- accel_tol_fact: optional local filtering on the free-surface acceleration to prevent
  breaking; off when absent (1000 = no local filtering).

**Line 3.** Grid flags 7–9: 0 even, 1 clustered. Ghost flags 10–12: 0 off (kinematic
condition imposed directly), 1 on (ghost layer below the bottom; applies to GhostGridZ).

**Line 4.** Finite-difference stencils and preconditioner; default `3 3 3 1 1 1`.

**Line 5.** Scheme: 1 RK4, 2 low-storage RK45. If CFL ≠ 0, dt = CFL·dx_min/c with c from the
incident wave. Extrapolation 1: RK stages optimised by extrapolation.

**Line 6.** OW3D's default density is 1000; the files use 1025 kg/m³.

**Line 7.** Solver: 0 defect correction, 1 GMRES. Preconditioner: 0 none (matrix free,
direct), 1 linear LU (no elimination), 2 linear LU (ghost points eliminated), 3 multigrid (no
elimination). Coarsening: 0 Allan's, 1 Ole's.

**Line 8.** Used only for IncWaveType = 1; otherwise `1 1 1 1 1 1 1 1 1`.

**Line 9.** StoreDataOnOff: 0 no output, +stride binary, −stride ASCII every stride steps.
formattype: 0 binary, 1 unformatted, 20 kinematics output in nOutFiles files
`Kinematics_**.bin` (one range line each); 21, 22 per-time-step extraction (APEK); any
other value sets iKinematics = 0.

**Lines 10–14.** Ranges are grid indices (x, y) and time-step indices (t).

**Line 15.** LinearONOFF: 0 linear, 1 fully nonlinear. PressureTermONOFF: 0 none, 1 2D
Gaussian, 2 3D Gaussian, 3 3D tanh, 4 3D cos² surface pressure.

**Line 16.** Savitzky–Golay filter: on/off, half width, polynomial order, and boundary
filtering (sigma_filt 1–3).

**Line 17.** Relaxation zones on/off, ramp time, number of zones (generation and
absorption).

**Lines 18–19.** x, y start and end; ftype ±9 or ±10, the sign giving the direction.

**Lines 20–21.** Pressure damping on/off and number of zones; per zone: x, y start and end,
gamma0 (dynamic FSBC), Gamma0 (kinematic FSBC), i_damperType 0 friction on the velocity,
1 friction on the potential.

**Line 22.** 1 on, 0 off.

**Line 23** (IncWaveType = 2). Wave type id 2: the incident wave is read from the file named
last on the line (confirmed by the OW3D log of the SE runs: "The incident wave will be read
from file eta"); Tp and Hs are then for reference. Wave type id 3 with γ as the last value is
used for the OW3D JONSWAP runs (`library/JS`). Other ids are not used here; see the
OceanWave3D documentation.

## OW3D output files

`ReadKinematics.m` (Octave/MATLAB, in `~/OW3D_Out/WAVEGEM/`, outside the repository) reads the
`Kinematics_**.bin` files of a run and writes, as two-column text (time, value):

- `postOW3D/<probe>/`: values at the free surface at that probe:

  | File | Quantity |
  |---|---|
  | `eta` | surface elevation |
  | `etat` | time derivative of the surface elevation |
  | `etatt` | 2nd time derivative of the surface elevation |
  | `etax` | surface slope |
  | `p` | dynamic pressure per unit density, −(∂φ/∂t + ½(u² + w²)) |
  | `phi` | velocity potential |
  | `phit` | time derivative of the potential |
  | `u` | horizontal velocity |
  | `ut` | horizontal acceleration |
  | `wt` | vertical acceleration |
  | `u_prf` | horizontal velocity over the depth (one column per vertical level) |

- `postOW3D/eta_x@t=<t>s` (older runs: `eta_x@tend`): the free surface along the domain at the
  last output time.
- `Decomposition/eta0`–`eta3`: the elevation at probe 4 (50 % of the domain) for each phase
  shift, used by `Decomposition.jl` (full sea states).

## Acronyms

| Acronym | Meaning |
|---|---|
| CET | Critical event type (1: fairlead tension, 2: pitch) |
| CWE | Critical wave event |
| DHG | Design Hyper-Group |
| ERGEEs | Envelope regression with Gaussian elementary envelopes (CWE ERGEEs: of critical wave events) |
| FOWT | Floating offshore wind turbine |
| GEE | Gaussian elementary envelope |
| MPV | Most probable value (`_MPV` DHG sets use the modes of the fitted distributions) |
| NCDHGs | Non-conditioned DHGs (generated without the energy screening; set `dhg` and folder `DHGs/` since 2026-12-14) |
| DHGs_E99 | DHGs generated with the a-priori energy screening E̅₁ ≥ E̅₉₉ₜₕ (set `dhg_e99`; were the "conditioned" DHGs) |
| OFAST | OpenFAST |
| OW3D | OceanWave3D |
| ReFoGWs | Reconstruction with focused Gaussian wave groups (CWE ReFoGWs: of critical wave events) |
| SIWEH | Smoothed instantaneous wave energy history |
