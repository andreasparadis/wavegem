# SQLiteSchemas.jl
# Table schemas: init_*_db functions that create the tables of each database.
# Split from the former single-file SQLiteQueries.jl (now an include shim). Expects `using SQLite, DataFrames` in the calling script.

#############################################################################################
# ReEvent_* database
"""
    init_reevent_db(db_path)

Create the tables of a CWE-reconstruction database, `CWEs/<CET label>/ReEvent_<case>.db`, one
per critical event type, written by `BatchReEvent.jl` (`ReEvent.reevent_event`). Events are
keyed by `(run_id, local_id)`, as in `CWEs_<case>.db` and `ERGEEs_<case>.db` of the same CET.
- `time_histories`: the hyper-group record of each event: `time` [s] on the response-peak axis
  of the CWE (the `.Elev` files start it from 0), the resampled CWE `event`, its
  reconstruction from all GEEs `ReFoGWs` and from the 1st-pass GEEs `ReFoGWs_P1`, in m
  (Float64 BLOBs of equal length);
- `recon_stats`: errors of each reconstruction (`recon` = 'ReFoGWs' or 'ReFoGWs_P1'), over the
  band of the CWE (`ReEvent.recon_stats`): NMSE, maximum normalised cross-correlation and
  cosine similarity, in time (`t_`) and of the one-sided amplitude spectrum (`s_`).

The errors of the envelope fit (NMSE_u, NMSE_u_1p) are in `cwe_pars` of `ERGEEs_<case>.db`.

Creates the file if needed. Tables are created with `CREATE TABLE IF NOT EXISTS`, so existing
tables and their rows are kept, and a changed schema is not applied to an existing file:
delete it and regenerate. Closes the connection and returns `nothing`.
"""
function init_reevent_db(db_path::String)
    db = SQLite.DB(db_path)

    SQLite.DBInterface.execute(db, """
    CREATE TABLE IF NOT EXISTS time_histories (
        run_id INTEGER NOT NULL,
        local_id INTEGER NOT NULL,
        time BLOB NOT NULL,
        event BLOB NOT NULL,
        ReFoGWs BLOB NOT NULL,
        ReFoGWs_P1 BLOB NOT NULL,
        PRIMARY KEY (run_id, local_id)
    )
    """)

    SQLite.DBInterface.execute(db, """
    CREATE TABLE IF NOT EXISTS recon_stats (
        run_id INTEGER NOT NULL,
        local_id INTEGER NOT NULL,
        recon TEXT NOT NULL CHECK (recon IN ('ReFoGWs', 'ReFoGWs_P1')),
        t_NMSE REAL NOT NULL,
        t_CCR REAL NOT NULL,
        t_CS REAL NOT NULL,
        s_NMSE REAL NOT NULL,
        s_CCR REAL NOT NULL,
        s_CS REAL NOT NULL,
        PRIMARY KEY (run_id, local_id, recon)
    )
    """)

    close(db)
end

#############################################################################################
# OFastResp_* database
"""
    init_ofastresp_db(db_path)

Create the tables of an OpenFAST-response database, `OFastResp_Hs<H>_Tp<T>.db`, one per
case and FOWT, for the long full-sea-state runs. Written by `BatchPostOFast.jl`; read by
`Events.jl`, `BatchERGEEs.jl`, `CleanDatasets.jl` and `StatsERGEEs.jl`.
- `inp_sea_state`: sea-state features per elevation source (nominal JONSWAP and the
  OpenFAST elevations): Hₛ, Hₘ₀, H₁₃, Tₚ, γ, steepness, energy, Qp, ν. Holds the reference
  sea state used for normalisation (see `read_sea_state`);
- `thres_peaks_dist`: the 99th-percentile thresholds and the peak distribution fit, per
  critical event type (`CET`, its label: `MaxFair`, `MaxPitch`, `MaxHeave`) and source
  (`Empirical`, `Weibull`);
- `ext_resp_stats`: the critical-event statistics per `CET`, with the threshold source and
  value that selected the extremes (`thr_source`, `threshold`, in the response's units) and
  `Np_diff`, the number of peaks between the Empirical and Weibull 99th percentiles; `Lr` and
  `Np_thr` (peaks over rms) leave out the start-up transient of each run;
- `resp_extremes`: time and value of the extreme response of each CWE, per `CET` and run;
- `resp_stats`: statistics of each OpenFAST response channel per run.

The responses to the input wave trains (DHGs, ReFoGWs) are in `HyperGroupsResp_<case>.db`
(`init_hypergroupsresp_db`).

Creates the file if needed. Tables are created with `CREATE TABLE IF NOT EXISTS`, so existing
tables and their rows are kept, and a changed schema is not applied to an existing file:
delete it and regenerate. The full column lists are on the Database tables page. Closes the connection and returns `nothing`.
"""
function init_ofastresp_db(db_path::String)
    db = SQLite.DB(db_path)

    # Create "inp_sea_state" table
    SQLite.DBInterface.execute(db, """
    CREATE TABLE IF NOT EXISTS inp_sea_state (
        source TEXT PRIMARY KEY,
        Hs REAL,
        Hm0 REAL,
        H13 REAL,
        Tp REAL,
        gamma REAL,
        eps_ss REAL,
        Esp REAL,
        Qp REAL,
        nu REAL
    )
    """)

    # Create "thres_peaks_dist" table
    SQLite.DBInterface.execute(db, """
    CREATE TABLE IF NOT EXISTS thres_peaks_dist (
        CET TEXT,
        source TEXT,
        Q99th_thr REAL,
        Qout_thr REAL,
        Q2_thr REAL,
        var_thr REAL,
        threshold REAL,
        resp_mean REAL,
        init_ref REAL,
        par1 REAL,
        par2 REAL,
        par3 REAL,
        NMSE REAL,
        AIC REAL,
        PRIMARY KEY (CET, source)
    )
    """)

    # Create "ext_resp_stats" table
    SQLite.DBInterface.execute(db, """
    CREATE TABLE IF NOT EXISTS ext_resp_stats (
        CET TEXT PRIMARY KEY,
        thr_source TEXT,
        threshold REAL,
        Np_diff INTEGER,
        Nr INTEGER,
        Lr REAL,
        Np_thr INTEGER,
        Np_99th INTEGER,
        Ncwe INTEGER,
        r0 REAL,
        P99th REAL,
        Ccwe REAL,
        rcwe REAL
    )
    """)

    # Create "resp_extremes" table
    SQLite.DBInterface.execute(db, """
    CREATE TABLE IF NOT EXISTS resp_extremes (
        CET TEXT NOT NULL,
        run_id INTEGER NOT NULL,
        cwe_id INTEGER NOT NULL,
        t REAL,
        value REAL,
        PRIMARY KEY (CET, run_id, cwe_id)
    )
    """)

    # Create "resp_stats" table
    SQLite.DBInterface.execute(db, """
    CREATE TABLE IF NOT EXISTS resp_stats (
        case_id TEXT,
        run_id INTEGER,
        RespVar TEXT,
        mean REAL,
        std REAL,
        median REAL,
        rms REAL,
        skew REAL,
        kurt REAL,
        maxval REAL,
        PRIMARY KEY (case_id, run_id, RespVar)
    )
    """)

    close(db)

    return nothing
end

#############################################################################################
# Per case responses to the input wave trains: HyperGroupsResp_*.db
# Value columns of every response table: the response, the normalised wave parameters of one
# input wave train (spectral_parameters: by the equivalent JONSWAP of the case) and the
# reference values. The comments of init_hypergroupsresp_db give the definitions.
const HGRESP_VALUE_COLS = ("t_Fmax", "F_max", "Fi_nrm", "Hmax_nrm", "H13_nrm", "Tp_nrm", "ess_nrm",
                           "E_nrm", "Smax_nrm", "Cs_nrm", "P_nrm", "GF_siweh", "wdot", "E2m", "E2p",
                           "Fi_ref", "Hs_ref", "Tp_ref", "E_JS", "Smax_JS", "Cs_JS")
# Input sets: table prefix => keyed by the generated train (dhg_id) or by the event it
# reconstructs (run_id, local_id, as in CWEs_<case>.db)
const HGRESP_SETS = ("dhg" => :generated, "dhg_e99" => :generated,
                     "refogws" => :event, "refogws_p1" => :event, "cwe_iso" => :event)
# Value columns of state_snapshots (StateSnapshots.jl): time, and the state of the FOWT
# (func/snapshots.jl, SNAPSHOT_COLS)
const STATE_SNAPSHOT_VALUE_COLS = ("t", "t_to_peak", "surge", "heave", "pitch", "surge_vel",
                                   "heave_vel", "pitch_rate")
# Columns of the newwave table (one row per case)
const NEWWAVE_COLS = ("Hs_ref", "Tp_ref", "gamma", "Nr", "Lr", "Tz", "Nwaves", "Hrem", "Hmax",
                      "H13", "Smax", "Hmax_nrm", "H13_nrm", "E_nrm", "Smax_nrm", "t_Fmax", "F_max",
                      "Fi_nrm", "Fi_ref")

"""
    init_hypergroupsresp_db(db_path)

Create the tables of the per-case database of OpenFAST responses to input wave trains,
`HyperGroupsResp_<case_label>.db` in `<case>/<d>/0/<FOWT>/HyperGroupsResponse/`
(`hgresp_db_file`). Written by `PostOFastCalibration.jl` and `PostOFastValidation.jl`
(through `HyperGroupsResponse.jl`); read by `PostSetsCalibration.jl`, `PostSetsValidation.jl`
and `BatchCleanDatasets.jl` (the event condition).

One pair of tables per input set, for the nonlinear (`_nln_resp`, OpenFAST's `Wave1Elev`) and
the 1st-order (`_lin_resp`, `Wave1Elev1`) elevation of the train:
- `dhg_*`: the DHGs generated without screening, keyed by `(case_id, dhg_id)`;
- `dhg_e99_*`: the DHGs generated with the a-priori energy screening (E̅₁ ≥ E̅₉₉ₜₕ, from the
  power law of the `dhg` set), keyed by `(case_id, dhg_id)`;
- `refogws_*`, `refogws_p1_*`: reconstructions of the CWEs from all GEEs and from the 1st
  pass, keyed by the event they reconstruct, `(run_id, local_id)`;
- `cwe_iso_*`: the exact CWEs (1st-order elevation of the long run), run from rest on the
  record of their reconstructions, keyed by `(run_id, local_id)` (since 2026-12-19).

Value columns (the response columns are the same in both tables of a pair):
- `t_Fmax` [s], `F_max` [kN]: time and value of the peak fairlead tension of the run;
  `Fi_nrm` = F_max/Fᵢʳᵉᶠ − 1;
- `Hmax_nrm` = Hmax/Hₛᴿ (largest zero down-crossing wave), `H13_nrm` = H₁/₃/Hₛᴿ, `Tp_nrm` =
  Tₚ/Tₚᴿ, `ess_nrm` (steepness H₁/₃·2π/(gTₚ²) over Hₛᴿ·2π/(gTₚᴿ²)), `E_nrm` = (H₁/₃²/16)/E_JS,
  `Smax_nrm` = Sₘₐₓ/Smax_JS (maximum local envelope steepness κₘₐₓ·uₘₐₓ), `Cs_nrm` (spectral
  centroid over that of the JONSWAP), `P_nrm` (spectral wave power over that of the JONSWAP);
- `GF_siweh`: SIWEH groupiness factor σ(E)/Ē of the elevation over the whole record (Bartlett
  window of length Tₚᴿ, `siweh_groupiness`, as `params_nln`/`params_lin` of the CWEs; since
  2026-12-16);
- `wdot` [m/s²]: maximum vertical acceleration of the elevation (breaking indicator);
- `E2m`, `E2p`: energy of the 2nd-order difference- and sum-frequency parts of the train
  (`Wave1Elev − Wave1Elev1`, split at the 1st-order peak frequency), over the 1st-order energy;
- `Fi_ref` = Fᵢʳᵉᶠ [kN]; `Hs_ref` = Hₛᴿ [m], `Tp_ref` = Tₚᴿ [s]: the reference sea state, Hm0
  and Tp of `Wave1Elev1` in `inp_sea_state` of `OFastResp_<case>.db` (as in `Events.jl`);
  `E_JS` = Hₛᴿ²/16 [m²], `Smax_JS` = κₚHₛᴿ/2, `Cs_JS` [Hz]: the JONSWAP references
  (`spectral_parameters`; `Cs_JS` depends slightly on the frequency step of the train).

`newwave` (one row per case, `case_id`): the NewWave of the expected Rayleigh maximum wave
height of the long runs, its response and parameters. `Nr`, `Lr` [s]: number and length of the
long runs (`ext_resp_stats`); `Tz` [s]: zero up-crossing period of the JONSWAP (√(m₀/m₂), moments in Hz; until
2026-12-16 from m₂ ≈ 0.043ωₚ²m₀, ≈ 6× too long); `Nwaves` = Nr·Lr/Tz; `Hrem` = Hₛᴿ·√(ln(Nwaves)/2) [m]; `Hmax`, `H13`, `Smax` of the
NewWave, normalised as above in `Hmax_nrm`, `H13_nrm`, `E_nrm`, `Smax_nrm`; `t_Fmax`, `F_max`,
`Fi_nrm` of its OpenFAST run (`outD_NewWave`; NULL until it exists).

`state_snapshots` (since 2026-12-19, `StateSnapshots.jl`): the state of the FOWT at the start of
each OpenFAST run of an input wave train and at its response peak, raw (`outD_`; rates by central
differences). `source`: `long` (the CWE in its long run) or a set of `HGRESP_SETS`. Keys:
`run_id`, `local_id` of the event (0 for the generated sets), `dhg_id` (0 for the events), and
`instant`, `start` or `peak`. For the sets, `start` is t = 0 of their record (from rest) and
`peak` their own peak (`t_Fmax`). For the long run, `peak` is the CWE's peak (`resp_extremes.t`)
and `start` is the instant of the long run at which the runs of its window (`cwe_iso`, `refogws`,
`refogws_p1`) start from rest: t_peak + the first time of `record_grid` of the window (NULL
values if it lies before the run). Values: `t` [s] on the record's own axis (the long run's
OpenFAST time), `t_to_peak` = t − the record's peak time, `surge`, `heave` [m], `pitch` [deg],
`surge_vel`, `heave_vel` [m/s], `pitch_rate` [deg/s] (`SNAPSHOT_COLS`).

Until 2026-12-14 the sets were in one file each and normalised by the NewWave (`E_NW`,
`Smax_NW`, `Cs_NW`); `ncdhg` was the unscreened set and `dhg` the screened one. Creates the
file if needed (`CREATE TABLE IF NOT EXISTS`: a changed schema is not applied to an existing
file; delete it and regenerate). Closes the connection and returns `nothing`.
"""
function init_hypergroupsresp_db(db_path::String)
    db = SQLite.DB(db_path)
    vals = join(("$c REAL" for c in HGRESP_VALUE_COLS), ",\n    ")
    try
        for (set, key) in HGRESP_SETS, elev in ("nln", "lin")
            head, pk = key === :generated ?
                ("case_id TEXT NOT NULL,\n    dhg_id INTEGER NOT NULL", "(case_id, dhg_id)") :
                ("run_id INTEGER NOT NULL,\n    local_id INTEGER NOT NULL", "(run_id, local_id)")
            SQLite.DBInterface.execute(db, """
            CREATE TABLE IF NOT EXISTS $(set)_$(elev)_resp (
                $head,
                $vals,
                PRIMARY KEY $pk
            )
            """)
        end
        nw = join(("$c $(c ∈ ("Nr",) ? "INTEGER" : "REAL")" for c in NEWWAVE_COLS), ",\n    ")
        SQLite.DBInterface.execute(db, """
        CREATE TABLE IF NOT EXISTS newwave (
            case_id TEXT PRIMARY KEY,
            $nw
        )
        """)
        SQLite.DBInterface.execute(db, """
        CREATE TABLE IF NOT EXISTS state_snapshots (
            source TEXT NOT NULL,
            run_id INTEGER NOT NULL,
            local_id INTEGER NOT NULL,
            dhg_id INTEGER NOT NULL,
            instant TEXT NOT NULL CHECK (instant IN ('start', 'peak')),
            $(join(("$c REAL" for c in STATE_SNAPSHOT_VALUE_COLS), ",\n    ")),
            PRIMARY KEY (source, run_id, local_id, dhg_id, instant)
        )
        """)
    finally
        close(db)
    end
    return nothing
end

#############################################################################################
# Per case Critical Wave Events database: CWEs_*.db
"""
    init_cwes_db(db_path)

Create the tables of a critical-wave-event database, `CWEs_<case>.db`, written by
`Events.jl` (one row per event, keyed by the critical event type `CET`, the label of
`func/cet.jl` as in `resp_extremes`, the run `run_id` and the event number within the run
`local_id`, the `cwe_id` of `resp_extremes`; each CET has its own events):
- `time_histories`: the time vector and the nonlinear, linear, 2nd-order difference and sum,
  and 3rd-order elevations of the event, each stored as a `BLOB` of raw `Float64` values
  (see `add_lin_elev!` and `read_lin_elev`). The time is relative to the extreme response
  (t = 0 at the response peak; absolute time = `time` + `resp_extremes.t` of the OFastResp
  database). `t_lb`, `t_ub`: the limits of the CWE, the frequency band of the 1st-order
  elevation, on the same time axis; they are samples of `time` (stored unrounded). The
  stored window extends one up- and one down-crossing beyond them on each side (padding for
  the envelope edges and the reconstruction), and the CWE duration `dT_ev` = `t_ub − t_lb`;
- `skipped`: the same, for events not processed further (e.g. fewer than two zero
  down-crossings);
- `params_nln`, `params_lin`: wave parameters of the nonlinear and linear elevations: Hmax,
  H₁₃, SIWEH groupiness and energy, event duration, crest-to-response lag, normalised energy
  and steepness, the reference sea state, and the wave-run counts.

Creates the file if needed. Tables are created with `CREATE TABLE IF NOT EXISTS`, so existing
tables and their rows are kept, and a changed schema is not applied to an existing file:
delete it and regenerate. The full column lists are on the Database tables page. Closes the connection and returns `nothing`.
"""
function init_cwes_db(db_path::String)
    db = SQLite.DB(db_path)

    # Create "time_histories" table
    SQLite.DBInterface.execute(db, """
    CREATE TABLE IF NOT EXISTS time_histories (
        CET TEXT NOT NULL,
        run_id INTEGER NOT NULL,
        local_id INTEGER NOT NULL,
        t_lb REAL NOT NULL,
        t_ub REAL NOT NULL,
        time BLOB NOT NULL,
        nln BLOB NOT NULL,
        lin BLOB NOT NULL,
        minus_2nd BLOB NOT NULL,
        plus_2nd BLOB NOT NULL,
        third BLOB NOT NULL,
        PRIMARY KEY (CET, run_id, local_id)
    )
    """)

    # Create "skipped" table
    SQLite.DBInterface.execute(db, """
    CREATE TABLE IF NOT EXISTS skipped (
        CET TEXT NOT NULL,
        run_id INTEGER NOT NULL,
        local_id INTEGER NOT NULL,
        t_lb REAL NOT NULL,
        t_ub REAL NOT NULL,
        time BLOB NOT NULL,
        nln BLOB NOT NULL,
        lin BLOB NOT NULL,
        minus_2nd BLOB NOT NULL,
        plus_2nd BLOB NOT NULL,
        third BLOB NOT NULL,
        PRIMARY KEY (CET, run_id, local_id)
    )
    """)

    # Create "params_nln" table: nonlinear elevation (one row per stored, non-skipped event)
    #   Hmax     : maximum zero down-crossing wave height [m]
    #   H13      : mean of the highest 1/3 of the event's wave heights [m]
    #   GF_siweh : SIWEH-based groupiness factor (Funke & Mansard) [-]
    #   E_siweh  : mean SIWEH energy, ≈ variance of η [m²]
    #   dT_ev    : CWE duration ΔTₑᵥ = t_ub − t_lb of time_histories (the frequency band) [s]
    #   dt_crest : crest time of the maximum wave minus response peak time [s] (< 0: crest precedes the peak)
    # JONSWAP-normalised quantities (from spectral_parameters, cf. dhg_nln_resp/dhg_lin_resp):
    #   E_nrm    : E / E_JS, with E = H₁₃²/16 (H₁₃ from Hs13) [-]
    #   Smax_nrm : Sₘₐₓ / Smax_JS, Sₘₐₓ = max local envelope steepness κₘₐₓ·uₘₐₓ [-]
    #   Hs_ref   : JONSWAP significant wave height Hₛᴿ [m]
    #   Tp_ref   : JONSWAP peak period Tₚᴿ [s]
    #   E_JS     : JONSWAP reference energy Hₛᴿ²/16 [m²]
    #   Smax_JS  : JONSWAP reference steepness κₚ·Hₛᴿ/2 [-]
    # Reference JONSWAP (both tables): fitted to the Wave1Elev1 (1st order) spectrum,
    # read from inp_sea_state of OFastResp_*.db (Hs_ref = Hm0, Tp_ref = Tp, γ = gamma)
    # Runs of high waves (Goda), threshold Hs_ref:
    #   N_high   : number of waves with H > Hs_ref [-]
    #   N_runs   : number of runs of consecutive waves with H > Hs_ref [-] (mean run length = N_high/N_runs)
    #   j_max    : length of the longest run [-]
    SQLite.DBInterface.execute(db, """
    CREATE TABLE IF NOT EXISTS params_nln (
        CET TEXT NOT NULL,
        run_id INTEGER NOT NULL,
        local_id INTEGER NOT NULL,
        Hmax REAL NOT NULL,
        H13 REAL NOT NULL,
        GF_siweh REAL NOT NULL,
        E_siweh REAL NOT NULL,
        dT_ev REAL NOT NULL,
        dt_crest REAL NOT NULL,
        E_nrm REAL NOT NULL,
        Smax_nrm REAL NOT NULL,
        Hs_ref REAL NOT NULL,
        Tp_ref REAL NOT NULL,
        E_JS REAL NOT NULL,
        Smax_JS REAL NOT NULL,
        N_high INTEGER NOT NULL,
        N_runs INTEGER NOT NULL,
        j_max INTEGER NOT NULL,
        PRIMARY KEY (CET, run_id, local_id)
    )
    """)

    # Create "params_lin" table: same columns for the linear (1st order) elevation
    SQLite.DBInterface.execute(db, """
    CREATE TABLE IF NOT EXISTS params_lin (
        CET TEXT NOT NULL,
        run_id INTEGER NOT NULL,
        local_id INTEGER NOT NULL,
        Hmax REAL NOT NULL,
        H13 REAL NOT NULL,
        GF_siweh REAL NOT NULL,
        E_siweh REAL NOT NULL,
        dT_ev REAL NOT NULL,
        dt_crest REAL NOT NULL,
        E_nrm REAL NOT NULL,
        Smax_nrm REAL NOT NULL,
        Hs_ref REAL NOT NULL,
        Tp_ref REAL NOT NULL,
        E_JS REAL NOT NULL,
        Smax_JS REAL NOT NULL,
        N_high INTEGER NOT NULL,
        N_runs INTEGER NOT NULL,
        j_max INTEGER NOT NULL,
        PRIMARY KEY (CET, run_id, local_id)
    )
    """)

    close(db)

    return nothing
end

#############################################################################################
# Per case and CET ERGEEs results database: ERGEEs_*.db
"""
    init_ergees_db(db_path)

Create the tables of an ERGEEs database, `ERGEEs_<case>.db`, one per critical event type
(CET), in `<case>/<d>/0/<FOWT>/CWEs/<CET label>/`, written only by `BatchERGEEs.jl`: the
envelope regression of each CWE of that CET in `CWEs_<case>.db`, keyed like it by `run_id`
and `local_id` (the CET is given by the folder).
- `cwe_pars`: one row per event, normalised (see `ERGEEs.ergees_norm`);
- `gee_pars`: one row per GEE, keyed by its regression `pass` (1: peaks of the envelope,
  2: peaks of the 1st-pass remainder) and its number `n` within the pass, normalised;
- `gee_pars_dim`: the same GEEs in physical units, the deterministic record of the
  regression (reproduction of the event, `BatchReEvent.jl`);
- `peak_intervals` (a view over `gee_pars`): intervals between successive GEE centres of
  the same pass, sorted in time.

Normalising quantities (not stored here): Hₛ, Tₚ (ωₚ = 2π/Tₚ) of the case's reference sea
state (Hm0, Tp of `Wave1Elev1` in `inp_sea_state` of `OFastResp_<case>.db`), ϵₛₛ =
2πHₛ/(gTₚ²); the CWE duration ΔTₑᵥ = `t_ub − t_lb` of `time_histories` in `CWEs_<case>.db`;
the FOWT's natural periods T₀ᵉᵛ (event level) and T₀ᵍ (group level) chosen by the CET
(`cet_periods` in `func/cet.jl`: MaxFair T₀ˢ and T₀ᵖ, MaxPitch T₀ᵖ, MaxHeave T₀ʰ), from
`WAVEGEM.FOWT`.

Creates the file if needed. Tables are created with `CREATE TABLE IF NOT EXISTS`, so existing
tables and their rows are kept, and a changed schema is not applied to an existing file:
delete it and regenerate. The full column lists are on the Database tables page. Closes the connection and returns `nothing`.
"""
function init_ergees_db(db_path::String)
    db = SQLite.DB(db_path)

    # "cwe_pars": one row per event [-]
    #   Om        : ω̃/ωₚ, carrier frequency of the linear fit of the Hilbert angle (in the band)
    #   phi_tld   : ϕ̃, intercept of that fit, in [−π, π) [rad]
    #   DelT_norm : ΔTₑᵥ/(ϵₛₛ·T₀ᵉᵛ)
    #   N_1p, N_2p: N/(ΔTₑᵥ/T₀ᵉᵛ), N the number of GEEs of the 1st, 2nd pass
    #   maxA      : max A/Hₛ of the 1st-pass GEEs (NULL without any)
    #   NMSE_u    : NMSE of the envelope fit with all GEEs, over the band
    #   NMSE_u_1p : the same with the 1st-pass GEEs only (as fitted jointly with the 2nd pass)
    #   N_iter_1p, N_iter_2p : Runge–Kutta iterations of the 1st and 2nd pass (0: no 2nd pass)
    SQLite.DBInterface.execute(db, """
    CREATE TABLE IF NOT EXISTS cwe_pars (
        run_id INTEGER NOT NULL,
        local_id INTEGER NOT NULL,
        Om REAL NOT NULL,
        phi_tld REAL NOT NULL,
        DelT_norm REAL NOT NULL,
        N_1p REAL NOT NULL,
        N_2p REAL NOT NULL,
        maxA REAL,
        NMSE_u REAL NOT NULL,
        NMSE_u_1p REAL NOT NULL,
        N_iter_1p INTEGER NOT NULL,
        N_iter_2p INTEGER NOT NULL,
        PRIMARY KEY (run_id, local_id)
    )
    """)

    # "gee_pars": one row per GEE, normalised [-]; n = 1, 2, … within the pass, in the order
    # of ergees_event (decreasing initial amplitude)
    #   A = A/Hₛ, T = T/Tₚ, T_d = T/T₀ᵍ, t_c = tᶜ/Tₚ, t_c_d = tᶜ/T₀ᵍ (tᶜ relative to the
    #   response peak), Om_n = ω̃ₙ/ωₚ, phi_n = ϕ̃ₙ [rad]
    SQLite.DBInterface.execute(db, """
    CREATE TABLE IF NOT EXISTS gee_pars (
        run_id INTEGER NOT NULL,
        local_id INTEGER NOT NULL,
        pass INTEGER NOT NULL,
        n INTEGER NOT NULL,
        A REAL NOT NULL,
        T REAL NOT NULL,
        T_d REAL NOT NULL,
        t_c REAL NOT NULL,
        t_c_d REAL NOT NULL,
        Om_n REAL NOT NULL,
        phi_n REAL NOT NULL,
        PRIMARY KEY (run_id, local_id, pass, n)
    )
    """)

    # "gee_pars_dim": the same GEEs in physical units
    #   t_c [s] (relative to the response peak), T [s], A [m], omega_n [rad/s], phi_n [rad]
    SQLite.DBInterface.execute(db, """
    CREATE TABLE IF NOT EXISTS gee_pars_dim (
        run_id INTEGER NOT NULL,
        local_id INTEGER NOT NULL,
        pass INTEGER NOT NULL,
        n INTEGER NOT NULL,
        t_c REAL NOT NULL,
        T REAL NOT NULL,
        A REAL NOT NULL,
        omega_n REAL NOT NULL,
        phi_n REAL NOT NULL,
        PRIMARY KEY (run_id, local_id, pass, n)
    )
    """)

    # "peak_intervals" (view): Δt̅ᶜ = Δtᶜ/Tₚ, Δt̅ᶜ_d = Δtᶜ/T₀ᵍ between successive GEE centres
    # of one event and pass, sorted in time; n = 1, 2, … (a pass with one GEE has none)
    SQLite.DBInterface.execute(db, """
    CREATE VIEW IF NOT EXISTS peak_intervals AS
    SELECT run_id, local_id, pass, n, Delta_t_c, Delta_t_c_d FROM (
        SELECT run_id, local_id, pass,
               ROW_NUMBER() OVER w - 1 AS n,
               t_c - LAG(t_c) OVER w AS Delta_t_c,
               t_c_d - LAG(t_c_d) OVER w AS Delta_t_c_d
        FROM gee_pars
        WINDOW w AS (PARTITION BY run_id, local_id, pass ORDER BY t_c)
    )
    WHERE n >= 1
    """)

    close(db)

    return nothing
end

#############################################################################################
# Decomp_* database
"""
    init_decomp_db(db_path)

Create the tables of a decomposition database, `Decomp_<case>.db`
(`library/SE/<case>/<d>/0/`), written by `BatchDecomposition.jl`: the third-order
decomposition of each run's OceanWave3D elevation, truncated to the record given to OpenFAST
(`Full.Elev` holds `time` and `lin` of `elev_decomp`). One row per run (`run_id`), or per run
and component:
- `elev_decomp`: time and the nonlinear elevation and its linear, 2nd-order difference and
  sum, and 3rd-order components, each a `BLOB` of raw `Float64` values (`read_decomp_elev`);
- `comp_pars`: wave and spectral parameters of each component;
- `spectra`: one-sided amplitude and phase spectra of each component (`read_decomp_spectra`);
- `provenance`: truncation, sea-state settings and the code version of the decomposition.

Creates the file if needed. Tables are created with `CREATE TABLE IF NOT EXISTS`, so existing
tables and their rows are kept, and a changed schema is not applied to an existing file:
delete it and regenerate. The full column lists are on the Database tables page. Closes the connection and returns `nothing`.
"""
function init_decomp_db(db_path::String)
    db = SQLite.DB(db_path)

    # Create "elev_decomp" table: time histories of one run, BLOBs of Float64
    #   time      : time [s], 0 at the first sample kept (provenance.tstart in the OW3D record)
    #   nln       : nonlinear elevation (OW3D, phase shift 0) [m]
    #   lin       : linear (1st-order) component [m]; the OpenFAST input Full.Elev
    #   minus_2nd : 2nd-order difference-frequency component [m]
    #   plus_2nd  : 2nd-order sum-frequency component [m]
    #   third     : 3rd-order component [m]
    SQLite.DBInterface.execute(db, """
    CREATE TABLE IF NOT EXISTS elev_decomp (
        run_id INTEGER NOT NULL,
        time BLOB NOT NULL,
        nln BLOB NOT NULL,
        lin BLOB NOT NULL,
        minus_2nd BLOB NOT NULL,
        plus_2nd BLOB NOT NULL,
        third BLOB NOT NULL,
        PRIMARY KEY (run_id)
    )
    """)

    # Create "comp_pars" table: one row per run and component (see comp_pars in decomposition.jl)
    #   component : nln, lin, minus_2nd, plus_2nd or third
    #   Hs        : 4σ [m]
    #   Tp        : 1/fₚ, fₚ the peak of the Welch PSD (DC excluded, interpolated) [s]
    #   Hmax      : largest zero down-crossing wave height, crossings about the mean [m]
    #   om_inst   : mean instantaneous frequency (Hilbert) of x − mean(x) [rad/s]
    #   Nw        : number of zero down-crossing waves [-]
    #   Nwe       : number of wave events (re-entries into the instantaneous-frequency band) [-]
    #               Hmax, om_inst, Nw, Nwe: NULL for minus_2nd, plus_2nd and third (bound
    #               components: wave heights, counts and frequencies are not meaningful)
    #   E         : spectral energy ∫S df of x − mean(x), Welch [m²]
    #   mean, std, rms [m], skew [-], kurt (excess kurtosis) [-]
    SQLite.DBInterface.execute(db, """
    CREATE TABLE IF NOT EXISTS comp_pars (
        run_id INTEGER NOT NULL,
        component TEXT NOT NULL,
        Hs REAL NOT NULL,
        Tp REAL NOT NULL,
        Hmax REAL,
        om_inst REAL,
        Nw INTEGER,
        Nwe INTEGER,
        E REAL NOT NULL,
        mean REAL NOT NULL,
        std REAL NOT NULL,
        rms REAL NOT NULL,
        skew REAL NOT NULL,
        kurt REAL NOT NULL,
        PRIMARY KEY (run_id, component)
    )
    """)

    # Create "spectra" table: one-sided spectra of one run, BLOBs of Float64
    #   f         : frequency [Hz], bins k·fs/Nfft (Nfft in provenance)
    #   amp_<c>   : amplitude of component <c> [m], the components' own amplitudes
    #               (one_side_asp norm = :signal; × n/Nfft for the coefficients that rebuild
    #               the zero-padded record)
    #   phi_<c>   : phase of component <c> [rad], in [−π, π], relative to time = 0
    SQLite.DBInterface.execute(db, """
    CREATE TABLE IF NOT EXISTS spectra (
        run_id INTEGER NOT NULL,
        f BLOB NOT NULL,
        amp_nln BLOB NOT NULL,
        phi_nln BLOB NOT NULL,
        amp_lin BLOB NOT NULL,
        phi_lin BLOB NOT NULL,
        amp_minus_2nd BLOB NOT NULL,
        phi_minus_2nd BLOB NOT NULL,
        amp_plus_2nd BLOB NOT NULL,
        phi_plus_2nd BLOB NOT NULL,
        amp_third BLOB NOT NULL,
        phi_third BLOB NOT NULL,
        PRIMARY KEY (run_id)
    )
    """)

    # Create "provenance" table: how each run was decomposed
    #   tstart, tend : record times of the first and last samples kept [s]
    #   n, dt        : number of samples, time step [s]
    #   Nfft         : FFT length of the decomposition (zero-padded) [-]
    #   fcut, Ti, Te : cut-off frequency [Hz], its period Tᵢ = 1/fcut [s], longest period Tₑ [s]
    #   gamma        : nominal JONSWAP γ of the case [-]
    #   gamma_fit    : γ fitted to the Welch PSD of the linear component [-]
    #   welch_nseg   : Welch segment length for Tp, E and gamma_fit [samples]
    #   recon_err    : max |sum of the four components − nln| [m]
    #   git_commit   : WAVEGEM commit the decomposition ran from
    #   git_dirty    : 1 if src/ had uncommitted changes then (the commit does not fully
    #                  describe the code)
    #   created      : date and time of the decomposition
    SQLite.DBInterface.execute(db, """
    CREATE TABLE IF NOT EXISTS provenance (
        run_id INTEGER NOT NULL,
        tstart REAL NOT NULL,
        tend REAL NOT NULL,
        n INTEGER NOT NULL,
        dt REAL NOT NULL,
        Nfft INTEGER NOT NULL,
        fcut REAL NOT NULL,
        Ti REAL NOT NULL,
        Te REAL NOT NULL,
        gamma REAL NOT NULL,
        gamma_fit REAL NOT NULL,
        welch_nseg INTEGER NOT NULL,
        recon_err REAL NOT NULL,
        git_commit TEXT NOT NULL,
        git_dirty INTEGER NOT NULL,
        created TEXT NOT NULL,
        PRIMARY KEY (run_id)
    )
    """)

    close(db)

    return nothing
end

#############################################################################################
# CleanDsets_* databases (per case) and CleanDsets.db (pooled over the calibration cases)
# Value columns of the data tables; the readers (read_clean_dbs, read_combined_clean_db) select
# them by name
const CLEAN_COLS = (CWE = ("Om", "phi_tld", "DTev", "N", "max_A"),
                    GEE = ("A", "T", "Td", "tc", "tcd", "Om_n", "phi_n"),
                    Dt = ("Dtc", "Dtcd"),
                    Fmoor = ("Fi_norm",),
                    recon = ("NMSE_u", "t_NMSE", "t_CCR", "t_CS", "s_NMSE", "s_CS"))

# Tables of a clean-data database; `lead` are the leading key columns (none per case,
# `case_id` when pooled)
function _clean_tables(db, lead::Vector{String})
    L = isempty(lead) ? "" : join(("$c TEXT NOT NULL" for c in lead), ", ") * ", "
    K = isempty(lead) ? "" : join(lead, ", ") * ", "
    SQLite.DBInterface.execute(db, """
    CREATE TABLE IF NOT EXISTS samples (
        variable TEXT PRIMARY KEY,
        mean REAL, std REAL, median REAL, IQR REAL, skew REAL, kurt REAL
    )
    """)
    SQLite.DBInterface.execute(db, """
    CREATE TABLE IF NOT EXISTS conditioning (
        $(L)pass INTEGER NOT NULL,
        fcond INTEGER NOT NULL,
        recon_set TEXT,
        threshold REAL,
        margin REAL,
        dt_floor REAL,
        iqr_k REAL,
        created TEXT,
        PRIMARY KEY ($(K)pass)
    )
    """)
    SQLite.DBInterface.execute(db, """
    CREATE TABLE IF NOT EXISTS event_flags (
        $(L)run_id INTEGER NOT NULL,
        local_id INTEGER NOT NULL,
        F_cwe REAL,
        F_rec REAL,
        ratio REAL,
        kept INTEGER NOT NULL,
        reason TEXT NOT NULL,
        PRIMARY KEY ($(K)run_id, local_id)
    )
    """)
    for (tab, cols) in pairs(CLEAN_COLS)
        n = tab in (:GEE, :Dt) ? "n INTEGER NOT NULL,\n    " : ""
        pk = tab in (:GEE, :Dt) ? "$(K)run_id, local_id, n" : "$(K)run_id, local_id"
        vals = join(("$c REAL" for c in cols), ", ")
        SQLite.DBInterface.execute(db, """
        CREATE TABLE IF NOT EXISTS $(tab) (
            $(L)run_id INTEGER NOT NULL,
            local_id INTEGER NOT NULL,
            $(n)$vals,
            kept INTEGER NOT NULL,
            PRIMARY KEY ($pk)
        )
        """)
    end
    return nothing
end

"""
    init_clean_db(db_path)

Create the tables of a per-case clean-data database of one regression pass,
`CleanDsets_<case_label>.db` in `<case>/<d>/0/<FOWT>/CleanDatasets/P<fgee>/` (`clean_db_file`),
written by `BatchCleanDatasets.jl` and read by `AggregateCleanDBs.jl` and `StatsERGEEs.jl`.
Every event, GEE and interval of the case is stored with its key and a `kept` flag (1: in the
clean dataset); the readers return the kept rows.
- `samples`: summary statistics (mean, std, median, IQR, skewness, kurtosis) of each variable
  before conditioning;
- `conditioning`: the settings used (pass, whether the event condition was applied, the
  reconstruction set, threshold [kN] and margin, the interval floor, the IQR factor `iqr_k` of
  the GEE fences on T̅_d, t̅ᶜ_d, Ωₙ, the date; `iqr_k` NULL in the databases of 2026-12-16, when
  the GEEs were not fenced here);
- `event_flags`: per event (`run_id, local_id`), the peak tension of the CWE and of its
  reconstruction [kN], their ratio, `kept` and the `reason`;
- `CWE`, `Fmoor`, `recon`: per event, the event parameters, the normalised peak tension and the
  reconstruction errors;
- `GEE`, `Dt`: per GEE and per interval (`run_id, local_id, n`, `n` as in `gee_pars` and
  `peak_intervals` of `ERGEEs_<case>.db`).

Until 2026-12-14 the tables were `GEE_clean`, `CWE_clean`, `Dt_clean`, `Fmoor_clean`, holding the
kept rows only, numbered by their row in the datasets. Creates the file if needed (`CREATE TABLE
IF NOT EXISTS`: delete the file to regenerate). Closes the connection and returns `nothing`.
"""
function init_clean_db(db_path::String)
    db = SQLite.DB(db_path)
    try
        _clean_tables(db, String[])
    finally
        close(db)
    end
    return nothing
end

"""
    init_allclean_db(db_path)

Create the tables of the clean-data database pooled over the calibration cases,
`CleanDsets.db` in `TotStats/<FOWT>/AggregateCleanDBs/P<fgee>/`, written by `AggregateCleanDBs.jl`
(rebuilt from the per-case databases on every run) and read by `StatsERGEEs.jl`,
`DHGModel.jl` and `PostSetsCalibration.jl`. The tables of [`init_clean_db`](@ref) with
`case_id` leading every key; `samples` holds the statistics of the pooled kept rows.

Until 2026-12-14 its rows were numbered by an auto-increment id, so that combining a case twice
added its rows twice. Creates the file if needed. Closes the connection and returns `nothing`.
"""
function init_allclean_db(db_path::String)
    db = SQLite.DB(db_path)
    try
        _clean_tables(db, ["case_id"])
    finally
        close(db)
    end
    return nothing
end

#############################################################################################
# ERGEEsStats_* database
"""
    init_ergees_stats_db(db_path)

Create the tables of a fitted-distribution database, per case (`<FOWT>/StatsERGEEs/P<fgee>/
ERGEEsStats_<case>.db`) or pooled over the calibration cases (`TotStats/<FOWT>/StatsERGEEs/P<fgee>/
ERGEEsStats.db`), written by `BatchStatsERGEEs.jl` (deleted and rewritten on every run):
- `distributions`: the distribution fitted to each variable, its two parameters, the `shift`
  subtracted from the sample before the fit (0 if none: the variable is `shift` + the
  distribution), moments and goodness of fit (NMSE, AIC, BIC, KS);
- `GEV_Distros`: GEV fits (ξ, σ, μ, 99th percentile) with goodness of fit;
- `GPD_Distros` (since 2026-12-18; per case only): generalised Pareto fits over a known
  threshold `u` (ξ, σ, 99th percentile, goodness of fit with AIC and BIC of 2 parameters, the
  number of values `n`): `Fi_moor`, the CWE peaks over F̅ⁱ₉₉ₜₕ, the long-run reference of the
  tail (methodology.md §5.3; GEV_Distros keeps its `Fi_moor` GEV, unchanged);
- `TDist`: Student-t fits (μ, σ, ν) with goodness of fit, the values fitted and given, and the
  fences they were kept within (`tcd`; in the pooled database also `tcd_dom`, the dominant GEE
  of each event, the one closest to the response peak; the columns `n`, `n_all`, `x_lb`, `x_ub`
  since 2026-12-16);
- `fences`: per variable, the 1.5·IQR fences (`k` the factor) applied once to its sample before
  all its fits, and the values kept and given (`n`, `n_all`); every fitted variable but F̅ⁱ
  (since 2026-12-16; NULL fences: none applied);
- `mixtures`: 2-component Gaussian mixtures (weight, mean, std of each component, the boundary
  `x_crit` between them, log-likelihood, AIC, BIC, sample size `n`);
- `Fmoor_quants`: theoretical and empirical quantiles of the normalised mooring response (of
  its GPD per case since 2026-12-18; of its GEV in the pooled database and before).

`shift` and `mixtures` since 2026-12-15. Creates the file if needed. Tables are created with
`CREATE TABLE IF NOT EXISTS`, so existing tables and their rows are kept, and a changed schema
is not applied to an existing file: delete it and regenerate. The full column lists are on the
Database tables page. Closes the connection and returns `nothing`.
"""
function init_ergees_stats_db(db_path::String)
    db = SQLite.DB(db_path)

    # Create "distributions" table
    SQLite.DBInterface.execute(db, """
    CREATE TABLE IF NOT EXISTS distributions (
        variable TEXT PRIMARY KEY,
        distribution TEXT,
        par1 REAL,
        par2 REAL,
        shift REAL,
        mean REAL,
        var_sqrt REAL,
        median REAL,
        mode REAL,
        skew REAL,
        kurt REAL,
        NMSE REAL,
        AIC REAL,
        BIC REAL,
        KS_stat REAL
    )
    """)

    # Create "GEV_Distros" table
    SQLite.DBInterface.execute(db, """
    CREATE TABLE IF NOT EXISTS GEV_Distros (
        variable TEXT PRIMARY KEY,
        xi REAL,
        sigma REAL,
        mu REAL,
        p99th REAL,
        NMSE REAL,
        AIC REAL,
        BIC REAL,
        KS_stat REAL
    )
    """)

    # Create "GPD_Distros" table (since 2026-12-18)
    SQLite.DBInterface.execute(db, """
    CREATE TABLE IF NOT EXISTS GPD_Distros (
        variable TEXT PRIMARY KEY,
        u REAL,
        xi REAL,
        sigma REAL,
        p99th REAL,
        NMSE REAL,
        AIC REAL,
        BIC REAL,
        KS_stat REAL,
        n INTEGER
    )
    """)

    # Create "TDists" table
    SQLite.DBInterface.execute(db, """
    CREATE TABLE IF NOT EXISTS TDist (
        variable TEXT PRIMARY KEY,
        mu REAL,
        sigma REAL,
        v REAL,
        NMSE REAL,
        AIC REAL,
        BIC REAL,
        KS_stat REAL,
        n INTEGER,
        n_all INTEGER,
        x_lb REAL,
        x_ub REAL
    )
    """)

    # Create "mixtures" table
    SQLite.DBInterface.execute(db, """
    CREATE TABLE IF NOT EXISTS mixtures (
        variable TEXT PRIMARY KEY,
        w1 REAL,
        mu1 REAL,
        sigma1 REAL,
        w2 REAL,
        mu2 REAL,
        sigma2 REAL,
        x_crit REAL,
        loglik REAL,
        AIC REAL,
        BIC REAL,
        n INTEGER
    )
    """)

    # Create "fences" table
    SQLite.DBInterface.execute(db, """
    CREATE TABLE IF NOT EXISTS fences (
        variable TEXT PRIMARY KEY,
        k REAL,
        n INTEGER,
        n_all INTEGER,
        x_lb REAL,
        x_ub REAL
    )
    """)

    # Create "GEV_quantiles" table
    SQLite.DBInterface.execute(db, """
    CREATE TABLE IF NOT EXISTS Fmoor_quants (
        id INTEGER PRIMARY KEY AUTOINCREMENT,
        Fi_norm_th REAL,
        Qth REAL,
        Fi_norm_emp REAL,
        Qemp REAL
    )
    """)

    close(db)
end

#############################################################################################
# DHGs_post database
"""
    init_dhgs_post_db(db_path)

Create the tables of the post-processing summary of one set of input wave trains over all
cases, `<Set>_post.db`: `DHGs_post.db`, `DHGs_E99_post.db`, `ReFoGWs_post.db`,
`ReFoGWs_P1_post.db` in `TotStats/<FOWT>/PostOFastCalibration/P<fgee>/` (`PostOFastCalibration.jl`),
and `DHGs_post.db`, `DHGs_E99_post.db` in `TotStats/<FOWT>/PostOFastValidation/` (`PostOFastValidation.jl`). One row
per case (`case_no`, its index in the script's case list, and `case_id`):
- `GEV_DHGs_Fi_norm`: GEV fit of the normalised peak tension F̅ᵢ of all the trains of the set,
  with quantiles and goodness of fit (the name is kept for every set);
- `GEV_DHGs_F99_Fi_norm`: the same fit post-hoc screened: only the trains with F̅ᵢ ≥ F̅ⁱ₉₉ₜₕ
  (the threshold of the long runs), IQR outliers removed;
- `GEV_long_Fi_norm`: the GEV of the CWE peak tensions of the long runs, copied from the
  per-case `ERGEEsStats_<case>.db` of `StatsERGEEs` (calibration only; kept, but no longer the
  reference since 2026-12-18);
- `GPD_long_Fi_norm` (since 2026-12-18; calibration only): the generalised Pareto of the CWE peak
  tensions of the long runs over their threshold `u` = F̅ⁱ₉₉ₜₕ, copied from `GPD_Distros` of the
  per-case `ERGEEsStats_<case>.db`: the long-run reference (methodology.md §5.3), with its
  median, 1st and 99th percentiles, goodness of fit and number of CWEs `n`;
- `GPD_DHGs_F99_Fi_norm` (since 2026-12-18): the generalised Pareto of the trains of the set with
  F̅ᵢ ≥ F̅ⁱ₉₉ₜₕ over the same threshold (no IQR removal), the columns of `GPD_long_Fi_norm`: its σ
  and ξ compare directly with the long runs' (the row is deleted with too few trains);
- `E1_power_law`: power law F̅ᵢ = aE̅₁ᵇ (1st-order energy), with E̅₉₉ₜₕ = (F̅ⁱ₉₉ₜₕ/a)^(1/b) and the
  counts above it, false positives and negatives;
- `breaking`: counts of trains below spilling (0.3) and plunging (0.5) breaking, by the
  steepness Sₘₐₓ and by the vertical acceleration ẇ/g of the 1st-order elevation;
- `long_stats`: reference sea state (Hm0, Tp of `Wave1Elev1`), its steepness, F̅ⁱ₉₉ₜₕ and Fᵢʳᵉᶠ;
- `resp_correlations` (since 2026-12-16; calibration only): the Pearson and Spearman
  correlation, and the number `n` of trains with both values, of each wave metric of the
  1st-order elevation with F̅ᵢ. Long format, keyed by `(case_id, source, metric)`, so a metric
  is added without a schema change. `source`: `set` (the trains of the set) or `cwe` (all CWEs
  of the case, the reference: `params_lin` of `CWEs_<case>.db` against their peaks in
  `resp_extremes`, the GEEs of pass 1 of `ERGEEs_<case>.db`). `metric` (`wave_metrics` of
  `HyperGroupsResponse`): `E_nrm`, `Smax` (absolute), `Hmax_nrm`, `H13_nrm`, `GF_siweh`, and
  from the GEEs of each train `Gmax` (peak of their summed envelope, Σ A̅ exp(−((t̅ − t̅ᶜ_d)/T̅_d)²))
  and `s_min` (smallest Δt̅ᶜ_d/(T̅_d,a + T̅_d,b) of consecutive GEEs); a metric without values is
  not written.

The NewWave moved to the `newwave` table of `HyperGroupsResp_<case>.db` on 2026-12-14; the
`Q99th` of `GEV_DHGs_Fi_norm` held the 1st percentile until then. Creates the file if needed.
Tables are created with `CREATE TABLE IF NOT EXISTS`, so existing tables and their rows are
kept, and a changed schema is not applied to an existing file: delete it and regenerate.
Closes the connection and returns `nothing`.
"""
function init_dhgs_post_db(db_path::String)
    db = SQLite.DB(db_path)
    # GEV fits of the set (all trains, and post-hoc screened at F̅ⁱ₉₉ₜₕ) and of the long runs
    for tab ∈ ("GEV_DHGs_F99_Fi_norm",)
        SQLite.DBInterface.execute(db, """
        CREATE TABLE IF NOT EXISTS $tab (
            case_no INTEGER,
            case_id TEXT,
            xi REAL,
            sigma REAL,
            mu REAL,
            Q2 REAL,
            Q1st REAL,
            Q99th REAL,
            NMSE REAL,
            AIC REAL,
            BIC REAL,
            KS_stat REAL,
            PRIMARY KEY (case_no, case_id)
        )
        """)
    end
    # Create "GEV_DHGs_Fi_norm" table
    SQLite.DBInterface.execute(db, """
    CREATE TABLE IF NOT EXISTS GEV_DHGs_Fi_norm (
        case_no INTEGER,    
        case_id TEXT,
        xi REAL,
        sigma REAL,
        mu REAL,
        Q2 REAL,
        Q1st REAL,
        Q99th REAL,
        NMSE REAL,
        AIC REAL,
        BIC REAL,
        KS_stat REAL,
        PRIMARY KEY (case_no, case_id)
    )
    """)

    # Create "E1_power_law" table
    SQLite.DBInterface.execute(db, """
    CREATE TABLE IF NOT EXISTS E1_power_law (
        case_no INTEGER,    
        case_id TEXT,
        a REAL,
        b REAL,
        E1_norm_99th REAL,
        Fi_norm_99th REAL,
        gt_E1_99th INTEGER,
        false_pos INTEGER,
        false_neg INTEGER,
        gt_F99th_long INTEGER,
        PRIMARY KEY (case_no, case_id)
    )
    """)

    # Create "breaking" table
    SQLite.DBInterface.execute(db, """
    CREATE TABLE IF NOT EXISTS breaking (
        case_no INTEGER,    
        case_id TEXT,
        SB_Smax INTEGER,
        PB_Smax INTEGER,
        SB_wdot INTEGER,
        PB_wdot INTEGER,
        PRIMARY KEY (case_no, case_id)
    )
    """)

    # Generalised Pareto over F̅ⁱ₉₉ₜₕ of the long runs and of the set's trains above it (2026-12-18)
    for tab ∈ ("GPD_long_Fi_norm", "GPD_DHGs_F99_Fi_norm")
        SQLite.DBInterface.execute(db, """
        CREATE TABLE IF NOT EXISTS $tab (
            case_no INTEGER,
            case_id TEXT,
            u REAL,
            xi REAL,
            sigma REAL,
            Q2 REAL,
            Q1st REAL,
            Q99th REAL,
            NMSE REAL,
            AIC REAL,
            BIC REAL,
            KS_stat REAL,
            n INTEGER,
            PRIMARY KEY (case_no, case_id)
        )
        """)
    end

    # Create "GEV_long_Fi_norm" table
    SQLite.DBInterface.execute(db, """
    CREATE TABLE IF NOT EXISTS GEV_long_Fi_norm (
        case_no INTEGER,    
        case_id TEXT,
        xi REAL,
        sigma REAL,
        mu REAL,
        Q2 REAL,
        Q1st REAL,
        Q99th REAL,
        NMSE REAL,
        AIC REAL,
        BIC REAL,
        KS_stat REAL,
        PRIMARY KEY (case_no, case_id)
    )
    """)

    # Create "long_stats" table
    SQLite.DBInterface.execute(db, """
    CREATE TABLE IF NOT EXISTS long_stats (
        case_no INTEGER,    
        case_id TEXT,
        Hs REAL,
        Tp REAL,
        ess REAL,
        Fi_norm_99th REAL,
        Fi_ref REAL,
        PRIMARY KEY (case_no, case_id)
    )
    """)

    # Create "resp_correlations" table (long format: one row per case, source and metric)
    SQLite.DBInterface.execute(db, """
    CREATE TABLE IF NOT EXISTS resp_correlations (
        case_no INTEGER,
        case_id TEXT NOT NULL,
        source TEXT NOT NULL,
        metric TEXT NOT NULL,
        n INTEGER,
        pearson REAL,
        spearman REAL,
        PRIMARY KEY (case_id, source, metric)
    )
    """)

    close(db)
end


#############################################################################################
# DHGModel database
"""
    init_dhgmodel_db(db_path)

Create the tables of the DHG parameter model, `TotStats/<FOWT>/FitDHGModel/P<fgee>/<variant>/DHGModel.db`,
written by `FitDHGModel.jl` (deleted and rewritten on every run) and read by `DHGenerator.jl`
(`read_dhg_model`):
- `cond_models`: one row per conditional model x₂ | x₁ (`name`: `A_tcd`, `Td_A`, `Omn_Td`):
  the variables (`x3`: a second conditioning variable, NULL if none), the `family` of x₂
  (bare type name), `kind` (`poly`: polynomial parameter curves; `curves`: Gaussian(s) +
  Fourier terms; `product`: polynomials of x₁ times factors of x₃, `ProductCondModel`), the
  `parametrisation` of the curves (`natural`: the parameters of the family; `mean_shape`: its
  mean and shape, since 2026-12-15 for `Omn_Td`), how they were `fit` (`binned`: through the
  bin fits; `direct`: by maximum likelihood on all GEEs), the binning and `nmin` of its bins, the
  fitted range [`lo`, `hi`] of x₁ (outer bin centres; beyond it the parameters are held), the
  number of GEEs `n` and the pass `fgee`;
- `cond_coefs`: the coefficients of each model, `(name, param, term, k, value)` as
  `coef_rows` (`func/cond_model.jl`) gives them;
- `cond_bins`: the bin fits each model was fitted on (centre, x₁ extent, count, the two
  parameters, log-likelihood);
- `marginals`: the marginal distributions the generator draws from, copied from
  `ERGEEsStats.db` (`tcd`: Student-t, `par1..3` = μ, σ, ν; `Dtcd`: `shift` + the distribution),
  and `tcd_dom`, the location of the dominant GEE (Student-t, copied from `ERGEEsStats.db`
  since 2026-12-16; fitted by `FitDHGModel` to the largest GEE before);
- `mpv`: the most probable values of the joint histograms (`DTev`, `N`, `tcd`, `A`, `Td`) and
  `tlag`, the lag of the elevation crest behind the response peak (T₀ₚ units);
- `phase_model`: the phase model ϕₙ | u (`func/phase_model.jl`, `methodology.md` §5.10) as
  `(param, value)` rows (`phase_rows`: `c`, `Omega_before`, `Omega_after`, `kappa0_*`, `L_*`,
  `p_*`, `split_Omega`, `split_kappa`, `loglik`, `n`);
- `phase_bands`: the phases against the phase model by bands [`lo`, `hi`) of |u|, before and
  after the crest (`phase_coherence`): `n`, the mean resultant length and mean angle of the
  residuals (`R_data`, `angle_data`) and the model's mean resultant length (`R_model`);
- `dependence`: the dependence statistics (`stat`: `spearman`, `kendall`, `dcor`, `mi` [nats])
  of the pairs of chain variables, of the data (`source = 'empirical'`, `lo`, `hi` its 95 %
  interval by half-sampling, `nrep` the half-samples) and of the generator's chain (`'model'`, mean and 2.5–97.5 % over `nrep`
  draws) (`DHGModel.dependence_table`, §5.11);
- `fit_metrics`: metrics of each model against the data (`model`: `A_tcd`, `Td_A`, `Omn_Td`,
  `phi_u`; `metric`, `value`, `se`, `p`, `n`; `DHGModel.fit_checks`, §5.11).

Since 2026-12-15 (replaces the coefficients hard-coded in `DHGen_IO.jl`). Creates the file if
needed. Tables are created with `CREATE TABLE IF NOT EXISTS`, so existing tables and their rows
are kept, and a changed schema is not applied to an existing file: delete it and regenerate.
Closes the connection and returns `nothing`.
"""
function init_dhgmodel_db(db_path::String)
    db = SQLite.DB(db_path)

    SQLite.DBInterface.execute(db, """
    CREATE TABLE IF NOT EXISTS cond_models (
        name TEXT PRIMARY KEY,
        x1 TEXT NOT NULL,
        x2 TEXT NOT NULL,
        x3 TEXT,
        family TEXT NOT NULL,
        kind TEXT NOT NULL CHECK (kind IN ('poly', 'curves', 'product')),
        parametrisation TEXT NOT NULL CHECK (parametrisation IN ('natural', 'mean_shape')),
        fit TEXT NOT NULL CHECK (fit IN ('binned', 'direct')),
        binning TEXT NOT NULL,
        nmin INTEGER NOT NULL,
        lo REAL NOT NULL,
        hi REAL NOT NULL,
        n INTEGER NOT NULL,
        fgee INTEGER NOT NULL
    )
    """)

    SQLite.DBInterface.execute(db, """
    CREATE TABLE IF NOT EXISTS cond_coefs (
        name TEXT NOT NULL,
        param INTEGER NOT NULL CHECK (param IN (1, 2)),
        term TEXT NOT NULL,
        k INTEGER NOT NULL,
        value REAL NOT NULL,
        PRIMARY KEY (name, param, term, k)
    )
    """)

    SQLite.DBInterface.execute(db, """
    CREATE TABLE IF NOT EXISTS cond_bins (
        name TEXT NOT NULL,
        i INTEGER NOT NULL,
        centre REAL NOT NULL,
        lo REAL NOT NULL,
        hi REAL NOT NULL,
        count INTEGER NOT NULL,
        par1 REAL NOT NULL,
        par2 REAL NOT NULL,
        loglik REAL NOT NULL,
        PRIMARY KEY (name, i)
    )
    """)

    SQLite.DBInterface.execute(db, """
    CREATE TABLE IF NOT EXISTS marginals (
        variable TEXT PRIMARY KEY,
        distribution TEXT NOT NULL,
        par1 REAL NOT NULL,
        par2 REAL NOT NULL,
        par3 REAL,
        shift REAL NOT NULL
    )
    """)

    SQLite.DBInterface.execute(db, """
    CREATE TABLE IF NOT EXISTS mpv (
        variable TEXT PRIMARY KEY,
        value REAL NOT NULL
    )
    """)

    SQLite.DBInterface.execute(db, """
    CREATE TABLE IF NOT EXISTS phase_model (
        param TEXT PRIMARY KEY,
        value REAL NOT NULL
    )
    """)

    SQLite.DBInterface.execute(db, """
    CREATE TABLE IF NOT EXISTS phase_bands (
        side TEXT NOT NULL CHECK (side IN ('before', 'after')),
        lo REAL NOT NULL,
        hi REAL NOT NULL,
        n INTEGER NOT NULL,
        R_data REAL NOT NULL,
        angle_data REAL NOT NULL,
        R_model REAL NOT NULL,
        PRIMARY KEY (side, lo)
    )
    """)

    SQLite.DBInterface.execute(db, """
    CREATE TABLE IF NOT EXISTS dependence (
        x1 TEXT NOT NULL,
        x2 TEXT NOT NULL,
        stat TEXT NOT NULL,
        source TEXT NOT NULL CHECK (source IN ('empirical', 'model')),
        value REAL NOT NULL,
        lo REAL NOT NULL,
        hi REAL NOT NULL,
        n INTEGER NOT NULL,
        nrep INTEGER NOT NULL,
        PRIMARY KEY (x1, x2, stat, source)
    )
    """)

    SQLite.DBInterface.execute(db, """
    CREATE TABLE IF NOT EXISTS fit_metrics (
        model TEXT NOT NULL,
        metric TEXT NOT NULL,
        value REAL NOT NULL,
        se REAL,
        p REAL,
        n INTEGER NOT NULL,
        PRIMARY KEY (model, metric)
    )
    """)

    close(db)
end

#############################################################################################
# CalibrationData database (CalibrationData.jl; read by DHGenerator.jl)
"""
    init_calibdata_db(db_path)

Create the tables of `TotStats/<FOWT>/CalibrationData/P<fgee>/CalibrationData.db`, written by
`CalibrationData.jl`: what `DHGenerator.jl` needs of the calibration cases, gathered from the
databases of the calibration chain so that the generator travels with it and `DHGModel.db`
alone (it was hard-coded in `DHGen_IO.jl` until 2026-12-15).
- `fowt`: the FOWT the model is calibrated on (one row): water depth [m], natural periods
  `T0s`, `T0h`, `T0p` [s], the initial fairlead tension `Fi_ref` [kN] and the `CET`;
- `cases`: per calibration case (`case_id`, the code of `js_case`, e.g. `LEG`; `case_label`,
  e.g. `Hs7_Tp12`, the label of the generator's folders): the nominal `Hs_nom`, `Tp_nom`, the
  reference sea state of the long runs (`Hs` = Hm0, `Tp`, `gamma` of the JONSWAP fitted to
  `Wave1Elev1`, `read_long_ref`; `methodology.md` §2.3, §5.3), the spectral energy of that
  JONSWAP `E_JS` = m₀ = Hs²/16 in m² (`spectrum` is normalised to it; the reference of the
  normalised energy E̅ of the generated DHGs, which must exceed it, `methodology.md` §5.13), the cut-off `fcut` [Hz] and
  return period `Te` [s] of the case, the 99th-percentile threshold of the response `Fthr`
  [kN] and normalised, `Fi_norm_99th` = Fthr/Fi_ref − 1, the long runs (`Nr` of `Lr` s), the
  number of zero down-crossing waves of their linear elevation `Nw` (the sum of `Nw` of the
  `lin` rows of `comp_pars` in `Decomp_<case>.db`, over the decomposed records) and the Rayleigh
  most probable maximum wave height of those waves, `Hrem` = Hs·√(ln Nw/2) [m], the upper bound
  of the wave height of a generated DHG (`methodology.md` §5.13);
- `energy_thresholds`: the power law F̅ᵢ = aE̅₁ᵇ of a set of input wave trains (`source`, e.g.
  `refogws_p1`, `dhg`) per case, from `E1_power_law` of its `<Set>_post.db`, and the energy
  threshold `E1_norm_99th` = (Fi_norm_99th/a)^(1/b) on the JONSWAP scale (E̅₁ = H₁/₃²/Hₛᴿ²).

The same schema holds the validation pairs of a FOWT, `TotStats/<FOWT>/ValidationData/
ValidationData.db` (`ValidationData.jl`), and the custom cases typed in by hand (e.g. with DB
Browser for SQLite), `TotStats/<FOWT>/CustomData/CustomData.db`; `DHGenerator.jl` reads any of
them (`DHGen_IO.data_role`, 2026-12-21). Only what the generator uses is `NOT NULL`: `fowt`,
`depth`, `T0s`, `T0p` of `fowt` and `case_id`, `case_label`, `Hs`, `Tp`, `gamma`, `fcut`, `Nw` of
`cases`. The other columns describe the long runs of a case and may be NULL in a custom case
(`Hrem` NULL: the generator computes it from `Hs` and `Nw`).

Creates the file if needed. Tables are created with `CREATE TABLE IF NOT EXISTS`, so existing
tables and their rows are kept, and a changed schema is not applied to an existing file:
delete it and regenerate. Closes the connection and returns `nothing`.
"""
function init_calibdata_db(db_path::String)
    db = SQLite.DB(db_path)

    SQLite.DBInterface.execute(db, """
    CREATE TABLE IF NOT EXISTS fowt (
        fowt TEXT PRIMARY KEY,
        depth REAL NOT NULL,
        T0s REAL NOT NULL,
        T0h REAL,
        T0p REAL NOT NULL,
        Fi_ref REAL,
        CET TEXT
    )
    """)

    SQLite.DBInterface.execute(db, """
    CREATE TABLE IF NOT EXISTS cases (
        case_id TEXT PRIMARY KEY,
        case_no INTEGER,
        case_label TEXT NOT NULL,
        Hs_nom REAL,
        Tp_nom REAL,
        Hs REAL NOT NULL,
        Tp REAL NOT NULL,
        gamma REAL NOT NULL,
        E_JS REAL,
        fcut REAL NOT NULL,
        Te REAL,
        Fthr REAL,
        Fi_norm_99th REAL,
        Nr INTEGER,
        Lr REAL,
        Nw INTEGER NOT NULL,
        Hrem REAL
    )
    """)

    SQLite.DBInterface.execute(db, """
    CREATE TABLE IF NOT EXISTS energy_thresholds (
        source TEXT NOT NULL,
        case_id TEXT NOT NULL,
        a REAL NOT NULL,
        b REAL NOT NULL,
        E1_norm_99th REAL NOT NULL,
        Fi_norm_99th REAL NOT NULL,
        PRIMARY KEY (source, case_id)
    )
    """)

    close(db)
end
