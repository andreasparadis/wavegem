# SQLiteQuery.jl
# Functions that read data from the databases.
# Split from the former single-file SQLiteQueries.jl (now an include shim), plus the generic query_table.
# Expects `using SQLite, DataFrames` in the calling script.

#############################################################################################
# Generic query

"""
    query_table(db, table; cols=nothing, cond=nothing, params=(), order=nothing)
    query_table(db_path, table; ...)

Read columns from one table of an SQLite database and return `(df, all_cols)`. `db` is an open
`SQLite.DB`, which is left open, so a loop can open the database once and query it many
times; with a path `db_path` the database is opened and closed for this one query.
- `df`       : DataFrame with the requested columns (all columns if `cols === nothing`)
- `all_cols` : Vector{String} with the names of every column in `table`

Keywords:
- `cols`   : a String/Symbol or a vector of them. Checked against the table schema.
- `cond`   : optional SQL condition, inserted after `WHERE`. Use `?` placeholders for values.
- `params` : values bound to the `?` placeholders in `cond`.
- `order`  : optional ORDER BY clause, e.g. "run_id, local_id".

`cond` and `order` are inserted as raw SQL, so write them yourself; never build them from untrusted input.

# Examples
```julia
df, colnames = query_table(db, "cwe_pars")
df, _ = query_table(db, "cwe_pars"; cols=["DelT_norm", "Om"], order="run_id, local_id")
df, _ = query_table(db, "resp_stats"; cols=:rms, cond="RespVar = ?", params=("FAIRTEN2",),
                    order="case_id, run_id")
```
"""
function query_table(db::SQLite.DB, table::AbstractString;
                     cols=nothing, cond=nothing, params=(), order=nothing)
    # Quote an SQL identifier (table/column name): handles spaces, odd chars, embedded quotes
    qid(s) = "\"" * replace(String(s), "\"" => "\"\"") * "\""

    # Every column name of the table, from its schema
    info = DataFrame(DBInterface.execute(db, "PRAGMA table_info($(qid(table)))"))
    isempty(info) && error("Table '$table' not found in $(db.file)")
    all_cols = String.(info.name)

    # Requested columns, checked against the schema
    if cols === nothing
        sel = all_cols
    elseif cols isa Union{AbstractString,Symbol}
        sel = [String(cols)]
    else
        sel = String.(collect(cols))
    end
    bad = setdiff(sel, all_cols)
    isempty(bad) || error("Unknown column(s) $(bad) in '$table'. Available: $(all_cols)")

    sql = "SELECT " * join(qid.(sel), ", ") * " FROM " * qid(table)
    cond  === nothing || (sql *= " WHERE " * cond)
    order === nothing || (sql *= " ORDER BY " * order)

    df = DataFrame(DBInterface.execute(db, sql, collect(params)))
    return df, all_cols
end

function query_table(db_path::AbstractString, table::AbstractString; kwargs...)
    isfile(db_path) || error("Database not found: $db_path")
    db = SQLite.DB(db_path)
    try
        return query_table(db, table; kwargs...)
    finally
        close(db)
    end
end

#############################################################################################
# Per case and CET ERGEEs and ReEvent databases: datasets for the statistics
"""
    read_ergees_datasets(ergees_path, reevent_path; pass = 1)

The normalised datasets of one case and CET for the statistics (`CleanDatasets.jl`), from
`ERGEEs_<case>.db` (`cwe_pars`, `gee_pars`, `peak_intervals`) and `ReEvent_<case>.db`
(`recon_stats`). `pass` (1 or 2) selects the GEEs and intervals of that pass, the matching
N̅ (`N_1p`, `N_2p`), envelope error (`NMSE_u_1p`, `NMSE_u`) and reconstruction
(`ReFoGWs_P1`, `ReFoGWs`). Events without a 1st-pass GEE (`maxA` NULL) are left out of the
event datasets, with a warning.

Returns a named tuple, rows ordered by `(run_id, local_id)` (and pass, n):
- `keys`: `DataFrame` of `run_id, local_id`, one row per event (the rows of `CWE` and `recon`);
- `CWE`: columns `[Om phi_tld DelT_norm N maxA]`;
- `GEE`: columns `[A T T_d t_c t_c_d Om_n phi_n]`, one row per GEE of the pass, and
  `GEE_keys`, its `run_id, local_id, n`;
- `Dt`: columns `[Delta_t_c Delta_t_c_d]`, one row per interval, `Dt_keys`, its
  `run_id, local_id, n`, and `Dt_ev`, the row of `keys` of each interval's event (0 if that
  event is not in `keys`);
- `recon`: columns `[NMSE_u t_NMSE t_CCR t_CS s_NMSE s_CS]`.
Throws an `ArgumentError` for another `pass` or a missing file, an error if an event lacks its
reconstruction.
"""
function read_ergees_datasets(ergees_path::AbstractString, reevent_path::AbstractString; pass::Integer = 1)
    pass ∈ (1, 2) || throw(ArgumentError("pass = $pass: choose 1 or 2"))
    for f ∈ (ergees_path, reevent_path)
        isfile(f) || throw(ArgumentError("$f not found"))
    end
    N, NMSE_u, recon = pass == 1 ? ("N_1p", "NMSE_u_1p", "ReFoGWs_P1") : ("N_2p", "NMSE_u", "ReFoGWs")

    cwe, gee, dt = SQLite.DB(ergees_path) |> db -> try
        (DBInterface.execute(db, """
             SELECT run_id, local_id, Om, phi_tld, DelT_norm, $N AS N, maxA, $NMSE_u AS NMSE_u
             FROM cwe_pars ORDER BY run_id, local_id""") |> DataFrame,
         DBInterface.execute(db, """
             SELECT run_id, local_id, n, A, T, T_d, t_c, t_c_d, Om_n, phi_n FROM gee_pars WHERE pass = ?
             ORDER BY run_id, local_id, n""", (Int64(pass),)) |> DataFrame,
         DBInterface.execute(db, """
             SELECT run_id, local_id, n, Delta_t_c, Delta_t_c_d FROM peak_intervals WHERE pass = ?
             ORDER BY run_id, local_id, n""", (Int64(pass),)) |> DataFrame)
    finally
        close(db)
    end

    nA = count(ismissing, cwe.maxA)
    nA > 0 && @warn "$nA event(s) without a 1st-pass GEE left out of the event datasets"
    cwe = cwe[.!ismissing.(cwe.maxA), :]

    rs = SQLite.DB(reevent_path) |> db -> try
        DBInterface.execute(db, """
            SELECT run_id, local_id, t_NMSE, t_CCR, t_CS, s_NMSE, s_CS FROM recon_stats
            WHERE recon = ?""", (recon,)) |> DataFrame
    finally
        close(db)
    end
    rs = leftjoin(cwe[:, [:run_id, :local_id, :NMSE_u]], rs, on = [:run_id, :local_id])
    sort!(rs, [:run_id, :local_id])
    any(ismissing, rs.t_NMSE) && error("Events of $(ergees_path) without a reconstruction in $(reevent_path): run BatchReEvent.jl")

    row = Dict((k.run_id, k.local_id) => i for (i, k) ∈ enumerate(eachrow(cwe)))
    M(df, cols) = Matrix{Float64}(df[:, cols])
    return (keys = cwe[:, [:run_id, :local_id]],
            CWE = M(cwe, [:Om, :phi_tld, :DelT_norm, :N, :maxA]),
            GEE = M(gee, [:A, :T, :T_d, :t_c, :t_c_d, :Om_n, :phi_n]),
            GEE_keys = gee[:, [:run_id, :local_id, :n]],
            Dt = M(dt, [:Delta_t_c, :Delta_t_c_d]),
            Dt_keys = dt[:, [:run_id, :local_id, :n]],
            Dt_ev = [get(row, (r.run_id, r.local_id), 0) for r ∈ eachrow(dt)],
            recon = M(rs, [:NMSE_u, :t_NMSE, :t_CCR, :t_CS, :s_NMSE, :s_CS]))
end

"""
    calculate_ratios(db_path)

For the 1st-pass GEEs of each event in an ERGEEs database (`gee_pars`), in time order, the
interval Δt̅ᶜ_d between consecutive GEEs and the ratios of their widths T_d and amplitudes A
(later over earlier).

Returns a matrix with one row per interval: `[Delta_t_c_d, T_d ratio, A ratio]`.
"""
function calculate_ratios(db_path::String)
    db = SQLite.DB(db_path)
    df = try
        DBInterface.execute(db, """
            SELECT run_id, local_id, t_c_d, T_d, A FROM gee_pars WHERE pass = 1
            ORDER BY run_id, local_id, t_c""") |> DataFrame
    finally
        close(db)
    end

    R = Matrix{Float64}(undef, 0, 3)
    for g ∈ groupby(df, [:run_id, :local_id])
        for i ∈ 1:nrow(g)-1
            R = vcat(R, [g.t_c_d[i+1]-g.t_c_d[i]  g.T_d[i+1]/g.T_d[i]  g.A[i+1]/g.A[i]])
        end
    end
    return R
end

"""
    read_tcr_dom(db_path)

The centre t̅ᶜ_d = tᶜ/T₀ᵍ of the dominant GEE (1st pass, `n = 1`) of every event in an
ERGEEs database (`gee_pars`), ordered by event. Returns a `Vector{Float64}`. Throws an
`ArgumentError` if the file does not exist (instead of creating an empty one).
"""
function read_tcr_dom(db_path::String)
    isfile(db_path) || throw(ArgumentError("$db_path not found"))
    db = SQLite.DB(db_path)
    try
        df = DBInterface.execute(db, """
            SELECT t_c_d FROM gee_pars WHERE pass = 1 AND n = 1
            ORDER BY run_id, local_id""") |> DataFrame
        return Vector{Float64}(df.t_c_d)
    finally
        close(db)
    end
end

"""
    extract_preceding_intervals(db_path)

For each event in an ERGEEs database with at least two 1st-pass GEEs, the interval in
t̅ᶜ_d between the dominant GEE (`n = 1`) and the GEE just before it in time; events whose
dominant GEE comes first are skipped. Intervals above 5 are reported with a warning.

Returns a `Vector{Float64}`; empty, with a warning, if the file does not exist.
"""
function extract_preceding_intervals(db_path::String)
    if !isfile(db_path)
        @warn "Database file not found: $db_path"
        return Float64[]
    end

    db = SQLite.DB(db_path)
    df = try
        DBInterface.execute(db, """
            SELECT run_id, local_id, n, t_c_d FROM gee_pars WHERE pass = 1
            ORDER BY run_id, local_id, t_c""") |> DataFrame
    finally
        close(db)
    end

    preceding_intervals = Float64[]
    for g ∈ groupby(df, [:run_id, :local_id])
        k = findfirst(==(1), g.n)          # dominant GEE, in time order
        (isnothing(k) || k == 1) && continue
        dt_prec = g.t_c_d[k] - g.t_c_d[k-1]
        dt_prec > 5.0 && @warn "Unusually large interval detected!" run_id=g.run_id[1] local_id=g.local_id[1] dt_prec
        push!(preceding_intervals, dt_prec)
    end

    return preceding_intervals
end

#############################################################################################
# OFastResp_* database
"""
    read_sea_state(db_path, source)

Read the sea state of one elevation source (e.g. `"lin"`, `"JONSWAP"`) from
`inp_sea_state` of an OFastResp database: the reference used to normalise the events.

Returns `Hm0, Tp, gamma` (γ fitted, except for source `"JONSWAP"`). Throws an error unless
exactly one row matches.
"""
function read_sea_state(db_path::String, source::String)
    # Read the sea-state features of one elevation source from the "inp_sea_state" table
    # (written by BatchPostOFast.jl). Returns the spectral significant wave height Hm0,
    # the peak period Tp and the JONSWAP γ (fitted, except for source "JONSWAP").
    db = SQLite.DB(db_path)
    df = DBInterface.execute(db, "SELECT Hm0, Tp, gamma FROM inp_sea_state WHERE source = ?", (source,)) |> DataFrame
    SQLite.close(db)
    if nrow(df) != 1
        error("No unique '$source' row in inp_sea_state of $db_path")
    end
    return df.Hm0[1], df.Tp[1], df.gamma[1]
end

"""
    read_extremes(db_path, CET, run)

Read the extreme responses of critical event type `CET` (its label: `"MaxFair"`, …; see
`cet_info`) for one run from `resp_extremes` of an OFastResp database, ordered by `cwe_id`.

Returns a `DataFrame` with columns `cwe_id`, `t`, `value` (no rows if the run has no events).
"""
function read_extremes(db_path::AbstractString, CET::AbstractString, run::Integer)
    db = SQLite.DB(db_path)
    try
        return DBInterface.execute(db, """
            SELECT cwe_id, t, value
            FROM resp_extremes
            WHERE CET = ? AND run_id = ?
            ORDER BY cwe_id
        """, (CET, Int64(run))) |> DataFrame
    finally
        SQLite.close(db)
    end
end

"""
    read_resp_runs(db_path)

Read the run ids that have OpenFAST responses in an OFastResp database: the distinct `run_id`
of `resp_stats`, which `BatchPostOFast.jl` writes for every run it processes, with or without
extremes (`resp_extremes` has no rows for a run without events).

Returns a sorted `Vector{Int}`.
"""
function read_resp_runs(db_path::AbstractString)
    db = SQLite.DB(db_path)
    try
        df = DBInterface.execute(db, "SELECT DISTINCT run_id FROM resp_stats ORDER BY run_id") |> DataFrame
        return Int.(df.run_id)
    finally
        SQLite.close(db)
    end
end

"""
    read_fairten2_rms(db_path)

Read the RMS of the fairlead tension `FAIRTEN2` of every run from `resp_stats` of an
OFastResp database, ordered by case and run.

Returns a vector.
"""
function read_fairten2_rms(db_path::String)
    db = SQLite.DB(db_path)

    # Query to select rms values where RespVar is "FAIRTEN2"
    result = DBInterface.execute(db, """
        SELECT rms
        FROM resp_stats
        WHERE RespVar = 'FAIRTEN2'
        ORDER BY case_id, run_id
    """) |> DataFrame

    close(db)

    # Return the rms values as a vector
    return result.rms
end

#############################################################################################
# Per case Critical Wave Events database: CWEs_*.db
"""
    read_lin_elev(stmt, CET, run_id, local_id)

Read one event's time history with the prepared statement `stmt`, which must select the
columns `time` and `elev` (BLOBs of `Float64`, as written by `add_lin_elev!`) for a
`(CET, run_id, local_id)`, with `CET` the label of the critical event type (e.g.
`"MaxFair"`), in that order of placeholders. Throws a `KeyError` if there is no such event.

Returns `t, elev`. The current CWEs schema has no `elev` column; select e.g.
`lin AS elev` from `time_histories` (see the known issues).
"""
function read_lin_elev(stmt::SQLite.Stmt, CET::AbstractString, run_id::Integer, local_id::Integer)
    df = DBInterface.execute(stmt, (String(CET), Int64(run_id), Int64(local_id))) |> DataFrame
    isempty(df) && throw(KeyError((CET, run_id, local_id)))

    t = copy(reinterpret(Float64, df.time[1]))
    elev = copy(reinterpret(Float64, df.elev[1]))
    return t, elev
end

"""
    read_cwe_band(stmt, CET, run_id, local_id)

Read the limits of one CWE (the frequency band; `t_lb`, `t_ub` of `time_histories` or
`skipped`, on the stored time axis) with the prepared statement `stmt`, which must select
`t_lb, t_ub` for a `(CET, run_id, local_id)`, in that order of placeholders. Throws a
`KeyError` if there is no such event. Returns `(t_lb, t_ub)`; the CWE duration ΔTₑᵥ is
`t_ub − t_lb`.
"""
function read_cwe_band(stmt::SQLite.Stmt, CET::AbstractString, run_id::Integer, local_id::Integer)
    df = DBInterface.execute(stmt, (String(CET), Int64(run_id), Int64(local_id))) |> DataFrame
    isempty(df) && throw(KeyError((CET, run_id, local_id)))
    return Float64(df.t_lb[1]), Float64(df.t_ub[1])
end

#############################################################################################
# Per case and CET ERGEEs and ReEvent databases: ERGEEs_*.db, ReEvent_*.db
"""
    gees_dim_stmt(db)

Prepared statement for [`read_gees_dim`](@ref) on the **open** ERGEEs database `db`.
"""
gees_dim_stmt(db::SQLite.DB) = SQLite.Stmt(db, """
    SELECT pass, n, t_c, T, A, omega_n, phi_n FROM gee_pars_dim
    WHERE run_id = ? AND local_id = ? ORDER BY pass, n""")

"""
    read_gees_dim(stmt, run_id, local_id)

Read the GEEs of one event in physical units (`gee_pars_dim` of `ERGEEs_<case>.db`) with the
statement `stmt` = [`gees_dim_stmt`](@ref)`(db)`, ordered by pass and number. Throws a
`KeyError` if the event has no GEE. Returns a `DataFrame` with columns `pass`, `n`, `t_c` [s],
`T` [s], `A` [m], `omega_n` [rad/s], `phi_n` [rad], the input of `ReEvent.reevent_event`.
"""
function read_gees_dim(stmt::SQLite.Stmt, run_id::Integer, local_id::Integer)
    df = DBInterface.execute(stmt, (Int64(run_id), Int64(local_id))) |> DataFrame
    isempty(df) && throw(KeyError((run_id, local_id)))
    return df
end

"""
    read_reevent_elev(db, run_id, local_id)

Read the hyper-group record of one event from `time_histories` of a `ReEvent_<case>.db` (open
connection `db`). Throws a `KeyError` if the event is not there. Returns a named tuple of
`Float64` vectors `(time, event, ReFoGWs, ReFoGWs_P1)`.
"""
function read_reevent_elev(db::SQLite.DB, run_id::Integer, local_id::Integer)
    df = DBInterface.execute(db, """
        SELECT time, event, ReFoGWs, ReFoGWs_P1 FROM time_histories
        WHERE run_id = ? AND local_id = ?""", (Int64(run_id), Int64(local_id))) |> DataFrame
    isempty(df) && throw(KeyError((run_id, local_id)))
    return (time = blob_f64(df.time[1]), event = blob_f64(df.event[1]),
            ReFoGWs = blob_f64(df.ReFoGWs[1]), ReFoGWs_P1 = blob_f64(df.ReFoGWs_P1[1]))
end

#############################################################################################
# Decomp_* database
"""
    blob_f64(b)

`Float64` values stored as raw bytes in a `BLOB` (written with `f64_blob`).
"""
blob_f64(b) = copy(reinterpret(Float64, b))

"""
    read_decomp_elev(db, run_id; cols = ("time", "lin"))

Read time histories of one run from `elev_decomp` of a `Decomp_<case>.db` (open connection
`db`). `cols`: any of `time`, `nln`, `lin`, `minus_2nd`, `plus_2nd`, `third`. Throws a
`KeyError` if the run is not in the database.

Returns a named tuple of `Float64` vectors, one per column, e.g. `(time = …, lin = …)`.
"""
function read_decomp_elev(db::SQLite.DB, run_id::Integer; cols = ("time", "lin"))
    allowed = ("time", "nln", "lin", "minus_2nd", "plus_2nd", "third")
    cols = String.(collect(cols))
    bad = setdiff(cols, allowed)
    isempty(bad) || error("Unknown column(s) $(bad) in 'elev_decomp'. Available: $(allowed)")
    df = DBInterface.execute(db, "SELECT $(join(cols, ", ")) FROM elev_decomp WHERE run_id = ?",
                             (Int64(run_id),)) |> DataFrame
    isempty(df) && throw(KeyError(run_id))
    return NamedTuple{Tuple(Symbol.(cols))}(Tuple(blob_f64(df[1, c]) for c in cols))
end

"""
    read_decomp_spectra(db, run_id)

Read the spectra of one run from `spectra` of a `Decomp_<case>.db` (open connection `db`).
Throws a `KeyError` if the run is not in the database.

Returns `f, amp, phi`: frequencies [Hz] and the amplitude [m] and phase [rad] matrices, one
column per component (nln, lin, minus_2nd, plus_2nd, third), as written by `add_decomp_run!`.
"""
function read_decomp_spectra(db::SQLite.DB, run_id::Integer)
    df = DBInterface.execute(db, "SELECT * FROM spectra WHERE run_id = ?", (Int64(run_id),)) |> DataFrame
    isempty(df) && throw(KeyError(run_id))
    comps = ("nln", "lin", "minus_2nd", "plus_2nd", "third")
    f = blob_f64(df[1, "f"])
    amp = reduce(hcat, [blob_f64(df[1, "amp_" * c]) for c in comps])
    phi = reduce(hcat, [blob_f64(df[1, "phi_" * c]) for c in comps])
    return f, amp, phi
end

"""
    read_decomp_provenance(db)

The runs of a `Decomp_<case>.db` (open connection `db`) and the settings they were decomposed
with: a `DataFrame` of `run_id`, `tstart`, `tend`, `fcut`, `gamma` from `provenance`, ordered
by `run_id` (empty if no run is stored).
"""
function read_decomp_provenance(db::SQLite.DB)
    return DBInterface.execute(db, "SELECT run_id, tstart, tend, fcut, gamma FROM provenance ORDER BY run_id") |> DataFrame
end

#############################################################################################
# CleanDsets_* databases (per case) and CleanDsets.db (pooled)
# The kept rows of one table, columns of CLEAN_COLS, in key order
function _read_clean(db::SQLite.DB, tab::Symbol)
    cols = join(CLEAN_COLS[tab], ", ")
    info = DataFrame(DBInterface.execute(db, "PRAGMA table_info($tab)"))
    lead = "case_id" ∈ info.name ? "case_id, " : ""
    n = tab ∈ (:GEE, :Dt) ? ", n" : ""
    return DBInterface.execute(db, "SELECT $cols FROM $tab WHERE kept = 1 ORDER BY $(lead)run_id, local_id$n") |> DataFrame
end

"""
    read_clean_dbs(db_path)

Read the clean dataset (the rows with `kept = 1`) of a clean-data database: per case,
`CleanDsets_<case>.db` (`clean_db_file`), or pooled, `CleanDsets.db` of `AggregateCleanDBs.jl`;
rows in key order (`case_id`, `run_id`, `local_id`, `n`).

Returns `gee, cwe, dt, Fi_norm`: matrices with the columns
`[A, T, Td, tc, tcd, Om_n, phi_n]`, `[Om, phi_tld, DTev, N, max_A]` and
`[Dtc, Dtcd]`, and the vector of normalised mooring responses. Throws an `ArgumentError` if
the file does not exist.
"""
function read_clean_dbs(db_path::String)
    isfile(db_path) || throw(ArgumentError("$db_path not found"))
    db = SQLite.DB(db_path)
    try
        M(t) = Matrix{Float64}(_read_clean(db, t))
        return M(:GEE), M(:CWE), M(:Dt), Vector{Float64}(_read_clean(db, :Fmoor).Fi_norm)
    finally
        close(db)
    end
end

"""
    read_combined_clean_db(db_path)

The same as [`read_clean_dbs`](@ref), kept for the scripts that read the pooled database.
"""
read_combined_clean_db(db_path::String) = read_clean_dbs(db_path)

"""
    read_cwe_peaks(db_path)

The normalised peak tension F̅ⁱ of every CWE of a clean-data database (per case or pooled),
kept or dropped by the conditioning (all rows of `Fmoor`), in key order. The sample of the
long-run reference GEV: the tail of the extreme responses of the sea state, whatever the
reconstruction of each event achieves (`methodology.md` §5.3, 2026-12-15). Throws an
`ArgumentError` if the file does not exist.
"""
function read_cwe_peaks(db_path::String)
    isfile(db_path) || throw(ArgumentError("$db_path not found"))
    db = SQLite.DB(db_path)
    try
        info = DataFrame(DBInterface.execute(db, "PRAGMA table_info(Fmoor)"))
        lead = "case_id" ∈ info.name ? "case_id, " : ""
        df = DBInterface.execute(db, "SELECT Fi_norm FROM Fmoor ORDER BY $(lead)run_id, local_id") |> DataFrame
        return Vector{Float64}(df.Fi_norm)
    finally
        close(db)
    end
end

#############################################################################################
# ERGEEsStats_* database
"""
    read_distributions(db_path)

Read the fitted distributions from `distributions` of an ERGEEsStats database.

Returns a `Dict` from variable name to a named tuple
`(distribution, par1, par2, shift, mean, var_sqrt, median, mode, skew, kurt)`, with missing
values as NaN (`shift` as 0: the variable is `shift` + the distribution). The goodness-of-fit
columns are not read. Throws an `ArgumentError` if the file does not exist.
"""
function read_distributions(db_path::String)
    isfile(db_path) || throw(ArgumentError("$db_path not found"))
    db = SQLite.DB(db_path)

    # Read all data from the table
    df = DBInterface.execute(db, """
        SELECT variable, distribution, par1, par2, shift, mean, var_sqrt, median, mode, skew, kurt
        FROM distributions
        ORDER BY _rowid_
    """) |> DataFrame

    close(db)

    # Helper function to convert missing values to NaN for Float64 fields
    c_nan(x) = coalesce(x, NaN)

    # Construct Dictionary: "variable_name" => (distribution = ..., par1 = ..., ...)
    dist_dict = Dict(
        row.variable => (
            distribution = row.distribution,
            par1         = c_nan(row.par1),
            par2         = c_nan(row.par2),
            shift        = coalesce(row.shift, 0.0),
            mean         = c_nan(row.mean),
            var_sqrt     = c_nan(row.var_sqrt),
            median       = c_nan(row.median),
            mode         = c_nan(row.mode),
            skew         = c_nan(row.skew),
            kurt         = c_nan(row.kurt),
        )
        for row in eachrow(df)
    )

    return dist_dict
end

"""
    read_GEV_distros(db_path)

Read the GEV fits from `GEV_Distros` of an ERGEEsStats database.

Returns `varname, pars`: the variable name of the **first** row only, and a matrix with one
row `[xi, sigma, mu]` per stored fit. Meant for a table with a single fit.
"""
function read_GEV_distros(db_path::String)
    db = SQLite.DB(db_path)

    # Read all data from the table
    varname = DBInterface.execute(db, """
        SELECT variable
        FROM GEV_Distros
        ORDER BY _rowid_
    """) |> DataFrame |> first |> first

    result = DBInterface.execute(db, """
        SELECT xi, sigma, mu
        FROM GEV_Distros
        ORDER BY _rowid_
    """) |> DataFrame

    close(db)

    return varname, Matrix(result)
end

"""
    read_fences(db_path)

The fences of the variables of a fitted-distribution database (`fences`, `add_fences`): a
`DataFrame` with `variable, k, n, n_all, x_lb, x_ub`, `missing` where no fence was applied.
"""
function read_fences(db_path::String)
    isfile(db_path) || throw(ArgumentError("$db_path not found"))
    db = SQLite.DB(db_path)
    try
        return DataFrame(DBInterface.execute(db, "SELECT variable, k, n, n_all, x_lb, x_ub FROM fences ORDER BY variable"))
    finally
        close(db)
    end
end

"""
    read_TDist(db_path)

Read the Student-t fits from `TDist` of an ERGEEsStats database.

Returns a `Dict` from variable name to `(mu, sigma, v)`.
"""
function read_TDist(db_path::String)
    db = SQLite.DB(db_path)

    # Fetch the variable names and their parameters together in one query
    df = DBInterface.execute(db, """
        SELECT variable, mu, sigma, v
        FROM TDist
    """) |> DataFrame

    close(db)

    # Construct a Dictionary mapping variable names to their parameters
    # Dict( "variable_name" => (mu, sigma, v) )
    tdist_dict = Dict(
        row[:variable] => (row[:mu], row[:sigma], row[:v]) 
        for row in eachrow(df)
    )

    return tdist_dict
end

"""
    read_fmoor_quants(db_path)

Read the quantiles of the normalised mooring response from `Fmoor_quants` of an ERGEEsStats
database, in insertion order, dropping the NULL padding of each column.

Returns `Fi_norm_th, Qth, Fi_norm_emp, Qemp`.
"""
function read_fmoor_quants(db_path::String)
    db = SQLite.DB(db_path)

    # Query all data from the table
    data = DBInterface.execute(db, "SELECT Fi_norm_th, Qth, Fi_norm_emp, Qemp FROM Fmoor_quants ORDER BY id") |>
           DataFrame

    # Close the database connection
    close(db)

    # Extract each column as a vector
    Fi_norm_th_vec = Float64[skipmissing(data.Fi_norm_th)...]
    Qth_vec = Float64[skipmissing(data.Qth)...]
    Fi_norm_emp_vec = Float64[skipmissing(data.Fi_norm_emp)...]
    Qemp_vec = Float64[skipmissing(data.Qemp)...]

    return Fi_norm_th_vec, Qth_vec, Fi_norm_emp_vec, Qemp_vec
end

#############################################################################################
# DHG parameters (gees table)
"""
    read_dhg_pars(db_path)

Read the GEE parameters of a set of generated DHGs from the `gees` table of a DHG database
(`DHG_<case>.db`, written by `DHGenerator.jl`), ordered by DHG (`run_id`) and GEE.

Returns a named tuple `(N, M, tcr, A, Tr, Omn, phin, Dtcr)`: N GEEs per DHG (counted for the
first DHG, assumed equal for all), M DHGs, the parameter vectors of all GEEs, and the
intervals between successive centres after sorting each DHG's `tcr`.
"""
function read_dhg_pars(db_path::String)
    db = SQLite.DB(db_path)
    
    # Query all records sorted by run_id and n
    query = "SELECT run_id, n, tcr, Tr, A, Omn, phin FROM gees ORDER BY run_id, n"
    df = DBInterface.execute(db, query) |> DataFrame
    SQLite.close(db)
    
    # Calculate M: count of distinct run_id values
    unique_runs = unique(df.run_id)
    M = length(unique_runs)
    
    # Calculate N: count of n entries for the first run_id
    first_run_id = df.run_id[1]
    N = count(==(first_run_id), df.run_id)
    
    # Extract parameter vectors directly
    tcr = df.tcr
    A = df.A
    Tr = df.Tr
    Omn = df.Omn
    phin = df.phin
    
    # Compute Δt̅ᶜᵣ: difference between consecutive values of sorted tcr per run_id group and concatenate
    Dtcr = Float64[]
    for run in unique_runs
        run_tcrs = df.tcr[df.run_id .== run]
        append!(Dtcr, diff(sort(run_tcrs)))
    end
    
    # Return a NamedTuple matching your dictionary-like accessing keys
    return (
        N = N,
        M = M,
        tcr = tcr,
        A = A,
        Tr = Tr,
        Omn = Omn,
        phin = phin,
        Dtcr = Dtcr
    )
end


#############################################################################################
# Per case responses to the input wave trains (HyperGroupsResp_*.db) and long-run statistics
"""
    read_hgresp(db_path, tab_name)

All rows of a response table of `HyperGroupsResp_<case>.db` (`<set>_nln_resp` or
`<set>_lin_resp`, `init_hypergroupsresp_db`), in key order (`dhg_id`, or `run_id, local_id`
for the sets keyed by event, `HGRESP_SETS`). Throws an error if the file or the table does not
exist.
"""
function read_hgresp(db_path::AbstractString, tab_name::AbstractString)
    keyed = Dict("$(s)_$(e)_resp" => k for (s, k) ∈ HGRESP_SETS for e ∈ ("nln", "lin"))
    order = get(keyed, tab_name, :generated) === :event ? "run_id, local_id" : "case_id, dhg_id"
    df, _ = query_table(db_path, tab_name; order = order)
    return df
end

"""
    read_newwave(db_path, case_id)

The `newwave` row of `case_id` in `HyperGroupsResp_<case>.db` as a one-row `DataFrame`, or
`nothing` if there is none.
"""
function read_newwave(db_path::AbstractString, case_id::AbstractString)
    df, _ = query_table(db_path, "newwave"; cond = "case_id = ?", params = (case_id,))
    return nrow(df) == 1 ? df : nothing
end

"""
    read_state_snapshots(db_path; source = nothing)

The rows of `state_snapshots` of a `HyperGroupsResp_<case>.db` (`StateSnapshots.jl`), of one
`source` (`"long"` or a set) or of all, ordered by source, key and instant. Throws an error if
the file or the table does not exist.
"""
function read_state_snapshots(db_path::AbstractString; source = nothing)
    df, _ = source === nothing ?
        query_table(db_path, "state_snapshots"; order = "source, run_id, local_id, dhg_id, instant DESC") :
        query_table(db_path, "state_snapshots"; cond = "source = ?", params = (String(source),),
                    order = "run_id, local_id, dhg_id, instant DESC")
    return df
end

"""
    read_gev_distr(db_path, variable)

The GEV fit of `variable` (e.g. `"Fi_moor"`) in `GEV_Distros` of an `ERGEEsStats` database
(`StatsERGEEs.jl`): a named tuple `(xi, sigma, mu, p99th, NMSE, AIC, BIC, KS_stat)`, or
`nothing` if the file or the row does not exist.
"""
function read_gev_distr(db_path::AbstractString, variable::AbstractString)
    isfile(db_path) || return nothing
    df, _ = query_table(db_path, "GEV_Distros"; cond = "variable = ?", params = (variable,))
    nrow(df) == 1 || return nothing
    r = df[1, :]
    return (xi = r.xi, sigma = r.sigma, mu = r.mu, p99th = r.p99th, NMSE = r.NMSE, AIC = r.AIC,
            BIC = r.BIC, KS_stat = r.KS_stat)
end

"""
    read_gpd_distr(db_path, variable)

The generalised Pareto fit of `variable` (e.g. `"Fi_moor"`) in `GPD_Distros` of a per-case
`ERGEEsStats` database (`StatsERGEEs.jl`, since 2026-12-18): a named tuple `(u, xi, sigma,
p99th, NMSE, AIC, BIC, KS_stat, n)`, or `nothing` if the file, the table (a database written
before 2026-12-18) or the row does not exist.
"""
function read_gpd_distr(db_path::AbstractString, variable::AbstractString)
    isfile(db_path) || return nothing
    db = SQLite.DB(db_path)
    has = try
        !isempty(DataFrame(DBInterface.execute(db, "PRAGMA table_info(GPD_Distros)")))
    finally
        close(db)
    end
    has || return nothing
    df, _ = query_table(db_path, "GPD_Distros"; cond = "variable = ?", params = (variable,))
    nrow(df) == 1 || return nothing
    r = df[1, :]
    return (u = r.u, xi = r.xi, sigma = r.sigma, p99th = r.p99th, NMSE = r.NMSE, AIC = r.AIC,
            BIC = r.BIC, KS_stat = r.KS_stat, n = r.n)
end

"""
    read_resp_correlations(db_path; case_id = nothing)

The rows of `resp_correlations` of a `<Set>_post.db` (all cases, or one `case_id`), ordered by
case, source and metric: a `DataFrame` with `case_no, case_id, source, metric, n, pearson,
spearman`.
"""
function read_resp_correlations(db_path::AbstractString; case_id = nothing)
    isfile(db_path) || throw(ArgumentError("$db_path not found"))
    kw = case_id === nothing ? () : (cond = "case_id = ?", params = (String(case_id),))
    df, _ = query_table(db_path, "resp_correlations"; order = "case_no, case_id, source, metric", kw...)
    return df
end

"""
    read_long_ref(db_path; CET = "MaxFair")

The reference of a case's long runs from its `OFastResp_<case>.db` (`BatchPostOFast.jl`):
`(Hs, Tp, gamma)`, Hm0, Tp and fitted γ of `Wave1Elev1` (`read_sea_state`), and from
`ext_resp_stats` of `CET` the `threshold` [kN] of the extremes, the number of runs `Nr` and
their length `Lr` [s]. Throws an error if a row is missing.
"""
function read_long_ref(db_path::AbstractString; CET::AbstractString = "MaxFair")
    isfile(db_path) || error("Database not found: $db_path (run BatchPostOFast.jl)")
    Hs, Tp, γ = read_sea_state(db_path, "Wave1Elev1")
    df, _ = query_table(db_path, "ext_resp_stats"; cols = ["threshold", "Nr", "Lr"],
                        cond = "CET = ?", params = (CET,))
    nrow(df) == 1 || error("No '$CET' row in ext_resp_stats of $db_path")
    return (Hs = Hs, Tp = Tp, gamma = γ, threshold = df.threshold[1], Nr = df.Nr[1], Lr = df.Lr[1])
end

#############################################################################################
# DHGModel database (init_dhgmodel_db)
"""
    read_cond_models(db_path; build = model_from_rows)

The conditional models of a `DHGModel.db` (`FitDHGModel.jl`): a `Dict` of name (`"A_tcd"`,
`"Td_A"`, `"Omn_Td"`) to model, each rebuilt by `build(kind, family, binning, range, coefs,
bins; parametrisation, fit)`, by default `model_from_rows` of `func/cond_model.jl` (which the
caller must include). A `product` model is conditioned on `x3` as well (`cond_samp(m, x; x₃)`).
"""
function read_cond_models(db_path::AbstractString; build = model_from_rows)
    isfile(db_path) || error("Database not found: $db_path (run FitDHGModel.jl)")
    M, _ = query_table(db_path, "cond_models")
    C, _ = query_table(db_path, "cond_coefs")
    B, _ = query_table(db_path, "cond_bins")
    models = Dict{String, Any}()
    for r in eachrow(M)
        c = [(Int(x.param), String(x.term), Int(x.k), Float64(x.value)) for x in eachrow(C) if x.name == r.name]
        b = [(Int(x.i), x.centre, x.lo, x.hi, Int(x.count), x.par1, x.par2, x.loglik) for x in eachrow(B) if x.name == r.name]
        models[r.name] = build(r.kind, r.family, r.binning, (r.lo, r.hi), c, b; parametrisation = r.parametrisation,
                               fit = r.fit)
    end
    return models
end

"""
    read_dhg_model(db_path; build = model_from_rows, family = family_type)

Everything `DHGenerator.jl` reads from a `DHGModel.db`: a named tuple of
- `models`: [`read_cond_models`](@ref) (`build`);
- `marginals`: a `Dict` of variable to distribution (`TDist` as `LocationScale(μ, σ, TDist(ν))`,
  others as `shift` + the distribution, a `LocationScale` when the shift is not 0; the type of
  a name from `family`, by default `family_type` of `func/cond_model.jl`);
- `mpv`: a `Dict` of variable to most probable value;
- `phase`: the phase model, rebuilt from the rows of `phase_model` by `phase`, by default
  `phase_from_rows` of `func/phase_model.jl` (which the caller must include); `nothing` if the
  table is empty (a database written before 2026-12-15, evening).
"""
function read_dhg_model(db_path::AbstractString; build = model_from_rows, family = family_type,
                        phase = phase_from_rows)
    models = read_cond_models(db_path; build)
    D, _ = query_table(db_path, "marginals")
    marg = Dict{String, Any}()
    for r in eachrow(D)
        if r.distribution == "TDist"
            marg[r.variable] = LocationScale(r.par1, r.par2, TDist(r.par3))
        else
            d = family(r.distribution)(r.par1, r.par2)
            marg[r.variable] = r.shift == 0 ? d : LocationScale(r.shift, 1.0, d)
        end
    end
    P, _ = query_table(db_path, "mpv")
    db = SQLite.DB(db_path)
    hasphase = try
        !isempty(DataFrame(DBInterface.execute(db, "SELECT name FROM sqlite_master WHERE type = 'table' AND name = 'phase_model'")))
    finally
        close(db)
    end
    Φ = hasphase ? first(query_table(db_path, "phase_model")) : DataFrame()
    return (models = models, marginals = marg, mpv = Dict(String(r.variable) => Float64(r.value) for r in eachrow(P)),
            phase = nrow(Φ) == 0 ? nothing : phase([(String(r.param), Float64(r.value)) for r in eachrow(Φ)]))
end

"""
    read_model_checks(db_path)

The checks of the DHG model stored in a `DHGModel.db`: a named tuple of the tables
`dependence`, `fit_metrics` and `phase_bands` as `DataFrame`s (`hi` of the last band 1e300, i.e.
unbounded).
"""
function read_model_checks(db_path::AbstractString)
    isfile(db_path) || throw(ArgumentError("$db_path not found"))
    return (dependence = first(query_table(db_path, "dependence")),
            fit_metrics = first(query_table(db_path, "fit_metrics")),
            phase_bands = first(query_table(db_path, "phase_bands")))
end

#############################################################################################
# CalibrationData database (init_calibdata_db)
"""
    read_calibration_data(db_path, case_id; source = "refogws_p1")

What `DHGenerator.jl` needs of the case `case_id` (the code of `js_case`, e.g. `"LEG"`, or the
`case_id` typed into a custom case) from a database of the schema of `init_calibdata_db`: a
`CalibrationData.db` (`CalibrationData.jl`), a `ValidationData.db` (`ValidationData.jl`) or a
`CustomData.db` filled by hand. A named tuple with the columns of `cases` (`case_id`,
`case_label`, `Hs_nom`, `Tp_nom`, `Hs`, `Tp`, `gamma`, `E_JS`, `fcut`, `Te`, `Fthr`,
`Fi_norm_99th`, `Nr`, `Lr`, `Nw`, `Hrem`), of `fowt` (`fowt`, `depth`, `T0s`, `T0h`, `T0p`,
`Fi_ref`, `CET`), and `E1_norm_99th`, `a`, `b` of the power law of the set `source` (`nothing`
if the database has none for the case). A NULL column (allowed in a custom case) is `nothing`.
"""
function read_calibration_data(db_path::AbstractString, case_id::AbstractString; source::AbstractString = "refogws_p1")
    isfile(db_path) || error("Database not found: $db_path")
    F, _ = query_table(db_path, "fowt")
    nrow(F) == 1 || error("$db_path: table fowt holds $(nrow(F)) rows, expected 1")
    C, _ = query_table(db_path, "cases"; cond = "case_id = ?", params = (case_id,))
    if nrow(C) != 1
        all_ids, _ = query_table(db_path, "cases"; cols = "case_id", order = "case_no, case_id")
        error("No case '$case_id' in $db_path; it holds $(join(all_ids.case_id, ", "))")
    end
    E, _ = query_table(db_path, "energy_thresholds"; cond = "source = ? AND case_id = ?", params = (source, case_id))
    c, f = C[1, :], F[1, :]
    opt(x, T) = ismissing(x) ? nothing : T(x)    # NULL → nothing
    return (case_id = String(c.case_id), case_label = String(c.case_label),
            Hs_nom = opt(c.Hs_nom, Float64), Tp_nom = opt(c.Tp_nom, Float64),
            Hs = Float64(c.Hs), Tp = Float64(c.Tp), gamma = Float64(c.gamma), E_JS = opt(c.E_JS, Float64),
            fcut = Float64(c.fcut), Te = opt(c.Te, Float64), Fthr = opt(c.Fthr, Float64),
            Fi_norm_99th = opt(c.Fi_norm_99th, Float64), Nr = opt(c.Nr, Int), Lr = opt(c.Lr, Float64),
            Nw = Int(c.Nw), Hrem = opt(c.Hrem, Float64),
            fowt = String(f.fowt), depth = Float64(f.depth), T0s = Float64(f.T0s), T0h = opt(f.T0h, Float64),
            T0p = Float64(f.T0p), Fi_ref = opt(f.Fi_ref, Float64), CET = opt(f.CET, String),
            E1_norm_99th = nrow(E) == 1 ? Float64(E.E1_norm_99th[1]) : nothing,
            a = nrow(E) == 1 ? Float64(E.a[1]) : nothing, b = nrow(E) == 1 ? Float64(E.b[1]) : nothing)
end

"""
    read_wave_count(db_path; component = "lin", runs = nothing)

The waves of the decomposed runs of a `Decomp_<case>.db` (`BatchDecomposition.jl`), from the
`component` rows of `comp_pars`: a named tuple with `Nw`, the number of zero down-crossing waves
summed over the runs, `Hmax` [m], the largest of them, and `nruns`. `runs`: the run ids to count
(e.g. those run in OpenFAST, when a case has more decomposed runs), or `nothing` for every run;
an error if one of them is not in the database. Only `nln` and `lin` carry waves (NULL for the
bound components): an error otherwise, or if the database is missing.
"""
function read_wave_count(db_path::AbstractString; component::AbstractString = "lin", runs = nothing)
    isfile(db_path) || throw(ArgumentError("$db_path not found (run BatchDecomposition.jl)"))
    C, _ = query_table(db_path, "comp_pars"; cols = ["run_id", "Nw", "Hmax"], cond = "component = ?",
                       params = (component,), order = "run_id")
    nrow(C) > 0 || error("$db_path: no '$component' rows in comp_pars")
    if runs !== nothing
        absent = setdiff(runs, C.run_id)
        isempty(absent) || error("$db_path: run(s) $absent not in comp_pars")
        C = C[in.(C.run_id, Ref(Set(runs))), :]
    end
    any(ismissing, C.Nw) && error("$db_path: component '$component' has no wave count")
    return (Nw = Int(sum(C.Nw)), Hmax = Float64(maximum(C.Hmax)), nruns = nrow(C))
end
