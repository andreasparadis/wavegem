# SQLitePopulate.jl
# Functions that write rows into the database tables.
# Split from the former single-file SQLiteQueries.jl (now an include shim), plus the generic insert_rows.
# Expects `using SQLite, DataFrames` in the calling script.

#############################################################################################
# Generic insert

"""
    insert_rows(db_path, table, cols, data; on_conflict=nothing)

Insert rows into the columns `cols` of `table`. All rows go in one transaction.

`data` can be:
- a Matrix        : one row per matrix row
- a vector of rows: each row a Tuple or Vector (allows mixed types, e.g. (run_id, "case", 1.2))
- a single row    : a Tuple, or a Vector of scalars
- a DataFrame     : the `cols` columns are taken from it by name

`on_conflict` : `nothing` (plain INSERT), `:replace` (INSERT OR REPLACE) or `:ignore` (INSERT OR IGNORE).

The column names are checked against the table schema, and each row must have `length(cols)` values.

# Examples
```julia
insert_rows(db, "cwe_pars", ["run_id", "local_id", "Om"], (1, 3, 0.8))
insert_rows(db, "Dt", [:run_id, :local_id, :n, :Dtc, :Dtcd, :kept], rows; on_conflict=:replace)
```
"""
function insert_rows(db_path::AbstractString, table::AbstractString, cols, data; on_conflict=nothing)
    # Quote an SQL identifier (table/column name): handles spaces, odd chars, embedded quotes
    qid(s) = "\"" * replace(String(s), "\"" => "\"\"") * "\""

    @assert isfile(db_path) "Database not found: $db_path"
    cols = cols isa Union{AbstractString,Symbol} ? [String(cols)] : String.(collect(cols))
    ncol = length(cols)

    verb = on_conflict === nothing  ? "INSERT" :
           on_conflict === :replace ? "INSERT OR REPLACE" :
           on_conflict === :ignore  ? "INSERT OR IGNORE" :
           error("on_conflict must be nothing, :replace or :ignore (got $on_conflict)")

    # Normalise data into an iterable of rows
    rows = if data isa AbstractDataFrame
        (collect(r) for r in eachrow(data[!, cols]))
    elseif data isa AbstractMatrix
        eachrow(data)
    elseif data isa Tuple
        (data,)
    elseif data isa AbstractVector && !isempty(data) && first(data) isa Union{Tuple,AbstractVector}
        data
    elseif data isa AbstractVector
        (data,)
    else
        error("Unsupported data type $(typeof(data))")
    end

    db = SQLite.DB(db_path)
    try
        info = DataFrame(DBInterface.execute(db, "PRAGMA table_info($(qid(table)))"))
        isempty(info) && error("Table '$table' not found in $db_path")
        bad = setdiff(cols, String.(info.name))
        isempty(bad) || error("Unknown column(s) $(bad) in '$table'. Available: $(String.(info.name))")

        sql = "$verb INTO $(qid(table)) (" * join(qid.(cols), ", ") * ") VALUES (" *
              join(fill("?", ncol), ", ") * ")"
        stmt = DBInterface.prepare(db, sql)

        n = 0
        SQLite.transaction(db) do
            for row in rows
                length(row) == ncol ||
                    error("Row $(n + 1) has $(length(row)) values, expected $ncol ($(join(cols, ", ")))")
                DBInterface.execute(stmt, collect(row))
                n += 1
            end
        end
        return n
    finally
        close(db)
    end
end

#############################################################################################
# Per case and CET reconstruction database: ReEvent_*.db
"""
    reevent_stmts(db)

Prepared statements for [`add_reevent_event!`](@ref) on the **open** ReEvent database `db`
(`init_reevent_db`): build them once per database, outside the event loop.
"""
function reevent_stmts(db::SQLite.DB)
    return (th = SQLite.Stmt(db, """
                INSERT OR REPLACE INTO time_histories (run_id, local_id, time, event, ReFoGWs, ReFoGWs_P1)
                VALUES (?, ?, ?, ?, ?, ?)"""),
            stats = SQLite.Stmt(db, """
                INSERT OR REPLACE INTO recon_stats (run_id, local_id, recon, t_NMSE, t_CCR, t_CS,
                                                    s_NMSE, s_CCR, s_CS)
                VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?)"""))
end

"""
    add_reevent_event!(db, st, run_id, local_id, res)

Write the reconstruction of one event to a ReEvent database (`init_reevent_db`) through the
**open** connection `db` and its statements `st` = [`reevent_stmts`](@ref)`(db)`. `res` is the
named tuple of `ReEvent.reevent_event`: `t`, `η`, `ηᵣ`, `η₁ₚ` fill `time_histories` (Float64
BLOBs), `stats` and `stats₁ₚ` the rows 'ReFoGWs' and 'ReFoGWs_P1' of `recon_stats`. Rows of the
same key are replaced. One transaction per event. Returns `nothing`.
"""
function add_reevent_event!(db::SQLite.DB, st, run_id::Integer, local_id::Integer, res)
    key = (Int64(run_id), Int64(local_id))
    n = length(res.t)
    all(length(v) == n for v ∈ (res.η, res.ηᵣ, res.η₁ₚ)) ||
        throw(DimensionMismatch("Event $key: time histories of different lengths"))
    row(s) = Float64.((s.t_NMSE, s.t_CCR, s.t_CS, s.s_NMSE, s.s_CCR, s.s_CS))

    SQLite.transaction(db) do
        DBInterface.execute(st.th, (key..., f64_blob(res.t), f64_blob(res.η), f64_blob(res.ηᵣ),
                                    f64_blob(res.η₁ₚ)))
        DBInterface.execute(st.stats, (key..., "ReFoGWs", row(res.stats)...))
        DBInterface.execute(st.stats, (key..., "ReFoGWs_P1", row(res.stats₁ₚ)...))
    end

    return nothing
end

#############################################################################################
# OFastResp_* database
"""
    add_inp_sea_state(db_path, elev_src, Hₛᴿ, Hₘ₀, H₁₃, Tₚ, γ, Tₚᴿ, γ_fit, ϵₛₛ, Eₛₚ, Qₚ, ν)

Write the sea-state features of four elevation sources to `inp_sea_state`, one row each,
keyed by `elev_src[i]`. The first source is the nominal JONSWAP and gets `Tₚ`, `γ`; the other
three get the fitted `Tₚᴿ`, `γ_fit`. The vector arguments hold one value per source.
Written in one transaction; returns `nothing`. Opens and closes the connection; rows with the same primary key are replaced (`INSERT OR REPLACE`).
"""
function add_inp_sea_state(
    db_path::String,
    elev_src::Tuple,
    Hₛᴿ::AbstractVector{<:Real},
    Hₘ₀::AbstractVector{<:Real},
    H₁₃::AbstractVector{<:Real},
    Tₚ::Real,
    γ::Real,
    Tₚᴿ::Real,
    γ_fit::Real,
    ϵₛₛ::AbstractVector{<:Real},
    Eₛₚ::AbstractVector{<:Real},
    Qₚ::AbstractVector{<:Real},
    ν::AbstractVector{<:Real}
)

    db = SQLite.DB(db_path)
    try
        tp_col    = [Float64(Tₚ);  fill(Float64(Tₚᴿ), 3)]
        gamma_col = [Float64(γ);   fill(Float64(γ_fit), 3)]

        stmt = SQLite.Stmt(
            db,
            """
            INSERT OR REPLACE INTO inp_sea_state
                (source, Hs, Hm0, H13, Tp, gamma, eps_ss, Esp, Qp, nu)
            VALUES
                (?1, ?2, ?3, ?4, ?5, ?6, ?7, ?8, ?9, ?10)
            """
        )

        SQLite.transaction(db) do
            for i in 1:4
                DBInterface.execute(
                    stmt,
                    (
                        elev_src[i],
                        Hₛᴿ[i],
                        Hₘ₀[i],
                        H₁₃[i],
                        tp_col[i],
                        gamma_col[i],
                        ϵₛₛ[i],
                        Eₛₚ[i],
                        Qₚ[i],
                        ν[i],
                    )
                )
            end
        end
    finally
        SQLite.close(db)
    end

    return nothing
end

"""
    add_thres_peaks_dist(db_path, values)

Write one row to `thres_peaks_dist`: `values` is a 14-element tuple
`(CET, source, Q99th_thr, Qout_thr, Q2_thr, var_thr, threshold, resp_mean, init_ref, par1,
par2, par3, NMSE, AIC)`, the response thresholds and the fit of the peak distribution for one
critical event type and source. The quantiles are of the normalised peaks
(peak − resp_mean)/threshold − 1; `threshold` is the reference rms about `resp_mean`, the
case mean of the response (`missing` when the CET keeps its mean: fairlead tension).
Throws an `ArgumentError` for another length. Returns `nothing`. Opens and closes the connection; rows with the same primary key are replaced (`INSERT OR REPLACE`).
"""
function add_thres_peaks_dist(db_path::String, values::Tuple)
    length(values) == 14 || throw(
        ArgumentError("Expected a 14-element tuple for thres_peaks_dist, got $(length(values))."),
    )

    db = SQLite.DB(db_path)

    sql = """
    INSERT OR REPLACE INTO thres_peaks_dist (
        CET, source, Q99th_thr, Qout_thr, Q2_thr, var_thr,
        threshold, resp_mean, init_ref, par1, par2, par3, NMSE, AIC
    )
    VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
    """

    stmt = SQLite.Stmt(db, sql)
    try
        DBInterface.execute(stmt, values)
    finally
        SQLite.close(db)
    end
    return nothing
end

"""
    add_resp_extremes(db, CET, run_id, tᶠ, Aᶠ)

Write the extreme responses of one run and critical event type to `resp_extremes`: `CET` is
the label (`"MaxFair"`, …; see `cet_info`), times `tᶠ` and values `Aᶠ`, numbered `cwe_id` =
1, 2, … in order. Takes an **open** connection `db` and leaves it open; all rows go in one
transaction. The existing rows of that `CET` and run are deleted first, so a rerun leaves
exactly the new events (none, for empty input). Throws a `DimensionMismatch` if the lengths
differ.
"""
function add_resp_extremes(
    db::SQLite.DB,
    CET::AbstractString,
    run_id::Integer,
    tᶠ::AbstractVector{<:Real},
    Aᶠ::AbstractVector{<:Real},
)
    length(tᶠ) == length(Aᶠ) || throw(
        DimensionMismatch("tᶠ (length $(length(tᶠ))) and Aᶠ (length $(length(Aᶠ))) must have the same length."),
    )

    SQLite.transaction(db) do
        # Old events of the run go first: a rerun with fewer events must not keep stale rows
        DBInterface.execute(db, "DELETE FROM resp_extremes WHERE CET = ? AND run_id = ?", (CET, run_id))
        isempty(tᶠ) && return
        stmt = SQLite.Stmt(
            db,
            """
            INSERT INTO resp_extremes (CET, run_id, cwe_id, t, value)
            VALUES (?, ?, ?, ?, ?)
            """,
        )
        try
            for (cwe_id, (t_val, A_val)) in enumerate(zip(tᶠ, Aᶠ))
                DBInterface.execute(
                    stmt,
                    (CET, run_id, cwe_id, Float64(t_val), Float64(A_val)),
                )
            end
        finally
            DBInterface.close!(stmt)
        end
    end

    return nothing
end

"""
    add_ext_resp_stats(db_path, CET, thr_source, threshold, Np_diff, stats)

Write the extreme-response statistics of the critical event type `CET` (its label) to
`ext_resp_stats`, with the threshold that selected the extremes: its `thres_peaks_dist`
source `thr_source` and value `threshold` (response units), and `Np_diff`, the number of
peaks between the Empirical and Weibull 99th percentiles.
`stats = (Nr, Lr, Np_thr, Np_99th, Ncwe, r0, P99th, Ccwe, rcwe)`, the rates from `cwe_rates`
(`Lr` and `Np_thr` without the transient). Returns `nothing`. Opens
and closes the connection; the `CET`'s row is replaced (`INSERT OR REPLACE`).
"""
function add_ext_resp_stats(db_path::String, CET::String, thr_source::String, threshold::Real,
                            Np_diff::Integer, stats::NTuple{9, Real})
    db = SQLite.DB(db_path)

    sql = """
    INSERT OR REPLACE INTO ext_resp_stats (CET, thr_source, threshold, Np_diff,
                                           Nr, Lr, Np_thr, Np_99th, Ncwe, r0, P99th, Ccwe, rcwe)
    VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
    """
    try
        SQLite.DBInterface.execute(db, sql, (CET, thr_source, Float64(threshold), Np_diff, stats...))
    finally
        SQLite.close(db)
    end
    return nothing
end

"""
    add_respstats(db_path, case, run, data)

Write the statistics of the response variables of one run to `resp_stats`.
`data = (variables, stats)`: one row per variable, `stats` holding the columns
`[mean, std, median, rms, skew, kurt, maxval]`. Opens and closes the connection; rows with the same primary key are replaced (`INSERT OR REPLACE`).
"""
function add_respstats(db_path::String, case::String, run::Int, data::Tuple{Vector{String}, Matrix{Float64}})
    db = SQLite.DB(db_path)
    Var, stats_matrix = data

    # Check that the number of rows in stats_matrix matches the length of variables
    @assert size(stats_matrix, 1) == length(Var) "Number of rows in stats_matrix must match length of variables."

    # Insert one row per variable
    for i in eachindex(Var)
        # Extract the i-th row of stats_matrix (all stats for the i-th variable)
        stats_row = stats_matrix[i, :]
        SQLite.DBInterface.execute(db, """
            INSERT OR REPLACE INTO resp_stats (case_id, run_id, RespVar, mean, std, median, rms, skew, kurt, maxval)
            VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
        """, [case, run, Var[i], stats_row...])
    end

    close(db)
end

"""
    add_hgresp(db_path, tab_name, rows; clear = false)

Write the responses of one set of input wave trains to `tab_name` of a
`HyperGroupsResp_<case>.db` (`init_hypergroupsresp_db`): `<set>_nln_resp` or `<set>_lin_resp`
for a set of `HGRESP_SETS`; any other name throws an error. `rows` is a `DataFrame` with the
key columns of the set (`case_id`, `dhg_id` for the generated sets; `run_id`, `local_id` for
the reconstructions) and the value columns `HGRESP_VALUE_COLS`, by name (other columns are
ignored; a missing one throws an error). All rows go in one transaction; rows with the same
key are replaced, and with `clear = true` every row of the table is deleted first (a set that
is processed again may have fewer trains). Replaces `add_dhg_resp` and `add_refogws_resp` (2026-12-14). Returns
`nothing`.
"""
function add_hgresp(db_path::String, tab_name::String, rows::DataFrame; clear::Bool = false)
    keyed = Dict("$(s)_$(e)_resp" => k for (s, k) ∈ HGRESP_SETS for e ∈ ("nln", "lin"))
    haskey(keyed, tab_name) || error("Invalid table name: '$tab_name'. Must be one of $(sort(collect(keys(keyed)))).")
    kcols = keyed[tab_name] === :generated ? ("case_id", "dhg_id") : ("run_id", "local_id")
    cols = (kcols..., HGRESP_VALUE_COLS...)
    miss = setdiff(cols, names(rows))
    isempty(miss) || error("rows lack the columns $(miss)")
    conv(c, v) = ismissing(v) ? missing : c == "case_id" ? String(v) : c ∈ ("dhg_id", "run_id", "local_id") ? Int64(v) : Float64(v)

    db = SQLite.DB(db_path)
    try
        SQLite.transaction(db) do
            clear && DBInterface.execute(db, "DELETE FROM $tab_name")
            stmt = SQLite.Stmt(db, """
                INSERT OR REPLACE INTO $tab_name ($(join(cols, ", ")))
                VALUES ($(join(fill("?", length(cols)), ", ")))""")
            for r ∈ eachrow(rows)
                DBInterface.execute(stmt, Tuple(conv(c, r[c]) for c ∈ cols))
            end
        end
    finally
        close(db)
    end
    return nothing
end

"""
    add_newwave(db_path, case_id, nw)

Write the NewWave of a case to `newwave` of a `HyperGroupsResp_<case>.db`: `nw` holds the
fields `NEWWAVE_COLS` by name (a `NamedTuple`; `missing` or `NaN` for the response before the
OpenFAST run exists, stored as NULL). The row of `case_id` is replaced. Returns `nothing`.
"""
function add_newwave(db_path::String, case_id::AbstractString, nw)
    val(c) = (v = getproperty(nw, Symbol(c)); ismissing(v) || (v isa AbstractFloat && isnan(v)) ? missing :
              c == "Nr" ? Int64(v) : Float64(v))
    db = SQLite.DB(db_path)
    try
        DBInterface.execute(db, """
            INSERT OR REPLACE INTO newwave (case_id, $(join(NEWWAVE_COLS, ", ")))
            VALUES ($(join(fill("?", length(NEWWAVE_COLS) + 1), ", ")))""",
            (String(case_id), (val(c) for c ∈ NEWWAVE_COLS)...))
    finally
        close(db)
    end
    return nothing
end

"""
    add_state_snapshots(db_path, source, rows; clear = true)

Write the state snapshots of one source (`"long"` or a set of `HGRESP_SETS`) to
`state_snapshots` of a `HyperGroupsResp_<case>.db` (`init_hypergroupsresp_db`; `StateSnapshots.jl`).
`rows` is a `DataFrame` (or a vector of `NamedTuple`s) with the columns `run_id`, `local_id`,
`dhg_id`, `instant` and `STATE_SNAPSHOT_VALUE_COLS`, by name; `missing` values are stored as
NULL. With `clear = true` the rows of `source` are deleted first, so a rerun replaces them; rows
with the same key are replaced in any case. One transaction. Returns `nothing`.
"""
function add_state_snapshots(db_path::String, source::String, rows; clear::Bool = true)
    valid = ("long", first.(HGRESP_SETS)...)
    source ∈ valid || error("Invalid source '$source': must be one of $(valid)")
    df = DataFrame(rows)
    cols = ("run_id", "local_id", "dhg_id", "instant", STATE_SNAPSHOT_VALUE_COLS...)
    miss = setdiff(cols, names(df))
    isempty(miss) || error("rows lack the columns $(miss)")
    conv(c, v) = ismissing(v) ? missing : c == "instant" ? String(v) :
                 c ∈ ("run_id", "local_id", "dhg_id") ? Int64(v) : Float64(v)
    db = SQLite.DB(db_path)
    try
        SQLite.transaction(db) do
            clear && DBInterface.execute(db, "DELETE FROM state_snapshots WHERE source = ?", (source,))
            stmt = SQLite.Stmt(db, """
                INSERT OR REPLACE INTO state_snapshots (source, $(join(cols, ", ")))
                VALUES ($(join(fill("?", length(cols) + 1), ", ")))""")
            for r ∈ eachrow(df)
                DBInterface.execute(stmt, (source, (conv(c, r[c]) for c ∈ cols)...))
            end
        end
    finally
        close(db)
    end
    return nothing
end

#############################################################################################
# Per case Critical Wave Events database: CWEs_*.db
"""
    add_cwe_params!(db, table, CET, run_id, local_id, Hmax, H13, GF_siweh, E_siweh, dT_ev,
                    dt_crest, norm_out, JS_out, run_stats; digits = 3)

Write the wave parameters of one event to `table` (`params_nln` or `params_lin`; any other
name throws an error) of a CWEs database, through the **open** connection `db`. `CET` is
the label of the critical event type (`cet_info(CET).label`, e.g. `"MaxFair"`).

From `norm_out` and `JS_out` (as returned by `spectral_parameters`) it stores the normalised
energy and steepness, and the reference Hₛ, Tₚ, energy and steepness; `run_stats =
(N_high, N_runs, j_max)` are the wave-run counts. Real values are rounded to `digits`
decimals. Rows with the same (CET, run_id, local_id) are replaced. Returns `nothing`.
"""
function add_cwe_params!(db::SQLite.DB,
    table::String,
    CET::AbstractString,
    run_id::Integer,
    local_id::Integer,
    Hmax::Real,
    H13::Real,
    GF_siweh::Real,
    E_siweh::Real,
    dT_ev::Real,
    dt_crest::Real,
    norm_out::Tuple,
    JS_out::Tuple,
    run_stats::Tuple;
    digits::Integer = 3,
    )
    # Insert (or replace) one event's row in the "params_*" table of CWEs_*.db
    # All stored values are rounded to `digits` decimal places.
    # norm_out, JS_out : as returned by spectral_parameters
    #   norm_out = (H̅₁₃, T̅ₚ, ϵ̅ₛₛ, E̅, S̅, C̅ₛ, P̅)
    #   JS_out   = (Hₛᴿ, Tₚᴿ, ϵₛₛⱼ, Eᴶ, Sᴶ, Cₛᴶ, Pᴶₛₚ, κ̅ᴶ)
    # run_stats = (N_high, N_runs, j_max) : runs of waves above the threshold Hs_ref (wave_runs)

    # Table name safety check (the name is interpolated into the SQL)
    allowed_tables = ("params_nln", "params_lin")
    if !(table in allowed_tables)
        error("Invalid table name: '$table'. Must be one of $allowed_tables.")
    end

    E_nrm, Smax_nrm = norm_out[4], norm_out[5]
    Hs_ref, Tp_ref, E_JS, Smax_JS = JS_out[1], JS_out[2], JS_out[4], JS_out[5]

    vals = round.(Float64.((Hmax, H13, GF_siweh, E_siweh, dT_ev, dt_crest,
                            E_nrm, Smax_nrm, Hs_ref, Tp_ref, E_JS, Smax_JS)); digits = digits)
    N_high, N_runs, j_max = Int64(run_stats[1]), Int64(run_stats[2]), Int64(run_stats[3])

    DBInterface.execute(db, """
        INSERT OR REPLACE INTO $table (CET, run_id, local_id, Hmax, H13, GF_siweh, E_siweh, dT_ev,
                                       dt_crest, E_nrm, Smax_nrm, Hs_ref, Tp_ref, E_JS, Smax_JS,
                                       N_high, N_runs, j_max)
        VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
    """, (String(CET), Int64(run_id), Int64(local_id), vals..., N_high, N_runs, j_max))

    return nothing
end

"""
    lin_elev_stmt(db, table)

Prepared `INSERT OR REPLACE` statement for a time-history table of a CWEs database
(`time_histories` or `skipped`), to pass to [`add_lin_elev!`](@ref). The table name is
inserted into the SQL directly, so pass only names defined in the code.
"""
function lin_elev_stmt(db::SQLite.DB, table::String)
    # Prepared INSERT for a time-history table of CWEs_*.db ("time_histories" or "skipped").
    # The table name is interpolated into the SQL (placeholders cannot bind identifiers),
    # so only pass table names defined in the code.
    return SQLite.Stmt(db, """
        INSERT OR REPLACE INTO $(table) (CET, run_id, local_id, t_lb, t_ub, time, nln, lin,
                                         minus_2nd, plus_2nd, third)
        VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
    """)
end

"""
    add_lin_elev!(stmt, CET, run_id, local_id, t_lb, t_ub, t_vec, nln, lin, minus_2nd, plus_2nd, third)

Write the time histories of one event with the prepared statement `stmt` from
[`lin_elev_stmt`](@ref), keyed by the critical event type label `CET` (e.g. `"MaxFair"`),
`run_id` and `local_id`: the CWE limits `t_lb`, `t_ub` (the frequency band, on the axis of
`t_vec`; stored unrounded), and the time, nonlinear, linear, 2nd-order difference and sum,
and 3rd-order elevations of the stored window, each stored as a `BLOB` of raw `Float64`
bytes (read back with `read_lin_elev`). `t_vec` and `nln` must have the same length, and
`t_lb`, `t_ub` must be samples of `t_vec` with `t_lb < t_ub`. Returns `nothing`.
"""
function add_lin_elev!(stmt::SQLite.Stmt,
    CET::AbstractString,
    run_id::Integer, 
    local_id::Integer, 
    t_lb::Real,
    t_ub::Real,
    t_vec::AbstractVector{<:Real}, 
    nln::AbstractVector{<:Real},
    lin::AbstractVector{<:Real},
    minus_2nd::AbstractVector{<:Real},
    plus_2nd::AbstractVector{<:Real},
    third::AbstractVector{<:Real},
    )
    # Overloads accepting a prepared SQLite.Stmt

    length(t_vec) == length(nln) || throw(
        DimensionMismatch(
            "Event ($run_id, $local_id): time (length $(length(t_vec))) and elev (length $(length(nln))) must match.",
        ),
    )

    (t_lb < t_ub && t_lb ∈ t_vec && t_ub ∈ t_vec) || throw(ArgumentError(
        "Event ($CET, $run_id, $local_id): the CWE limits $t_lb, $t_ub must be samples of the time vector, t_lb < t_ub."))

    t_blob = Vector{UInt8}(reinterpret(UInt8, collect(Float64, t_vec)))
    nln_blob = Vector{UInt8}(reinterpret(UInt8, collect(Float64, nln)))
    lin_blob = Vector{UInt8}(reinterpret(UInt8, collect(Float64, lin)))
    minus_2nd_blob = Vector{UInt8}(reinterpret(UInt8, collect(Float64, minus_2nd)))
    plus_2nd_blob = Vector{UInt8}(reinterpret(UInt8, collect(Float64, plus_2nd)))
    third_blob = Vector{UInt8}(reinterpret(UInt8, collect(Float64, third)))

    DBInterface.execute(stmt, (String(CET), Int64(run_id), Int64(local_id), Float64(t_lb), Float64(t_ub),
                               t_blob, nln_blob, lin_blob, minus_2nd_blob, plus_2nd_blob, third_blob))
    return nothing
end

#############################################################################################
# Per case and CET ERGEEs results database: ERGEEs_*.db
"""
    ergees_stmts(db)

Prepared statements for [`add_ergees_event!`](@ref) on the **open** ERGEEs database `db`
(`init_ergees_db`): build them once per database, outside the event loop.
"""
function ergees_stmts(db::SQLite.DB)
    # Table names are fixed here (placeholders cannot bind identifiers)
    del(tab) = SQLite.Stmt(db, "DELETE FROM $tab WHERE run_id = ? AND local_id = ?")
    return (del = map(del, ("cwe_pars", "gee_pars", "gee_pars_dim")),
            cwe = SQLite.Stmt(db, """
                INSERT INTO cwe_pars (run_id, local_id, Om, phi_tld, DelT_norm, N_1p, N_2p, maxA,
                                      NMSE_u, NMSE_u_1p, N_iter_1p, N_iter_2p)
                VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)"""),
            gee = SQLite.Stmt(db, """
                INSERT INTO gee_pars (run_id, local_id, pass, n, A, T, T_d, t_c, t_c_d, Om_n, phi_n)
                VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)"""),
            dim = SQLite.Stmt(db, """
                INSERT INTO gee_pars_dim (run_id, local_id, pass, n, t_c, T, A, omega_n, phi_n)
                VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?)"""))
end

"""
    add_ergees_event!(db, st, run_id, local_id, res, nrm)

Write the ERGEEs results of one event to an ERGEEs database (`init_ergees_db`) through the
**open** connection `db` and its statements `st` = [`ergees_stmts`](@ref)`(db)`: `res`, the
named tuple of `ERGEEs.ergees_event`, fills `gee_pars_dim`; `nrm = (cwe, gee)` from
`ERGEEs.ergees_norm(res; …)` fills `cwe_pars` and `gee_pars` and gives the key (`pass`, `n`)
of each GEE. The event's previous rows are deleted first, so a rerun with fewer GEEs leaves
none behind. Values are stored unrounded. One transaction per event. Returns `nothing`.
"""
function add_ergees_event!(db::SQLite.DB, st, run_id::Integer, local_id::Integer, res, nrm)
    key = (Int64(run_id), Int64(local_id))
    cwe, gee = nrm
    N = length(gee.pass)
    all(length(getfield(res, k)) == N for k ∈ (:tᶜ, :T, :A, :ω̃ₙ, :ϕ̃ₙ)) &&
        all(length(v) == N for v ∈ gee) ||
        throw(DimensionMismatch("Event $key: GEE parameters of different lengths"))

    f(x) = ismissing(x) ? missing : Float64(x)
    SQLite.transaction(db) do
        foreach(s -> DBInterface.execute(s, key), st.del)

        DBInterface.execute(st.cwe, (key..., f.((cwe.Om, cwe.phi_tld, cwe.DelT_norm, cwe.N_1p,
                                     cwe.N_2p, cwe.maxA, cwe.NMSE_u, cwe.NMSE_u_1p))...,
                                     Int64(cwe.N_iter_1p), Int64(cwe.N_iter_2p)))
        for k ∈ 1:N
            gk = (key..., Int64(gee.pass[k]), Int64(gee.n[k]))
            DBInterface.execute(st.gee, (gk..., Float64.((gee.A[k], gee.T[k], gee.T_d[k], gee.t_c[k],
                                         gee.t_c_d[k], gee.Om_n[k], gee.phi_n[k]))...))
            DBInterface.execute(st.dim, (gk..., Float64.((res.tᶜ[k], res.T[k], res.A[k], res.ω̃ₙ[k],
                                         res.ϕ̃ₙ[k]))...))
        end
    end

    return nothing
end

#############################################################################################
# Decomp_* database
"""
    f64_blob(v)

Raw bytes of `v` as `Float64` values, for a `BLOB` column (read back with `blob_f64`).
"""
f64_blob(v) = Vector{UInt8}(reinterpret(UInt8, collect(Float64, v)))

"""
    add_decomp_run!(db, run_id, t, comps, pars, f, amp, phi, prov)

Write the decomposition of one run to all four tables of a `Decomp_<case>.db` (open
connection `db`), in one transaction, replacing any rows of the same run (`INSERT OR
REPLACE`):
- `t`, `comps`: time vector and the n × 5 matrix of the elevation and its components, columns
  in the order nln, lin, minus_2nd, plus_2nd, third (`elev_decomp`);
- `pars`: five named tuples from `comp_pars`, same order (`comp_pars`);
- `f`, `amp`, `phi`: frequencies and the amplitude and phase matrices from `decomp_spectra`
  (`spectra`);
- `prov`: named tuple with the `provenance` columns other than `run_id`.
Returns `nothing`.
"""
function add_decomp_run!(db::SQLite.DB, run_id::Integer, t, comps::AbstractMatrix, pars,
                         f, amp::AbstractMatrix, phi::AbstractMatrix, prov::NamedTuple)
    comp_names = ("nln", "lin", "minus_2nd", "plus_2nd", "third")
    n = length(t)
    size(comps) == (n, 5) || throw(DimensionMismatch("comps is $(size(comps)), expected ($n, 5)"))
    length(pars) == 5 || throw(DimensionMismatch("pars has $(length(pars)) entries, expected 5"))
    size(amp) == size(phi) == (length(f), 5) ||
        throw(DimensionMismatch("amp $(size(amp)), phi $(size(phi)), expected ($(length(f)), 5)"))
    prov_cols = (:tstart, :tend, :n, :dt, :Nfft, :fcut, :Ti, :Te, :gamma, :gamma_fit,
                 :welch_nseg, :recon_err, :git_commit, :git_dirty, :created)
    Set(keys(prov)) == Set(prov_cols) ||
        error("prov must have the fields $(prov_cols) (got $(keys(prov)))")
    par_cols = (:Hs, :Tp, :Hmax, :om_inst, :Nw, :Nwe, :E, :mean, :std, :rms, :skew, :kurt)
    rid = Int64(run_id)

    SQLite.transaction(db) do
        DBInterface.execute(db, """
            INSERT OR REPLACE INTO elev_decomp (run_id, time, nln, lin, minus_2nd, plus_2nd, third)
            VALUES (?, ?, ?, ?, ?, ?, ?)
        """, (rid, f64_blob(t), (f64_blob(comps[:, k]) for k in 1:5)...))

        stmt = SQLite.Stmt(db, """
            INSERT OR REPLACE INTO comp_pars (run_id, component, $(join(par_cols, ", ")))
            VALUES (?, ?, $(join(fill("?", length(par_cols)), ", ")))
        """)
        for (k, c) in enumerate(comp_names)
            p = pars[k]
            DBInterface.execute(stmt, (rid, c, (getfield(p, s) for s in par_cols)...))
        end

        DBInterface.execute(db, """
            INSERT OR REPLACE INTO spectra (run_id, f, amp_nln, phi_nln, amp_lin, phi_lin,
                amp_minus_2nd, phi_minus_2nd, amp_plus_2nd, phi_plus_2nd, amp_third, phi_third)
            VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
        """, (rid, f64_blob(f), Iterators.flatten((f64_blob(amp[:, k]), f64_blob(phi[:, k])) for k in 1:5)...))

        DBInterface.execute(db, """
            INSERT OR REPLACE INTO provenance (run_id, $(join(prov_cols, ", ")))
            VALUES (?, $(join(fill("?", length(prov_cols)), ", ")))
        """, (rid, (prov[s] isa Bool ? Int64(prov[s]) : prov[s] for s in prov_cols)...))
    end
    return nothing
end

#############################################################################################
# CleanDsets_* databases (per case) and CleanDsets.db (pooled)
"""
    add_samples(db_path, data)

Write summary statistics to `samples`: `data = (variables, stats)`, one row per variable,
`stats` holding the columns `[mean, std, median, IQR, skew, kurt]`. Opens and closes the connection; rows with the same primary key are replaced (`INSERT OR REPLACE`).
"""
function add_samples(db_path::String, data::Tuple{Vector{String}, Matrix{Float64}})
    variables, stats_matrix = data
    size(stats_matrix, 1) == length(variables) || error("Number of rows in stats_matrix must match length of variables.")
    db = SQLite.DB(db_path)
    try
        SQLite.transaction(db) do
            for i in eachindex(variables)
                SQLite.DBInterface.execute(db, """
                    INSERT OR REPLACE INTO samples (variable, mean, std, median, IQR, skew, kurt)
                    VALUES (?, ?, ?, ?, ?, ?, ?)
                """, [variables[i], stats_matrix[i, :]...])
            end
        end
    finally
        close(db)
    end
    return nothing
end

# Key columns of a clean-data table, per case
_clean_key(tab::Symbol) = tab ∈ (:GEE, :Dt) ? ["run_id", "local_id", "n"] : ["run_id", "local_id"]

"""
    add_clean_rows(db_path, tab, keys, vals, kept)

Write the rows of one data table (`tab` = `:CWE`, `:GEE`, `:Dt`, `:Fmoor` or `:recon`, columns
in `CLEAN_COLS`) of a per-case clean-data database (`init_clean_db`): `keys`, a `DataFrame`
with `run_id`, `local_id` (and `n` for `:GEE` and `:Dt`); `vals`, a matrix with the value
columns (a vector for `:Fmoor`), one row per key; `kept`, whether each row is in the clean
dataset. All rows go in one transaction; rows with the same key are replaced. Returns `nothing`.
"""
function add_clean_rows(db_path::String, tab::Symbol, keys::DataFrame, vals::AbstractVecOrMat, kept::AbstractVector{Bool})
    haskey(CLEAN_COLS, tab) || error("Unknown clean-data table $tab. Available: $(Base.keys(CLEAN_COLS))")
    kc, vc = _clean_key(tab), collect(CLEAN_COLS[tab])
    V = reshape(Float64.(vals), size(vals, 1), :)
    issubset(kc, names(keys)) || error("keys of $tab must have the columns $kc")
    size(V, 2) == length(vc) || error("$tab takes $(length(vc)) value columns $vc, got $(size(V, 2))")
    nrow(keys) == size(V, 1) == length(kept) || error("keys, vals and kept of $tab differ in length")

    db = SQLite.DB(db_path)
    try
        SQLite.transaction(db) do
            stmt = SQLite.Stmt(db, """
                INSERT OR REPLACE INTO $tab ($(join([kc; vc; "kept"], ", ")))
                VALUES ($(join(fill("?", length(kc) + length(vc) + 1), ", ")))""")
            for i ∈ 1:nrow(keys)
                DBInterface.execute(stmt, ((Int64(keys[i, c]) for c ∈ kc)..., V[i, :]..., Int64(kept[i])))
            end
        end
    finally
        close(db)
    end
    return nothing
end

"""
    add_event_flags(db_path, flags)

Write the conditioning outcome of each event to `event_flags` of a per-case clean-data database
(`init_clean_db`): `flags`, a `DataFrame` with `run_id`, `local_id`, `F_cwe`, `F_rec`, `ratio`
(`missing` where there is no reconstruction response), `kept` and `reason` (as returned by
`CleanDatasets.clean_case`). Rows with the same key are replaced. Returns `nothing`.
"""
function add_event_flags(db_path::String, flags::DataFrame)
    cols = ["run_id", "local_id", "F_cwe", "F_rec", "ratio", "kept", "reason"]
    issubset(cols, names(flags)) || error("flags must have the columns $cols")
    db = SQLite.DB(db_path)
    try
        SQLite.transaction(db) do
            stmt = SQLite.Stmt(db, "INSERT OR REPLACE INTO event_flags ($(join(cols, ", "))) VALUES (?, ?, ?, ?, ?, ?, ?)")
            for r ∈ eachrow(flags)
                DBInterface.execute(stmt, (Int64(r.run_id), Int64(r.local_id), r.F_cwe, r.F_rec, r.ratio,
                                           Int64(r.kept), String(r.reason)))
            end
        end
    finally
        close(db)
    end
    return nothing
end

"""
    add_conditioning(db_path, c)

Write the settings of a conditioning run to `conditioning` of a per-case clean-data database
(`init_clean_db`): `c`, a named tuple with `pass`, `fcond`, `recon_set`, `threshold` [kN],
`margin`, `dt_floor`, `iqr_k` (the factor of the GEE fences on T̅_d, t̅ᶜ_d, Ωₙ; `missing`
where they do not apply). The date is added. Returns `nothing`.
"""
function add_conditioning(db_path::String, c::NamedTuple)
    db = SQLite.DB(db_path)
    try
        DBInterface.execute(db, """
            INSERT OR REPLACE INTO conditioning (pass, fcond, recon_set, threshold, margin, dt_floor, iqr_k, created)
            VALUES (?, ?, ?, ?, ?, ?, ?, datetime('now'))""",
            (Int64(c.pass), Int64(c.fcond), c.recon_set, c.threshold, c.margin, c.dt_floor, c.iqr_k))
    finally
        close(db)
    end
    return nothing
end

"""
    pool_clean_db(case_db_path, pooled_db_path, case_id)

Copy every row of a per-case clean-data database (`CleanDsets_<case>.db`) to the pooled one
(`CleanDsets.db`, `init_allclean_db`) under `case_id`: `conditioning`, `event_flags` and the
data tables, kept and dropped rows alike. Rows with the same key are replaced, so pooling a
case twice leaves one copy. `samples` is not copied (the pooled statistics are computed on the
pooled data). Returns `nothing`.
"""
function pool_clean_db(case_db_path::String, pooled_db_path::String, case_id::AbstractString)
    isfile(case_db_path) || throw(ArgumentError("$case_db_path not found"))
    db = SQLite.DB(pooled_db_path)
    try
        DBInterface.execute(db, "ATTACH DATABASE ? AS src", (case_db_path,))
        try
            SQLite.transaction(db) do
                for tab ∈ ("conditioning", "event_flags", String.(Base.keys(CLEAN_COLS))...)
                    cols = DBInterface.execute(db, "PRAGMA src.table_info($tab)") |> DataFrame
                    c = join(cols.name, ", ")
                    DBInterface.execute(db, "INSERT OR REPLACE INTO main.$tab (case_id, $c) SELECT ?, $c FROM src.$tab",
                                        (String(case_id),))
                end
            end
        finally
            DBInterface.execute(db, "DETACH DATABASE src")
        end
    finally
        close(db)
    end
    return nothing
end

#############################################################################################
# ERGEEsStats_* database
"""
    add_gev_distr(db_path, data)

Write a GEV fit to `GEV_Distros`:
`data = (variable, xi, sigma, mu, p99th, NMSE, AIC, BIC, KS_stat)`. Opens and closes the connection; rows with the same primary key are replaced (`INSERT OR REPLACE`).
"""
function add_gev_distr(db_path::String, data::Tuple{String, Float64, Float64, Float64, Float64, Float64, Float64, Float64, Float64})
    db = SQLite.DB(db_path)
    SQLite.DBInterface.execute(db, """
        INSERT OR REPLACE INTO GEV_Distros (variable, xi, sigma, mu, p99th, NMSE, AIC, BIC, KS_stat)
        VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?)
    """, [data...])
    close(db)
end

"""
    add_gpd_distr(db_path, r)

Write a generalised Pareto fit to `GPD_Distros` (since 2026-12-18): `r` a named tuple
`(variable, u, xi, sigma, p99th, NMSE, AIC, BIC, KS_stat, n)` (`StatsERGEEs.stats_dataset`,
`gpd`). Opens and closes the connection; rows with the same primary key are replaced (`INSERT
OR REPLACE`).
"""
function add_gpd_distr(db_path::String, r::NamedTuple)
    db = SQLite.DB(db_path)
    try
        SQLite.DBInterface.execute(db, """
            INSERT OR REPLACE INTO GPD_Distros (variable, u, xi, sigma, p99th, NMSE, AIC, BIC, KS_stat, n)
            VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
        """, Any[String(r.variable), Float64(r.u), Float64(r.xi), Float64(r.sigma), Float64(r.p99th),
                 Float64(r.NMSE), Float64(r.AIC), Float64(r.BIC), Float64(r.KS_stat), Int(r.n)])
    finally
        close(db)
    end
    return nothing
end

"""
    add_TDist(db_path, data; n = missing, n_all = missing, x_lb = missing, x_ub = missing)

Write a Student-t fit to `TDist`: `data = (variable, mu, sigma, v, NMSE, AIC, BIC, KS_stat)`;
`n` the values fitted, `n_all` the values given and `x_lb`, `x_ub` the fences they were kept
within (`tcd_dom`, 1.5·IQR; NULL where none). Opens and closes the connection; rows with the
same primary key are replaced (`INSERT OR REPLACE`).
"""
function add_TDist(db_path::String, data::Tuple{String, Float64, Float64, Float64, Float64, Float64, Float64, Float64};
                   n = missing, n_all = missing, x_lb = missing, x_ub = missing)
    db = SQLite.DB(db_path)
    SQLite.DBInterface.execute(db, """
        INSERT OR REPLACE INTO TDist (variable, mu, sigma, v, NMSE, AIC, BIC, KS_stat, n, n_all, x_lb, x_ub)
        VALUES ( ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
    """, [data..., n, n_all, x_lb, x_ub])
    close(db)
end

"""
    add_gev_quantiles(db_path, data)

Write theoretical and empirical quantiles of the normalised mooring response to
`Fmoor_quants`: `data = (Fi_norm_th, Qth, Fi_norm_emp, Qemp)`. Shorter vectors are padded with
NaN, stored as NULL. Rows get an auto-increment id, so **calling it again appends a second
copy** rather than replacing (see the known issues). Opens and closes the connection.
"""
function add_gev_quantiles(db_path::String, data::Tuple{Vector{Float64}, Vector{Float64}, Vector{Float64}, Vector{Float64}})
    db = SQLite.DB(db_path)
    Fi_norm_th, Qth, Fi_norm_emp, Qemp = data

    # Determine the maximum length among all vectors
    max_length = max(length(Fi_norm_th), length(Fi_norm_emp))

    # Pad shorter vectors with NaN to match max_length
    Fi_norm_th_padded = vcat(Fi_norm_th, fill(NaN, max_length - length(Fi_norm_th)))
    Qth_padded = vcat(Qth, fill(NaN, max_length - length(Qth)))
    Fi_norm_emp_padded = vcat(Fi_norm_emp, fill(NaN, max_length - length(Fi_norm_emp)))
    Qemp_padded = vcat(Qemp, fill(NaN, max_length - length(Qemp)))

    # Insert one row per set of values
    for i in 1:max_length
        SQLite.DBInterface.execute(db, """
            INSERT OR REPLACE INTO Fmoor_quants (Fi_norm_th, Qth, Fi_norm_emp, Qemp)
            VALUES (?, ?, ?, ?)
        """, [Fi_norm_th_padded[i], Qth_padded[i], Fi_norm_emp_padded[i], Qemp_padded[i]])
    end

    close(db)
end

"""
    add_distributions(db_path, data)

Write fitted distributions to `distributions`: `data = (variables, distributions, stats)`,
one row per variable, `stats` holding the columns `[par1, par2, mean, var_sqrt, median, mode,
skew, kurt, NMSE, AIC, BIC, KS_stat]`; `shift`, one per variable (default 0), is what was
subtracted from the sample before the fit. Opens and closes the connection; rows with the same
primary key are replaced (`INSERT OR REPLACE`).
"""
function add_distributions(db_path::String, data::Tuple{Vector{String}, Vector{String}, Matrix{Float64}};
                           shift::AbstractVector{<:Real} = zeros(length(data[1])))
    db = SQLite.DB(db_path)
    variables, distributions, stats_matrix = data

    # Check that the number of rows in stats_matrix matches the length of variables and distributions
    @assert size(stats_matrix, 1) == length(variables) == length(distributions) == length(shift) "Number of rows in stats_matrix must match length of variables, distributions and shift."

    # Insert one row per (variable, distribution) pair
    for i in eachindex(variables)
        s = stats_matrix[i, :]
        SQLite.DBInterface.execute(db, """
            INSERT OR REPLACE INTO distributions (variable, distribution, par1, par2, shift, mean, var_sqrt, median, mode, skew, kurt, NMSE, AIC, BIC, KS_stat)
            VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
        """, [variables[i], distributions[i], s[1], s[2], Float64(shift[i]), s[3:end]...])
    end

    close(db)
end

"""
    add_mixture(db_path, row)

Write a 2-component Gaussian mixture to `mixtures`: `row` a named tuple (or `DataFrame` row)
with `variable, w1, mu1, sigma1, w2, mu2, sigma2, x_crit, loglik, AIC, BIC, n`. Opens and
closes the connection; a row with the same `variable` is replaced (`INSERT OR REPLACE`).
"""
function add_mixture(db_path::String, row)
    cols = (:variable, :w1, :mu1, :sigma1, :w2, :mu2, :sigma2, :x_crit, :loglik, :AIC, :BIC, :n)
    db = SQLite.DB(db_path)
    try
        SQLite.DBInterface.execute(db, """
            INSERT OR REPLACE INTO mixtures ($(join(cols, ", ")))
            VALUES ($(join(fill("?", length(cols)), ", ")))
        """, [row[c] for c in cols])
    finally
        close(db)
    end
    return nothing
end

"""
    add_fences(db_path, rows)

Write the fences of the variables of a fitted-distribution database to `fences`: `rows`, named
tuples (or `DataFrame` rows) with `variable, k, n, n_all, x_lb, x_ub` (`missing` where none), as
`StatsERGEEs.stats_dataset` returns them. Opens and closes the connection; rows with the same
`variable` are replaced (`INSERT OR REPLACE`). Returns `nothing`.
"""
function add_fences(db_path::String, rows)
    cols = (:variable, :k, :n, :n_all, :x_lb, :x_ub)
    db = SQLite.DB(db_path)
    try
        st = SQLite.Stmt(db, """
            INSERT OR REPLACE INTO fences ($(join(cols, ", ")))
            VALUES ($(join(fill("?", length(cols)), ", ")))""")
        for r in rows
            SQLite.DBInterface.execute(st, [r[c] for c in cols])
        end
    finally
        close(db)
    end
    return nothing
end

#############################################################################################
# DHGs_post database
"""
    replace_case_row(db_path, table, case_id, cols, vals)

Replace the row of case `case_id` in `table` of a `<Set>_post.db`: delete every row with that
`case_id`, whatever its `case_no`, then insert `vals` into `cols`, in one transaction. The key
is `(case_no, case_id)` and `case_no` is the position of the case in the caller's list, so a
run on a subset of the cases numbers a case differently; replacing by the key alone left the
row of the earlier number in place (a case twice, `PostSetsCalibration` refusing the tables).
`table` must be one of the callers' allowlisted names.
"""
function replace_case_row(db_path::String, table::String, case_id::String, cols, vals)
    sql = "INSERT INTO $table ($(join(cols, ", "))) VALUES ($(join(fill("?", length(cols)), ", ")))"
    db = SQLite.DB(db_path)
    try
        SQLite.transaction(db) do
            DBInterface.execute(db, "DELETE FROM $table WHERE case_id = ?", (case_id,))
            DBInterface.execute(db, sql, Any[vals...])
        end
    finally
        close(db)
    end
    return nothing
end

"""
    add_GEV_pars(db_path, table_name, case_info, gev_data)

Write one case's GEV fit of the normalised response to `table_name` (`GEV_DHGs_Fi_norm`,
`GEV_DHGs_F99_Fi_norm` or `GEV_long_Fi_norm`; any other name throws an error). `case_info = (case_no, case_id)`,
`gev_data = ((xi, sigma, mu), (Q2, Q1st, Q99th), (NMSE, AIC, BIC, KS_stat))`. Opens and closes the connection; every row of the case (`case_id`, whatever its `case_no`) is replaced (`replace_case_row`).
"""
function add_GEV_pars(
    db_path::String, 
    table_name::String, 
    case_info::Tuple{<:Integer, String}, 
    gev_data::Tuple{NTuple{3, <:Real}, NTuple{3, <:Real}, NTuple{4, <:Real}}
)
    # 1. Validate target table
    allowed_tables = ("GEV_DHGs_Fi_norm", "GEV_DHGs_F99_Fi_norm", "GEV_long_Fi_norm")
    if !(table_name in allowed_tables)
        error("Invalid table name: '$table_name'. Must be one of $allowed_tables.")
    end

    # 2. Unpack inputs
    case_no, case_id = case_info
    (xi, sigma, mu), (Q2, Q1st, Q99th), (NMSE, AIC, BIC, KS_stat) = gev_data

    # 3. Replace the case's row
    replace_case_row(db_path, table_name, case_id,
                     ("case_no", "case_id", "xi", "sigma", "mu", "Q2", "Q1st", "Q99th", "NMSE", "AIC", "BIC", "KS_stat"),
                     (case_no, case_id, xi, sigma, mu, Q2, Q1st, Q99th, NMSE, AIC, BIC, KS_stat))
end

"""
    add_GPD_pars(db_path, table_name, case_info, gpd_data)

Write one case's generalised Pareto fit of the normalised response over its threshold to
`table_name` (`GPD_long_Fi_norm` or `GPD_DHGs_F99_Fi_norm`, since 2026-12-18; any other name
throws an error). `case_info = (case_no, case_id)`, `gpd_data = ((xi, sigma, u), (Q2, Q1st,
Q99th), (NMSE, AIC, BIC, KS_stat), n)`. Opens and closes the connection; every row of the case
(`case_id`, whatever its `case_no`) is replaced (`replace_case_row`).
"""
function add_GPD_pars(db_path::String, table_name::String, case_info::Tuple{<:Integer, String},
                      gpd_data::Tuple{NTuple{3, <:Real}, NTuple{3, <:Real}, NTuple{4, <:Real}, Integer})
    table_name ∈ ("GPD_long_Fi_norm", "GPD_DHGs_F99_Fi_norm") ||
        error("Invalid table name: '$table_name'. Must be GPD_long_Fi_norm or GPD_DHGs_F99_Fi_norm.")
    case_no, case_id = case_info
    (xi, sigma, u), (Q2, Q1st, Q99th), (NMSE, AIC, BIC, KS_stat), n = gpd_data
    replace_case_row(db_path, table_name, case_id,
                     ("case_no", "case_id", "u", "xi", "sigma", "Q2", "Q1st", "Q99th", "NMSE", "AIC", "BIC", "KS_stat", "n"),
                     (case_no, case_id, u, xi, sigma, Q2, Q1st, Q99th, NMSE, AIC, BIC, KS_stat, Int(n)))
    return nothing
end

"""
    add_E1_power_law(db_path, case_info, a, b, E1_norm_99th, Fi_norm_99th, gt_E1_99th,
                     false_pos, false_neg, gt_F99th_long)

Write one case's power-law fit between normalised energy and response to `E1_power_law`:
coefficients `a`, `b`, the 99th-percentile thresholds, the count above the energy threshold,
false positives and negatives, and the count above the long-simulation 99th percentile.
`case_info = (case_no, case_id)`. Opens and closes the connection; every row of the case (`case_id`, whatever its `case_no`) is replaced (`replace_case_row`).
"""
function add_E1_power_law(
    db_path::String,
    case_info::Tuple{<:Integer, String},
    a::Real,
    b::Real,
    E1_norm_99th::Real,
    Fi_norm_99th::Real,
    gt_E1_99th::Integer,
    false_pos::Integer,
    false_neg::Integer,
    gt_F99th_long::Integer
)
    case_no, case_id = case_info
    replace_case_row(db_path, "E1_power_law", case_id,
                     ("case_no", "case_id", "a", "b", "E1_norm_99th", "Fi_norm_99th",
                      "gt_E1_99th", "false_pos", "false_neg", "gt_F99th_long"),
                     (case_no, case_id, a, b, E1_norm_99th, Fi_norm_99th,
                      gt_E1_99th, false_pos, false_neg, gt_F99th_long))
end

"""
    add_breaking(db_path, case_info, SB_Smax, PB_Smax, SB_wdot, PB_wdot)

Write one case's breaking counts to `breaking`, by the steepness (`Smax`) and
vertical-acceleration (`wdot`) criteria. `case_info = (case_no, case_id)`. Opens and closes the connection; every row of the case (`case_id`, whatever its `case_no`) is replaced (`replace_case_row`).
"""
function add_breaking(
    db_path::String,
    case_info::Tuple{<:Integer, String},
    SB_Smax::Integer,
    PB_Smax::Integer,
    SB_wdot::Integer,
    PB_wdot::Integer
)
    case_no, case_id = case_info
    replace_case_row(db_path, "breaking", case_id,
                     ("case_no", "case_id", "SB_Smax", "PB_Smax", "SB_wdot", "PB_wdot"),
                     (Int(case_no), case_id, Int(SB_Smax), Int(PB_Smax), Int(SB_wdot), Int(PB_wdot)))
end

"""
    add_long_stats(db_path, case_info, Hs, Tp, ess, Fi_norm_99th, Fi_ref)

Write one case's long-simulation statistics to `long_stats`: sea state, steepness, the 99th
percentile of the normalised response and the reference response. `case_info =
(case_no, case_id)`. Opens and closes the connection; every row of the case (`case_id`, whatever its `case_no`) is replaced (`replace_case_row`).
"""
function add_long_stats(
    db_path::String,
    case_info::Tuple{<:Integer, String},
    Hs::Float64,
    Tp::Float64,
    ess::Float64,
    Fi_norm_99th::Float64,
    Fi_ref::Float64
)
    case_no, case_id = case_info
    replace_case_row(db_path, "long_stats", case_id,
                     ("case_no", "case_id", "Hs", "Tp", "ess", "Fi_norm_99th", "Fi_ref"),
                     (Int(case_no), case_id, Float64(Hs), Float64(Tp), Float64(ess),
                      Float64(Fi_norm_99th), Float64(Fi_ref)))
end

"""
    add_resp_correlations(db_path, case_info, source, rows)

Write the correlations of the wave metrics with the response of one case and `source` (`"set"`
or `"cwe"`) to `resp_correlations` of a `<Set>_post.db` (`init_dhgs_post_db`). `rows` has the
columns `metric`, `n`, `pearson`, `spearman` (`HyperGroupsResponse.metric_correlations`);
`case_info = (case_no, case_id)`. The earlier rows of the case and source are deleted first, so a
metric dropped from `rows` does not stay. One transaction; returns `nothing`.
"""
function add_resp_correlations(db_path::String, case_info::Tuple{<:Integer, String},
                               source::AbstractString, rows::DataFrame)
    case_no, case_id = case_info
    db = SQLite.DB(db_path)
    try
        SQLite.transaction(db) do
            DBInterface.execute(db, "DELETE FROM resp_correlations WHERE case_id = ? AND source = ?",
                                (case_id, String(source)))
            stmt = SQLite.Stmt(db, """
                INSERT INTO resp_correlations (case_no, case_id, source, metric, n, pearson, spearman)
                VALUES (?, ?, ?, ?, ?, ?, ?)""")
            for r ∈ eachrow(rows)
                DBInterface.execute(stmt, (Int(case_no), case_id, String(source), String(r.metric),
                                           Int(r.n), Float64(r.pearson), Float64(r.spearman)))
            end
        end
    finally
        DBInterface.close!(db)
    end
    return nothing
end

#############################################################################################
# DHGModel database (init_dhgmodel_db)
"""
    add_cond_model(db_path, name, rec; x1, x2, x3 = nothing, n, nmin, fgee)

Write a conditional model under `name` into `cond_models`, `cond_coefs` and `cond_bins` of a
`DHGModel.db`, replacing any model of that name. `rec` is its `model_record`
(`func/cond_model.jl`): `family`, `kind`, `parametrisation`, `fit`, `binning`, `range`, and the
rows `coefs` and `bins`.
`x1`, `x2`: the variable names (`x3`: the second conditioning variable of a `product` model);
`n`: the number of GEEs; `nmin`: the bin size; `fgee`: the pass.
"""
function add_cond_model(db_path::AbstractString, name::AbstractString, rec; x1::AbstractString,
                        x2::AbstractString, x3 = nothing, n::Integer, nmin::Integer, fgee::Integer)
    db = SQLite.DB(db_path)
    try
        for tab in ("cond_coefs", "cond_bins")
            DBInterface.execute(db, "DELETE FROM $tab WHERE name = ?", [name])
        end
    finally
        close(db)
    end
    insert_rows(db_path, "cond_models",
                ["name", "x1", "x2", "x3", "family", "kind", "parametrisation", "fit", "binning", "nmin", "lo", "hi", "n", "fgee"],
                (name, x1, x2, isnothing(x3) ? missing : String(x3), rec.family, rec.kind, rec.parametrisation,
                 rec.fit, rec.binning, Int(nmin),
                 rec.range[1], rec.range[2], Int(n), Int(fgee)); on_conflict = :replace)
    insert_rows(db_path, "cond_coefs", ["name", "param", "term", "k", "value"],
                [(name, r...) for r in rec.coefs])
    insert_rows(db_path, "cond_bins", ["name", "i", "centre", "lo", "hi", "count", "par1", "par2", "loglik"],
                [(name, r...) for r in rec.bins])
    return nothing
end

"""
    add_dhgmodel_marginal(db_path, variable, distribution, pars; shift = 0.0)

Write a marginal distribution into `marginals` of a `DHGModel.db`: its bare type name, two or
three parameters (`TDist`: μ, σ, ν) and the `shift` added to it.
"""
function add_dhgmodel_marginal(db_path::AbstractString, variable::AbstractString,
                               distribution::AbstractString, pars; shift::Real = 0.0)
    p = collect(Float64, pars)
    length(p) in (2, 3) || throw(ArgumentError("2 or 3 parameters, got $(length(p))"))
    insert_rows(db_path, "marginals", ["variable", "distribution", "par1", "par2", "par3", "shift"],
                (variable, distribution, p[1], p[2], length(p) == 3 ? p[3] : missing, Float64(shift));
                on_conflict = :replace)
end

"""
    add_mpv(db_path, values)

Write the most probable values (`variable => value` pairs) into `mpv` of a `DHGModel.db`.
"""
add_mpv(db_path::AbstractString, values) =
    insert_rows(db_path, "mpv", ["variable", "value"], [(String(k), Float64(v)) for (k, v) in values];
                on_conflict = :replace)

"""
    add_phase_model(db_path, rows)

Write the phase model into `phase_model` of a `DHGModel.db`: `(param, value)` rows as
`phase_rows` (`func/phase_model.jl`) gives them.
"""
add_phase_model(db_path::AbstractString, rows) =
    insert_rows(db_path, "phase_model", ["param", "value"], [(String(r[1]), Float64(r[2])) for r in rows];
                on_conflict = :replace)

"""
    add_phase_bands(db_path, bands)

Write the phases against the phase model by bands of |u| into `phase_bands` of a `DHGModel.db`:
named tuples `(side, lo, hi, n, R_data, angle_data, R_model)` as `phase_coherence` gives them
(an infinite `hi` is stored as 1e300).
"""
add_phase_bands(db_path::AbstractString, bands) =
    insert_rows(db_path, "phase_bands", ["side", "lo", "hi", "n", "R_data", "angle_data", "R_model"],
                [(b.side, b.lo, isfinite(b.hi) ? b.hi : 1e300, b.n, b.R_data, b.angle_data, b.R_model) for b in bands];
                on_conflict = :replace)

"""
    add_dependence(db_path, rows)

Write dependence statistics into `dependence` of a `DHGModel.db`: rows `(x1, x2, stat, source,
value, lo, hi, n, nrep)` as `DHGModel.dependence_table` gives them.
"""
add_dependence(db_path::AbstractString, rows) =
    insert_rows(db_path, "dependence", ["x1", "x2", "stat", "source", "value", "lo", "hi", "n", "nrep"],
                collect(rows); on_conflict = :replace)

"""
    add_fit_metrics(db_path, rows)

Write metrics of the models into `fit_metrics` of a `DHGModel.db`: rows `(model, metric, value,
se, p, n)`, `se` and `p` `missing` where they do not apply (`DHGModel.fit_checks`).
"""
add_fit_metrics(db_path::AbstractString, rows) =
    insert_rows(db_path, "fit_metrics", ["model", "metric", "value", "se", "p", "n"],
                collect(rows); on_conflict = :replace)

#############################################################################################
# CalibrationData database (init_calibdata_db)
"""
    add_calib_fowt(db_path, row)

Write the FOWT of a `CalibrationData.db` into `fowt`: `row` a named tuple with `fowt, depth,
T0s, T0h, T0p, Fi_ref, CET`.
"""
add_calib_fowt(db_path::AbstractString, r) =
    insert_rows(db_path, "fowt", ["fowt", "depth", "T0s", "T0h", "T0p", "Fi_ref", "CET"],
                (r.fowt, r.depth, r.T0s, r.T0h, r.T0p, r.Fi_ref, r.CET); on_conflict = :replace)

const CALIB_CASE_COLS = ["case_id", "case_no", "case_label", "Hs_nom", "Tp_nom", "Hs", "Tp", "gamma",
                         "E_JS", "fcut", "Te", "Fthr", "Fi_norm_99th", "Nr", "Lr", "Nw", "Hrem"]

"""
    add_calib_case(db_path, row)

Write one calibration case into `cases` of a `CalibrationData.db`: `row` a named tuple with the
fields of `CALIB_CASE_COLS` (`init_calibdata_db`).
"""
add_calib_case(db_path::AbstractString, r) =
    insert_rows(db_path, "cases", CALIB_CASE_COLS, Tuple(r[Symbol(c)] for c in CALIB_CASE_COLS);
                on_conflict = :replace)

"""
    add_energy_thresholds(db_path, source, rows)

Write the power laws of the set `source` into `energy_thresholds` of a `CalibrationData.db`:
`rows` with the fields `case_id, a, b, E1_norm_99th, Fi_norm_99th` (e.g. the `E1_power_law`
table of its `<Set>_post.db` as a `DataFrame`).
"""
add_energy_thresholds(db_path::AbstractString, source::AbstractString, rows) =
    insert_rows(db_path, "energy_thresholds", ["source", "case_id", "a", "b", "E1_norm_99th", "Fi_norm_99th"],
                [(String(source), String(r.case_id), Float64(r.a), Float64(r.b), Float64(r.E1_norm_99th),
                  Float64(r.Fi_norm_99th)) for r in (rows isa AbstractDataFrame ? eachrow(rows) : rows)];
                on_conflict = :replace)
