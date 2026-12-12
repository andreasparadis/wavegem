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
insert_rows(db, "event_pars", ["run_id", "evID", "glb_evID", "DelT_norm"], (1, 3, 42, 0.8))
insert_rows(db, "Dt_clean", [:Dtc, :Dtcd, :Dtce], dt_matrix; on_conflict=:ignore)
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
# ReEvent_* database
"""
    add_recon_stats(db_path, tab_name, run_id, evID, glb_evID, stats)

Write the reconstruction errors of one event to `tab_name` (`recon_stats` or `recon_stats_1p`)
of a ReEvent database. `stats = [u_NMSE, t_NMSE, t_CCR, t_CS, s_NMSE, s_CCR, s_CS]`: NMSE of
the envelope, and NMSE, correlation and cosine similarity of the time series and the
spectrum. Opens and closes the connection; rows with the same primary key are replaced (`INSERT OR REPLACE`).
"""
function add_recon_stats(db_path::String, tab_name::String, run_id::Int, evID::Int, glb_evID::Int, stats::Vector{Float64})
    db = SQLite.DB(db_path)
    # stats = [u_NMSE, t_NMSE, t_CCR, t_CS, s_NMSE, s_CCR, s_CS]
    SQLite.DBInterface.execute(db, """
        INSERT OR REPLACE INTO $tab_name (run_id, evID, glb_evID, u_NMSE, t_NMSE, t_CCR, t_CS, s_NMSE, s_CCR, s_CS)
        VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
    """, [run_id, evID, glb_evID, stats...])
    close(db)
end

"""
    add_gee_norm_pars(db_path, tab_name, run_id, evID, glb_evID, pars_gees)

Write the normalised GEE parameters of one event to `tab_name` (`GEE_norm_pars`,
`GEE_1p_norm_pars` or `GEE_2p_norm_pars`): one row per row of `pars_gees`, numbered
n = 1, 2, …; columns `[t_c, t_c_r, t_c_e, T, T_r, T_e, A, Om_n, phi_n]`. Opens and closes the connection; rows with the same primary key are replaced (`INSERT OR REPLACE`).
"""
function add_gee_norm_pars(db_path::String, tab_name::String, run_id::Int, evID::Int, glb_evID::Int, pars_gees::Matrix{Float64})
    db = SQLite.DB(db_path)
    # pars_gees is a matrix where each row represents a Gaussian envelope
    # and each column represents a parameter: [t_c, t_c_r, t_c_e, T, T_r, T_e, A, Om_n, phi_n]
    N_gee = size(pars_gees, 1)  # Number of Gaussian envelopes

    for n in 1:N_gee
        t_c = pars_gees[n, 1]
        t_c_r = pars_gees[n, 2]
        t_c_e = pars_gees[n, 3]
        T = pars_gees[n, 4]
        T_r = pars_gees[n, 5]
        T_e = pars_gees[n, 6]
        A = pars_gees[n, 7]
        Om_n = pars_gees[n, 8]
        phi_n = pars_gees[n, 9]

        SQLite.DBInterface.execute(db, """
            INSERT OR REPLACE INTO $tab_name (run_id, evID, glb_evID, n, t_c, t_c_r, t_c_e, T, T_r, T_e, A, Om_n, phi_n)
            VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
        """, [run_id, evID, glb_evID, n, t_c, t_c_r, t_c_e, T, T_r, T_e, A, Om_n, phi_n])
    end
    close(db)
end

"""
    add_ev_pars(db_path, run_id, evID, glb_evID, pars_event)

Write the normalised parameters of one event to `event_pars`.
`pars_event = [DelT_norm, N_gee_norm, N_gee_1p_norm, Om, phi_tld, maxA, Hs_norm, Tp_norm,
T2m_norm]` (9 values; the comment in the code lists 8). Opens and closes the connection; rows with the same primary key are replaced (`INSERT OR REPLACE`).
"""
function add_ev_pars(db_path::String, run_id::Int, evID::Int, glb_evID::Int, pars_event::Vector{Float64})
    db = SQLite.DB(db_path)
    # pars_event = [DelT_norm, N_gee, Om, phi_tld, maxA, Hs_norm, Tp_norm, T2m_norm]
    SQLite.DBInterface.execute(db, """
        INSERT OR REPLACE INTO event_pars (run_id, evID, glb_evID, DelT_norm, N_gee_norm, N_gee_1p_norm, Om, phi_tld, maxA, Hs_norm, Tp_norm, T2m_norm)
        VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
    """, [run_id, evID, glb_evID, pars_event...])
    close(db)
end

"""
    add_maxfair_99th(db_path, run_id, evID, glb_evID, pars_max_fair)

Write the response peak of one event to `MaxFair_99th`:
`pars_max_fair = [Hs_run, Tp_run, eps_ss, t, F]`, the run's sea state and steepness, and the
time and value of the peak. Opens and closes the connection; rows with the same primary key are replaced (`INSERT OR REPLACE`).
"""
function add_maxfair_99th(db_path::String, run_id::Int, evID::Int, glb_evID::Int, pars_max_fair::Vector{Float64})
    db = SQLite.DB(db_path)
    # pars_max_fair = [Hs_run, Tp_run, eps_ss, t, F]
    SQLite.DBInterface.execute(db, """
        INSERT OR REPLACE INTO MaxFair_99th (run_id, evID, glb_evID, Hs_run, Tp_run, eps_ss, t, F)
        VALUES (?, ?, ?, ?, ?, ?, ?, ?)
    """, [run_id, evID, glb_evID, pars_max_fair...])
    close(db)
end

"""
    add_peak_intervals(db_path, tab_name, run_id, evID, glb_evID, pars_intervals)

Write the intervals between successive GEE centres of one event to `tab_name`
(`peak_intervals`, `peak_interv_1p` or `peak_interv_2p`): one row per row of
`pars_intervals` (N_gee − 1 rows), numbered n = 1, 2, …; columns
`[Delta_t_c, Delta_t_c_r, Delta_t_c_e]`. Opens and closes the connection; rows with the same primary key are replaced (`INSERT OR REPLACE`).
"""
function add_peak_intervals(db_path::String, tab_name::String, run_id::Int, evID::Int, glb_evID::Int, pars_intervals::Matrix{Float64})
    db = SQLite.DB(db_path)
    # pars_intervals is a matrix with N_gee-1 rows and 3 columns: [Δt̅ᶜ, Δt̅ᶜᵣ, Δt̅ᶜₑ]
    N_intervals = size(pars_intervals, 1)  # Number of intervals (N_gee-1)

    for n in 1:N_intervals
        Delta_t_c = pars_intervals[n, 1]
        Delta_t_c_r = pars_intervals[n, 2]
        Delta_t_c_e = pars_intervals[n, 3]

        SQLite.DBInterface.execute(db, """
            INSERT OR REPLACE INTO $tab_name (run_id, evID, glb_evID, n, Delta_t_c, Delta_t_c_r, Delta_t_c_e)
            VALUES (?, ?, ?, ?, ?, ?, ?)
        """, [run_id, evID, glb_evID, n, Delta_t_c, Delta_t_c_r, Delta_t_c_e])
    end
    close(db)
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
`stats = (Nr, Lr, Np_thr, Np_99th, Ncwe, r0, P99th, Ccwe, rcwe)`. Returns `nothing`. Opens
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
    add_proc_stats(db_path, data)

Write one case's summary to `proc_stats`:
`data = (case_id, Hs_50th, Tp_50th, eps_ss_50th, F1p_50th, TotNoEv)`, the medians of the sea
state, steepness and response, and the total number of events. Opens and closes the connection; rows with the same primary key are replaced (`INSERT OR REPLACE`).
"""
function add_proc_stats(db_path::String, data::Tuple{String, Float64, Float64, Float64, Float64, Int})
    db = SQLite.DB(db_path)
    SQLite.DBInterface.execute(db, """
        INSERT OR REPLACE INTO proc_stats (case_id, Hs_50th, Tp_50th, eps_ss_50th, F1p_50th, TotNoEv)
        VALUES (?, ?, ?, ?, ?, ?)
    """, [data...])
    close(db)
end

"""
    add_peak_exp_dist(db_path, case_id, run_id, stats)

Write the exponential fit to the response peaks of one run to `peak_exp_dist`:
`stats = [lambda, median, var, F1p_norm, RefVar]` (asserted to have 5 values). Opens and closes the connection; rows with the same primary key are replaced (`INSERT OR REPLACE`).
"""
function add_peak_exp_dist(db_path::String, case_id::String, run_id::Int, stats::Vector{Float64})
    # Check that stats has the correct length (5 elements: lambda, median, var, F1p_norm, RefVar)
    @assert length(stats) == 5 "stats must have 5 elements: [lambda, median, var, F1p_norm, RefVar]"

    # Unpack stats for clarity
    lambda, median, var, F1p_norm, RefVar = stats

    db = SQLite.DB(db_path)

    # Insert the data into the peak_exp_dist table
    SQLite.DBInterface.execute(db, """
        INSERT OR REPLACE INTO peak_exp_dist (case_id, run_id, lambda, median, var, F1p_norm, RefVar)
        VALUES (?, ?, ?, ?, ?, ?, ?)
    """, [case_id, run_id, lambda, median, var, F1p_norm, RefVar])

    close(db)
end

"""
    add_dhg_resp(db_path, tab_name, case_id, dhg_stats, ref_vars)

Write the normalised response and wave parameters of a set of input wave trains to
`tab_name` (`dhg_nln_resp` or `dhg_lin_resp`; any other name throws an error).

- `dhg_stats = (Fi_nrm, Hmax_nrm, H13_nrm, Tp_nrm, ess_nrm, E_nrm, Smax_nrm, Cs_nrm)`: vectors
  with one value per wave train; row i gets `dhg_id = i`.
- `ref_vars = (Fi_ref, Hs_ref, Tp_ref, E_NW, Smax_NW, Cs_NW)`: scalars repeated on every row.

All rows go in one transaction. Opens and closes the connection; rows with the same primary key are replaced (`INSERT OR REPLACE`).
"""
function add_dhg_resp(db_path::String, tab_name::String, case_id::String, dhg_stats::Tuple, ref_vars::Tuple)
    # 1. Table name safety check
    allowed_tables = ("dhg_nln_resp", "dhg_lin_resp")
    if !(tab_name in allowed_tables)
        error("Invalid table name: '$tab_name'. Must be one of $allowed_tables.")
    end

    # 2. Length assertions
    @assert length(dhg_stats) == 8 "dhg_stats must have 8 elements: (Fi_nrm, Hmax_nrm, H13_nrm, Tp_nrm, ess_nrm, E_nrm, Smax_nrm, Cs_nrm)"
    @assert length(ref_vars) == 6 "ref_vars must have 6 elements: (Fi_ref, Hs_ref, Tp_ref, E_NW, Smax_NW, Cs_NW)"

    # Unpack the tuples
    Fi_nrm, Hmax_nrm, H13_nrm, Tp_nrm, ess_nrm, E_nrm, Smax_nrm, Cs_nrm = dhg_stats
    Fi_ref, Hs_ref, Tp_ref, E_NW, Smax_NW, Cs_NW = ref_vars

    N = length(Fi_nrm)

    sql = """
        INSERT OR REPLACE INTO $tab_name (
            case_id, dhg_id, Fi_nrm, Hmax_nrm, H13_nrm, Tp_nrm, ess_nrm, E_nrm, 
            Smax_nrm, Cs_nrm, Fi_ref, Hs_ref, Tp_ref, E_NW, Smax_NW, Cs_NW
        ) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
    """

    db = SQLite.DB(db_path)
    try
        # Wrap inserts in a transaction for extreme speedup
        SQLite.DBInterface.execute(db, "BEGIN TRANSACTION;")
        
        for i in 1:N
            SQLite.DBInterface.execute(
                db, 
                sql, 
                [
                    case_id, Int(i),
                    Float64(Fi_nrm[i]), Float64(Hmax_nrm[i]), Float64(H13_nrm[i]), 
                    Float64(Tp_nrm[i]), Float64(ess_nrm[i]), Float64(E_nrm[i]), 
                    Float64(Smax_nrm[i]), Float64(Cs_nrm[i]),
                    Float64(Fi_ref), Float64(Hs_ref), Float64(Tp_ref), 
                    Float64(E_NW), Float64(Smax_NW), Float64(Cs_NW)
                ]
            )
        end
        
        SQLite.DBInterface.execute(db, "COMMIT;")
    finally
        close(db)
    end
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
# CleanData_* database
"""
    add_samples(db_path, data)

Write summary statistics to `samples`: `data = (variables, stats)`, one row per variable,
`stats` holding the columns `[mean, std, median, IQR, skew, kurt]`. Opens and closes the connection; rows with the same primary key are replaced (`INSERT OR REPLACE`).
"""
function add_samples(db_path::String, data::Tuple{Vector{String}, Matrix{Float64}})
    db = SQLite.DB(db_path)
    variables, stats_matrix = data

    # Check that the number of rows in stats_matrix matches the length of variables
    @assert size(stats_matrix, 1) == length(variables) "Number of rows in stats_matrix must match length of variables."

    # Insert one row per variable
    for i in eachindex(variables)
        # Extract the i-th row of stats_matrix (all stats for the i-th variable)
        stats_row = stats_matrix[i, :]
        SQLite.DBInterface.execute(db, """
            INSERT OR REPLACE INTO samples (variable, mean, std, median, IQR, skew, kurt)
            VALUES (?, ?, ?, ?, ?, ?, ?)
        """, [variables[i], stats_row...])
    end

    close(db)
end

"""
    add_gee_clean(db_path, data)

Write the cleaned GEE parameters to `GEE_clean`: `data = (glb_n, stats)`, one row per GEE,
`stats` with 9 columns in the order `[A, T, Td, Te, tc, tcr, tce, Om_n, phi_n]` (the order
of the insert; the assert message lists them in another order). Opens and closes the connection; rows with the same primary key are replaced (`INSERT OR REPLACE`).
"""
function add_gee_clean(db_path::String, data::Tuple{Vector{Int}, Matrix{Float64}})
    db = SQLite.DB(db_path)
    glb_num, stats_matrix = data

    # Check dimensions
    @assert size(stats_matrix, 1) == length(glb_num) "Number of rows in stats_matrix must match length of glb_evIDs."
    @assert size(stats_matrix, 2) == 9 "stats_matrix must have 9 columns (tc, tcr, tce, T, Td, Te, A, Om_n, phi_n)."

    # Insert one row per glb_n
    for i in eachindex(glb_num)
        # Extract the row for this glb_evID (all 9 columns)
        row_data = stats_matrix[i, :]

        # Insert into the database
        SQLite.DBInterface.execute(db, """
            INSERT OR REPLACE INTO GEE_clean (glb_n, A, T, Td, Te, tc, tcr, tce, Om_n, phi_n)
            VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
        """, [glb_num[i], row_data...])  # row_data... unpacks all 9 columns
    end

    close(db)
end

"""
    add_cwe_clean(db_path, data)

Write the cleaned event parameters to `CWE_clean`: `data = (glb_evIDs, stats)`, one row per
event, `stats` with 5 columns `[Om, phi_tld, DTev, N, max_A]`. Opens and closes the connection; rows with the same primary key are replaced (`INSERT OR REPLACE`).
"""
function add_cwe_clean(db_path::String, data::Tuple{Vector{Int}, Matrix{Float64}})
    db = SQLite.DB(db_path)
    glb_evIDs, stats_matrix = data

    @assert size(stats_matrix, 1) == length(glb_evIDs) "Number of rows in stats_matrix must match length of glb_evIDs."
    @assert size(stats_matrix, 2) == 5 "stats_matrix must have 5 columns (Om, phi_tld, DTev, N, max_A)."

    for i in eachindex(glb_evIDs)
        Om, phi_tld, DTev, N, max_A = stats_matrix[i, :]
        SQLite.DBInterface.execute(db, """
            INSERT OR REPLACE INTO CWE_clean (glb_evID, Om, phi_tld, DTev, N, max_A)
            VALUES (?, ?, ?, ?, ?, ?)
        """, [glb_evIDs[i], Om, phi_tld, DTev, N, max_A])
    end

    close(db)
end

"""
    add_dt_clean(db_path, data)

Write the cleaned intervals between GEE centres to `Dt_clean`: `data = (evIDs, dt)`, `dt`
with 3 columns `[Dtc, Dtcd, Dtce]`. The interval number `id` restarts at 1 for each event,
so rows of the same event must be consecutive. Opens and closes the connection; rows with the same primary key are replaced (`INSERT OR REPLACE`).
"""
function add_dt_clean(db_path::String, data::Tuple{Vector{Int}, Matrix{Float64}})
    db = SQLite.DB(db_path)
    evIDs, dt_vals = data
    tmp_id = 1

    @assert size(dt_vals, 1) == length(evIDs) "Number of rows in matrix must match length of evIDs."
    @assert size(dt_vals, 2) == 3 "Input matrix must have 3 columns (Dtc, Dtcd, Dtce)."

    for i in eachindex(evIDs)
        Dtc, Dtcd, Dtce = dt_vals[i, :]
        if (i > 1) && (evIDs[i] != evIDs[i-1])
            tmp_id = 1
        elseif (i > 1) && (evIDs[i] == evIDs[i-1])
            tmp_id += 1
        end

        SQLite.DBInterface.execute(db, """
            INSERT OR REPLACE INTO Dt_clean (glb_evID, id, Dtc, Dtcd, Dtce)
            VALUES (?, ?, ?, ?, ?)
        """, [evIDs[i], tmp_id, Dtc, Dtcd, Dtce])
    end

    close(db)
end

"""
    add_fmoor_clean(db_path, data)

Write the cleaned normalised mooring responses to `Fmoor_clean`:
`data = (evIDs, Fi_norm)`, one row per event. Opens and closes the connection; rows with the same primary key are replaced (`INSERT OR REPLACE`).
"""
function add_fmoor_clean(db_path::String, data::Tuple{Vector{Int}, Vector{Float64}})
    db = SQLite.DB(db_path)
    evIDs, fair = data

    @assert length(fair) == length(evIDs) "Number of rows in matrix must match length of evIDs."

    for i in eachindex(evIDs)
        SQLite.DBInterface.execute(db, """
            INSERT OR REPLACE INTO Fmoor_clean (glb_evID, Fi_norm)
            VALUES (?, ?)
        """, [evIDs[i], fair[i]])
    end

    close(db)
end

#############################################################################################
# CleanData: combines CleanData_* databases from all cases
"""
    combine_clean_dbs(case_db_path, combined_db_path)

Append the cleaned data of one per-case database (`CleanDsets_<case>.db`) to the combined
database (`CleanDsets.db`, created by `init_allclean_db`): the rows of `GEE_clean`,
`CWE_clean`, `Dt_clean` and `Fmoor_clean`, without their ids. The combined tables number rows
with an auto-increment id, so `INSERT OR IGNORE` never skips anything: **running it twice for
a case adds the rows twice** (see the known issues). `samples` is not copied.
"""
function combine_clean_dbs(case_db_path::String, combined_db_path::String) 
    combined_db = SQLite.DB(combined_db_path)
    # Process each case database
    case_db = SQLite.DB(case_db_path)

    # Copy GEE_clean data (exclude glb_n)
    gee_data = DBInterface.execute(case_db, """
        SELECT A, T, Td, Te, tc, tcr, tce, Om_n, phi_n
        FROM GEE_clean
    """) |> DataFrame

    for row in eachrow(gee_data)
        SQLite.DBInterface.execute(combined_db, """
            INSERT OR IGNORE INTO GEE_clean (A, T, Td, Te, tc, tcr, tce, Om_n, phi_n)
            VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?)
        """, [row.A, row.T, row.Td, row.Te, row.tc, row.tcr, row.tce, row.Om_n, row.phi_n])
    end

    # Copy CWE_clean data (exclude glb_evID)
    cwe_data = DBInterface.execute(case_db, """
        SELECT Om, phi_tld, DTev, N, max_A
        FROM CWE_clean
    """) |> DataFrame

    for row in eachrow(cwe_data)
        SQLite.DBInterface.execute(combined_db, """
            INSERT OR IGNORE INTO CWE_clean (Om, phi_tld, DTev, N, max_A)
            VALUES (?, ?, ?, ?, ?)
        """, [row.Om, row.phi_tld, row.DTev, row.N, row.max_A])
    end

    # Copy Dt_clean data (all columns)
    dt_data = DBInterface.execute(case_db, """
        SELECT Dtc, Dtcd, Dtce
        FROM Dt_clean
    """) |> DataFrame

    for row in eachrow(dt_data)
        SQLite.DBInterface.execute(combined_db, """
            INSERT OR IGNORE INTO Dt_clean (Dtc, Dtcd, Dtce)
            VALUES (?, ?, ?)
        """, [row.Dtc, row.Dtcd, row.Dtce])
    end

    # Copy Fmoor_clean data (all columns)
    fmoor_data = DBInterface.execute(case_db, """
        SELECT Fi_norm
        FROM Fmoor_clean
    """) |> DataFrame

    for row in eachrow(fmoor_data)
        SQLite.DBInterface.execute(combined_db, """
            INSERT OR IGNORE INTO Fmoor_clean (Fi_norm)
            VALUES (?)
        """, [row.Fi_norm])
    end

    close(case_db)
    close(combined_db)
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
    add_TDist(db_path, data)

Write a Student-t fit to `TDist`: `data = (variable, mu, sigma, v, NMSE, AIC, BIC, KS_stat)`.
Opens and closes the connection; rows with the same primary key are replaced (`INSERT OR REPLACE`).
"""
function add_TDist(db_path::String, data::Tuple{String, Float64, Float64, Float64, Float64, Float64, Float64, Float64})
    db = SQLite.DB(db_path)
    SQLite.DBInterface.execute(db, """
        INSERT OR REPLACE INTO TDist (variable, mu, sigma, v, NMSE, AIC, BIC, KS_stat)
        VALUES ( ?, ?, ?, ?, ?, ?, ?, ?)
    """, [data...])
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
skew, kurt, NMSE, AIC, BIC, KS_stat]`. Opens and closes the connection; rows with the same primary key are replaced (`INSERT OR REPLACE`).
"""
function add_distributions(db_path::String, data::Tuple{Vector{String}, Vector{String}, Matrix{Float64}})
    db = SQLite.DB(db_path)
    variables, distributions, stats_matrix = data

    # Check that the number of rows in stats_matrix matches the length of variables and distributions
    @assert size(stats_matrix, 1) == length(variables) == length(distributions) "Number of rows in stats_matrix must match length of variables and distributions."

    # Insert one row per (variable, distribution) pair
    for i in eachindex(variables)
        stats_row = stats_matrix[i, :]
        SQLite.DBInterface.execute(db, """
            INSERT OR REPLACE INTO distributions (variable, distribution, par1, par2, mean, var_sqrt, median, mode, skew, kurt, NMSE, AIC, BIC, KS_stat)
            VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
        """, [variables[i], distributions[i], stats_row...])
    end

    close(db)
end

#############################################################################################
# DHGs_post database
"""
    add_GEV_pars(db_path, table_name, case_info, gev_data)

Write one case's GEV fit of the normalised response to `table_name` (`GEV_DHGs_Fi_norm` or
`GEV_long_Fi_norm`; any other name throws an error). `case_info = (case_no, case_id)`,
`gev_data = ((xi, sigma, mu), (Q2, Q1st, Q99th), (NMSE, AIC, BIC, KS_stat))`. Opens and closes the connection; rows with the same primary key are replaced (`INSERT OR REPLACE`).
"""
function add_GEV_pars(
    db_path::String, 
    table_name::String, 
    case_info::Tuple{<:Integer, String}, 
    gev_data::Tuple{NTuple{3, <:Real}, NTuple{3, <:Real}, NTuple{4, <:Real}}
)
    # 1. Validate target table
    allowed_tables = ("GEV_DHGs_Fi_norm", "GEV_long_Fi_norm")
    if !(table_name in allowed_tables)
        error("Invalid table name: '$table_name'. Must be one of $allowed_tables.")
    end

    # 2. Unpack inputs
    case_no, case_id = case_info
    (xi, sigma, mu), (Q2, Q1st, Q99th), (NMSE, AIC, BIC, KS_stat) = gev_data

    # 3. Construct SQL
    sql = """
    INSERT OR REPLACE INTO $table_name (
        case_no, case_id, xi, sigma, mu, Q2, Q1st, Q99th, NMSE, AIC, BIC, KS_stat
    ) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?);
    """

    # 4. Open DB, execute, and guarantee closure
    db = SQLite.DB(db_path)
    try
        DBInterface.execute(
            db, 
            sql, 
            [case_no, case_id, xi, sigma, mu, Q2, Q1st, Q99th, NMSE, AIC, BIC, KS_stat]
        )
    finally
        DBInterface.close!(db) # or close(db)
    end
end

"""
    add_E1_power_law(db_path, case_info, a, b, E1_norm_99th, Fi_norm_99th, gt_E1_99th,
                     false_pos, false_neg, gt_F99th_long)

Write one case's power-law fit between normalised energy and response to `E1_power_law`:
coefficients `a`, `b`, the 99th-percentile thresholds, the count above the energy threshold,
false positives and negatives, and the count above the long-simulation 99th percentile.
`case_info = (case_no, case_id)`. Opens and closes the connection; rows with the same primary key are replaced (`INSERT OR REPLACE`).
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

    sql = """
    INSERT OR REPLACE INTO E1_power_law (
        case_no, case_id, a, b, E1_norm_99th, Fi_norm_99th,
        gt_E1_99th, false_pos, false_neg, gt_F99th_long
    ) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?);
    """

    db = SQLite.DB(db_path)
    try
        DBInterface.execute(
            db,
            sql,
            [
                case_no, case_id, a, b, E1_norm_99th, Fi_norm_99th,
                gt_E1_99th, false_pos, false_neg, gt_F99th_long
            ]
        )
    finally
        DBInterface.close!(db)
    end
end

"""
    add_breaking(db_path, case_info, SB_Smax, PB_Smax, SB_wdot, PB_wdot)

Write one case's breaking counts to `breaking`, by the steepness (`Smax`) and
vertical-acceleration (`wdot`) criteria. `case_info = (case_no, case_id)`. Opens and closes the connection; rows with the same primary key are replaced (`INSERT OR REPLACE`).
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

    sql = """
    INSERT OR REPLACE INTO breaking (
        case_no, case_id, SB_Smax, PB_Smax, SB_wdot, PB_wdot
    ) VALUES (?, ?, ?, ?, ?, ?);
    """

    db = SQLite.DB(db_path)
    try
        DBInterface.execute(
            db,
            sql,
            [
                Int(case_no), case_id,
                Int(SB_Smax), Int(PB_Smax), Int(SB_wdot), Int(PB_wdot)
            ]
        )
    finally
        DBInterface.close!(db)
    end
end

"""
    add_NewWave(db_path, case_info, Hrem, Nwaves, Hmax_norm, H13_norm, Smax, Fi_norm)

Write one case's reference NewWave to `NewWave`: the Rayleigh expected maximum height
`Hrem`, the number of waves it assumes, the normalised heights, steepness and response.
`case_info = (case_no, case_id)`. Opens and closes the connection; rows with the same primary key are replaced (`INSERT OR REPLACE`).
"""
function add_NewWave(
    db_path::String,
    case_info::Tuple{<:Integer, String},
    Hrem::Float64,
    Nwaves::Integer,
    Hmax_norm::Float64,
    H13_norm::Float64,
    Smax::Float64,
    Fi_norm::Float64
)
    case_no, case_id = case_info

    sql = """
    INSERT OR REPLACE INTO NewWave (
        case_no, case_id, Hrem, Nwaves, Hmax_norm, H13_norm, Smax, Fi_norm
    ) VALUES (?, ?, ?, ?, ?, ?, ?, ?);
    """

    db = SQLite.DB(db_path)
    try
        DBInterface.execute(
            db,
            sql,
            [
                Int(case_no), case_id,
                Float64(Hrem), Int(Nwaves), Float64(Hmax_norm),
                Float64(H13_norm), Float64(Smax), Float64(Fi_norm)
            ]
        )
    finally
        DBInterface.close!(db)
    end
end

"""
    add_long_stats(db_path, case_info, Hs, Tp, ess, Fi_norm_99th, Fi_ref)

Write one case's long-simulation statistics to `long_stats`: sea state, steepness, the 99th
percentile of the normalised response and the reference response. `case_info =
(case_no, case_id)`. Opens and closes the connection; rows with the same primary key are replaced (`INSERT OR REPLACE`).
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

    sql = """
    INSERT OR REPLACE INTO long_stats (
        case_no, case_id, Hs, Tp, ess, Fi_norm_99th, Fi_ref
    ) VALUES (?, ?, ?, ?, ?, ?, ?);
    """

    db = SQLite.DB(db_path)
    try
        DBInterface.execute(
            db,
            sql,
            [
                Int(case_no), case_id,
                Float64(Hs), Float64(Tp), Float64(ess),
                Float64(Fi_norm_99th), Float64(Fi_ref)
            ]
        )
    finally
        DBInterface.close!(db)
    end
end
