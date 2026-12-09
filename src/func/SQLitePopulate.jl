# SQLitePopulate.jl
# Functions that write rows into the database tables.
# Split verbatim from SQLiteQueries.jl, plus the generic insert_rows.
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
function add_recon_stats(db_path::String, tab_name::String, run_id::Int, evID::Int, glb_evID::Int, stats::Vector{Float64})
    db = SQLite.DB(db_path)
    # stats = [u_NMSE, t_NMSE, t_CCR, t_CS, s_NMSE, s_CCR, s_CS]
    SQLite.DBInterface.execute(db, """
        INSERT OR REPLACE INTO $tab_name (run_id, evID, glb_evID, u_NMSE, t_NMSE, t_CCR, t_CS, s_NMSE, s_CCR, s_CS)
        VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
    """, [run_id, evID, glb_evID, stats...])
    close(db)
end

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

function add_ev_pars(db_path::String, run_id::Int, evID::Int, glb_evID::Int, pars_event::Vector{Float64})
    db = SQLite.DB(db_path)
    # pars_event = [DelT_norm, N_gee, Om, phi_tld, maxA, Hs_norm, Tp_norm, T2m_norm]
    SQLite.DBInterface.execute(db, """
        INSERT OR REPLACE INTO event_pars (run_id, evID, glb_evID, DelT_norm, N_gee_norm, N_gee_1p_norm, Om, phi_tld, maxA, Hs_norm, Tp_norm, T2m_norm)
        VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
    """, [run_id, evID, glb_evID, pars_event...])
    close(db)
end

function add_maxfair_99th(db_path::String, run_id::Int, evID::Int, glb_evID::Int, pars_max_fair::Vector{Float64})
    db = SQLite.DB(db_path)
    # pars_max_fair = [Hs_run, Tp_run, eps_ss, t, F]
    SQLite.DBInterface.execute(db, """
        INSERT OR REPLACE INTO MaxFair_99th (run_id, evID, glb_evID, Hs_run, Tp_run, eps_ss, t, F)
        VALUES (?, ?, ?, ?, ?, ?, ?, ?)
    """, [run_id, evID, glb_evID, pars_max_fair...])
    close(db)
end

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
    Eₛₚ::AbstractVector{<:Real}
)

    db = SQLite.DB(db_path)
    try
        tp_col    = [Float64(Tₚ);  fill(Float64(Tₚᴿ), 3)]
        gamma_col = [Float64(γ);   fill(Float64(γ_fit), 3)]

        stmt = SQLite.Stmt(
            db,
            """
            INSERT OR REPLACE INTO inp_sea_state
                (source, Hs, Hm0, H13, Tp, gamma, eps_ss, Esp)
            VALUES
                (?1, ?2, ?3, ?4, ?5, ?6, ?7, ?8)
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
                    )
                )
            end
        end
    finally
        SQLite.close(db)
    end

    return nothing
end

function add_thres_peaks_dist(db_path::String, values::Tuple)
    db = SQLite.DB(db_path)

    length(values) == 13 || throw(
        ArgumentError("Expected a 13-element tuple for rms_peaks_distr, got $(length(values))."),
    )

    sql = """
    INSERT OR REPLACE INTO thres_peaks_dist (
        CET, source, Q99th_thr, Qout_thr, Q2_thr, var_thr,
        threshold, init_ref, par1, par2, par3, NMSE, AIC
    )
    VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
    """

    stmt = SQLite.Stmt(db, sql)
    try
        DBInterface.execute(stmt, values)
    finally
        SQLite.close(db)
    end
    return nothing
end

function add_fairten_extremes(
    db::SQLite.DB,
    run_id::Integer,
    tᶠ::AbstractVector{<:Real},
    Aᶠ::AbstractVector{<:Real},
)
    length(tᶠ) == length(Aᶠ) || throw(
        DimensionMismatch("tᶠ (length $(length(tᶠ))) and Aᶠ (length $(length(Aᶠ))) must have the same length."),
    )

    isempty(tᶠ) && return nothing

    SQLite.transaction(db) do
        stmt = SQLite.Stmt(
            db,
            """
            INSERT OR REPLACE INTO fairten_extremes (run_id, cwe_id, t, F)
            VALUES (?, ?, ?, ?)
            """,
        )
        try
            for (cwe_id, (t_val, F_val)) in enumerate(zip(tᶠ, Aᶠ))
                DBInterface.execute(
                    stmt,
                    (run_id, cwe_id, Float64(t_val), Float64(F_val)),
                )
            end
        finally
            DBInterface.close!(stmt)
        end
    end

    return nothing
end

function add_ext_resp_stats(db_path::String, CET::String, stats::NTuple{9, Real})
    db = SQLite.DB(db_path)

    sql = """
    INSERT OR REPLACE INTO ext_resp_stats (CET, Nr, Lr, Np_thr, Np_99th, Ncwe, r0, P99th, Ccwe, rcwe)
    VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
    """
    SQLite.DBInterface.execute(db, sql,  (CET, stats...))

    SQLite.close(db)
    return nothing
end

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

function add_proc_stats(db_path::String, data::Tuple{String, Float64, Float64, Float64, Float64, Int})
    db = SQLite.DB(db_path)
    SQLite.DBInterface.execute(db, """
        INSERT OR REPLACE INTO proc_stats (case_id, Hs_50th, Tp_50th, eps_ss_50th, F1p_50th, TotNoEv)
        VALUES (?, ?, ?, ?, ?, ?)
    """, [data...])
    close(db)
end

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
# CleanData_* database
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
function add_gev_distr(db_path::String, data::Tuple{String, Float64, Float64, Float64, Float64, Float64, Float64, Float64, Float64})
    db = SQLite.DB(db_path)
    SQLite.DBInterface.execute(db, """
        INSERT OR REPLACE INTO GEV_Distros (variable, xi, sigma, mu, p99th, NMSE, AIC, BIC, KS_stat)
        VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?)
    """, [data...])
    close(db)
end

function add_TDist(db_path::String, data::Tuple{String, Float64, Float64, Float64, Float64, Float64, Float64, Float64})
    db = SQLite.DB(db_path)
    SQLite.DBInterface.execute(db, """
        INSERT OR REPLACE INTO TDist (variable, mu, sigma, v, NMSE, AIC, BIC, KS_stat)
        VALUES ( ?, ?, ?, ?, ?, ?, ?, ?)
    """, [data...])
    close(db)
end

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
