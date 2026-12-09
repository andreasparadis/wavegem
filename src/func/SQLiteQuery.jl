# SQLiteQuery.jl
# Functions that read data from the databases.
# Split verbatim from SQLiteQueries.jl, plus the generic query_table.
# Expects `using SQLite, DataFrames` in the calling script.

#############################################################################################
# Generic query

"""
    query_table(db_path, table; cols=nothing, cond=nothing, params=(), order=nothing)

Read columns from one table of an SQLite database and return `(df, all_cols)`:
- `df`       : DataFrame with the requested columns (all columns if `cols === nothing`)
- `all_cols` : Vector{String} with the names of every column in `table`

Keywords:
- `cols`   : a String/Symbol or a vector of them. Checked against the table schema.
- `cond`   : optional SQL condition, inserted after `WHERE`. Use `?` placeholders for values.
- `params` : values bound to the `?` placeholders in `cond`.
- `order`  : optional ORDER BY clause, e.g. "run_id, glb_evID".

`cond` and `order` are inserted as raw SQL, so write them yourself; never build them from untrusted input.

# Examples
```julia
df, colnames = query_table(db, "event_pars")
df, _ = query_table(db, "event_pars"; cols=["DelT_norm", "Om"], order="run_id, glb_evID")
df, _ = query_table(db, "resp_stats"; cols=:rms, cond="RespVar = ?", params=("FAIRTEN2",),
                    order="case_id, run_id")
```
"""
function query_table(db_path::AbstractString, table::AbstractString;
                     cols=nothing, cond=nothing, params=(), order=nothing)
    # Quote an SQL identifier (table/column name): handles spaces, odd chars, embedded quotes
    qid(s) = "\"" * replace(String(s), "\"" => "\"\"") * "\""

    isfile(db_path) || error("Database not found: $db_path")
    db = SQLite.DB(db_path)
    try
        # Every column name of the table, from its schema
        info = DataFrame(DBInterface.execute(db, "PRAGMA table_info($(qid(table)))"))
        isempty(info) && error("Table '$table' not found in $db_path")
        all_cols = String.(info.name)

        # Requested columns, checked against the schema
        sel = cols === nothing ? all_cols :
              (cols isa Union{AbstractString,Symbol} ? [String(cols)] : String.(collect(cols)))
        bad = setdiff(sel, all_cols)
        isempty(bad) || error("Unknown column(s) $(bad) in '$table'. Available: $(all_cols)")

        sql = "SELECT " * join(qid.(sel), ", ") * " FROM " * qid(table)
        cond  === nothing || (sql *= " WHERE " * cond)
        order === nothing || (sql *= " ORDER BY " * order)

        df = DataFrame(DBInterface.execute(db, sql, collect(params)))
        return df, all_cols
    finally
        close(db)
    end
end

#############################################################################################
# ReEvent_* database
function read_gee_norm_pars(db_path::String, tab_name::String)
    db = SQLite.DB(db_path)

    gee_df = DBInterface.execute(db, """
        SELECT t_c, t_c_r, t_c_e, T, T_r, T_e, A, Om_n, phi_n
        FROM $tab_name
        ORDER BY glb_evID, n
    """) |> DataFrame

    close(db)

    # Return results
    return (
        gee_df.t_c,
        gee_df.t_c_r,
        gee_df.t_c_e,
        gee_df.T,
        gee_df.T_r,
        gee_df.T_e,
        gee_df.A,
        gee_df.Om_n,
        gee_df.phi_n
    )
end

function read_max_fair_99th(db_path::String)
    db = SQLite.DB(db_path)

    maxfair_df = DBInterface.execute(db, """
        SELECT Hs_run, Tp_run, eps_ss, t, F
        FROM MaxFair_99th
        ORDER BY run_id, glb_evID
    """) |> DataFrame

    close(db)

    return (
        maxfair_df.Hs_run,
        maxfair_df.Tp_run,
        maxfair_df.eps_ss,
        maxfair_df.t,
        maxfair_df.F
    )
end

function read_event_pars(db_path::String)
    db = SQLite.DB(db_path)

    # Query to extract T2 and DeltaT columns
    event_df = DBInterface.execute(db, """
        SELECT DelT_norm, N_gee_norm, N_gee_1p_norm, Om, phi_tld, maxA, Hs_norm, Tp_norm, T2m_norm
        FROM event_pars
        ORDER BY run_id, glb_evID
    """) |> DataFrame

    close(db)

    return (
        event_df.DelT_norm, 
        event_df.N_gee_norm, 
        event_df.N_gee_1p_norm,
        event_df.Om, 
        event_df.phi_tld, 
        event_df.maxA,
        event_df.Hs_norm,
        event_df.Tp_norm,   
        event_df.T2m_norm,
    )
end

function read_recon_stats(db_path::String, tab_name::String)
    db = SQLite.DB(db_path)

    # Query to extract columns
    rec_stats = DBInterface.execute(db, """
        SELECT u_NMSE, t_NMSE, t_CCR, t_CS, s_NMSE, s_CCR, s_CS
        FROM $tab_name
        ORDER BY glb_evID
    """) |> DataFrame

    close(db)

    return (
        rec_stats.u_NMSE, 
        rec_stats.t_NMSE, 
        rec_stats.t_CCR, 
        rec_stats.t_CS, 
        rec_stats.s_NMSE, 
        rec_stats.s_CCR, 
        rec_stats.s_CS
    )
end

function read_peak_intervals(db_path::String, tab_name::String)
    db = SQLite.DB(db_path)

    intervals_df = DBInterface.execute(db, """
        SELECT glb_evID, Delta_t_c, Delta_t_c_r, Delta_t_c_e
        FROM $tab_name
        ORDER BY glb_evID, n
    """) |> DataFrame

    close(db)

    return (
        intervals_df.glb_evID,
        intervals_df.Delta_t_c, 
        intervals_df.Delta_t_c_r, 
        intervals_df.Delta_t_c_e
    )
end

function read_reeventdb_stats(db_path::String)
    db = SQLite.DB(db_path)

    # Total number of runs
    num_runs = DBInterface.execute(db, """
        SELECT COUNT(DISTINCT run_id)
        FROM event_pars
    """) |> first |> first

    # Total number of events
    num_events = DBInterface.execute(db, """
        SELECT COUNT(DISTINCT glb_evID)
        FROM event_pars
    """) |> first |> first

    # Total number of GEEs (number of rows in GEE_norm_pars)
    total_gees = DBInterface.execute(db, """
        SELECT COUNT(*)
        FROM GEE_norm_pars
    """) |> first |> first

    # Total number of 1st pass GEEs (number of rows in GEE_1p_norm_pars)
    total_gees_1p = DBInterface.execute(db, """
        SELECT COUNT(*)
        FROM GEE_1p_norm_pars
    """) |> first |> first

    # Total number of 2nd pass GEEs (number of rows in GEE_2p_norm_pars)
    total_gees_2p = DBInterface.execute(db, """
        SELECT COUNT(*)
        FROM GEE_2p_norm_pars
    """) |> first |> first

    # Number of events per run
    events_per_run_df = DBInterface.execute(db, """
        SELECT run_id, COUNT(glb_evID) as num_events
        FROM event_pars
        GROUP BY run_id
        ORDER BY run_id
    """) |> DataFrame

    # Number of GEEs per event (from GEE_norm_pars, grouped by glb_evID)
    gees_per_event_df = DBInterface.execute(db, """
        SELECT glb_evID, COUNT(*) as N_gee
        FROM GEE_norm_pars
        GROUP BY glb_evID
        ORDER BY glb_evID
    """) |> DataFrame

    # Number of 1st pass GEEs per event (from GEE_1p_norm_pars, grouped by glb_evID)
    gees_1p_per_event_df = DBInterface.execute(db, """
        SELECT glb_evID, COUNT(*) as N_gee
        FROM GEE_1p_norm_pars
        GROUP BY glb_evID
        ORDER BY glb_evID
    """) |> DataFrame

    # Number of 2nd pass GEEs per event (from GEE_2p_norm_pars, grouped by glb_evID)
    gees_2p_per_event_df = DBInterface.execute(db, """
        SELECT glb_evID, COUNT(*) as N_gee
        FROM GEE_2p_norm_pars
        GROUP BY glb_evID
        ORDER BY glb_evID
    """) |> DataFrame

    close(db)

    return (
        num_runs,
        num_events,
        total_gees,
        total_gees_1p,
        total_gees_2p,
        events_per_run_df.num_events,
        gees_per_event_df.N_gee,
        gees_1p_per_event_df.N_gee,
        gees_2p_per_event_df.N_gee  
    )
end

function calculate_ratios(db_path::String)
    db = SQLite.DB(db_path)

    # Read Delta_t_c_r values grouped by glb_evID from peak_interv_1p
    interv_data = DBInterface.execute(db, """
        SELECT glb_evID, Delta_t_c_r
        FROM peak_interv_1p
        ORDER BY glb_evID, n
    """) |> DataFrame

    # Read T_r and A values grouped by glb_evID from GEE_1p_norm_pars
    gee_data = DBInterface.execute(db, """
        SELECT glb_evID, T_r, A
        FROM GEE_1p_norm_pars
        ORDER BY glb_evID, n
    """) |> DataFrame

    # Group Delta_t_c_r by glb_evID
    interv_grouped = groupby(interv_data, :glb_evID)

    # Group T_r and A by glb_evID
    gee_grouped = groupby(gee_data, :glb_evID)

    # Convert grouped DataFrames to dictionaries for easier access
    # Key: glb_evID, Value: DataFrame subgroup
    gee_dict = Dict{Int, DataFrame}()
    for subdf in gee_grouped
        glb_evID = subdf[1, :glb_evID]
        gee_dict[glb_evID] = subdf
    end

    # Initialize result matrix: [glb_evID, Delta_t_c_r, T_r_ratio, A_ratio]
    result_matrix = Matrix{Union{Int, Float64}}(undef, 0, 4)

    # Iterate over each group in interv_grouped
    for interv_subdf in interv_grouped
        glb_evID = interv_subdf[1, :glb_evID]  # Get glb_evID from the first row of the subgroup

        # Get the corresponding subgroup from gee_dict
        gee_subdf = get(gee_dict, glb_evID, nothing)
        if gee_subdf === nothing
            @warn "No matching glb_evID=$glb_evID in GEE_1p_norm_pars"
            continue
        end

        Delta_t_c_r_values = interv_subdf.Delta_t_c_r
        T_r_values = gee_subdf.T_r
        A_values = gee_subdf.A

        # Check that T_r and A have one more entry than Delta_t_c_r
        if length(T_r_values) != length(Delta_t_c_r_values) + 1 ||
           length(A_values) != length(Delta_t_c_r_values) + 1
            @warn "Mismatched lengths for glb_evID=$glb_evID: " *
                  "Delta_t_c_r=$(length(Delta_t_c_r_values)), " *
                  "T_r=$(length(T_r_values)), A=$(length(A_values))"
            continue
        end

        # Calculate ratios for consecutive T_r and A values
        for i in 1:length(Delta_t_c_r_values)
            T_r_ratio = T_r_values[i+1] / T_r_values[i]
            A_ratio = A_values[i+1] / A_values[i]

            # Append to result matrix: [glb_evID, Delta_t_c_r, T_r_ratio, A_ratio]
            result_matrix = vcat(result_matrix, [glb_evID Delta_t_c_r_values[i] T_r_ratio A_ratio])
        end
    end

    close(db)
    return result_matrix
end

function read_tcr_dom(db_path::String)
    db = SQLite.DB(db_path)

    stmt = SQLite.Stmt(db, """
        SELECT t_c_r 
        FROM GEE_1p_norm_pars 
        WHERE n = 1
    """)
    
    q_res = SQLite.DBInterface.execute(stmt)
    
    tcr_values = map(row -> Float64(row.t_c_r), q_res)
    
    return tcr_values
end

function extract_preceding_intervals(db_path::String)
    if !isfile(db_path)
        @warn "Database file not found: $db_path"
        return Float64[]
    end

    db = SQLite.DB(db_path)
    
    # Explicitly pull t_c (raw time) alongside t_c_r to verify
    query = """
    SELECT glb_evID, n, t_c, t_c_r 
    FROM GEE_1p_norm_pars
    WHERE t_c_r IS NOT NULL
    """
    
    df = DBInterface.execute(db, query) |> DataFrame
    close(db)

    if isempty(df)
        return Float64[]
    end

    preceding_intervals = Float64[]

    grouped = groupby(df, :glb_evID)

    for sub_df in grouped
        if nrow(sub_df) < 2
            continue
        end

        # Find the dominant peak (n = 1)
        idx_n1 = findfirst(==(1), sub_df.n)
        
        if isnothing(idx_n1)
            continue
        end

        # Sort the sub_df BY TIME (t_c or t_c_r) to establish physical temporal sequence
        sorted_sub = sort(sub_df, :t_c_r)

        # Find where n = 1 ended up in the time-sorted sequence
        pos_n1 = findfirst(==(1), sorted_sub.n)

        # If n=1 is NOT the first peak in chronological order, get the peak immediately before it!
        if pos_n1 > 1
            t_c_r_dom = sorted_sub.t_c_r[pos_n1]
            t_c_r_prev = sorted_sub.t_c_r[pos_n1 - 1] # Strictly the adjacent previous peak in time!

            dt_prec = t_c_r_dom - t_c_r_prev
            
            # Diagnostic check if value is absurdly large
            if dt_prec > 5.0
                @warn "Unusually large interval detected!" glb_evID=sorted_sub.glb_evID[1] dt_prec=dt_prec t_dom=t_c_r_dom t_prev=t_c_r_prev
            end

            push!(preceding_intervals, dt_prec)
        end
    end

    return preceding_intervals
end

#############################################################################################
# OFastResp_* database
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
# CleanData: combines CleanData_* databases from all cases
function read_clean_dbs(case_db_path::String)
    case_db = SQLite.DB(case_db_path)

    gee_data = DBInterface.execute(case_db, """
        SELECT A, T, Td, Te, tc, tcr, tce, Om_n, phi_n
        FROM GEE_clean
    """) |> DataFrame

    cwe_data = DBInterface.execute(case_db, """
        SELECT Om, phi_tld, DTev, N, max_A
        FROM CWE_clean
    """) |> DataFrame

    dt_data = DBInterface.execute(case_db, """
        SELECT Dtc, Dtcd, Dtce
        FROM Dt_clean
    """) |> DataFrame

    fmoor_data = DBInterface.execute(case_db, """
        SELECT Fi_norm
        FROM Fmoor_clean
    """) |> DataFrame

    close(case_db)

    return Matrix(gee_data), Matrix(cwe_data), Matrix(dt_data), fmoor_data.Fi_norm
end

function read_combined_clean_db(db_path::String)
    db = SQLite.DB(db_path)

    # Read GEE_clean table (9 columns)
    gee_df = DBInterface.execute(db, """
        SELECT A, T, Td, Te, tc, tcr, tce, Om_n, phi_n
        FROM GEE_clean
    """) |> DataFrame
    all_gee_data = Matrix(gee_df)  # Convert DataFrame to matrix

    # Read CWE_clean table (5 columns)
    cwe_df = DBInterface.execute(db, """
        SELECT Om, phi_tld, DTev, N, max_A
        FROM CWE_clean
    """) |> DataFrame
    all_cwe_data = Matrix(cwe_df)  # Convert DataFrame to matrix

    # Read Dt_clean table (3 columns)
    dt_df = DBInterface.execute(db, """
        SELECT Dtc, Dtcd, Dtce
        FROM Dt_clean
    """) |> DataFrame
    all_Dt_data = Matrix(dt_df)  # Convert DataFrame to matrix

    # Read Fmoor_clean table (1 column)
    fmoor_df = DBInterface.execute(db, "SELECT Fi_norm FROM Fmoor_clean") |> DataFrame
    all_Fmoor = fmoor_df.Fi_norm  # Extract vector directly

    close(db)

    return all_gee_data, all_cwe_data, all_Dt_data, all_Fmoor
end

#############################################################################################
# ERGEEsStats_* database
function read_distributions(db_path::String)
    db = SQLite.DB(db_path)

    # Read all data from the table
    df = DBInterface.execute(db, """
        SELECT variable, distribution, par1, par2, mean, var_sqrt, median, mode, skew, kurt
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

