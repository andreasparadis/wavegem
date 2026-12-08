function init_reevent_db(db_path::String)
    # ReEvent.db schema
    db = SQLite.DB(db_path)

    # Table names
    tab_recon = "recon_stats"
    tab_recon_1p = "recon_stats_1p"
    tab_gee = "GEE_norm_pars"
    tab_gee_1p = "GEE_1p_norm_pars"
    tab_gee_2p = "GEE_2p_norm_pars"
    tab_ev = "event_pars"
    tab_maxfair = "MaxFair_99th"
    tab_intervals = "peak_intervals"
    tab_interv_1p = "peak_interv_1p"
    tab_interv_2p = "peak_interv_2p"

    # Create tables
    SQLite.DBInterface.execute(db, """
    CREATE TABLE IF NOT EXISTS $tab_recon (
        run_id INTEGER,
        evID INTEGER,
        glb_evID INTEGER PRIMARY KEY,
        u_NMSE REAL,
        t_NMSE REAL,
        t_CCR REAL,
        t_CS REAL,
        s_NMSE REAL,
        s_CCR REAL,
        s_CS REAL
    )
    """)

    # Create reconstruction stats table for 1st pass
    SQLite.DBInterface.execute(db, """
    CREATE TABLE IF NOT EXISTS $tab_recon_1p (
        run_id INTEGER,
        evID INTEGER,
        glb_evID INTEGER PRIMARY KEY,
        u_NMSE REAL,
        t_NMSE REAL,
        t_CCR REAL,
        t_CS REAL,
        s_NMSE REAL,
        s_CCR REAL,
        s_CS REAL
    )
    """)

    SQLite.DBInterface.execute(db, """
    CREATE TABLE IF NOT EXISTS $(tab_gee) (
        run_id INTEGER,
        evID INTEGER,
        glb_evID INTEGER,
        n INTEGER,
        t_c REAL,
        t_c_r REAL,
        t_c_e REAL,
        T REAL,
        T_r REAL,
        T_e REAL,
        A REAL,
        Om_n REAL,
        phi_n REAL,
        PRIMARY KEY (glb_evID, n)
    )
    """)

    SQLite.DBInterface.execute(db, """
    CREATE TABLE IF NOT EXISTS $(tab_gee_1p) (
        run_id INTEGER,
        evID INTEGER,
        glb_evID INTEGER,
        n INTEGER,
        t_c REAL,
        t_c_r REAL,
        t_c_e REAL,
        T REAL,
        T_r REAL,
        T_e REAL,
        A REAL,
        Om_n REAL,
        phi_n REAL,
        PRIMARY KEY (glb_evID, n)
    )
    """)

    SQLite.DBInterface.execute(db, """
    CREATE TABLE IF NOT EXISTS $(tab_gee_2p) (
        run_id INTEGER,
        evID INTEGER,
        glb_evID INTEGER,
        n INTEGER,
        t_c REAL,
        t_c_r REAL,
        t_c_e REAL,
        T REAL,
        T_r REAL,
        T_e REAL,
        A REAL,
        Om_n REAL,
        phi_n REAL,
        PRIMARY KEY (glb_evID, n)
    )
    """)

    SQLite.DBInterface.execute(db, """
    CREATE TABLE IF NOT EXISTS $tab_ev (
        run_id INTEGER,
        evID INTEGER,
        glb_evID INTEGER PRIMARY KEY,
        DelT_norm REAL,
        N_gee_norm REAL,
        N_gee_1p_norm REAL,
        Om REAL,
        phi_tld REAL,
        maxA REAL,
        Hs_norm REAL,
        Tp_norm REAL,
        T2m_norm REAL
    )
    """)

    SQLite.DBInterface.execute(db, """
    CREATE TABLE IF NOT EXISTS $tab_maxfair (
        run_id INTEGER,
        evID INTEGER,
        glb_evID INTEGER PRIMARY KEY,
        Hs_run REAL,
        Tp_run REAL,
        eps_ss REAL,
        t REAL,
        F REAL
    )
    """)

    # Create peak_intervals table
    SQLite.DBInterface.execute(db, """
    CREATE TABLE IF NOT EXISTS $tab_intervals (
        run_id INTEGER,
        evID INTEGER,
        glb_evID INTEGER,
        n INTEGER,
        Delta_t_c REAL,
        Delta_t_c_r REAL,
        Delta_t_c_e REAL,
        PRIMARY KEY (glb_evID, n)
    )
    """)

    # Create peak_intervals table for 1st pass
    SQLite.DBInterface.execute(db, """
    CREATE TABLE IF NOT EXISTS $tab_interv_1p (
        run_id INTEGER,
        evID INTEGER,
        glb_evID INTEGER,
        n INTEGER,
        Delta_t_c REAL,
        Delta_t_c_r REAL,
        Delta_t_c_e REAL,
        PRIMARY KEY (glb_evID, n)
    )
    """)

    # Create peak_intervals table for 2nd pass
    SQLite.DBInterface.execute(db, """
    CREATE TABLE IF NOT EXISTS $tab_interv_2p (
        run_id INTEGER,
        evID INTEGER,
        glb_evID INTEGER,
        n INTEGER,
        Delta_t_c REAL,
        Delta_t_c_r REAL,
        Delta_t_c_e REAL,
        PRIMARY KEY (glb_evID, n)
    )
    """)

    close(db)
end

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

    # Create "fairten_extremes" table
    SQLite.DBInterface.execute(db, """
    CREATE TABLE IF NOT EXISTS fairten_extremes (
        run_id INTEGER NOT NULL,
        cwe_id INTEGER NOT NULL,
        t REAL,
        F REAL,
        PRIMARY KEY (run_id, cwe_id)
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

    # Create "proc_stats" table
    SQLite.DBInterface.execute(db, """
    CREATE TABLE IF NOT EXISTS proc_stats (
        case_id TEXT PRIMARY KEY,
        Hs_50th REAL,
        Tp_50th REAL,
        eps_ss_50th REAL,
        F1p_50th REAL,
        TotNoEv INTEGER
    )
    """)

    # Create "peak_exp_dist" table
    SQLite.DBInterface.execute(db, """
    CREATE TABLE IF NOT EXISTS peak_exp_dist (
        case_id TEXT,
        run_id INTEGER,
        lambda REAL,
        median REAL,
        var REAL,
        F1p_norm REAL,
        RefVar REAL,
        PRIMARY KEY (case_id, run_id)
    )
    """)

    # Create "dhg_nln_resp" table
    SQLite.DBInterface.execute(db, """
    CREATE TABLE IF NOT EXISTS dhg_nln_resp (
        case_id TEXT,
        dhg_id INTEGER,
        Fi_nrm REAL,
        Hmax_nrm REAL,
        H13_nrm REAL,
        Tp_nrm REAL,
        ess_nrm REAL,
        E_nrm REAL,
        Smax_nrm REAL,
        Cs_nrm REAL,
        Fi_ref REAL,
        Hs_ref REAL,
        Tp_ref REAL,
        E_NW REAL,
        Smax_NW REAL,
        Cs_NW REAL,
        PRIMARY KEY (case_id, dhg_id)
    )
    """)

    # Create "dhg_lin_resp" table
    SQLite.DBInterface.execute(db, """
    CREATE TABLE IF NOT EXISTS dhg_lin_resp (
        case_id TEXT,
        dhg_id INTEGER,
        Fi_nrm REAL,
        Hmax_nrm REAL,
        H13_nrm REAL,
        Tp_nrm REAL,
        ess_nrm REAL,
        E_nrm REAL,
        Smax_nrm REAL,
        Cs_nrm REAL,
        Fi_ref REAL,
        Hs_ref REAL,
        Tp_ref REAL,
        E_NW REAL,
        Smax_NW REAL,
        Cs_NW REAL,
        PRIMARY KEY (case_id, dhg_id)
    )
    """)
end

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

function read_extremes(db_path::AbstractString, run::Integer, table::AbstractString)
    db = SQLite.DB(db_path)
    @show db.file
    run = Int64(run)
    try
        data = DBInterface.execute(db, """
            SELECT *
            FROM $table
            WHERE run_id = ?
            ORDER BY cwe_id
        """, (run,)) |> DataFrame

        return data
    finally
        SQLite.close(db)
    end
end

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
function init_cwes_db(db_path::String)
    db = SQLite.DB(db_path)

    # Create "time_histories" table
    SQLite.DBInterface.execute(db, """
    CREATE TABLE IF NOT EXISTS time_histories (
        run_id INTEGER NOT NULL,
        local_id INTEGER NOT NULL,
        time BLOB NOT NULL,
        nln BLOB NOT NULL,
        lin BLOB NOT NULL,
        minus_2nd BLOB NOT NULL,
        plus_2nd BLOB NOT NULL,
        third BLOB NOT NULL,
        PRIMARY KEY (run_id, local_id)
    )
    """)

    # Create "skipped" table
    SQLite.DBInterface.execute(db, """
    CREATE TABLE IF NOT EXISTS skipped (
        run_id INTEGER NOT NULL,
        local_id INTEGER NOT NULL,
        time BLOB NOT NULL,
        nln BLOB NOT NULL,
        lin BLOB NOT NULL,
        minus_2nd BLOB NOT NULL,
        plus_2nd BLOB NOT NULL,
        third BLOB NOT NULL,
        PRIMARY KEY (run_id, local_id)
    )
    """)

    # Create "params_nln" table: nonlinear elevation (one row per stored, non-skipped event)
    #   Hmax     : maximum zero down-crossing wave height [m]
    #   H13      : mean of the highest 1/3 of the event's wave heights [m]
    #   GF_siweh : SIWEH-based groupiness factor (Funke & Mansard) [-]
    #   E_siweh  : mean SIWEH energy, ≈ variance of η [m²]
    #   dT_ev    : exact event duration ΔTₑᵥ [s]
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
        PRIMARY KEY (run_id, local_id)
    )
    """)

    # Create "params_lin" table: same columns for the linear (1st order) elevation
    SQLite.DBInterface.execute(db, """
    CREATE TABLE IF NOT EXISTS params_lin (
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
        PRIMARY KEY (run_id, local_id)
    )
    """)

    close(db)

    return nothing
end

function add_cwe_params!(db::SQLite.DB,
    table::String,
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
        INSERT OR REPLACE INTO $table (run_id, local_id, Hmax, H13, GF_siweh, E_siweh, dT_ev, dt_crest,
                                       E_nrm, Smax_nrm, Hs_ref, Tp_ref, E_JS, Smax_JS,
                                       N_high, N_runs, j_max)
        VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
    """, (Int64(run_id), Int64(local_id), vals..., N_high, N_runs, j_max))

    return nothing
end

function lin_elev_stmt(db::SQLite.DB, table::String)
    # Prepared INSERT for a time-history table of CWEs_*.db ("time_histories" or "skipped").
    # The table name is interpolated into the SQL (placeholders cannot bind identifiers),
    # so only pass table names defined in the code.
    return SQLite.Stmt(db, """
        INSERT OR REPLACE INTO $(table) (run_id, local_id, time, nln, lin, minus_2nd, plus_2nd, third)
        VALUES (?, ?, ?, ?, ?, ?, ?, ?)
    """)
end

function add_lin_elev!(stmt::SQLite.Stmt,
    run_id::Integer, 
    local_id::Integer, 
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

    t_blob = Vector{UInt8}(reinterpret(UInt8, collect(Float64, t_vec)))
    nln_blob = Vector{UInt8}(reinterpret(UInt8, collect(Float64, nln)))
    lin_blob = Vector{UInt8}(reinterpret(UInt8, collect(Float64, lin)))
    minus_2nd_blob = Vector{UInt8}(reinterpret(UInt8, collect(Float64, minus_2nd)))
    plus_2nd_blob = Vector{UInt8}(reinterpret(UInt8, collect(Float64, plus_2nd)))
    third_blob = Vector{UInt8}(reinterpret(UInt8, collect(Float64, third)))

    DBInterface.execute(stmt, (Int64(run_id), Int64(local_id), t_blob, nln_blob, lin_blob, minus_2nd_blob, plus_2nd_blob, third_blob))
    return nothing
end

function read_lin_elev(stmt::SQLite.Stmt, run_id::Integer, local_id::Integer)
    df = DBInterface.execute(stmt, (Int64(run_id), Int64(local_id))) |> DataFrame
    isempty(df) && throw(KeyError((run_id, local_id)))

    t = copy(reinterpret(Float64, df.time[1]))
    elev = copy(reinterpret(Float64, df.elev[1]))
    return t, elev
end

#############################################################################################
# CleanData_* database
function init_clean_db(db_path::String)
    db = SQLite.DB(db_path)

    # Create "samples" table
    SQLite.DBInterface.execute(db, """
    CREATE TABLE IF NOT EXISTS samples (
        variable TEXT PRIMARY KEY,
        mean REAL,
        std REAL,
        median REAL,
        IQR REAL,
        skew REAL,
        kurt REAL
    )
    """)

    SQLite.DBInterface.execute(db, """
    CREATE TABLE IF NOT EXISTS GEE_clean (
        glb_n INTEGER PRIMARY KEY,
        A REAL,
        T REAL,
        Td REAL,
        Te REAL,
        tc REAL,
        tcr REAL,
        tce REAL,
        Om_n REAL,
        phi_n REAL
    )
    """)

    SQLite.DBInterface.execute(db, """
    CREATE TABLE IF NOT EXISTS CWE_clean (
        glb_evID INTEGER PRIMARY KEY,
        Om REAL,
        phi_tld REAL,
        DTev REAL,
        N REAL,
        max_A REAL
    )
    """)

    SQLite.DBInterface.execute(db, """
    CREATE TABLE IF NOT EXISTS Dt_clean (
        glb_evID INTEGER,
        id INTEGER,
        Dtc REAL,
        Dtcd REAL,
        Dtce REAL,
        PRIMARY KEY (glb_evID, id)
    )
    """)

    SQLite.DBInterface.execute(db, """
    CREATE TABLE IF NOT EXISTS Fmoor_clean (
        glb_evID INTEGER PRIMARY KEY,
        Fi_norm REAL
    )
    """)

    close(db)
end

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
function init_allclean_db(db_path::String)
    db = SQLite.DB(db_path)

    # Create "samples" table
    SQLite.DBInterface.execute(db, """
    CREATE TABLE IF NOT EXISTS samples (
        variable TEXT PRIMARY KEY,
        mean REAL,
        std REAL,
        median REAL,
        IQR REAL,
        skew REAL,
        kurt REAL
    )
    """)

    # GEE_clean (without glb_n)
    SQLite.DBInterface.execute(db, """
    CREATE TABLE IF NOT EXISTS GEE_clean (
        id INTEGER PRIMARY KEY AUTOINCREMENT,
        A REAL,
        T REAL,
        Td REAL,
        Te REAL,
        tc REAL,
        tcr REAL,
        tce REAL,
        Om_n REAL,
        phi_n REAL
    )
    """)

    # CWE_clean (without glb_evID)
    SQLite.DBInterface.execute(db, """
    CREATE TABLE IF NOT EXISTS CWE_clean (
        id INTEGER PRIMARY KEY AUTOINCREMENT,
        Om REAL,
        phi_tld REAL,
        DTev REAL,
        N REAL,
        max_A REAL
    )
    """)

    # Dt_clean (unchanged)
    SQLite.DBInterface.execute(db, """
    CREATE TABLE IF NOT EXISTS Dt_clean (
        id INTEGER PRIMARY KEY AUTOINCREMENT,
        Dtc REAL,
        Dtcd REAL,
        Dtce REAL
    )
    """)

    # Fmoor_clean (unchanged)
    SQLite.DBInterface.execute(db, """
    CREATE TABLE IF NOT EXISTS Fmoor_clean (
        id INTEGER PRIMARY KEY AUTOINCREMENT,
        Fi_norm REAL
    )
    """)

    close(db)
end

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
function init_ergees_stats_db(db_path::String)
    db = SQLite.DB(db_path)

    # Create "distributions" table
    SQLite.DBInterface.execute(db, """
    CREATE TABLE IF NOT EXISTS distributions (
        variable TEXT PRIMARY KEY,
        distribution TEXT,
        par1 REAL,
        par2 REAL,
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
        KS_stat REAL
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
# DHGs_post database
function init_dhgs_post_db(db_path::String)
    db = SQLite.DB(db_path)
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

    # Create "NewWave" table
    SQLite.DBInterface.execute(db, """
    CREATE TABLE IF NOT EXISTS NewWave (
        case_no INTEGER,    
        case_id TEXT,
        Hrem REAL,
        Nwaves INTEGER,
        Hmax_norm REAL,
        H13_norm REAL,
        Smax REAL,
        Fi_norm REAL,
        PRIMARY KEY (case_no, case_id)
    )
    """)
    
    close(db)
end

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