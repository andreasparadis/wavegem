# SQLiteSchemas.jl
# Table schemas: init_*_db functions that create the tables of each database.
# Split verbatim from SQLiteQueries.jl. Expects `using SQLite, DataFrames` in the calling script.

#############################################################################################
# ReEvent_* database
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
        Esp REAL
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

