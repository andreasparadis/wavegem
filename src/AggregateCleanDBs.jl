# AggregateCleanDBs.jl: pools the clean-data databases of the calibration cases
# (BatchCleanDatasets.jl) into one per pass, and draws the box plots per case and the scatter
# plots of the pooled datasets (grey: all rows, red: kept rows).
# Inputs:  library/SE/<case>/d<depth>m/0/<FOWT>/CleanDatasets/P<fgee>/CleanDsets_<case>.db
# Outputs: library/SE/TotStats/<FOWT>/AggregateCleanDBs/P<fgee>/
#            CleanDsets.db  (init_allclean_db; rebuilt from the per-case databases on every run)
#            figures/box_*.pdf, figures/sc_*.pdf
# The fits of the marginal distributions are in StatsERGEEs.jl.
using SQLite, DataFrames
using Plots, PGFPlotsX, LaTeXStrings, StatsPlots

include("WAVEGEM.jl");        import .WAVEGEM          # settings
include("CleanDatasets.jl");  import .CleanDatasets    # sample_table
include("func/SQLiteQueries.jl")

push!(PGFPlotsX.CUSTOM_PREAMBLE, "\\usepackage{amsmath}")
pgfplotsx()
default(titlefontsize = 11, guidefontsize = 11, tickfontsize = 11, legendfontsize = 10,
        legend_position = :topright, fontfamily = "serif")

#############################################################################################
# INPUT
cases = WAVEGEM.cases   # all calibration cases
fgees = (1, 2)          # Passes
fplot = true            # Draw and save the plots
fdisp = false           # Display them

rhead = ["Fi_norm"; "Om"; "phi_tld"; "DTev"; "N"; "max_A"; "A"; "T"; "Td"; "tc"; "tcd"; "Om_n"; "phi_n";
         "Dtc"; "Dtcd"; "u_NMSE"; "t_NMSE"; "t_CCR"; "t_CS"; "s_NMSE"; "s_CS"]

"""
    read_pooled(db_path, tab)

Every row of `tab` of a pooled clean-data database (kept and dropped), in key order, with
`kept` as `Bool`.
"""
function read_pooled(db_path, tab)
    n = tab ∈ ("GEE", "Dt") ? ", n" : ""
    df, _ = query_table(db_path, tab; order = "case_id, run_id, local_id$n")
    df.kept = df.kept .== 1
    return df
end

for fgee ∈ fgees
    out_dir = WAVEGEM.totstats_dir(WAVEGEM.stats_path, WAVEGEM.FOWT_mdl, "AggregateCleanDBs"; fgee)
    figs = WAVEGEM.fig_dir(out_dir)
    mkpath(out_dir)
    pooled = joinpath(out_dir, "CleanDsets.db")
    isfile(pooled) && rm(pooled)
    init_allclean_db(pooled)

    # Pool the cases
    labels = Dict{String, LaTeXString}()
    for c ∈ cases
        cs = WAVEGEM.case(c[1], c[2])
        f = WAVEGEM.clean_db_file(cs, WAVEGEM.FOWT_mdl, fgee)
        if !isfile(f)
            @warn "$(cs.case_id), pass $(fgee): $f not found (run BatchCleanDatasets.jl); left out"
            continue
        end
        pool_clean_db(f, pooled, cs.case_id)
        labels[cs.case_id] = L"H_s,T_p = (%$(c[1]),%$(c[2]))"
    end
    isempty(labels) && (@warn "Pass $(fgee): no case to pool"; continue)

    # Datasets: all rows, with case and kept flag
    T = Dict(t => read_pooled(pooled, t) for t ∈ ("CWE", "GEE", "Dt", "Fmoor", "recon", "event_flags"))
    cnd, _ = query_table(pooled, "conditioning")

    # Statistics of the kept rows of all cases
    K(t) = Matrix{Float64}(T[t][T[t].kept, collect(CLEAN_COLS[Symbol(t)])])
    S = CleanDatasets.sample_table
    samp = round.(1000 .* [S(K("Fmoor")); S(K("CWE")); S(K("GEE")); S(K("Dt")); S(K("recon"))]) ./ 1000
    add_samples(pooled, (rhead, samp))

    fl = T["event_flags"]
    println("Pass $(fgee): $(length(labels)) cases, events $(count(fl.kept))/$(nrow(fl)), ",
            "GEEs $(count(T["GEE"].kept))/$(nrow(T["GEE"])), intervals $(count(T["Dt"].kept))/$(nrow(T["Dt"])) kept -> $(pooled)")
    show(combine(groupby(fl, [:case_id, :reason]), nrow => :events), allrows = true); println()

    fplot || continue
    mkpath(figs)
    ##########################################################################################
    # PLOTS
    ## Box plots per case, of every row (as conditioned on: events and GEEs before dropping)
    box_vars = [("Fmoor", "Fi_norm", L"\overline{F}^i_{moor}", "box_Fair"),
                ("GEE", "A", L"\overline{A}", "box_A"), ("GEE", "T", L"\overline{T}", "box_T"),
                ("GEE", "Td", L"\overline{T}_d", "box_Tr"), ("GEE", "Om_n", L"\Omega_n", "box_Ωn"),
                ("GEE", "phi_n", L"\phi_n", "box_phin"), ("CWE", "Om", L"\Omega", "box_Ω"),
                ("CWE", "phi_tld", L"\tilde{\phi}", "box_betadot"),
                ("CWE", "DTev", L"\overline{\Delta T}_{ev}", "box_DTev"), ("CWE", "N", L"\overline{N}", "box_N"),
                ("Dt", "Dtc", L"\overline{\Delta t}^c", "box_Dtc"), ("Dt", "Dtcd", L"\overline{\Delta t}^c_d", "box_Dtcr"),
                ("recon", "NMSE_u", L"NMSE_u", "box_NMSE_u"), ("recon", "s_NMSE", L"NMSE_s", "box_NMSE_s"),
                ("recon", "t_CS", L"CS_t", "box_CS_t")]
    for (t, col, ylab, name) ∈ box_vars
        p = plot(ylabel = ylab)
        for g ∈ groupby(T[t], :case_id; sort = false)
            boxplot!(p, g[:, col], label = labels[g.case_id[1]], leg = :outerright)
        end
        fdisp && display(p)
        savefig(p, joinpath(figs, "$(name).pdf"))
    end

    ## Scatter plots of the main pairs (grey: all rows, red: kept rows)
    function sc(t, x, y, xl, yl)
        d = T[t]
        p = plot(d[:, x], d[:, y], xlab = xl, ylab = yl, legend = false, seriestype = :scatter, ms = 1, mc = :grey)
        plot!(p, d[d.kept, x], d[d.kept, y], seriestype = :scatter, ms = 2, mc = :transparent, markerstrokecolor = :red)
        return p
    end
    T["ev"] = innerjoin(T["CWE"], select(T["Fmoor"], Not(:kept)), on = [:case_id, :run_id, :local_id])
    scatters = [(sc("GEE", "Td", "A", L"\overline{T}_d", L"\overline{A}"), "sc_Td_A"),
                (sc("GEE", "tcd", "Td", L"\overline{t}^c_d", L"\overline{T}_d"), "sc_tcd_Td"),
                (sc("GEE", "tcd", "A", L"\overline{t}^c_d", L"\overline{A}"), "sc_tcd_A"),
                (sc("GEE", "A", "Om_n", L"\overline{A}", L"\Omega_n"), "sc_A_Omn"),
                (sc("CWE", "DTev", "N", L"\overline{\Delta T}_{ev}", L"\overline{N}"), "sc_DT_N"),
                (sc("CWE", "DTev", "Om", L"\overline{\Delta T}_{ev}", L"\Omega"), "sc_DT_Om"),
                (sc("ev", "max_A", "Fi_norm", L"max(\overline{A})", L"\overline{F}^i_{moor}"), "sc_maxA_Fimoor")]
    ## Event condition: peak tension of the reconstruction against that of the CWE
    if any(!ismissing, fl.F_rec)
        d = dropmissing(fl, :F_rec)
        p = plot(d.F_cwe, d.F_rec, xlab = L"F^{cwe}_{max}~[kN]", ylab = L"F^{rec}_{max}~[kN]", legend = false,
                 seriestype = :scatter, ms = 1, mc = :grey)
        plot!(p, d.F_cwe[d.kept], d.F_rec[d.kept], seriestype = :scatter, ms = 2, mc = :transparent, markerstrokecolor = :red)
        plot!(p, x -> x, extrema(d.F_cwe)..., lc = :black, ls = :dash)
        push!(scatters, (p, "sc_Fcwe_Frec"))
    end
    for (p, name) ∈ scatters
        fdisp && display(p)
        savefig(p, joinpath(figs, "$(name).pdf"))
    end
end
