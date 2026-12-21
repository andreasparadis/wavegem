# DHGFunctions.jl
# The functions of DHGenerator.jl. DHGenerator, DHGen_IO and DHGFunctions are a self-contained
# group (decisions.md, 2026-12-11 and 2026-12-15): they include nothing from src/func or
# WAVEGEM.jl, so that the generator can be handed over with DHGModel.db and CalibrationData.db
# alone. Most of the functions below are therefore copies of src/func, grouped by their source
# file; test/test_dhg_copies.jl checks that each copy is the same code as its source (comments
# and docstrings aside). Fix a function in src/func and copy it here, never the other way round.
# Generator-only, at the top: `gee_pair_resolved`, `gee_place`, `joint_pdf_hmap` (a variant without the
# dependence statistics of stat_process.jl, which take n² steps on the 2¹⁶ samples of the sanity
# checks), and the writers of the DHG database (`DHG_<case>.db`).
#
# Needs in the including script: Statistics, StatsBase, Distributions, Random, FFTW, DSP,
# SpecialFunctions, SQLite, DataFrames, Plots, LaTeXStrings, and the globals `ρ` and `cb` (read by
# `spectral_parameters`, as in wave_theory.jl).

#############################################################################################
# Generator only

"""
    gee_pair_resolved(A₁, c₁, T₁, A₂, c₂, T₂; n = 4001)

Whether ERGEEs could tell two GEEs apart: their summed envelope A₁g₁ + A₂g₂,
g = exp(−((t − c)/T)²), has two maxima (methodology.md §5.15, idea 7b). Every stationary point of
the sum lies between the centres, where the derivative is positive at the left centre and negative
at the right one, so it has one or three zeros there: two maxima if three. Counted as the sign
changes of the derivative on `n` points between the centres. For equal widths the exact
condition is |ln(A₂/A₁)| < 2 ln x₋ + Δ√(Δ²/4 − 1), x₋ = Δ/2 − √(Δ²/4 − 1), Δ = √2·|c₂ − c₁|/T
(two normal densities; never for Δ ≤ 2, i.e. |c₂ − c₁| ≤ √2·T). Not required: that the two maxima
are MinPeakDist apart, as ERGEEs' peak detection also asks; it changed the generated parameters by
about 0.01 (§5.15).
"""
function gee_pair_resolved(A₁, c₁, T₁, A₂, c₂, T₂; n::Int = 4001)
    c₁ > c₂ && return gee_pair_resolved(A₂, c₂, T₂, A₁, c₁, T₁; n)
    c₁ == c₂ && return false
    nz, s₀ = 0, 0.0
    for t in range(c₁, c₂, length = n)
        ġ = -2A₁*(t - c₁)/T₁^2*exp(-((t - c₁)/T₁)^2) - 2A₂*(t - c₂)/T₂^2*exp(-((t - c₂)/T₂)^2)
        s = sign(ġ)
        s != 0 && s₀ != 0 && s != s₀ && (nz += 1)
        s != 0 && (s₀ = s)
    end
    return nz ≥ 3
end

"""
    gee_place(t̅ᶜᵣ_dom, Δtᶜᵣ_Fit, NoGEEs, draw; s_Fit = nothing, cap = 100, resolve = :all,
              tol = 1e-4, maxiter = 100)

The GEEs of a DHG, placed one at a time outward from the central one at `t̅ᶜᵣ_dom`: first
⌈(NoGEEs − 1)/2⌉ before it, then ⌊(NoGEEs − 1)/2⌋ after it (an even count puts the extra GEE
before the central one). `draw(t̅ᶜ, u)` gives the rest of a GEE at the centre t̅ᶜ from the
probabilities `u = (u_A, u_T)` (the generator: A̅ the quantile u_A of A̅ | t̅ᶜ_d, T̅_d the quantile
u_T of T̅_d | A̅, and their parameters) and returns a tuple whose first two entries are A̅ and
T̅_d; `u` uniform on (0, 1) makes it a random draw.

The interval of a new GEE from the GEE placed before it on its side (methodology.md §5.15):
- `s_Fit` a distribution (since 2026-12-17, the author's decision): Δt̅ᶜ_d = s·(T̅_d,placed +
  T̅_d,new), s from `s_Fit`. `u` and s are drawn once; the centre starts at a provisional interval
  from `Δtᶜᵣ_Fit` and is iterated, c = c_placed ± s·(T̅_d,placed + T̅_d(c)), T̅_d(c) from `draw(c, u)`
  with `u` held, until it moves less than `tol` (T₀ₚ units; a fixed point: the same s and
  quantiles, only the centre adjusting); the GEE is that of the last `draw`, so its interval is
  exactly s·(T̅_d,placed + T̅_d,new). Not converged in `maxiter` steps: a failed attempt;
- `s_Fit = nothing`: Δt̅ᶜ_d from `Δtᶜᵣ_Fit` (the marginal of the intervals, before 2026-12-17).
Each new GEE is drawn whole again (new `u`, s, provisional interval) until it is resolved against
the GEE placed before it (`gee_pair_resolved`; §5.15, idea 7b), at most `cap` attempts. `resolve`
chooses the GEEs tested: `:all`, every one (every adjacent pair resolved; the author's decision of
2026-12-17), or `:central`, only the first on each side, so the central GEE is resolved from both
neighbours and the outer GEEs are placed without the test (the variant *central + both
neighbours* of §5.15). Returns `(t̅ᶜᵣ, Δtᶜᵣ, P, nredraw, ok)`: the sorted centres, their intervals,
the tuples of `draw` in the same order, the failed attempts (unresolved or not converged), and
`false` if a GEE reached the cap (the DHG is then to be rejected). Replaced `tcr_cond_samp`
(2026-12-17), which drew all the centres first, so that nothing tied the widths to the spacing.
"""
function gee_place(t̅ᶜᵣ_dom, Δtᶜᵣ_Fit, NoGEEs, draw; s_Fit = nothing, cap::Int = 100, resolve::Symbol = :all,
                   tol::Real = 1e-4, maxiter::Int = 100)
    NoGEEs ≥ 1 || throw(ArgumentError("NoGEEs = $NoGEEs: at least 1"))
    resolve ∈ (:all, :central) || throw(ArgumentError("resolve = :$resolve: :all or :central"))
    c = [float(t̅ᶜᵣ_dom)]
    P = [draw(c[1], (rand(), rand()))]
    nredraw, ok = 0, true
    Nₗ = cld(NoGEEs - 1, 2)
    for (side, nside) in ((-1, Nₗ), (1, NoGEEs - 1 - Nₗ))
        cₚ, Pₚ = c[1], P[1]          # the GEE placed before, on this side
        for k in 1:nside
            test = resolve === :all || k == 1   # :central tests only the central GEE's neighbour
            cₙ, Pₙ = cₚ, Pₚ
            resolved = false
            for _ in 1:cap
                u = (rand(), rand())
                cₙ = cₚ + side*rand(Δtᶜᵣ_Fit)
                Pₙ = draw(cₙ, u)
                converged = true
                if !isnothing(s_Fit)
                    s = rand(s_Fit)
                    converged = false
                    for _ in 1:maxiter
                        c⁺ = cₚ + side*s*(Pₚ[2] + Pₙ[2])
                        Δc, cₙ = abs(c⁺ - cₙ), c⁺
                        Δc < tol && (converged = true; break)
                        Pₙ = draw(cₙ, u)
                    end
                end
                resolved = converged && (!test || gee_pair_resolved(Pₚ[1], cₚ, Pₚ[2], Pₙ[1], cₙ, Pₙ[2]))
                resolved && break
                nredraw += 1
            end
            ok &= resolved
            push!(c, cₙ);  push!(P, Pₙ)
            cₚ, Pₚ = cₙ, Pₙ
        end
    end
    i = sortperm(c)
    return c[i], diff(c[i]), P[i], nredraw, ok
end

function joint_pdf_hmap(x₁, x₂, fbin; lims = nothing)
    # fbin: Bin flag = 0: sqrt, [1:∞]: Freedman-Diaconis rule
    # lims: nothing (the edges span the samples) or ((x₁ˡᵇ, x₁ᵘᵇ), (x₂ˡᵇ, x₂ᵘᵇ)): the edges span
    #   these limits and the pairs outside them are dropped (as joint_pdf_hmap of stat_process.jl)
    if !isnothing(lims)
        (x₁ˡᵇ, x₁ᵘᵇ), (x₂ˡᵇ, x₂ᵘᵇ) = lims
        inl = (x₁ˡᵇ .<= x₁ .<= x₁ᵘᵇ) .& (x₂ˡᵇ .<= x₂ .<= x₂ᵘᵇ)
        x₁, x₂ = x₁[inl], x₂[inl]
    else
        x₁ᵘᵇ = maximum(x₁)
        x₁ˡᵇ = minimum(x₁)
        x₂ᵘᵇ = maximum(x₂)
        x₂ˡᵇ = minimum(x₂)
    end
    n₁ = length(x₁)
    n₂ = length(x₂)

    if fbin == 0
        # Number of bins
        N₁ = Int(floor(sqrt(n₁))+1)
        N₂ = Int(floor(sqrt(n₂))+1)
    else 
        temp_sort = sort(x₁)
        if mod(n₁,2) == 0
            Q1 = median(temp_sort[1:Int(n₁/2)])
            Q3 = median(temp_sort[Int(n₁/2+1):end])
            IQR = Q3.-Q1
        else
            Q1 = median(temp_sort[1:Int((n₁-1)/2)])
            Q3 = median(temp_sort[Int((n₁+3)/2):end])
            IQR = Q3.-Q1
        end
        wᵇ = 2*IQR*n₁^(-1/3)
        N₁ = Int(floor((x₁ᵘᵇ-x₁ˡᵇ)/wᵇ)) + 1  

        temp_sort = sort(x₂)
        if mod(n₂,2) == 0
            Q1 = median(temp_sort[1:Int(n₂/2)])
            Q3 = median(temp_sort[Int(n₂/2+1):end])
            IQR = Q3.-Q1
        else
            Q1 = median(temp_sort[1:Int((n₂-1)/2)])
            Q3 = median(temp_sort[Int((n₂+3)/2):end])
            IQR = Q3.-Q1
        end
        wᵇ = 2*IQR*n₂^(-1/3)
        N₂ = Int(floor((x₂ᵘᵇ-x₂ˡᵇ)/wᵇ)) + 1 
    end

    x₁ᵇ = range(x₁ˡᵇ, x₁ᵘᵇ, length=N₁)
    x₂ᵇ = range(x₂ˡᵇ, x₂ᵘᵇ, length=N₂)

    hist = fit(Histogram, (x₁, x₂), (x₁ᵇ,x₂ᵇ), closed=:right)
    e₁ = hist.edges[1]
    e₂ = hist.edges[2]
    Wᴴ = hist.weights
    probabs = (Wᴴ / sum(Wᴴ))'
    hmap_x1x2 = contourf(e₁[1:end-1],e₂[1:end-1], probabs*100, 
                    color=:plasma, colorbar_title="P[%]",lw=0, grid=:none, xlim=(e₁[1], e₁[end-1]), ylim=(e₂[1], e₂[end-1]))

    return hmap_x1x2, probabs, e₁, e₂, Wᴴ
end

# Function to initialize an SQLite database and table for HyperGroups if they don't exist
function initialize_database(db::SQLite.DB)
    # Create the time_histories table if it doesn't exist
    SQLite.execute(db, """
    CREATE TABLE IF NOT EXISTS time_histories (
        run_id INTEGER NOT NULL,
        time REAL NOT NULL,
        amp REAL NOT NULL,
        PRIMARY KEY (run_id, time)
    )
    """)

    # Create the gees table if it doesn't exist
    SQLite.execute(db, """
    CREATE TABLE IF NOT EXISTS gees (
        run_id INTEGER NOT NULL,
        n INTEGER,
        tcr REAL,
        Tr REAL,
        A REAL,
        Omn REAL,
        phin REAL,
        PRIMARY KEY (run_id,n)
    )
    """)

    # Create the stats table if it doesn't exist
    SQLite.execute(db, """
    CREATE TABLE IF NOT EXISTS stats (
        run_id INTEGER PRIMARY KEY,
        H̅ₛᴳ REAL,
        T̅ₚᴳ REAL,
        ϵ̅ₛₛᴳ REAL,
        E̅ᴳ REAL,
        S̅ᴳ REAL
    )
    """)
end

# Function to add a new time history as rows
function add_time_history(db::SQLite.DB, t::Vector{Float64}, ηᴳ::Vector{Float64}, run_name::Int)
    # Prepare the statement ONCE outside the loop
    stmt = SQLite.Stmt(db, """
        INSERT INTO time_histories (
        run_id, time, amp
        ) 
        VALUES (?, ?, ?)
    """)
    
    # Wrap the loop in a transaction to batch write directly to memory before dumping to disk
    SQLite.transaction(db) do
        for i ∈ eachindex(ηᴳ)
            SQLite.execute(stmt, [run_name, t[i], ηᴳ[i]])
        end
    end
end

function add_gee_pars(db::SQLite.DB, run_name::Int, data::Matrix{Float64})
    # Check dimensions
    N = size(data, 1)
    
    stmt = SQLite.Stmt(db, """
        INSERT OR REPLACE INTO gees (
            run_id, n, tcr, Tr, A, Omn, phin
        ) 
        VALUES (?, ?, ?, ?, ?, ?, ?)
    """)

    SQLite.transaction(db) do
        for i ∈ 1:N
            # Indexing directly avoids matrix slice allocations (`data[i, :]`)
            SQLite.execute(stmt, [run_name, i, data[i,1], data[i,2], data[i,3], data[i,4], data[i,5]])
        end
    end
end

"""
    write_stats(db, t, JP)

After the last DHG: the normalised parameters of every DHG in `db` (`spectral_parameters`,
normalised by the equivalent JONSWAP `JP = (Hₛᴿ, Tₚᴿ, γ, Tᶜᵘᵗ, Tₑ, d, g)`, as the responses of
`PostOFastCalibration`) into the table `stats` (`H̅ₛᴳ` = H₁/₃/Hₛᴿ, `T̅ₚᴳ`, `ϵ̅ₛₛᴳ`, `E̅ᴳ` = H₁/₃²/Hₛᴿ²,
`S̅ᴳ` = Sₘₐₓ/(κₚHₛᴿ/2); until 2026-12-15 E̅ and S̅ were relative to a NewWave), and the mean
elevation of the DHGs. Returns a figure of the mean elevation and of the mean amplitude spectrum
of the DHGs against the JONSWAP, and the mean elevation.
"""
function write_stats(db::SQLite.DB, t::Vector{Float64}, JP::Tuple)
    # 1. Get the total run count efficiently using the clean integer column
    result = SQLite.DBInterface.execute(db, "SELECT COUNT(DISTINCT run_id) FROM time_histories") |> first |> first
    N = Int(result)

    # Pre-allocate containers for speed
    all_Mᴳ = Vector{Vector{Float64}}(undef, N)
    all_ηᴳ = Vector{Vector{Float64}}(undef, N)
    fᴳ = Float64[]

    # Prepare database statements ONCE using raw integers.
    # Because (run_id, time) is the PRIMARY KEY, SQLite scans this query instantly!
    select_stmt = SQLite.Stmt(db, "SELECT amp FROM time_histories WHERE run_id = ? ORDER BY time")
    insert_stmt = SQLite.Stmt(db, "INSERT OR IGNORE INTO stats (run_id, H̅ₛᴳ, T̅ₚᴳ, ϵ̅ₛₛᴳ, E̅ᴳ, S̅ᴳ) VALUES (?, ?, ?, ?, ?, ?)")

    # Execute all operations inside a single, fast RAM transaction
    SQLite.transaction(db) do
        for run_id in 1:N
            # Stream the data straight from the database into a flat Float64 array 
            q_res = SQLite.DBInterface.execute(select_stmt, [run_id])
            ηᴳ = map(row -> Float64(row.amp), q_res)
            # Store elevation profile for this run
            all_ηᴳ[run_id] = ηᴳ

            # Perform spectral analysis calculations
            spec = spectral_analysis(ηᴳ, t; window=:none)
            current_fᴳ = spec.freq
            Mᴳ = spec.asp
            norm_quants, _ = spectral_parameters(ηᴳ, t, JP)
            H̅₁₃, T̅ₚ, ϵ̅¹³ₛₛ, E̅, S̅, _, _ = norm_quants

            if isempty(fᴳ)
                fᴳ = current_fᴳ
            end

            # Batch write results to the DB
            SQLite.execute(insert_stmt, [run_id, H̅₁₃, T̅ₚ, ϵ̅¹³ₛₛ, E̅, S̅])

            # Store the individual spectra vector smoothly
            all_Mᴳ[run_id] = Mᴳ
        end
    end

    # Element-wise averaging across all runs
    M_matrix = hcat(all_Mᴳ...)       # Dimension: (Length of individual Spectrum) x (N runs)
    M_mean = mean(M_matrix, dims=2)  # Calculates point-by-point average across columns
    M_mean_vec = vec(M_mean)         # Flattens back to a 1D Vector for plotting

    # Mean Surface Elevation
    η_matrix = hcat(all_ηᴳ...)       # Dimension: (length of time vector) x N
    η_mean_vec = vec(mean(η_matrix, dims=2))

    norm_quants, _, JS_out, _ = spectral_parameters(η_mean_vec, t, JP)

    # Equivalent JONSWAP on the frequency step of the DHGs (as in spectral_parameters)
    Hₛᴿ, Tₚᴿ, γ, Tᶜᵘᵗ, Tₑ, _, _ = JP
    df = fᴳ[2] - fᴳ[1]
    Nₛⱼ = Int(floor(1/df * (1/Tᶜᵘᵗ - 1/Tₑ))+1)
    fⱼ, Sⱼ = spectrum(Hₛᴿ, Tₚᴿ, γ, Tᶜᵘᵗ, Tₑ, Nₛⱼ)
    aⱼ = sqrt.(2*Sⱼ.*df)
    fₚ = 1/Tₚᴿ

    plt_spec = plot(title="Spectral comparison - Hs=$(Hₛᴿ), Tp=$(Tₚᴿ)", xlab=L"q=f/f_p", ylab=L"A(f)~[m]", xlim=(0,5),
                    palette=[cb[11]; cb[8]; cb[4]], legend=:topright)
    # Plot the reference spectrum
    JS_lab = latexstring(
            "\\mathrm{JONSWAP}:~H_s=~", round(Hₛᴿ, digits=3),
            " , \\gamma=", round(γ, digits=3),
            " , E=", round(JS_out[4], digits=3)
        )
    plot!(plt_spec, fⱼ./fₚ, aⱼ, lab=JS_lab, lw=3)
    DHG_lab = latexstring(
            "\\mathrm{Mean~DHG}:~\\overline{H}_{1/3}=~", round(norm_quants[1], digits=3),
            " , \\overline{E}=", round(norm_quants[4], digits=3),
            " , \\overline{S}_{max}=", round(norm_quants[5], digits=3)
        )
    plot!(plt_spec, fᴳ./fₚ, M_mean_vec, lab=DHG_lab, lw=3)
    # Plot mean surface elevation time series (separate plot)
    plt_eta = plot(t, η_mean_vec, 
        title = "Mean surface elevation",
        label=L"\mathrm{mean}~ \eta (t)", 
        xlabel=L"t", 
        ylabel=L"\eta", 
        lw=2, 
        palette=[cb[1]]
    )

    plt_DHG = plot(plt_eta, plt_spec, layout = @layout[a;b])

    return plt_DHG, η_mean_vec
end

#############################################################################################
# Copies of src/func (test/test_dhg_copies.jl checks them against their sources)

# ---- from func/wave_theory.jl ----

function dispersion(T, d)
    # Linear dispersion relation ω² = g k tanh(k d), solved for k with Newton's method.
    # Returns the wavelength λ, the history of λ over the iterations, the final relative
    # change ϵ and the number of iterations i (same outputs as the earlier fixed-point version).
    # Newton converges monotonically from Eckart's initial guess for any T and d.
    g = 9.81
    ω = 2π / T

    # Infinite period (ω = 0): infinitely long wave
    if ω == 0
        return Inf, [Inf], 0.0, 0
    end

    # Eckart's approximation as initial guess
    k = ω^2 / g / sqrt(tanh(ω^2 * d / g))
    λ = [2π / k]

    ϵ = 1.0
    i = 0
    max_iter = 50
    while ϵ > 1e-12 && i < max_iter
        i += 1
        th = tanh(k * d)
        F = g * k * th - ω^2
        dF = g * th + g * k * d * (1 - th^2)
        k_next = k - F / dF
        ϵ = abs(k_next - k) / k
        k = k_next
        push!(λ, 2π / k)
    end

    return λ[end], λ, ϵ, i
end

function max_wave_height(η, t)
    # Max wave height from a surface-elevation time history.
    # A wave is the segment between two consecutive zero down-crossings.
    # With fewer than two down-crossings there is no complete wave: the whole record
    # is treated as one wave and the flag `fallback` is returned as true.
    if isempty(η)
        throw(ArgumentError("η is empty"))
    end

    # Down-crossings: η goes from > 0 to ≤ 0 (also catches samples exactly at zero)
    iᵈ = findall((η[1:end-1] .> 0) .& (η[2:end] .<= 0))

    # Start (a) and end (b) index of each wave window
    if length(iᵈ) ≥ 2
        fallback = false
        a = iᵈ[1:end-1]
        b = iᵈ[2:end]
    else
        fallback = true
        a = [firstindex(η)]
        b = [lastindex(η)]
    end

    nw = length(a)
    H  = zeros(Float64, nw)
    tᴴ = zeros(Float64, nw)
    i⁻ = zeros(Int, nw)
    i⁺ = zeros(Int, nw)

    for m in 1:nw
        ηmin, jmin = findmin(η[a[m]:b[m]])
        ηmax, jmax = findmax(η[a[m]:b[m]])
        H[m]  = ηmax - ηmin
        i⁻[m] = a[m] + jmin - 1     # global index of trough
        i⁺[m] = a[m] + jmax - 1     # global index of crest
        tᴴ[m] = t[i⁺[m]]
    end

    Hₘₐₓ, k = findmax(H)
    return H, tᴴ, Hₘₐₓ, t[i⁻[k]], t[i⁺[k]], η[i⁻[k]], η[i⁺[k]], i⁻[k], i⁺[k], iᵈ, fallback
end

function Hs13(η; threshold_factor=0.05)
    # Calculates the significant wave height of a sea-state based 
    # on the average of the top 1/3 of wave heights, filtered for ripples.
    
    # 1. Find Down-crossings (positive to negative)
    signs = sign.(η)
    iᵈ = findall(diff(signs) .== -2) 
    
    M = length(iᵈ)
    if M < 2
        error("Not enough down-crossings found to compute sea-state statistics.")
    end
    
    # 2. Allocate and extract ALL individual wave heights
    # A wave event is defined from down-crossing m to down-crossing m+1
    H_all = zeros(Float64, M - 1)
    
    for m ∈ 1:M-1
        slice = η[iᵈ[m]:iᵈ[m+1]]
        if !isempty(slice)
            H_all[m] = maximum(slice) - minimum(slice)
        end
    end
    
    # 3. Filter out non-physical high-frequency ripples using local variance (4*std)
    H_sigma = 4.0 * std(η)
    wave_threshold = threshold_factor * H_sigma
    H_filtered = filter(h -> h > wave_threshold, H_all)
    
    if isempty(H_filtered)
        error("All waves were filtered out. Check your threshold_factor or signal variance.")
    end

    # 4. Calculate H_1/3 Significant Wave Height
    # Sort wave heights in descending order (highest first)
    sort!(H_filtered, rev=true)
    
    # Find the index marking the top 1/3 of waves
    num_waves = length(H_filtered)
    top_third_idx = round(Int, num_waves / 3)
    
    # Prevent edge case bounds errors
    top_third_idx = max(1, top_third_idx) 
    
    # Average the highest 1/3
    H_13 = mean(H_filtered[1:top_third_idx])
    
    return H_13, H_filtered
end

function spectral_parameters(η::Vector{Float64}, t::Vector{Float64}, JP::Tuple; η¹::Vector{Float64} = η)
    # Same quantities as spec_pars_NW_norm, normalised with an equivalent JONSWAP spectrum
    #   η¹ : 1st order component of η, whose instantaneous frequency sets κₘₐₓ
    #        (default η itself, i.e. when η is already the 1st order elevation)
    Hₛᴿ, Tₚᴿ, γ, Tᶜᵘᵗ, Tₑ, d, g = JP

    # Spectral analysis
    spec = spectral_analysis(η, t; window=:none)

    m₀ = spec.Pav      # Total variance
    # Hₛ = 4 * std(η)  # Significant wave height
    Hₛ = 4 * sqrt(m₀)  # Significant wave height (spectral)
    Tₚ = 1 / spec.fp   # Peak wave period
    Cₛ = spec.centroid # spectral centroid
    fₚ = 1 / Tₚᴿ

    # Significant wave height (1/3 definition)
    H₁₃, _ = Hs13(η; threshold_factor=0.05)

    # Energy-weighted wavenumber
    Nₛ = length(spec.freq)
    κⱼ = zeros(Float64,Nₛ)
    for j ∈ 2:Nₛ
        λⱼ,_ = dispersion(1/spec.freq[j],d)
        κⱼ[j] = 2π/λⱼ
    end
    κ̅ = sum((spec.asp).^2 .* κⱼ) / sum((spec.asp).^2)
    Pₛₚ = 1/2*ρ*g*sum(spec.vsd*spec.df)

    # Maximum local envelope steepness
    ## Hilbert transform and envelope of surface elevation
    ## Envelope maximum from η; wavenumber from the 1st order instantaneous frequency there
    ## (bound harmonics distort the local phase of η at steep crests and inflate its ωᴴ)
    u, _, _, _ = inst_freq_extra(η,t)
    uₘₐₓ, iᵤₘ = findmax(u)
    _, _, ωᴴ¹, _ = inst_freq_extra(η¹,t)
    ωᴴₘₐₓ = ωᴴ¹[iᵤₘ]
    λₘₐₓ,_ = dispersion(2π/ωᴴₘₐₓ,d)
    κₘₐₓ = 2π/λₘₐₓ   # wavenumber
    Sₘₐₓ = κₘₐₓ*uₘₐₓ

    # Equivalent JONSWAP spectrum
    Nₛⱼ = Int(floor(1/spec.df * (1/Tᶜᵘᵗ - 1/Tₑ))+1)
    fⱼ,Sⱼ = spectrum(Hₛᴿ,Tₚᴿ,γ,Tᶜᵘᵗ,Tₑ,Nₛⱼ)
    aⱼ = sqrt.(2*Sⱼ.*spec.df)

    # JONSWAP reference quantities
    Eᴶ = Hₛᴿ^2 / 16                        # energy (H₁₃ definition ↔ Hₛᴿ)
    Cₛᴶ = sum(aⱼ .* fⱼ) / sum(aⱼ)          # spectral centroid (same definition as spectral_analysis)
    Pᴶₛₚ = 1/2*ρ*g*sum(Sⱼ*spec.df)

    ## Energy-weighted wavenumber
    κᴶ = zeros(Float64,Nₛⱼ)
    for j ∈ 1:Nₛⱼ
        λⱼ,_ = dispersion(1/fⱼ[j],d)
        κᴶ[j] = 2π/λⱼ
    end
    κ̅ᴶ = sum(aⱼ.^2 .* κᴶ) / sum(aⱼ.^2)

    ## Characteristic sea-state steepness κₚ·Hₛᴿ/2 (reference for Sₘₐₓ)
    λₚ,_ = dispersion(Tₚᴿ,d)
    κₚ = 2π/λₚ
    Sᴶ = κₚ*Hₛᴿ/2

    # Normalized quantities
    H̅₁₃ = H₁₃ / Hₛᴿ
    T̅ₚ = Tₚ / Tₚᴿ
    ϵₛₛ = H₁₃ / Tₚ^2 * 2π / g
    ϵₛₛⱼ = Hₛᴿ / Tₚᴿ^2 * 2π / g
    ϵ̅ₛₛ = ϵₛₛ/ϵₛₛⱼ

    # Normalized energy and steepness
    E = H₁₃^2 / 16
    E̅ = E / Eᴶ
    S̅ = Sₘₐₓ / Sᴶ
    C̅ₛ = Cₛ/Cₛᴶ
    P̅ = Pₛₚ / Pᴶₛₚ

    # Initialize the plot
    plt_HGS = plot(title="Spectral comparison - Hs=$Hₛᴿ, Tp=$Tₚᴿ", xlab=L"q=f/f_p", ylab=L"A(f)~[m]", xlim=(0,Tₚᴿ/Tᶜᵘᵗ),
                    palette=[cb[11]; cb[8]; cb[4]], legend=:topright)
    # Plot the reference spectrum
    plot!(plt_HGS, fⱼ./fₚ, aⱼ, lab="JONSWAP", lw=3)
    plot!(plt_HGS, spec.freq./fₚ, spec.asp, lab="DHG", lw=3)

    norm_out = (H̅₁₃, T̅ₚ, ϵ̅ₛₛ, E̅, S̅, C̅ₛ, P̅)
    abs_out = (H₁₃, Tₚ, ϵₛₛ, E, Sₘₐₓ, Cₛ, Pₛₚ, κ̅)
    JS_out = (Hₛᴿ, Tₚᴿ, ϵₛₛⱼ, Eᴶ, Sᴶ, Cₛᴶ, Pᴶₛₚ, κ̅ᴶ)

    # Return the computed statistics
    return norm_out, abs_out, JS_out, plt_HGS
end


# ---- from func/jonswap.jl ----

"""
    spectrum(Hₛ, Tₚ, γ, Tᵢ, Tₑ, N)

JONSWAP variance spectrum (DNV-RP-C205 form, parameterised by Hₛ and Tₚ) on `N` equally
spaced frequencies from 1/`Tₑ` to 1/`Tᵢ` [Hz].

The spectrum is rescaled so that its discrete variance on this grid is exactly m₀ = Hₛ²/16,
which compensates for the energy cut off outside [1/Tₑ, 1/Tᵢ]. `jonswap_grid`
applies the same scaling on a given grid.

# Arguments
- `Hₛ`, `Tₚ`, `γ`: significant wave height [m], peak period [s], peak enhancement factor.
- `Tᵢ`: shortest period [s], i.e. the cut-off. A value ≤ 0 is replaced by 0.4 s, with a warning.
- `Tₑ`: longest period [s], i.e. the return period of the record.
- `N`: number of frequencies.

Returns `f, S`: frequencies [Hz] and spectral density [m²/Hz].
"""
function spectrum(Hₛ,Tₚ,γ,Tᵢ,Tₑ,N)
    g::Float64 = 9.81
    S = zeros(Float64,N)

    if Tᵢ<=0
        print("\n -------------------- \n
            WARNING: The lowest wave period must be larger than 0.\n
            The value of Tᵢ was changed to Tᵢ=0.4 s \n")
        Tᵢ = Float64(Tᵢ)
        Tᵢ = 0.4
    end

    fₑ = 1/Tₑ;    ωᵢ = 2π/Tₑ
    fᵢ = 1/Tᵢ;    ωₑ = 2π/Tᵢ
    f = collect(range(fₑ,fᵢ,N))
    ω = 2π*f

    ωₚ = 2π/Tₚ # Peak circular frequency
    fₚ = 1/Tₚ # Peak frequency
    υₚ = g/ωₚ # wave celerity at deep water

    # Phillips parameter α for arbitrary γ (DNV-RP-C205 / Goda / Yamaguchi fit)
    α = 0.0624 / (0.230 + 0.0336 * γ - 0.185 / (1.9 + γ)) * (fₚ^4) * (Hₛ / 4)^2 / (g^2 / (2π)^4)
    # α = ((Hₛ*ωₚ^2)/(2.227g))^2 # Only for γ=3.3

    # DNV-RP-C205 direct spectrum coefficient (Yamaguchi fit)
    # This completely replaces α and safely normalizes for any γ
    C_J = 0.0624 / (0.230 + 0.0336 * γ - 0.185 / (1.9 + γ))

    x̃ = (ωₚ/22)^-3
    U₁₉ = υₚ/1.14
    U₁₀ = U₁₉/1.026
    x = x̃*U₁₀^2/g

    m₀ = Hₛ^2/16 # m₀ = 0.31*α*g^2 / ωₚ^4
    m₋₁ = 5.655*ωₚ^-1 * m₀
    m₁ = 0.191*ωₚ * m₀
    m₂ = 0.043*ωₚ^2 * m₀
    m₃ = 0.013*ωₚ^3 * m₀

    T1 = 2π*m₀/m₁
    Tz = 2π*sqrt(m₀/m₂)

    # Compute continuous JONSWAP spectrum
    for i in 1:N
        σ = (f[i] <= fₚ) ? 0.07 : 0.09
        r = exp(-0.5 * ((f[i] - fₚ) / (σ * fₚ))^2)
        
        # Standard DNV formulation parameterized directly by Hs and Tp
        S[i] = C_J * Hₛ^2 * fₚ^4 * f[i]^(-5) * exp(-1.25 * (fₚ / f[i])^4) * (γ^r)
    end

    # 4. Discrete Grid Energy Correction (Guarantees exact Hs on grid [fₑ, fᵢ])
    df = (fᵢ - fₑ) / (N - 1)
    m₀_discrete = sum(S) * df
    SF = m₀ / m₀_discrete   # Scale factor to compensate for truncation
    S .*= SF    # Rescale S by exact missing ratio
    # println("m₀_discrete/m₀ = ", round(m₀_discrete/m₀, digits=2), "(<1 => energy truncation) => scaling factor = ", SF)

    # JS_pars = []

    # println("----------------------------")
    # println("JONSWAP spectrum parameters:")
    # println("Tₚ=",Tₚ," [s]")
    # println("Hₛ=",Hₛ," [m]")
    # println("γ=",γ," [-]")
    # println("α=",α," [-]")
    # # println("x=",x," [m]")
    # # println("U₁₀=",U₁₀," [m/s]")
    # println("m₀=",m₀," [m²]")
    # # println("υₚ=",υₚ," [m/s]")
    # println("T₁=",T1,"[s]")
    # println("Tz=",Tz,"[s]")
    # println("----------------------------")

    return f,S
end


# ---- from func/signal_processing.jl ----

function spectral_analysis(x, t; window)
    # x: vector of signal values (assumed in [m] for the denoted units)
    # t: time vector
    # window: :none, :hann, or :hamming
    
    L = length(x)
    T = (t[end] - t[1]) / (L - 1)  # Sampling period (dt)
    fs = 1 / T                     # Sampling frequency
    duration = t[end] - t[1]       # Total signal duration

    # 1. Generate window weights
    w = ones(Float64, L)
    if window == :hann
        w = 0.5 .* (1.0 .- cos.(2π .* (0:L-1) ./ (L - 1)))
    elseif window == :hamming
        w = 0.54 .- 0.46 .* cos.(2π .* (0:L-1) ./ (L - 1))
    elseif window != :none
        error("Unknown window type. Use :none, :hann, or :hamming")
    end

    # 2. Apply windowing to mitigate spectral leakage
    x_windowed = x .* w

    # 3. Zero-pad to an efficient power of 2
    Nfft = nextpow(2, L)
    y = zeros(Float64, Nfft)
    y[1:L] = x_windowed[:]

    H = fft(real(y))               # Compute FFT

    # --- PARSEVAL'S THEOREM VALIDATION ---
    # Energy of the windowed signal in time domain vs frequency domain
    time_energy_windowed = sum(x_windowed .^ 2)
    freq_energy_windowed = sum(abs.(H) .^ 2) / Nfft
    
    # Calculate energy conservation ratio (Should be exactly 1.0)
    parseval_ratio = freq_energy_windowed / (time_energy_windowed + 1e-15)
    
    if abs(parseval_ratio - 1.0) > 1e-1
        @warn "Parseval's Theorem Violation! Energy is not conserved. Ratio: $parseval_ratio"
    end
    # -------------------------------------
    
    # Single-sided bounds index
    L1 = Int(Nfft / 2) + 1
    f1 = range(0, fs / 2, length = L1) |> collect
    df = fs / Nfft                 # Frequency resolution step

    # 4. Amplitude Spectrum [m] (Coherent Gain Correction)
    P2_amp = abs.(H) / sum(w)
    P1_amp = P2_amp[1:L1]
    P1_amp[2:end-1] .*= 2   # one-sided         

    # 5. One-Sided Phase Angle [rad] ∈ [-π, +π]
    one_sided_phase = angle.(H[1:L1])

    # 6. Power Spectral Density [m²/Hz] (Incoherent Gain Correction)
    P2_psd = (abs.(H) .^ 2) / (fs * sum(w .^ 2))
    P1_psd = P2_psd[1:L1]
    P1_psd[2:end-1] .*= 2   # one-sided 

    # 7. Amplitude Spectral Density [m/√Hz]
    amplitude_density = sqrt.(P1_psd)

    # 8. Variance Density Spectrum [m²/Hz]
    # Directly from window-corrected energy to preserve time-domain variance
    # P1_amp is scaled by the unpadded length L while df = fs/Nfft is the padded
    # resolution, so L/Nfft removes the zero-padding excess (Σ vsd·df = variance)
    variance_spectrum = 0.5 / df .* (P1_amp .^ 2) .* (L / Nfft)
    if window != :none
        # Map directly to the energy-preserved PSD to keep total variance
        variance_spectrum = copy(P1_psd) 
    end

    # --- Comparative Metrics ---
    average_power = sum(P1_psd) * df         # [m²] (=m₀ - Total variance)
    total_energy = average_power * duration  # [m²s]
    rms_value = sqrt(average_power)          # [m]
    dominant_freq = f1[argmax(P1_amp)]       # [Hz]
    spectral_centroid = sum(P1_amp .* f1) / (sum(P1_amp) + 1e-12) # [Hz]

    return (
        freq = f1,
        asp = P1_amp,
        phi = one_sided_phase,
        df = df,
        dt = T,
        asd = amplitude_density,         
        psd = P1_psd,
        vsd = variance_spectrum, 
        Etot = total_energy,
        Pav = average_power,
        RMS = rms_value,
        fp = dominant_freq,
        centroid = spectral_centroid
    )
end

"""
    one_side_asp(x, t; norm = :signal)

One-sided amplitude spectrum of the signal `x` sampled uniformly at times `t`, by FFT after
zero-padding to Nfft = nextpow(2, L) + 1 samples (L = length of `x`).

`norm` sets the amplitude scaling:
- `:signal` (default): 2|H|/L, the amplitudes of the signal's own components (a sinusoid of
  amplitude a on a bin reads a; Σ P1²/2 = mean square of `x` for broadband signals).
- `:padded`: 2|H|/Nfft, the Fourier coefficients of the zero-padded record, which rebuild it
  exactly as Σ P1 cos(2πf t + ϕ) over `t`. Use this to synthesise time series from the
  spectrum (`decomp_3rd`, `EventRecreat.jl`, `HGRecreate.jl`).
The DC term is not doubled in either case.

Frequencies are those of FFT bins 0 … (Nfft − 3)/2, f = k·fs/Nfft, so `df` = fs/Nfft.

Returns `f1, P1, ϕ₁, df, T, Nfft, H`: frequencies [Hz], amplitudes, phases [rad], frequency
step [Hz], time step [s], FFT length and the two-sided FFT.
"""
function one_side_asp(x,t; norm::Symbol=:signal)
    L = length(x) # Length of the time signal

    T = (t[end]-t[1])/(L-1) # Sampling period of the signal
    fs = 1/T # Sampling frequency

    Nfft = nextpow(2,L)+1
    y = zeros(Float64,Nfft)
    y[1:L] = x[:]

    H = fft(real(y)) # FFT of the signal
    norm ∈ (:signal, :padded) || error("norm must be :signal or :padded (got :$norm)")
    P2 = abs.(H) / (norm == :signal ? L : Nfft)   # two sided spectrum
    ϕ₂ = angle.(H)

    # single sided spectrum (bin k of the FFT is at k·fs/Nfft)
    L1 = Int((Nfft-1)/2)
    df = fs/Nfft
    f1 = collect(0:L1-1) .* df

    P1 = P2[1:L1]       # single sided spectrum
    P1[2:end] = 2*P1[2:end] # f > 0 (Nfft is odd: no Nyquist bin)

    ϕ₁ = ϕ₂[1:L1]

    return f1, P1, ϕ₁, df, T, Nfft, H
end

function inst_freq_extra(x,t)
    # Hilbert transform
    𝓗 = hilbert(x)     
    u = abs.(𝓗)             # envelope
    θ = angle.(𝓗)   # phase angle
    θᵤ = unwrap(θ)   # unwrapped phase angle

    # Calculation of instantaneous frequency 
    nₜ = length(t)
    ωᴴ = zeros(Float64, nₜ)     # Instantaneous frequency

    for i ∈ 2:nₜ-1
        ωᴴ[i] = (θᵤ[i+1] - θᵤ[i-1]) / (t[i+1]-t[i-1])
    end

    # Statistics of instantaneous frequency
    ω̅ᵢₙₛₜ = mean(ωᴴ)
    idᵤₚ = findall(diff(sign.(ωᴴ)) .== 2) # Up-crossings of instantaneous frequency
    Nᵤₚ = length(idᵤₚ)


    return u, θ, ωᴴ, ω̅ᵢₙₛₜ, idᵤₚ, Nᵤₚ
end

function derivatives(x,t)
    # Initialize variables
    m = length(t)
    𝚶⃗ₘ = zeros(Float64,m)
    ẋ, ẍ = 𝚶⃗ₘ[:], 𝚶⃗ₘ[:]

    # 1st differentiation
    for i ∈ 2:m-1
        ẋ[i] = (x[i+1] - x[i-1]) / (t[i+1]-t[i-1])
    end

    # Linear interpolation for first element
    ẋ[1] = 2*ẋ[2]-ẋ[3]

    # 2nd differentiation and storing of maxima and minima
    for i ∈ 2:m-1
        ẍ[i] = (ẋ[i+1] - ẋ[i-1]) / (t[i+1]-t[i-1])
    end

    # Linear interpolation of last element
    ẍ[end] = 2*ẍ[end-1]-ẍ[end-2]

    return ẋ, ẍ
end


# ---- from func/gausgress.jl ----

## Define the Elementary Gaussian model function
function gauss_envelope(t, a, tᶜ, T)
    g = a * exp.(-((t.-tᶜ)/T).^2)

    return g
end

# Define the Gaussian model function
function gauss_fun(t, a, tᶜ, T)
    N = length(tᶜ)
    G = sum(gauss_envelope(t, a[n], tᶜ[n], T[n]) for n in 1:N)

    return G
end

"""
    fcsd_wg(fⱼ, Sⱼ, t, Aₒ, tᶜ, ξ)

Linear focused wave group of crest amplitude `Aₒ` [m], focused at time `tᶜ` [s], built from
the spectrum `Sⱼ` on the uniform frequency grid `fⱼ` [Hz], with NewWave-type amplitudes
η̂ₙ = Aₒ Sₙ Δf / m₀ and the common phase `ξ` [rad]:
η(t) = Σ η̂ₙ cos(−ωₙ (t − tᶜ) + ξ).

Returns `η, η̂`: η(t) on `t` and the component amplitudes.
"""
function fcsd_wg(fⱼ, Sⱼ, t, Aₒ, tᶜ, ξ)
    Nₛ = length(fⱼ)
    M = length(t)

    ωⱼ = 2π * fⱼ
    dfⱼ = abs(fⱼ[end]-fⱼ[1])/(Nₛ-1)
    η̂ = zeros(Float64,Nₛ)

    # Random.seed!(Int.(round.(rand()*1000)))
    # distr = Rayleigh(1) # Rayleigh distribution with unit scale (i.e. Rayleigh(1))
    # ξ = π/2 * rand(Uniform(-1,1))
    # α = rand(distr,Nₛ)

    # Spectrum energy through integration == Variance m₀
    m₀ = sum(Sⱼ*dfⱼ)

    η = zeros(Float64,M)
    for n ∈ 1:Nₛ
        η̂[n] = Aₒ/m₀ * Sⱼ[n]*dfⱼ  
        for m ∈ 1:M
        η[m] = η[m] + η̂[n] * cos(-ωⱼ[n]*(t[m].- tᶜ) + ξ)
        # η[m] = η[m] + α[n] * η̂[n] * cos(-ωⱼ[n]*(t[m].-tᶜ)+ξ)
        end
    end

    return η, η̂
end


# ---- from func/cond_model.jl ----

"""
    BinnedFits

The fits of one two-parameter `family` in bins of the conditioning variable x₁: per bin, the
centre, the smallest and largest x₁ of its samples (`lo`, `hi`), the number of samples, the
fitted parameters (one row per bin, in the order of `Distributions.params`) and the
log-likelihood of the bin's samples under its fit. `binning` is `:count` or `:width`.
"""
struct BinnedFits
    family::Type
    binning::Symbol
    centres::Vector{Float64}
    lo::Vector{Float64}
    hi::Vector{Float64}
    counts::Vector{Int}
    params::Matrix{Float64}
    loglik::Vector{Float64}
end

abstract type AbstractCondModel end

"""
    CondModel

A fitted conditional model: x₂ | x₁ ~ `family`(Π₁(x₁), Π₂(x₁)), fitted over `range` (the outer
bin centres), with the bin fits it was fitted on. The curves are polynomials,
`evalpoly(x, coefs[j])` (coefficients in ascending order), of the parameters of
`parametrisation`: `:natural`, those of `Distributions.params`; or `:mean_shape`, the mean and
the shape of the family (`to_mean_shape`), converted back to the natural parameters
when evaluated.
"""
struct CondModel <: AbstractCondModel
    family::Type
    degrees::NTuple{2, Int}
    coefs::NTuple{2, Vector{Float64}}
    range::Tuple{Float64, Float64}
    bins::BinnedFits
    parametrisation::Symbol
end

CondModel(family, degrees, coefs, range, bins) = CondModel(family, degrees, coefs, range, bins, :natural)

"""
    GaussFourier

A parameter curve s + K·exp(−((x − μ)/T)²) + K₂·exp(−((x − μ₂)/T₂)²) + c₀ + Σᵢ aᵢ·cos(ωᵢx + ϕᵢ),
called as `g(x)`. The main Gaussian has the width T = Tₗ before its peak (x < μ) and T = Tᵣ
after it: symmetric when Tₗ = Tᵣ, split otherwise. The second Gaussian (a secondary bump, e.g.
the preceding group) is absent when K₂ = 0. Constructors: `GaussFourier(μ, K, T, s, c₀, a, ω, ϕ)`
(symmetric, no bump), `GaussFourier(μ, K, Tₗ, Tᵣ, s, c₀, a, ω, ϕ)` (no bump), or all fields. The
layout of `DHGen_IO.jl` (symmetric, no bump): (μ, K, T, s) = (sₜ, K, T, s),
(c₀, a₁, …) = (K₀ᶠ, K₁ᶠ, …), ω, ϕ.
"""
struct GaussFourier
    μ::Float64
    K::Float64
    Tₗ::Float64
    Tᵣ::Float64
    μ₂::Float64
    K₂::Float64
    T₂::Float64
    s::Float64
    c₀::Float64
    a::Vector{Float64}
    ω::Vector{Float64}
    ϕ::Vector{Float64}
end

GaussFourier(μ, K, Tₗ, Tᵣ, s, c₀, a, ω, ϕ) = GaussFourier(μ, K, Tₗ, Tᵣ, 0.0, 0.0, 1.0, s, c₀, a, ω, ϕ)

GaussFourier(μ, K, T, s, c₀, a, ω, ϕ) = GaussFourier(μ, K, T, T, s, c₀, a, ω, ϕ)

# The Gaussian part with widths Tₗ (x < μ) and Tᵣ (x ≥ μ)
split_gauss(x, μ, Tₗ, Tᵣ) = exp(-((x - μ) / (x < μ ? Tₗ : Tᵣ))^2)

(g::GaussFourier)(x::Real) = g.s + g.K * split_gauss(x, g.μ, g.Tₗ, g.Tᵣ) +
                             g.K₂ * exp(-((x - g.μ₂) / g.T₂)^2) + g.c₀ +
                             sum(g.a .* cos.(g.ω .* x .+ g.ϕ); init = 0.0)

"""
    CurveCondModel

A conditional model x₂ | x₁ ~ `family`(g₁(x₁), g₂(x₁)) with `GaussFourier` parameter
curves, fitted over `range` (the outer bin centres), with its bin fits. `fit`: `:binned` (the
curves fitted through the bin fits, `fit_conditional_gf`) or `:direct` (by maximum
likelihood on all samples, `fit_conditional_gf_ml`).
"""
struct CurveCondModel <: AbstractCondModel
    family::Type
    curves::NTuple{2, GaussFourier}
    range::Tuple{Float64, Float64}
    bins::BinnedFits
    fit::Symbol
end

CurveCondModel(family, curves, range, bins) = CurveCondModel(family, curves, range, bins, :binned)

"""
    ProductCondModel

A conditional model of x₂ on two variables, x₁ and x₃: x₂ | (x₁, x₃) ~ `family` with the mean
and the shape
    m(x₁, x₃) = P_m(x₁) · g(x₃),   g(x₃) = 1 + a (x₃ − t₀) exp(−((x₃ − t₀)/w_g)²),
    k(x₁, x₃) = P_k(x₁) · h(x₃),   h(x₃) = exp(b exp(−((x₃ − μ_h)/w_h)²)),
P_m and P_k polynomials of x₁ (`coefs`, ascending, `degrees`; x₁ held at the ends of `range`
beyond it), `g = (a, t₀, w_g)` and `h = (b, μ_h, w_h)`. Both factors tend to 1 away from their
centres, so far from them the model is the polynomial model of x₁ alone. For Ωₙ | (T̅_d, t̅ᶜ_d)
(`methodology.md` §5.12): g, odd about t₀, shifts the mean carrier frequency up before the
peak and down after it; h sharpens (b > 0) the distribution near the peak. `bins`: the bin fits
of x₁ (the start of the fit, the figures and the checks).
"""
struct ProductCondModel <: AbstractCondModel
    family::Type
    degrees::NTuple{2, Int}
    coefs::NTuple{2, Vector{Float64}}
    g::NTuple{3, Float64}
    h::NTuple{3, Float64}
    range::Tuple{Float64, Float64}
    bins::BinnedFits
end

"""
    to_mean_shape(family, θ), from_mean_shape(family, ψ)

The mean and the shape (ψ = (m, k)) of a two-parameter family from its natural parameters θ
(the order of `Distributions.params`), and back:
- `Gamma(α, θ)`: (αθ, α), back θ = m/α;
- `Weibull(κ, λ)`: (λ Γ(1 + 1/κ), κ), back λ = m/Γ(1 + 1/κ);
- `InverseGaussian(μ, λ)`: (μ, λ), its parameters already are the mean and the shape.
For these families the maximum-likelihood fit of a bin fixes its mean well (for the Gamma it
is the sample mean), while the two natural parameters are strongly correlated: curves of the
mean and the shape do not let the noise of one parameter shift the mean (`methodology.md` §5.8).
"""
function to_mean_shape(F::Type, θ)
    F === Gamma && return (θ[1] * θ[2], θ[1])
    F === Weibull && return (θ[2] * mean(Weibull(θ[1], 1.0)), θ[1])
    F === InverseGaussian && return (θ[1], θ[2])
    throw(ArgumentError("no mean–shape parametrisation for $(nameof(F))"))
end

function from_mean_shape(F::Type, ψ)
    F === Gamma && return (ψ[2], ψ[1] / ψ[2])
    F === Weibull && return (ψ[2], ψ[1] / mean(Weibull(ψ[2], 1.0)))
    F === InverseGaussian && return (ψ[1], ψ[2])
    throw(ArgumentError("no mean–shape parametrisation for $(nameof(F))"))
end

# The parameter curves of a model at x (no range rule), as the natural parameters of the family
function param_curves(m::CondModel, x::Real)
    p = (evalpoly(x, m.coefs[1]), evalpoly(x, m.coefs[2]))
    return m.parametrisation == :natural ? p : from_mean_shape(m.family, p)
end

param_curves(m::CurveCondModel, x::Real) = (m.curves[1](x), m.curves[2](x))

param_curves(m::ProductCondModel, x::Real, t::Real) =
    from_mean_shape(m.family, (evalpoly(x, m.coefs[1]) * mean_factor(m, t),
                               evalpoly(x, m.coefs[2]) * shape_factor(m, t)))

# Whether a model is conditioned on a second variable x₃ as well (`ProductCondModel`)
uses_x3(::AbstractCondModel) = false

uses_x3(::ProductCondModel) = true

"""
    mean_factor(m, x₃), shape_factor(m, x₃)

The factors g(x₃) and h(x₃) of a `ProductCondModel`.
"""
mean_factor(m::ProductCondModel, t::Real) = (z = (t - m.g[2]) / m.g[3]; 1 + m.g[1] * (t - m.g[2]) * exp(-z^2))

shape_factor(m::ProductCondModel, t::Real) = exp(m.h[1] * exp(-((t - m.h[2]) / m.h[3])^2))

"""
    cond_params(m, x; x₃ = nothing, outside = :clamp)

The parameters (Π₁, Π₂) of the model `m` at x₁ = `x` (and x₃ = `x₃` for a model conditioned on
it, `ProductCondModel`; other models ignore `x₃`). Beyond the fitted range of x₁ the
parameters are held at their values at the nearest end of the range (`outside = :clamp`, the
default, `methodology.md` §5.5) or the curves are extrapolated (`:extrapolate`).
"""
function cond_params(m::AbstractCondModel, x::Real; x₃ = nothing, outside::Symbol = :clamp)
    outside in (:extrapolate, :clamp) || throw(ArgumentError("outside must be :extrapolate or :clamp"))
    y = outside == :clamp ? clamp(x, m.range...) : x
    uses_x3(m) || return param_curves(m, y)
    x₃ isa Real || throw(ArgumentError("the model is conditioned on x₃ as well: give x₃"))
    return param_curves(m, y, x₃)
end

"""
    cond_dist(m, x; x₃ = nothing, outside = :clamp)

The distribution of x₂ given x₁ = `x` (and x₃, see `cond_params`); throws if the
parameters are invalid for the family there (e.g. a negative Weibull shape).
"""
cond_dist(m::AbstractCondModel, x::Real; x₃ = nothing, outside::Symbol = :clamp) =
    m.family(cond_params(m, x; x₃, outside)...)

"""
    cond_samp(m, x; x₃ = nothing, mode = false, lims = nothing, outside = :clamp)

One value of x₂ per value of x₁ in `x` (and of x₃ in `x₃`, a vector of the same length, for a
model conditioned on it), from the model `m`: a random draw, or with
`mode = true` the mode of each conditional distribution (the "most probable value" curves of
`DHGenerator`). `lims = (lo, hi)` truncates each conditional distribution to the interval from lo to hi,
the same as redrawing until a value falls inside (the mode is not truncated). Returns
`(x₂, Π₁, Π₂)`: the values and the parameters at each x.
"""
function cond_samp(m::AbstractCondModel, x::AbstractVector{<:Real}; x₃ = nothing, mode::Bool = false,
                   lims = nothing, outside::Symbol = :clamp)
    n = length(x)
    isnothing(x₃) || length(x₃) == n || throw(ArgumentError("x and x₃ differ in length"))
    y, Π₁, Π₂ = zeros(n), zeros(n), zeros(n)
    for i in 1:n
        d = cond_dist(m, x[i]; x₃ = isnothing(x₃) ? nothing : x₃[i], outside)
        Π₁[i], Π₂[i] = params(d)
        y[i] = mode ? Distributions.mode(d) : rand(isnothing(lims) ? d : truncated(d, lims...))
    end
    return y, Π₁, Π₂
end

# The families a model may be stored with, by the bare type name
const COND_FAMILIES = Dict(string(nameof(D)) => D for D in
                           (Weibull, InverseGaussian, Gamma, LogNormal, Normal))

"""
    family_type(name)

The distribution type of a stored family name (`"Weibull"`, `"InverseGaussian"`, `"Gamma"`,
`"LogNormal"`, `"Normal"`).
"""
family_type(name::AbstractString) = haskey(COND_FAMILIES, name) ? COND_FAMILIES[name] :
    throw(ArgumentError("unknown family $name; known: $(join(sort(collect(keys(COND_FAMILIES))), ", "))"))

const GF_SCALARS = ("mu", "K", "T_l", "T_r", "mu2", "K2", "T2", "s", "c0")

const PRODUCT_TERMS = (("g_a", "g_t0", "g_w"), ("h_b", "h_mu", "h_w"))

"""
    model_from_rows(kind, family, binning, range, coefs, bins; parametrisation = "natural",
                    fit = "binned")

Rebuild a model from its stored rows: `kind` `"poly"`, `"curves"` or `"product"`, `family` a
type or its name, `binning` the binning of its bins, `range` the fitted range (of x₁), `coefs`
rows as `coef_rows` gives them (any order), `bins` rows as `bin_rows` gives
them, `parametrisation` of a `"poly"` model (`"natural"` or `"mean_shape"`), `fit` of a
`"curves"` model (`"binned"` or `"direct"`).
"""
function model_from_rows(kind::AbstractString, family, binning, range, coefs, bins;
                         parametrisation = "natural", fit = "binned")
    F = family isa Type ? family : family_type(family)
    bs = sort(collect(bins), by = r -> r[1])
    b = BinnedFits(F, Symbol(binning), [Float64(r[2]) for r in bs], [Float64(r[3]) for r in bs],
                   [Float64(r[4]) for r in bs], [Int(r[5]) for r in bs],
                   [Float64(r[c]) for r in bs, c in 6:7], [Float64(r[8]) for r in bs])
    rg = (Float64(range[1]), Float64(range[2]))
    val(j, t, k) = only(Float64(r[4]) for r in coefs if r[1] == j && r[2] == t && r[3] == k)
    terms(j, t) = [Float64(r[4]) for r in sort([r for r in coefs if r[1] == j && r[2] == t], by = r -> r[3])]
    if kind == "poly"
        c = (terms(1, "c"), terms(2, "c"))
        return CondModel(F, (length(c[1]) - 1, length(c[2]) - 1), c, rg, b, Symbol(parametrisation))
    elseif kind == "curves"
        g = ntuple(j -> GaussFourier((val(j, t, 0) for t in GF_SCALARS)..., terms(j, "a"),
                                     terms(j, "omega"), terms(j, "phi")), 2)
        return CurveCondModel(F, g, rg, b, Symbol(fit))
    elseif kind == "product"
        c = (terms(1, "c"), terms(2, "c"))
        f(j) = Tuple(val(j, t, 0) for t in PRODUCT_TERMS[j])
        return ProductCondModel(F, (length(c[1]) - 1, length(c[2]) - 1), c, f(1), f(2), rg, b)
    end
    throw(ArgumentError("kind must be \"poly\", \"curves\" or \"product\""))
end


# ---- from func/phase_model.jl ----

"""
    PhaseModel

The phase model ϕₙ | u ~ VonMises(c − 2πΩ±u, κ(|u|)), u the distance from the crest in periods:
`c` [rad], `Ω` = (Ω₋, Ω₊) the slopes before and after the crest (in units of 2π per period), `κ`
= ((κ₀, L, p) before, (κ₀, L, p) after), κ(d) = κ₀/(1 + (d/L)^p); whether the slopes and the
concentrations were fitted per side (`split_Ω`, `split_κ`; otherwise the two sides are equal);
the log-likelihood `loglik` of the fit on its `n` GEEs.
"""
struct PhaseModel
    c::Float64
    Ω::NTuple{2, Float64}
    κ::NTuple{2, NTuple{3, Float64}}
    split_Ω::Bool
    split_κ::Bool
    loglik::Float64
    n::Int
end

# Angle wrapped into (−π, π]
wrap_angle(x::Real) = rem2pi(Float64(x), RoundNearest)

side(u::Real) = u < 0 ? 1 : 2

κ_curve(d::Real, (κ₀, L, p)) = κ₀ / (1 + (d / L)^p)

"""
    phase_mean(m, u), phase_kappa(m, u)

The mean phase c − 2πΩ±u (wrapped into (−π, π]) and the concentration κ(|u|) of the model `m`
at the distance `u` from the crest [periods].
"""
phase_mean(m::PhaseModel, u::Real) = wrap_angle(m.c - 2π * m.Ω[side(u)] * u)

phase_kappa(m::PhaseModel, u::Real) = κ_curve(abs(u), m.κ[side(u)])

"""
    phase_halfwidth(m, u; p = 0.8)

The half-width w [rad] of the central interval of probability `p` of ϕₙ about the mean phase of
the model `m` at the distance `u` from the crest [periods]: P(|ϕₙ − phase_mean(m, u)| ≤ w) = p
under the von Mises of concentration κ(|u|), by bisection on its cdf (`Distributions` has no
quantile of the von Mises). w tends to pπ as κ → 0. For the band of the model in figures.
"""
function phase_halfwidth(m::PhaseModel, u::Real; p::Real = 0.8)
    0 < p < 1 || throw(ArgumentError("p = $p must lie in (0, 1)"))
    d = VonMises(0.0, phase_kappa(m, u))
    lo, hi = 0.0, Float64(π)
    for _ in 1:60
        w = (lo + hi)/2
        2cdf(d, w) - 1 < p ? (lo = w) : (hi = w)
    end
    return (lo + hi)/2
end

"""
    phase_samp(m, u; rng = Random.default_rng())

One phase per distance in `u` from the model `m`, in (−π, π]: the mean phase plus a von Mises
draw of concentration κ(|u|) (uniform where κ < 1e-8).
"""
function phase_samp(m::PhaseModel, u::AbstractVector{<:Real}; rng = Random.default_rng())
    return map(u) do uᵢ
        κ = phase_kappa(m, uᵢ)
        ε = κ < 1e-8 ? rand(rng, Uniform(-π, π)) : rand(rng, VonMises(0.0, κ))
        wrap_angle(phase_mean(m, uᵢ) + ε)
    end
end

const PHASE_PARAMS = ("c", "Omega_before", "Omega_after", "kappa0_before", "L_before", "p_before",
                      "kappa0_after", "L_after", "p_after", "split_Omega", "split_kappa", "loglik", "n")

"""
    phase_from_rows(rows)

Rebuild a `PhaseModel` from `(param, value)` rows as `phase_rows` gives them (any
order).
"""
function phase_from_rows(rows)
    v = Dict(String(r[1]) => Float64(r[2]) for r in rows)
    missing_p = [p for p in PHASE_PARAMS if !haskey(v, p)]
    isempty(missing_p) || throw(ArgumentError("phase model rows lack $(join(missing_p, ", "))"))
    return PhaseModel(v["c"], (v["Omega_before"], v["Omega_after"]),
                      ((v["kappa0_before"], v["L_before"], v["p_before"]),
                       (v["kappa0_after"], v["L_after"], v["p_after"])),
                      v["split_Omega"] != 0, v["split_kappa"] != 0, v["loglik"], round(Int, v["n"]))
end


# ---- from func/SQLiteQuery.jl ----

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
- `models`: `read_cond_models` (`build`);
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

