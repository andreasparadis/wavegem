# The generator group (src/DHGenerator.jl, DHGen_IO.jl, DHGFunctions.jl), which is self-contained:
# the copies of src/func in DHGFunctions.jl against their sources, DHGFunctions.jl loading on its
# own, and CalibrationData.db written by the src/func writers and read by the generator's copy.
module TestDHGen

using Test

const SRC = joinpath(@__DIR__, "..", "src")
# The files DHGFunctions.jl copies from
const SOURCES = ["func/wave_theory.jl", "func/jonswap.jl", "func/signal_processing.jl", "func/gausgress.jl",
                 "func/cond_model.jl", "func/phase_model.jl", "func/SQLiteQuery.jl", "func/stat_process.jl"]
# Defined in DHGFunctions.jl only, or on purpose different from a function of the same name
# (joint_pdf_hmap: without the dependence statistics of stat_process.jl)
const LOCAL = Set(["gee_pair_resolved", "gee_place", "joint_pdf_hmap", "initialize_database", "add_time_history",
                   "add_gee_pars", "write_stats"])

isdoc(e) = e isa Expr && e.head == :macrocall && e.args[1] == GlobalRef(Core, Symbol("@doc"))
undoc(e) = isdoc(e) ? e.args[end] : e

# Line numbers removed (in a macro call replaced by nothing), so that only the code is compared
strip_lines(x) = x
function strip_lines(e::Expr)
    args = Any[]
    for (i, a) in enumerate(e.args)
        if a isa LineNumberNode
            e.head == :macrocall && i == 2 && push!(args, nothing)
        else
            push!(args, strip_lines(a))
        end
    end
    return Expr(e.head, args...)
end

# The name a top-level expression defines (a call overload `(g::T)(x)` as "(T)"), or nothing
function defname(e)
    e isa Expr || return nothing
    if e.head == :struct
        n = e.args[2]
        return string(n isa Expr ? n.args[1] : n)
    elseif e.head == :abstract
        n = e.args[1]
        return string(n isa Expr ? n.args[1] : n)
    elseif e.head == :const
        return defname(e.args[1])
    elseif e.head in (:function, :(=))
        s = e.args[1]
        while s isa Expr && s.head == :where
            s = s.args[1]
        end
        s isa Expr && s.head == :(::) && s.args[1] isa Expr && s.args[1].head == :call && (s = s.args[1])
        s isa Symbol && return string(s)
        s isa Expr && s.head == :call || return nothing
        f = s.args[1]
        return f isa Expr && f.head == :(::) ? "(" * string(f.args[end]) * ")" : string(f)
    end
    return nothing
end

# Name => the definitions of that name in a file (all methods), as code
function defs(path)
    ex = Meta.parseall(replace(read(path, String), "\r\n" => "\n"); filename = path)
    d = Dict{String, Vector{Any}}()
    for e in ex.args
        u = undoc(e)
        n = defname(u)
        isnothing(n) || push!(get!(d, n, Any[]), strip_lines(u))
    end
    return d
end

const D = defs(joinpath(SRC, "DHGFunctions.jl"))
const S = mergewith(vcat, (defs(joinpath(SRC, f)) for f in SOURCES)...)

# DHGFunctions.jl on its own, with the packages and globals DHGenerator.jl provides
module Gen
    using Statistics, StatsBase, Distributions, Random, FFTW, DSP, SpecialFunctions
    using SQLite, DataFrames, Plots, LaTeXStrings
    import ColorSchemes.darkrainbow
    const ρ, g = 1025.0, 9.81
    cb = darkrainbow
    include(joinpath(@__DIR__, "..", "src", "DHGFunctions.jl"))
end
# The writers of src/func
module W
    using SQLite, DataFrames
    include(joinpath(@__DIR__, "..", "src", "func", "SQLiteQueries.jl"))
end

@testset "DHG generator group" begin

@testset "DHGFunctions.jl copies match src/func" begin
    copied = sort([n for n in keys(D) if n ∉ LOCAL])
    @test length(copied) > 30
    for n in copied
        @test haskey(S, n)                  # every other definition is a copy
        haskey(S, n) || (@info "Not in src/func: $n"; continue)
        for e in D[n]
            same = any(==(e), S[n])
            same || @info "DHGFunctions.jl: $n differs from its source"
            @test same
        end
    end
    # The group includes nothing from src/func or WAVEGEM.jl
    for f in ("DHGenerator.jl", "DHGen_IO.jl", "DHGFunctions.jl")
        txt = read(joinpath(SRC, f), String)
        @test !occursin(r"^\s*include\(\"(func/|WAVEGEM)"m, txt)
    end
end

@testset "CalibrationData.db round trip" begin
    mktempdir() do dir
        p = joinpath(dir, "CalibrationData.db")
        W.init_calibdata_db(p)
        W.add_calib_fowt(p, (fowt = "1_OC4Semi", depth = 100.0, T0s = 102.388, T0h = 17.354, T0p = 26.253,
                             Fi_ref = 611.389, CET = "MaxFair"))
        W.add_calib_case(p, (case_id = "LEG", case_no = 6, case_label = "Hs7_Tp12", Hs_nom = 7.0, Tp_nom = 12.0,
                             Hs = 6.788, Tp = 11.907, gamma = 3.2, E_JS = 6.788^2/16, fcut = 17/32, Te = 32.0, Fthr = 1107.0,
                             Fi_norm_99th = 0.811, Nr = 20, Lr = 7851.625, Nw = 15505, Hrem = 14.906))
        W.add_energy_thresholds(p, "refogws_p1",
                                [(case_id = "LEG", a = 0.66, b = 0.46, E1_norm_99th = 1.567, Fi_norm_99th = 0.811)])
        c = Gen.read_calibration_data(p, "LEG")
        @test (c.Hs, c.Tp, c.gamma, c.E_JS, c.fcut, c.case_label) == (6.788, 11.907, 3.2, 6.788^2/16, 17/32, "Hs7_Tp12")
        @test (c.depth, c.T0p, c.Fi_ref, c.Nr) == (100.0, 26.253, 611.389, 20)
        @test (c.Nw, c.Hrem) == (15505, 14.906)
        @test (c.E1_norm_99th, c.a, c.b) == (1.567, 0.66, 0.46)
        @test isnothing(Gen.read_calibration_data(p, "LEG"; source = "dhg").E1_norm_99th)
        @test_throws ErrorException Gen.read_calibration_data(p, "LAE")
        @test_throws ErrorException Gen.read_calibration_data(joinpath(dir, "none.db"), "LEG")
    end
end

@testset "CustomData.db: only the columns the generator uses (NULL → nothing)" begin
    mktempdir() do dir
        p = joinpath(dir, "CustomData.db")
        W.init_calibdata_db(p)
        db = W.SQLite.DB(p)    # as typed by hand: only the NOT NULL columns
        W.DBInterface.execute(db, "INSERT INTO fowt (fowt, depth, T0s, T0p) VALUES ('3_OC4Semi_OG', 200.0, 112.191, 26.127)")
        W.DBInterface.execute(db, """INSERT INTO cases (case_id, case_label, Hs, Tp, gamma, fcut, Nw)
                                     VALUES ('CC1', 'CC_Hs9_Tp13', 9.0, 13.0, 2.1, 0.38, 12000)""")
        @test_throws W.SQLite.SQLiteException W.DBInterface.execute(db,   # Nw is required
            "INSERT INTO cases (case_id, case_label, Hs, Tp, gamma, fcut) VALUES ('CC2', 'x', 9.0, 13.0, 2.1, 0.38)")
        close(db)
        c = Gen.read_calibration_data(p, "CC1")
        @test (c.Hs, c.Tp, c.gamma, c.fcut, c.Nw, c.case_label) == (9.0, 13.0, 2.1, 0.38, 12000, "CC_Hs9_Tp13")
        @test (c.fowt, c.depth, c.T0s, c.T0p) == ("3_OC4Semi_OG", 200.0, 112.191, 26.127)
        @test all(isnothing, (c.Hrem, c.Te, c.Fthr, c.Fi_norm_99th, c.Nr, c.Lr, c.E_JS, c.Hs_nom, c.T0h, c.Fi_ref, c.CET,
                              c.E1_norm_99th))
    end
end

@testset "Wave count of Decomp_<case>.db (read_wave_count)" begin
    mktempdir() do dir
        p = joinpath(dir, "Decomp_Hs7_Tp12.db")
        W.init_decomp_db(p)
        db = W.SQLite.DB(p)
        ins = "INSERT INTO comp_pars (run_id, component, Hs, Tp, Hmax, Nw, E, mean, std, rms, skew, kurt) VALUES (?, ?, 7.0, 12.0, ?, ?, 3.0, 0.0, 1.7, 1.7, 0.0, 0.0)"
        for (r, Nw, H) in ((1, 760, 13.1), (2, 781, 14.6), (3, 774, 12.9))
            W.DBInterface.execute(db, ins, (r, "lin", H, Nw))
            W.DBInterface.execute(db, ins, (r, "nln", H + 1, Nw - 1))
            W.DBInterface.execute(db, ins, (r, "third", missing, missing))
        end
        close(db)
        wc = W.read_wave_count(p)
        @test (wc.Nw, wc.Hmax, wc.nruns) == (760 + 781 + 774, 14.6, 3)
        @test W.read_wave_count(p; component = "nln").Nw == 760 + 781 + 774 - 3
        wc = W.read_wave_count(p; runs = [1, 3])   # only the runs run in OpenFAST
        @test (wc.Nw, wc.Hmax, wc.nruns) == (760 + 774, 13.1, 2)
        @test_throws ErrorException W.read_wave_count(p; runs = [1, 4])
        @test_throws ErrorException W.read_wave_count(p; component = "third")   # no waves
        @test_throws ArgumentError W.read_wave_count(joinpath(dir, "none.db"))
    end
end

@testset "Resolution of two GEEs (gee_pair_resolved)" begin
    # Equal widths: two maxima iff |ln r| < 2 ln x₋ + Δ√(Δ²/4 − 1), Δ = √2 d/T (two normal densities)
    function exact(r, d, T)
        Δ = √2*d/T;  Δ ≤ 2 && return false
        q = sqrt(Δ^2/4 - 1)
        return abs(log(r)) < 2log(Δ/2 - q) + Δ*q
    end
    nbad = 0
    for r in 0.1:0.05:1.0, s in 0.5:0.01:1.4     # s = d/(T₁ + T₂)
        nbad += Gen.gee_pair_resolved(1.0, 0.0, 0.3, r, 0.6s, 0.3) != exact(r, 0.6s, 0.3)
    end
    @test nbad == 0
    @test !Gen.gee_pair_resolved(1.0, 0.0, 0.3, 1.0, 0.99*√2*0.3, 0.3)   # never below d = √2·T
    @test Gen.gee_pair_resolved(1.0, 0.0, 0.3, 1.0, 1.01*√2*0.3, 0.3)
    @test Gen.gee_pair_resolved(1.0, 0.5, 0.3, 0.6, -0.5, 0.25) == Gen.gee_pair_resolved(0.6, -0.5, 0.25, 1.0, 0.5, 0.3)
    # A small group on the flank of a large one merges where two equal groups do not (§5.15 table)
    @test Gen.gee_pair_resolved(1.0, 0.0, 0.3, 1.0, 0.48, 0.3) && !Gen.gee_pair_resolved(1.0, 0.0, 0.3, 0.4, 0.48, 0.3)
end

@testset "Placement of the GEEs (gee_place)" begin
    # The central GEE at its centre, ⌈(N − 1)/2⌉ GEEs before it and ⌊(N − 1)/2⌋ after it; every
    # adjacent pair resolved; the draws returned in the order of the centres
    Δ = Gen.Distributions.Uniform(0.3, 0.9)
    draw(c, u) = (Gen.quantile(Gen.Distributions.Uniform(0.2, 1.0), u[1]),
                  Gen.quantile(Gen.Distributions.Uniform(0.15, 0.45), u[2]), c)
    for (N, nl, nr) in ((1, 0, 0), (5, 2, 2), (6, 3, 2), (7, 3, 3), (8, 4, 3), (9, 4, 4))
        t, dt, P, nred, ok = Gen.gee_place(-0.1, Δ, N, draw)
        @test ok && length(t) == N == length(P) && issorted(t) && dt ≈ diff(t)
        @test count(<(-0.1), t) == nl && count(>(-0.1), t) == nr && -0.1 ∈ t
        @test all(x -> 0.3 ≤ x ≤ 0.9, dt)
        @test getindex.(P, 3) == t
        @test all(Gen.gee_pair_resolved(P[j][1], t[j], P[j][2], P[j+1][1], t[j+1], P[j+1][2]) for j in 1:N-1)
    end
    # Groups too wide for any interval: every redraw fails, the cap is reached
    t, dt, P, nred, ok = Gen.gee_place(0.0, Δ, 3, (c, u) -> (1.0, 2.0); cap = 5)
    @test !ok && nred == 10 && length(t) == 3
    @test_throws ArgumentError Gen.gee_place(0.0, Δ, 0, draw)
    @test_throws ArgumentError Gen.gee_place(0.0, Δ, 3, draw; resolve = :none)
    # :central tests only the first GEE on each side: the central GEE resolved from both
    # neighbours, the outer GEEs placed without the test (5 GEEs: 2 tested, not 4)
    t, dt, P, nred, ok = Gen.gee_place(0.0, Δ, 5, (c, u) -> (1.0, 2.0); cap = 5, resolve = :central)
    @test !ok && nred == 10 && length(t) == 5
    t, dt, P, nred, ok = Gen.gee_place(0.0, Δ, 5, (c, u) -> (1.0, 2.0); cap = 5)
    @test !ok && nred == 20
    for (N, nl, nr) in ((1, 0, 0), (2, 1, 0), (6, 3, 2), (9, 4, 4))
        t, dt, P, nred, ok = Gen.gee_place(-0.1, Δ, N, draw; resolve = :central)
        @test ok && length(t) == N && issorted(t) && count(<(-0.1), t) == nl && count(>(-0.1), t) == nr
        j = findfirst(==(-0.1), t)
        @test all(Gen.gee_pair_resolved(P[j][1], t[j], P[j][2], P[i][1], t[i], P[i][2])
                  for i in (j - 1, j + 1) if 1 ≤ i ≤ N)
    end
end

@testset "Placement through s (gee_place, s_Fit)" begin
    # The interval of each pair is s·(T̅₁ + T̅₂), s from s_Fit, the width of a GEE depending on its
    # centre (as T̅_d | A̅ | t̅ᶜ_d does): the centre a fixed point with the quantiles held
    Δ = Gen.Distributions.Uniform(0.3, 0.9)
    S = 1/√2 + Gen.Distributions.Gamma(5.0, 0.08)
    width(c, u) = 0.15 + 0.2u/(1 + c^2)                        # narrower away from t = 0
    draw(c, u) = (0.3 + 0.7u[1], width(c, u[2]), u)
    for N in (1, 2, 5, 9)
        t, dt, P, nred, ok = Gen.gee_place(-0.1, Δ, N, draw; s_Fit = S)
        @test ok && length(t) == N && issorted(t) && -0.1 ∈ t
        # the width of each GEE is that of its own centre: the fixed point reached
        @test all(isapprox(P[j][2], width(t[j], P[j][3][2]); atol = 1e-3) for j in 1:N)
        s = dt ./ [P[j][2] + P[j+1][2] for j in 1:N-1]
        @test all(>(1/√2), s)                                   # the support of s_Fit
        @test all(Gen.gee_pair_resolved(P[j][1], t[j], P[j][2], P[j+1][1], t[j+1], P[j+1][2]) for j in 1:N-1)
    end
    # s exact for the GEEs returned (the last draw of the iteration), whatever the tolerance
    Gen.Random.seed!(3)
    ok_s = true
    for _ in 1:200
        t, dt, P, _, ok = Gen.gee_place(0.0, Δ, 5, draw; s_Fit = Gen.Distributions.Dirac(1.2), tol = 1e-2)
        ok_s &= ok && all(j -> isapprox(dt[j], 1.2*(P[j][2] + P[j+1][2]); rtol = 1e-12), 1:4)
    end
    @test ok_s
    # A width independent of the centre: the interval is s·(T̅₁ + T̅₂) after one step, and the
    # s of the pairs follows s_Fit
    Gen.Random.seed!(5)
    sr = Float64[]
    for _ in 1:2000
        t, dt, P, _, ok = Gen.gee_place(0.0, Δ, 2, (c, u) -> (1.0, 0.3); s_Fit = S, resolve = :central)
        push!(sr, dt[1]/0.6)
    end
    @test isapprox(Gen.mean(sr), Gen.mean(S); rtol = 0.02) && isapprox(Gen.std(sr), Gen.std(S); rtol = 0.08)
    # Not converging (a width that oscillates with the centre): every attempt fails, the cap is reached
    # (the central GEE 0.5 wide; a new one 3 wide within 2 of it, 0.3 beyond: −3.5, −0.8, −3.5, …)
    flip(c, u) = (1.0, c ≥ 0 ? 0.5 : c > -2 ? 3.0 : 0.3)
    t, dt, P, nred, ok = Gen.gee_place(0.0, Δ, 2, flip; s_Fit = Gen.Distributions.Dirac(1.0), cap = 4, maxiter = 10)
    @test !ok && nred == 4
    # Without s_Fit the interval is drawn from Δ, as before 2026-12-17
    t, dt, P, nred, ok = Gen.gee_place(0.0, Δ, 7, draw)
    @test ok && all(x -> 0.3 ≤ x ≤ 0.9, dt)
end

@testset "Wave height of a DHG (max_wave_height)" begin
    t = collect(0.0:0.125:64.0)
    η = 2.0 .* sin.(2π .* t ./ 8) .* (1 .+ (t .> 32))     # waves of 4 m, then of 8 m
    @test Gen.max_wave_height(η, t)[3] ≈ 8.0 atol = 0.05
end

@testset "JONSWAP normalisation of a DHG" begin
    # A focused group of crest amplitude Hₛ on a JONSWAP: E̅ = H₁/₃²/Hₛ² and S̅ = Sₘₐₓ/(κₚHₛ/2)
    Hₛ, Tₚ, γ, d = 7.0, 12.0, 3.3, 100.0
    JP = (Hₛ, Tₚ, γ, 1/(17/32), 32.0, d, 9.81)
    t = collect(-128.0:0.125:128.0)
    f, S = Gen.spectrum(Hₛ, Tₚ, γ, JP[4], JP[5], 512)
    η, _ = Gen.fcsd_wg(f, S, t, Hₛ, 0.0, 0.0)
    nrm, ab, js, _ = Gen.spectral_parameters(η, t, JP)
    @test js[4] ≈ Hₛ^2/16                              # Eᴶ
    @test nrm[4] ≈ ab[1]^2/16 / (Hₛ^2/16)              # E̅
    κₚ = 2π / first(Gen.dispersion(Tₚ, d))
    @test nrm[5] ≈ ab[5] / (κₚ*Hₛ/2)                   # S̅
    @test isapprox(maximum(η), Hₛ; rtol = 0.02)        # the group focuses to its crest amplitude
end

end   # testset
end   # module
