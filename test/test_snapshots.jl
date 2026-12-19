# State snapshots of the FOWT (src/func/snapshots.jl, StateSnapshots.jl): the state at an instant
# of an OpenFAST output, the record grid of the CWE windows, and the state_snapshots table.
module TestSnapshots

using Test, DataFrames, DelimitedFiles, SQLite, Plots, LaTeXStrings, FFTW, DSP, Statistics

const SRC = joinpath(@__DIR__, "..", "src")
include(joinpath(SRC, "func", "signal_processing.jl"))
include(joinpath(SRC, "func", "snapshots.jl"))
include(joinpath(SRC, "func", "SQLiteQueries.jl"))

@testset "snapshots" begin
    # A synthetic OpenFAST output: surge, heave, pitch as known functions of time
    dt = 0.125
    t = collect(0:dt:200.0)
    ω = 2π/20
    surge, heave, pitch = 2 .+ sin.(ω .* t), 0.5 .* cos.(ω .* t), 0.1 .* t
    tens = 600 .+ 50 .* exp.(-((t .- 120) ./ 5).^2)
    channels = ["PtfmSurge", "PtfmHeave", "PtfmPitch", "Wave1Elev", "FAIRTEN2"]
    cont = hcat(t, surge, heave, pitch, zeros(length(t)), tens)

    @testset "record_states and snapshot" begin
        tt, X = record_states(cont, channels)
        @test size(X) == (length(t), 6) && tt == t
        @test X[:, 1:3] == hcat(surge, heave, pitch)
        s = snapshot(tt, X, 53.0)                                   # on a sample (no rate is 0 there)
        @test keys(s) == Symbol.(SNAPSHOT_COLS)
        @test s.surge ≈ 2 + sin(ω * 53) && s.heave ≈ 0.5cos(ω * 53) && s.pitch ≈ 5.3
        @test s.surge_vel ≈ ω * cos(ω * 53) rtol = 1e-3             # central differences
        @test s.heave_vel ≈ -0.5ω * sin(ω * 53) rtol = 1e-3
        @test s.pitch_rate ≈ 0.1
        s = snapshot(tt, X, 50.0625)                                # between samples: linear
        @test s.surge ≈ (surge[401] + surge[402]) / 2 && s.pitch ≈ 0.1 * 50.0625
        @test snapshot(tt, X, 0.0).pitch_rate ≈ 0.1                 # first point (extrapolated)
        @test snapshot(tt, X, 200.0).pitch_rate ≈ 0.1               # last point (backward difference)
        @test all(ismissing, snapshot(tt, X, -0.5))                 # outside the record
        @test all(ismissing, snapshot(tt, X, 200.1))
        @test_throws ErrorException record_states(cont[:, [1, 3, 4, 5, 6]], channels[2:end])   # no surge
        @test_throws ErrorException record_states(cont, channels[1:4])                        # names ≠ columns
    end

    @testset "record_peak, snapshot_row, outd_channels" begin
        @test record_peak(cont, channels, "FAIRTEN2") == 120.0
        @test_throws ErrorException record_peak(cont, channels, "FAIRTEN1")
        tt, X = record_states(cont, channels)
        r = snapshot_row((3, 7, 0), "start", 20.0, 120.0, snapshot(tt, X, 20.0))
        @test r.run_id == 3 && r.local_id == 7 && r.dhg_id == 0 && r.instant == "start"
        @test r.t == 20.0 && r.t_to_peak == -100.0 && r.pitch ≈ 2.0
        d = mktempdir()
        open(joinpath(d, "dataHdr"), "w") do io
            print(io, "Time\t", join(channels, "\t"), "\t")         # as ofpipe writes it: a trailing tab
        end
        @test outd_channels(joinpath(d, "dataHdr")) == channels
    end

    @testset "record_grid" begin
        g = record_grid(-100.0, 80.0, 8.0)                          # window 180 s: record 256 s
        @test length(g) == 256 * 8 && g[2] - g[1] ≈ 0.125
        @test g[1] ≈ -100.0 - (256 - 180)/2
        @test g[findfirst(≈(-100.0), g)] ≈ -100.0                   # the window lies on the grid
    end

    @testset "state_snapshots table" begin
        p = joinpath(mktempdir(), "HyperGroupsResp_test.db")
        init_hypergroupsresp_db(p)
        @test STATE_SNAPSHOT_VALUE_COLS[3:end] == SNAPSHOT_COLS
        tt, X = record_states(cont, channels)
        rows = [snapshot_row((2, 5, 0), "start", -10.0, 120.0, snapshot(tt, X, -10.0)),   # before the run
                snapshot_row((2, 5, 0), "peak", 120.0, 120.0, snapshot(tt, X, 120.0)),
                snapshot_row((1, 9, 0), "peak", 60.0, 60.0, snapshot(tt, X, 60.0))]
        add_state_snapshots(p, "long", rows)
        r = read_state_snapshots(p; source = "long")
        @test nrow(r) == 3 && r.run_id == [1, 2, 2] && r.instant == ["peak", "start", "peak"]
        @test ismissing(r.surge[2]) && r.t[2] == -10.0 && r.pitch[3] ≈ 12.0
        add_state_snapshots(p, "dhg", [snapshot_row((0, 0, 4), "peak", 120.0, 120.0, snapshot(tt, X, 120.0))])
        add_state_snapshots(p, "long", rows[2:3])                   # a rerun replaces the source's rows
        @test nrow(read_state_snapshots(p; source = "long")) == 2
        @test nrow(read_state_snapshots(p)) == 3 && read_state_snapshots(p).source == ["dhg", "long", "long"]
        @test_throws ErrorException add_state_snapshots(p, "ncdhg", rows)          # unknown source
        @test_throws ErrorException add_state_snapshots(p, "long", DataFrame(run_id = [1]))   # columns missing
        bad = [merge(rows[1], (instant = "end",))]
        @test_throws SQLite.SQLiteException add_state_snapshots(p, "long", bad)   # CHECK on instant
    end
end

end # module
