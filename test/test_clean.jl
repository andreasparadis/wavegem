# Conditioning of the datasets of one case: src/CleanDatasets.jl (clean_case, iqr_fences,
# sample_table), and the EVmap.txt reader of src/func/directories.jl.
module TestClean

using Test, DataFrames, Statistics

include(joinpath(@__DIR__, "..", "src", "CleanDatasets.jl"))
using .CleanDatasets
include(joinpath(@__DIR__, "..", "src", "func", "directories.jl"))

# Three events; event (1,3) has no 1st-pass GEE and is not in `keys`, but has a GEE
function datasets()
    keys = DataFrame(run_id = [1, 1, 2], local_id = [1, 2, 1])
    gk = DataFrame(run_id = [1, 1, 1, 1, 2, 2, 1], local_id = [1, 1, 2, 2, 1, 1, 3], n = [1, 2, 1, 2, 1, 2, 1])
    G = ones(7, 7)
    G[:, 3] = [0.20, 0.22, 0.18, 0.21, 0.19, 5.0, 0.2]   # T̅_d: GEE (2,1,2) far out
    G[:, 5] = zeros(7); G[:, 6] = ones(7)
    dk = DataFrame(run_id = [1, 1, 2], local_id = [1, 2, 1], n = [1, 1, 1])
    Dt = [1.0 0.5; 0.2 0.1; 2.0 1.0]                   # interval (1,2,1) below the floor
    return (keys = keys, GEE = G, GEE_keys = gk, Dt = Dt, Dt_keys = dk)
end

@testset "CleanDatasets" begin
    @testset "iqr_fences and sample_table" begin
        x = collect(1.0:9.0)
        @test iqr_fences(x) == (3.0 - 6.0, 7.0 + 6.0)
        @test iqr_fences([1.0, 2.0]) == (-Inf, Inf)
        S = sample_table([1.0 10; 2 20; 3 30; 4 40])
        @test size(S) == (2, 6) && S[:, 1] == [2.5, 25.0] && S[:, 3] == [2.5, 25.0] && S[:, 4] == [2.0, 20.0]
        @test all(isnan, sample_table([1.0]))
    end

    @testset "clean_case" begin
        ds = datasets()
        F_cwe = [1300.0, 1300.0, 1400.0]
        F_rec = [1260.0, 1200.0, missing]

        # Without the event condition every event is kept; GEEs of (1,3) are dropped
        r = clean_case(ds, F_cwe, F_rec; threshold = 1250.0, dt_floor = 0.5)
        @test r.ev == [true, true, true] && all(r.flags.reason .== "unconditioned")
        @test r.gee == [true, true, true, true, true, false, false]
        @test r.dt == [true, false, true]
        @test r.flags.ratio[1] ≈ 1260 / 1300 && ismissing(r.flags.ratio[3])

        # With it: (1,2) below the threshold, (2,1) without a response; their GEEs go with them
        r = clean_case(ds, F_cwe, F_rec; threshold = 1250.0, fcond = true, dt_floor = 0.5)
        @test r.ev == [true, false, false]
        @test r.flags.reason == ["above_threshold", "below_threshold", "no_response"]
        @test r.gee == [true, true, false, false, false, false, false] && r.dt == [true, false, false]
        @test r.fences[3] == (-Inf, Inf)    # fewer than 4 GEEs kept: no fences

        # A margin lets (1,2) in: 1200 ≥ 0.95·1250
        r = clean_case(ds, F_cwe, F_rec; threshold = 1250.0, margin = 0.05, fcond = true, dt_floor = 0.5)
        @test r.ev == [true, true, false]
        # The fences come from the GEEs of the kept events only (not the far-out GEE of (2,1))
        @test r.fences[3][2] < 0.3 && r.gee == [true, true, true, true, false, false, false]
        @test_throws ArgumentError clean_case(ds, F_cwe, F_rec; threshold = 1.0, margin = 1.0, dt_floor = 0.5)
        @test_throws ErrorException clean_case(ds, F_cwe[1:2], F_rec; threshold = 1.0, dt_floor = 0.5)
    end

    @testset "read_evmap" begin
        p = joinpath(mktempdir(), "EVmap.txt")
        write(p, "# global_id run local_id\n1 1 3\n2 1 7\n\n3 4 1\n")
        m = read_evmap(p)
        @test m.global_id == [1, 2, 3] && m.run_id == [1, 1, 4] && m.local_id == [3, 7, 1]
        @test DataFrame(m).local_id == [3, 7, 1]
        @test_throws ArgumentError read_evmap(p * ".none")
        write(p, "1 1\n")
        @test_throws ErrorException read_evmap(p)
    end
end

end # module
