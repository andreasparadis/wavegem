# WAVEGEM test suite. Run from the repository root:
#     julia --project=. test/runtests.jl
# The tests need no simulation data: they use synthetic input and temporary databases.
# Each file loads the helpers it tests into its own module, because some helper files define
# functions with the same names (see docs/context.md, "Pitfalls").
#
# Known bugs from docs/issues.md are written as @test_broken: they are reported as "Broken"
# while the bug is there, and as an error once it is fixed (then turn them into @test).
#
# To regenerate the database schema snapshot after an intended schema change:
#     WAVEGEM_UPDATE_SNAPSHOTS=1 julia --project=. test/runtests.jl

using Test

@testset "WAVEGEM" begin
    include("test_database.jl")
    include("test_wave_theory.jl")
    include("test_regression.jl")
    include("test_signal_processing.jl")
    include("test_decomposition.jl")
    include("test_ergees.jl")
    include("test_reevent.jl")
    include("test_peak_dist.jl")
    include("test_clean.jl")
    include("test_stats.jl")
    include("test_jpd.jl")
    include("test_hgresp.jl")
    include("test_snapshots.jl")
    include("test_sets_summary.jl")
    include("test_dhgen.jl")
end
