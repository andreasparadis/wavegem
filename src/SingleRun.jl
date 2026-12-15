module SingleRun
# Single-run frontend: the case, run and event that the single-run scripts process
# (SeaState, Decomposition, ExtremeWaveStats, PostOpenFast, HyperGroup), and what depends
# on them. Shared settings stay in WAVEGEM.jl; batch scripts do not use this file, they call
# WAVEGEM.case(Hₛ, Tₚ; run_id) per case. Include it after WAVEGEM.jl, in the same module:
#   include("WAVEGEM.jl");   import .WAVEGEM
#   include("SingleRun.jl"); import .SingleRun
import ..WAVEGEM

#############################################################################################
# Selection
## Significant wave height [m], Peak period [s] of the JONSWAP case
Hₛ, Tₚ = 8.0, 12.0
run_id::Int8 = 1      # Run identifier in each case (1,2,3..)
evID::Int8 = 1        # Which event? (Sorted by descending amplitude)

#############################################################################################
# Case-dependent quantities (func/case_setup.jl), under the names the scripts used to read
# from WAVEGEM.jl
cs = WAVEGEM.case(Hₛ, Tₚ; run_id = run_id)

γ, d, fcut = cs.γ, cs.d, cs.fcut
Tᵢ, tₑ = cs.Tᵢ, cs.tₑ
tstart, tend = cs.tstart, cs.tend   # Decomposition record [s]
GlobInp0 = (WAVEGEM.ρ, WAVEGEM.g, WAVEGEM.Ldom, d, Hₛ, Tₚ, γ, fcut)
GlobInp1 = (WAVEGEM.pdir, run_id, WAVEGEM.phi_id, WAVEGEM.prb_id)
GlobPaths = cs.paths

## SeaState: number of spectral components over [1/Tₑ, fcut] with resolution 1/tₑ
fmin = 1/WAVEGEM.Tₑ;    Δf = 1/tₑ
Nₛ = nextpow(2, (fcut-fmin)/Δf)
SeaStateInp = (WAVEGEM.fₛ, Nₛ, WAVEGEM.Cr, WAVEGEM.Aid)

## ERGEEs settings of this case
ERGEEsInp = WAVEGEM.ergees_inp(cs)

## HyperGroup: output folder of the total statistics (TotStats/<FOWT>/HyperGroup), or of those
## of this case (WAVEGEM.specific)
hg_dir = WAVEGEM.specific ? joinpath(pwd(),"library","SE",GlobPaths[2],"0","HyperGroup") :
                            WAVEGEM.totstats_dir(WAVEGEM.stats_path, WAVEGEM.FOWT_mdl, "HyperGroup")
HyperGroupInp = (hg_dir, WAVEGEM.gen_method, WAVEGEM.HGwout)

end
