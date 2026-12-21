# case_setup.jl
# Everything that depends on the case (and run): one function, called once per case by the
# batch scripts and by SingleRun.jl for the single-run scripts. The settings it needs come
# from WAVEGEM.jl (`WAVEGEM.SETTINGS`), passed in explicitly.
# Needs func/directories.jl (paths, js_case), func/calc_globals.jl (time_lims, decomp_lims)
# and func/jonswap.jl (DNV_gamma) to be included first.

"""
    case_setup(Hₛ, Tₚ, S; run_id = 0)

Case-dependent quantities of the JONSWAP case (Hₛ [m], Tₚ [s]) for run `run_id` (0: the case
summary folder), from the settings `S` (`WAVEGEM.SETTINGS`: fields `g`, `ρ`, `Ldom`, `d`, `fₛ`,
`Tₑ`, `γ₀`, `flong`, `fcoff`, `fgamma`, `whichFOWT`, `phi_id`, `prb_id`, `pdir`, and `group`,
the run group, `""` when absent).

The run group (`docs/plan.md` 4f): `""` for the folders at the depth level (the calibration
chain), `"validation"` for `<case>/<dstr>/validation/`, which requires the validation settings
(`fcoff = false`, `fgamma = true`) or stops. The OW3D output of every group is at the depth
level (see `paths`).

- γ: from `DNV_gamma` when `S.fgamma` is true or the depth is 200 m, otherwise `S.γ₀`;
- `fcut`, `Tᵢ`, `λ⁻`, `υ⁻`, `tₑ`: [`time_lims`](@ref) (fixed cut-off 1/Tₑ + 1/2 when `S.fcoff`,
  otherwise 5/Tₚ);
- `tstart`, `tend`: the decomposition record ([`decomp_lims`](@ref));
- `case_id` (`js_case`), `case_label` (`Hs<H>_Tp<T>`, the database suffix; `case_id` for a
  non-integer Hₛ or Tₚ), `dstr` (depth folder, e.g. `d100m`);
- `paths`: the 14 paths of `paths` for this run, in its order (`runstr`, `case_id`, `casedir`,
  `rundir`, `phipath`, `OW3Dcdir`, `OW3Drdir`, `OW3Dphipath`, `Decpath`, `DecEvs`, `DecFigs`,
  `postOFpath`, `postOW3Dpath`, `OFASTpath`);
- `summ_dir`: the case summary folder `<case>/<dstr>/[<group>/]0` (`OFastResp_*.db` and
  `CWEs/` are in its `<FOWT>` sub-folder, `Decomp_*.db` in it directly).

Returns a named tuple with these fields and `Hₛ`, `Tₚ`, `d`, `run_id`, `group`.
"""
function case_setup(Hₛ, Tₚ, S; run_id = 0)
    group = String(get(S, :group, ""))
    group ∈ RUN_GROUPS || error("Unknown run group \"$(group)\" (known: $(RUN_GROUPS))")
    group == "validation" && !(!S.fcoff && S.fgamma) &&
        error("Run group \"validation\" needs the validation settings (fcoff = false, fgamma = true); " *
              "got fcoff = $(S.fcoff), fgamma = $(S.fgamma)")
    γ = (S.fgamma || S.d == 200) ? DNV_gamma(Hₛ, Tₚ) : S.γ₀
    Tᵢ, λ⁻, υ⁻, tₑ, fcut = time_lims(S.flong, S.fcoff, S.Tₑ, Tₚ; g = S.g, Ldom = S.Ldom)
    tstart, tend = decomp_lims(S.Ldom, υ⁻, tₑ, S.fₛ)

    P = paths(S.pdir, run_id, S.phi_id, S.prb_id, S.flong, S.whichFOWT, Hₛ, Tₚ, S.Ldom; group = group)
    case_id = P[2]
    dstr = "d" * string(Int(S.d)) * "m"
    run_dstr = basename(dirname(P[1]))   # runstr: <pdir>/<case>/<dstr>/<run>, at the depth level
    run_dstr == dstr ||
        error("Depth $(S.d) m does not match FOWT $(S.whichFOWT), whose runs are in $(run_dstr)")
    case_label = isinteger(Hₛ) && isinteger(Tₚ) ? "Hs$(Int(Hₛ))_Tp$(Int(Tₚ))" : case_id
    summ_dir = isempty(group) ? joinpath(P[3], dstr, "0") : joinpath(P[3], dstr, group, "0")

    return (Hₛ = Hₛ, Tₚ = Tₚ, γ = γ, d = S.d, run_id = run_id, group = group,
            fcut = fcut, Tᵢ = Tᵢ, λ⁻ = λ⁻, υ⁻ = υ⁻, tₑ = tₑ, tstart = tstart, tend = tend,
            case_id = case_id, case_label = case_label, dstr = dstr,
            paths = P, summ_dir = summ_dir)
end

"""
    check_decomp_provenance(prov, cs, S)

Stop unless every run of a decomposition was made with the settings of the case `cs`
(`case_setup(Hₛ, Tₚ, S)`): `prov` is the `provenance` of `Decomp_<case>.db`
(`read_decomp_provenance`; columns `run_id`, `tstart`, `fcut`, `gamma`), and each run must have
`tstart` equal to `cs.tstart`, `fcut` equal to `cs.fcut` (relative 1e-9) and γ within 1e-3 of
`cs.γ` (stored to 3 decimals). A wrong `fcoff`, `fgamma` or FOWT in the settings then stops a
script instead of giving it another cut-off and γ than the `Full.Elev` it reads. The error names
the run, both sets of values and the flags of `S`. Also stops on an empty `prov`.
"""
function check_decomp_provenance(prov, cs, S)
    isempty(prov.run_id) && error("$(cs.case_id): the decomposition holds no run")
    for (run_id, tstart, fcut, gamma) ∈ zip(prov.run_id, prov.tstart, prov.fcut, prov.gamma)
        (tstart == cs.tstart && isapprox(fcut, cs.fcut; rtol = 1e-9) && abs(gamma - cs.γ) < 1e-3) ||
            error("$(cs.case_id) run $(run_id) was decomposed with tstart = $(tstart) s, fcut = $(fcut) Hz, ",
                  "γ = $(gamma); the settings give $(cs.tstart) s, $(cs.fcut) Hz, γ = $(round(cs.γ, digits = 3)) ",
                  "(fcoff = $(S.fcoff), fgamma = $(S.fgamma), FOWT $(S.whichFOWT))")
    end
    return nothing
end

"""
Known run groups (`docs/plan.md` 4f): `""` (the folders at the depth level: the calibration
chain) and `"validation"`.
"""
const RUN_GROUPS = ("", "validation")
