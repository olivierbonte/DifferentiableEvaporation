# Experiment: prognostic canopy air space energy balance (SUMMA / Vidale & Stöckli), with neutral, bulk-Richardson (ODE) and MOST (DAE) stability

## Context
The model now uses the closed-form Shuttleworth-Wallace/Lhomme solution (`total_evaporation`): R_n and G are prescribed, e_sat is linearised at T_a, and there is no surface temperature. This experiment solves for the temperatures instead. The full energy balance is driven by the standard land-surface inputs **SW_in and LW_in**, and G comes from an ISBA force-restore soil temperature.

Following SUMMA (Clark 2015, §3.1.4) and Vidale & Stöckli (2005), the canopy air space (CAS) is **prognostic**. Every energy unknown has a heat (or vapour) capacity, so the system is a **pure ODE, not a DAE**:
- **Neutral**: an ODE with no algebraic constraint and no singular mass matrix.
- **Bulk Richardson stability**: SUMMA computes it from the state temperatures ("stability can be computed using the temperature vector"). That is explicit, so it remains an ODE.
- **True MOST**: the Obukhov length loop makes ζ an algebraic unknown, so the model becomes a DAE. A DAE would also appear with a diagnosed CAS (ISBA-MEB), which is not studied here.
- SUMMA diagnoses e_m (its Eq. 70, a conductance-weighted mean). Here that would bring a loop back through the condensation switch (the canopy conductance depends on the sign of `e*(T_v) − e_m`). So **e_m is also prognostic**, as in Vidale & Stöckli.

Experiment only: no tests, no changes to `ProcessBasedModel`. Work on the new branch **`feature/exp_DAE`** (from `main`). **This plan is saved there** as `notebooks/explorative/prognostic_cas_plan.md`. Solver: **Rodas5P only**.

## Condensation switch: still needed, evaluated once
MEB and ISBA keep it. On the canopy, h_v = 1 when E < 0 (Boone 2017 §2.8.3, the same as `fraction_wet_vegetation_with_condensation`). On the soil, h_u = 1 when q_sat(T_s) < q_a (Boone 2017 Eq. 26; the current model lacks this).

It now acts on the real gradients `e*(T_v) − e_m` and `e*(T_s) − e_m`, which are explicit in the states, so the two-pass trick is gone. The flux is zero on both sides of the switch, so the RHS stays continuous and only the Jacobian jumps. If dew onset chatters, use `step_function(KavetskiSmoothing…)`.

## Equations (ODE)
States: `u = [w_1, w_2, w_r, T_v, T_s, T_2, T_m, e_m, acc_λE, acc_H, acc_G]`.

**Radiation** (inputs SW_in and LW_in; add `LW_in` = `LWdown` to `site_forcing`):
- `SW_nv = f_veg(1−α_v)SW_in` and `SW_ns = (1−f_veg)(1−α_s)SW_in`
- `LW_nv = f_veg·ε_v·(LW_in + ε_s σT_s⁴ − 2σT_v⁴)`
- `LW_ns = ε_s·((1−f_veg)·LW_in + f_veg ε_v σT_v⁴ − σT_s⁴)`
- Defaults (script constants): α_v = 0.15 and α_s = 0.25, ε_v = 0.98 and ε_s = 0.93. `ponytail:` constant albedos; check them against `SWup` or move them into θ later.

**Fluxes** (Choudhury/SW resistances unchanged: r_aa, r_ac, r_as, r_sc, r_ss):
- `H_v = ρc_p(T_v−T_m)/r_ac` and `H_s = ρc_p(T_s−T_m)/r_as`
- `λE_v = ρc_p/γ·(e*(T_v)−e_m)·[(1−f_eff)/(r_ac+r_sc) + f_eff/r_ac]`
- `λE_s = ρc_p/γ·(e*(T_s)−e_m)/(r_as + k_s r_ss)`, where `k_s = 0` on dew

**Canopy**: `dT_v/dt = (R_nv − H_v − λE_v)/C_v`, with `C_v = 0.2 kg m⁻²·LAI·c_w` (Sellers 1986, as in MEB; floor it at a small value for LAI → 0).

**Soil: ISBA force-restore** (Noilhan & Mahfouf 1996, the "1995 ISBA 2L update" in the vault, Eqs. 1–2, 17–18, 31; Deardorff 1978):
- Eq. 1: `dT_s/dt = C_T·(R_ns − H_s − λE_s) − (2π/τ)(T_s − T_2)`
- Eq. 2: `dT_2/dt = (T_s − T_2)/τ`, with the existing `τ` = 1 day
- Eq. 17 is the composite `1/C_T = (1−veg)/C_G + veg/C_V`. Here the model is two-source, so the soil row uses the bare-ground **`C_T = C_G`**.
- Eq. 18: `C_G = C_Gsat·(w_sat/w_2)^(b/(2 ln 10))`, capped at 1.5e-5 K m² J⁻¹ as ISBA does (`min` under thresholds).
- Eq. 31: `C_Gsat = (−1.557e-2·SAND − 1.441e-2·CLAY + 4.7021)·1e-6` K m² J⁻¹. Use sand from the soil file if it is there; otherwise C_Gsat ≈ 3.5e-6 (`ponytail:` loam default).
- `G = R_ns − H_s − λE_s` (the ISBA force term, heat into the soil).

**Canopy air space** (Vidale & Stöckli):
- `dT_m/dt = (H_v + H_s − ρc_p(T_m−T_a)/r_aa)/(ρc_p h_cas)`
- `de_m/dt = γ·(λE_v + λE_s − ρc_p/γ·(e_m−e_a)/r_aa)/(ρc_p h_cas)`
- `e_a = e*(T_a) − VPD_a`, and h_cas = canopy height `h` by default

**Water rows** are as in `compute_tendencies!` (`model.jl:508-510`), with E from the fluxes above (`Bigleaf.LE_to_ET`).

## Implementation: `notebooks/explorative/prognostic_cas_energy_balance.jl`
1. `git switch -c feature/exp_DAE`, then copy this plan to `notebooks/explorative/prognostic_cas_plan.md`.
2. `rhs!(du, u, p, t)`:
   - copy the shared part of `compute_diagnostics` (`model.jl:354-412`: roughness, f_veg, w_rmax, f_wet, C_1, resistances, r_sc, β → r_ss, canopy water fluxes)
   - replace the SW flux block (`model.jl:414-450`) with the equations above
   - write the water rows as `compute_tendencies!`
3. Forcing: reuse `EvaporationModel.forcing_table`, `ModelParameters`, `window_callback`, `site_forcing` and `site_parameters` (`src/site_data.jl`, adding `LW_in`; the SW model ignores it).
4. Use a plain `ODEProblem(rhs!, u0, times.span, p; callback=window_callback())` and solve with `Rodas5P(autodiff=AutoForwardDiff())`, `saveat = times.bounds`, `abstol` and `reltol` from `state_tolerances` (Inf for the accumulators).
5. Initial values: T_v = T_s = T_2 = T_m = T_a and e_m = e_a, plus about 1 week of spin-up before the analysed period.
6. Runs on DE-Tha (a few summer weeks): the current SW model against the prognostic CAS with stability ∈ {neutral, richardson, most} at h_cas = h, plus h_cas ∈ {h/10, h/100} for neutral. As h_cas → 0 the CAS approaches its quasi-steady (MEB) limit, which shows the stiffness cost. Richardson vs MOST compares the ODE and DAE routes to stability.
   - Compare λE, H, G against Qle, Qh and Qg, and modelled R_n against `Rnet`.
   - Compare T_s and T_v against the radiometric temperature from `LWup` if available.
   - Report the number of Rodas5P steps and the wall time.
7. One ForwardDiff gradient of the λE loss with respect to `r_smin`, to see whether AD through the stiff ODE works.

## Above-canopy stability: three variants, all in the experiment
MOST is never prognostic. The prognostic CAS only makes T_m known at each RHS evaluation; ζ = (z−d)/L(H(ζ), u*(ζ)) stays implicit even then. A `stability` switch in the script selects the variant (below-canopy r_as stays neutral: `ponytail:`, add SUMMA Eq. 86 if it matters):

1. **`:neutral`**: as above, a pure ODE.
2. **`:richardson`** (SUMMA Eqs. 84–85), still a pure ODE:
   - `Ri_b = g(z_obs−d_c)(T_a−T_m)/(u_a² · 0.5(T_a+T_m))`, explicit in the states
   - `r_aa ← r_aa / f(Ri_b)`, with the Louis (1979) function as SUMMA uses it (take the exact coefficients from the SUMMA technical description PDF in the vault, after Eq. 86)
   - Louis has a kink at Ri_b = 0 (stable/unstable branches): blend the branches with `step_function(thresholds, Ri_b, 0, …)`
3. **`:most`** (true MOST), a **DAE**:
   - ζ becomes a 9th state with a 0 entry in the mass matrix: `ODEFunction(rhs!; mass_matrix=Diagonal([1,…,1, 0, 1,1,1]))`, solved with Rodas5P (which handles mass-matrix DAEs)
   - `u* = k·u_a/(ln((z_obs−d_c)/z_0mc) − ψ_m(ζ))` and `r_aa = (ln((z_obs−d_c)/z_0mc) − ψ_h(ζ))/(k u*)`, with ψ_m and ψ_h from `Bigleaf.stability_correction(ζ; stab_formulation=Dyer1970())`
   - Algebraic row, written without dividing by H so it is not singular at H = 0: `ζ·u*³·T_a + k·g·(z_obs−d_c)·H_atm/(ρc_p) = 0`, with `H_atm = ρc_p(T_m−T_a)/r_aa(ζ)`
   - Clamp the ζ passed to ψ to [−5, 1] (threshold `clamp`); blend Dyer's branches at ζ = 0 as for Louis
   - Initial value ζ = 0; `BrownFullBasicInit` (default) makes it consistent. If the forcing jumps at window bounds leave ζ inconsistent, call `u_modified!(integrator, true)` in `next_window!`
- **Fix the sign bug in `ustar_from_u` (`resistances.jl:124`) in the package**: the right form is `k·u/(ln((z−d)/z_0m) − ψ_m)` (the docstring has the same error). The model always calls it with ψ_m = 0, so current results don't change.

## Files (branch `feature/exp_DAE`)
- new: `notebooks/explorative/prognostic_cas_energy_balance.jl`, `notebooks/explorative/prognostic_cas_plan.md`
- edit: `src/site_data.jl` (`LW_in` in `site_forcing`, sand in `site_parameters` if available), `src/EvaporationModel/src/resistances.jl` (`ustar_from_u` sign fix)

## Implementation notes (deviations from the plan above)
- **Smoothing, no hard clamping of states** (Kavetski & Kuczera 2007): all thresholds use the `ThresholdTreatment` API, default `KavetskiSmoothing()`.
  - C_G cap written for 1/C_G: `max` of `nonneg_pow(w_2/w_sat)/C_Gsat` and `1/C_G_MAX`, so there is no floor on w_2.
  - Dyer and Richardson branches use `max`/`min`/`step_function` with `factor_scale`.
  - ζ only limited (smooth clamp to [−5, 1]) as the argument of ψ, never as a state.
  - Soil dew switch: a smooth step on the potential soil flux.
  - The canopy condensation switch stays hard, as in the package.
- **Richardson function**: SUMMA's "standard" (Anderson 1976) option, `(1−5Ri)²` stable / `(1−16Ri)^½` unstable. The SUMMA technical note gives no Louis coefficients.
- **MOST**:
  - Full integrated profiles `ln((z−d)/z_0) − ψ(ζ) + ψ(ζ z_0/(z−d))`. Without the lower-boundary term, r_aa < 0 at DE-Tha (z_obs − d is only a few z_0).
  - `initializealg = BrownFullBasicInit()`, so ζ is re-solved after each forcing window change.
  - Dyer ψ written out in the script: Bigleaf's unstable ψ_m drops `−2atan(y) + π/2` (line break, `stability_correction.jl`).
- **SW baseline** solved with scalar `reltol`: `solve!` passes the per-state `reltol` vector from `state_tolerances`, which Rosenbrock methods forward to `LinearSolve.init` (MethodError `Float64(::Vector)`).
- **Albedo**: one composite value per site, the median observed SWup/SWdown at SW_in > 200 W m⁻² (`site_albedo`; 0.071 at DE-Tha), for canopy and soil. Constant in time, so the input stays SW_in.
- **Soil row**: ISBA composite `1/C_T = (1−f_veg)/C_G + f_veg/C_V` (Noilhan & Mahfouf 1996, Eq. 17; C_V = 2e-5 K m² J⁻¹) by default (`composite_C_T=false` for bare-soil C_G). Caveat: in ISBA, C_V stands for the vegetation inside a one-source surface, and the canopy here has its own heat capacity, so this may double count.
