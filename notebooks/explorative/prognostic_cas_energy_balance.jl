# Experiment: prognostic canopy air space (CAS) energy balance, SUMMA / Vidale & Stöckli style,
# against the closed-form Shuttleworth-Wallace (SW) model of EvaporationModel.
# See notebooks/explorative/prognostic_cas_plan.md for the equations and their sources.
#
# States: u = [w_1, w_2, w_r, T_v, T_s, T_2, T_m, e_m, (ζ), accumulators...]
#   T_v canopy, T_s soil surface, T_2 deep soil (ISBA force-restore), T_m and e_m CAS
#   temperature and vapour pressure (prognostic, depth h_cas), ζ the MOST stability parameter
#   (only for stability = :most, an algebraic state -> DAE).
# Stability of the above-canopy resistance:
#   :neutral     pure ODE
#   :richardson  bulk Richardson number from the states (SUMMA Eqs. 84-85), pure ODE
#   :most        Monin-Obukhov with the Obukhov length, ζ algebraic, DAE (mass matrix)
# Solver: Rodas5P only.
using DrWatson
@quickactivate "DifferentiableEvaporation"
using Bigleaf
using CairoMakie
using ComponentArrays
using Dates
using EvaporationModel
using ForwardDiff
using LinearAlgebra: Diagonal
using OrdinaryDiffEq
using OrdinaryDiffEq: SciMLBase
using OrdinaryDiffEqNonlinearSolve: BrownFullBasicInit
using Parameters: @unpack
using Statistics
using YAXArrays

include(srcdir("site_data.jl")) # site_forcing (with LW_in), site_parameters

const EM = EvaporationModel
const BC = BigleafConstants()

## Settings

const SITE = "DE-Tha"
const EVAL_START = DateTime(2018, 6, 1)
const EVAL_END = DateTime(2018, 6, 30, 23, 30)
const SPINUP = Day(7)
const TOL = 1e-6
# No hard clamping of states: every threshold goes through a ThresholdTreatment, smoothed as in
# Kavetski & Kuczera (2007). Dimensionless thresholds (ζ, Ri_b) use `factor_scale`.
const THRESHOLDS = KavetskiSmoothing()

# Radiation (TSEB-type two-source longwave). Albedo: one constant composite value per site, the
# median observed SWup/SWdown (see `site_albedo`), for canopy and soil alike. ponytail: constant
# in time and shared by both sources; split or calibrate if the shortwave partition matters
const ε_v, ε_s = 0.98, 0.93
# ISBA force-restore soil temperature (Noilhan & Mahfouf 1996, Eqs. 1-2, 17-18, 31)
const C_G_MAX = 1.5e-5 # K m² J⁻¹, cap on C_G as in ISBA
const C_V_ISBA = 2e-5 # K m² J⁻¹, vegetation thermal coefficient of the composite C_T (Eq. 17)
# Canopy heat capacity: 0.2 kg m⁻² of water per unit LAI (Sellers 1986), at least 1e4 J m⁻² K⁻¹
# for stems and branches (ISBA-MEB, Boone et al. 2017)
const C_W = 4186.0 # J kg⁻¹ K⁻¹
const C_V_MIN = 1e4 # J m⁻² K⁻¹

## Physics helpers

esat(T) = Bigleaf.Esat_from_Tair(T - BC.Kelvin) * BC.kPa2Pa # [Pa], T in K
γ_psy(T, p) = Bigleaf.psychrometric_constant(T - BC.Kelvin, p * BC.Pa2kPa) * BC.kPa2Pa # [Pa K⁻¹]
ρ_air(T, p) = Bigleaf.air_density(T - BC.Kelvin, p * BC.Pa2kPa) # [kg m⁻³]

# C_Gsat of Noilhan & Mahfouf (1996) Eq. 31 [K m² J⁻¹], sand and clay in %
c_gsat(x_sand, x_clay) = (-1.557e-2 * x_sand - 1.441e-2 * x_clay + 4.7021) * 1e-6

# Dyer (1970) integrated stability functions. Written out here because the unstable ψ_m of
# Bigleaf.stability_correction drops its `-2atan(y) + π/2` term (line break before it).
# Branches split with the treatment's max/min and blended with its step function at ζ = 0
# (smooth for KavetskiSmoothing, exact for HardThresholds).
function dyer_psi(ζ, t)
    s = factor_scale(t)
    ζ_s = max(t, ζ, zero(ζ), s) # stable branch
    ζ_u = min(t, ζ, zero(ζ), s) # unstable branch, ≤ 0 also when smoothed
    x = (1 - 16ζ_u)^(1 / 4)
    ψ_h_u = 2log((1 + x^2) / 2)
    ψ_m_u = 2log((1 + x) / 2) + log((1 + x^2) / 2) - 2atan(x) + π / 2
    k = step_function(t, ζ, zero(ζ), s)
    return (ψ_h=k * (-5ζ_s) + (1 - k) * ψ_h_u, ψ_m=k * (-5ζ_s) + (1 - k) * ψ_m_u)
end

# Stability factor f(Ri_b) of the "standard" option in SUMMA (Anderson 1976):
# (1 - 5Ri)² for stable conditions (0 at the critical Ri = 0.2), (1 - 16Ri)^½ for unstable.
# Ri capped at 0.19 in f (min under the treatment), so f > 0 (no zero exchange).
function richardson_factor(Ri, t)
    s = factor_scale(t)
    f_stable = (1 - 5min(t, Ri, oftype(Ri, 0.19), s))^2
    f_unstable = sqrt(1 - 16min(t, Ri, zero(Ri), s))
    k = step_function(t, Ri, zero(Ri), s)
    return k * f_stable + (1 - k) * f_unstable
end

## Model

# Settings of a run; `n_energy` energy states after the 3 water states
Base.@kwdef struct CASConfig{T}
    stability::Symbol = :neutral # :neutral, :richardson or :most
    h_cas::Float64 = 26.5 # [m] CAS depth (default: canopy height)
    C_Gsat::Float64
    α::Float64 # composite shortwave albedo [-]
    # Soil row thermal coefficient: true for ISBA's composite 1/C_T = (1-veg)/C_G + veg/C_V
    # (veg = f_veg), false for the bare-soil C_T = C_G
    composite_C_T::Bool = true
    thresholds::T = THRESHOLDS
end
n_energy(c::CASConfig) = c.stability == :most ? 6 : 5
const ACCUMULATED = (:λE, :H, :G, :R_n, :LW_up)

"""
    cas_diagnostics(u, θ, t, forcing, c::CASConfig)

Fluxes and tendencies for the state `u` (see the file header). The shared part (roughness,
resistances, surface resistances, canopy and soil water) is copied from
`EvaporationModel.compute_diagnostics`; the Shuttleworth-Wallace flux block is replaced by the
two-source energy balance with a prognostic CAS.
"""
function cas_diagnostics(u, θ, t, forcing, c::CASConfig)
    thresholds = c.thresholds
    w_1, w_2, w_r, T_v, T_s, T_2, T_m, e_m = u[1], u[2], u[3], u[4], u[5], u[6], u[7], u[8]
    @unpack h, z_0ms, w_sat, a, p_soil, b, w_wp, w_fc, C_1sat, C_2ref, C_3, d_1, d_2,
    z_obs, kB⁻¹, g_d, r_smin, k_ext = θ
    @unpack P, T_a, u_a, p_a, VPD_a, SW_in, LW_in, LAI = forcing
    u_a = max(u_a, EM.of_value_type(u_a, EM.U_MIN))
    FT = eltype(u)

    # --- shared with compute_diagnostics ---
    d_c, z_0mc = Bigleaf.roughness_parameters(RoughnessCanopyHeightLAI(), h, LAI; hs=z_0ms)
    f_veg = fractional_vegetation_cover(LAI, k_ext)
    w_rmax = max_canopy_capacity(LAI)
    f_wet = fraction_wet_vegetation(w_r, w_rmax, thresholds)
    w_1eq = EM.w_geq(w_2, w_sat, a, p_soil, thresholds)
    C_1 = EM.c_1(w_1, w_sat, b, C_1sat, w_wp, thresholds)
    C_2 = EM.c_2(w_2, w_sat, C_2ref)
    r_sc = EM.surface_resistance(
        EM.JarvisStewart(), SW_in, VPD_a, T_a, w_2, w_fc, w_wp, LAI, g_d, r_smin; thresholds
    )
    β = EM.soil_evaporation_efficiency(EM.Pielke92(), w_1, w_fc, thresholds)

    # --- above-canopy stability -> friction velocity and r_aa ---
    k = FT(BC.k)
    log_m = log((z_obs - d_c) / z_0mc)
    ζ = zero(FT)
    if c.stability == :most
        ζ = u[9]
        # Range of the Dyer functions: limits the argument, not the state ζ (smooth clamp)
        ζ_c = clamp(thresholds, ζ, FT(-5), FT(1), factor_scale(thresholds))
        # Full integrated profiles between z_0mc and z_obs: ψ(ζ) - ψ(ζ z_0/(z - d)). The
        # lower-boundary term matters over tall canopies, where (z_obs - d_c)/z_0mc is small;
        # without it ln - ψ turns negative in unstable conditions (r_aa < 0)
        ψ = dyer_psi(ζ_c, thresholds)
        ψ_0 = dyer_psi(ζ_c * z_0mc / (z_obs - d_c), thresholds)
        ustar = EM.ustar_from_u(u_a, z_obs, d_c, z_0mc, ψ.ψ_m - ψ_0.ψ_m)
        r_aa = (log_m - ψ.ψ_h + ψ_0.ψ_h) / (k * ustar)
    else
        ustar_n = EM.ustar_from_u(u_a, z_obs, d_c, z_0mc)
        f_stab = one(FT)
        if c.stability == :richardson # SUMMA Eq. 85, explicit in the states
            Ri = FT(BC.g) * (z_obs - d_c) * (T_a - T_m) / (u_a^2 * (T_a + T_m) / 2)
            f_stab = richardson_factor(Ri, thresholds)
        end
        ustar = ustar_n * sqrt(f_stab) # C_D = f C_DN
        r_aa = u_a / ustar^2 # = r_aa,neutral / f
    end
    r_ac = 1 / Bigleaf.Gb_constant_kB1(ustar, kB⁻¹)
    r_as = EM.soil_aerodynamic_resistance(EM.Choudhury1988soil(), ustar, h, d_c, z_0mc, z_0ms)

    # --- radiation (inputs SW_in, LW_in) ---
    σ = FT(BC.sigma)
    SW_nv = f_veg * (1 - c.α) * SW_in
    SW_ns = (1 - f_veg) * (1 - c.α) * SW_in
    LW_nv = f_veg * ε_v * (LW_in + ε_s * σ * T_s^4 - 2σ * T_v^4)
    LW_ns = ε_s * ((1 - f_veg) * LW_in + f_veg * ε_v * σ * T_v^4 - σ * T_s^4)
    R_nv = SW_nv + LW_nv
    R_ns = SW_ns + LW_ns
    R_n = R_nv + R_ns
    LW_up = LW_in - LW_nv - LW_ns

    # --- turbulent fluxes, canopy -> CAS -> atmosphere ---
    ρ = ρ_air(T_a, p_a)
    cp = FT(BC.cp)
    γ = γ_psy(T_a, p_a)
    e_a = esat(T_a) - VPD_a
    H_v = ρ * cp * (T_v - T_m) / r_ac
    H_s = ρ * cp * (T_s - T_m) / r_as
    H = ρ * cp * (T_m - T_a) / r_aa
    # Condensation switch on the real gradients (ISBA-MEB Halstead coefficients): dew on the
    # canopy goes to interception (no stomatal resistance), dew on the soil skips β
    λE_pv = ρ * cp / γ * (esat(T_v) - e_m) / r_ac # potential canopy flux (zero r_sc)
    λE_ps = ρ * cp / γ * (esat(T_s) - e_m) / r_as # potential soil flux (β = 1)
    # Canopy: kept hard, as in the package (a smoothed switch lets interception outrun w_r)
    f_eff = fraction_wet_vegetation_with_condensation(f_wet, λE_pv)
    λE_t = λE_pv * r_ac / (r_ac + r_sc) * (1 - f_eff)
    λE_i = λE_pv * f_eff
    k_s = step_function(thresholds, λE_ps, zero(λE_ps), flux_scale(thresholds)) # 1: evap., 0: dew
    λE_s = λE_ps * (k_s * β + (1 - k_s)) # 1/(r_as + r_ss) = β/r_as: no r_ss = ∞ at β = 0
    λE = ρ * cp / γ * (e_m - e_a) / r_aa

    # --- energy tendencies ---
    C_v = max(FT(0.2) * LAI * FT(C_W), FT(C_V_MIN))
    # C_G = C_Gsat (w_sat/w_2)^(b/2ln10), capped at C_G_MAX (Noilhan & Mahfouf 1996, Eq. 18).
    # Written for 1/C_G, so w_2 → 0 needs no floor on the state: nonneg_pow of w_2/w_sat (0 for
    # w_2 ≤ 0, smooth under KavetskiSmoothing) and the cap as a max of 1/C_G
    s_w = moisture_scale(thresholds)
    C_G_inv_raw = nonneg_pow(thresholds, w_2 / w_sat, b / (2log(10)), s_w / w_sat) / c.C_Gsat
    C_G_inv = max(thresholds, C_G_inv_raw, 1 / FT(C_G_MAX), factor_scale(thresholds) / FT(C_G_MAX))
    # Composite (Eq. 17) or bare-soil thermal coefficient of the soil row
    C_T = c.composite_C_T ? 1 / ((1 - f_veg) * C_G_inv + f_veg / FT(C_V_ISBA)) : 1 / C_G_inv
    G = R_ns - H_s - λE_s # heat into the soil, the ISBA force term
    dT_v = (R_nv - H_v - λE_t - λE_i) / C_v
    dT_s = C_T * G - 2π / EM.τ * (T_s - T_2)
    dT_2 = (T_s - T_2) / EM.τ
    dT_m = (H_v + H_s - H) / (ρ * cp * c.h_cas)
    de_m = γ * (λE_t + λE_i + λE_s - λE) / (ρ * cp * c.h_cas)
    # MOST: ζ = (z - d)/L with L = -u*³ T ρ c_p / (k g H), without dividing by H
    res_ζ = ζ * ustar^3 * T_a + k * FT(BC.g) * (z_obs - d_c) * H / (ρ * cp)

    # --- water (as compute_diagnostics / compute_tendencies!) ---
    T_c = T_a - FT(BC.Kelvin)
    E_t = Bigleaf.LE_to_ET(λE_t, T_c)
    E_i = Bigleaf.LE_to_ET(λE_i, T_c)
    E_s = Bigleaf.LE_to_ET(λE_s, T_c)
    P_c = canopy_input(P, f_veg)
    D_c = canopy_drainage(P, w_r, f_veg, k_ext)
    P_s = precip_below_canopy(P, P_c, D_c)
    Q_s = EM.surface_runoff(EM.StaticInfiltration(), P_s, w_2, w_sat, thresholds)
    D_1 = EM.diffusion_layer_1(w_1, w_1eq, C_2)
    K_2 = EM.vertical_drainage_layer_2(w_2, w_fc, C_3, d_2, thresholds)
    I_s = P_s - Q_s
    f_1 = EM.surface_infiltration_factor(w_1, w_sat)
    dw_1 = C_1 / (ρ_w * d_1) * (f_1 * I_s - E_s) - D_1
    dw_2 = 1 / (ρ_w * d_2) * (I_s - E_s - E_t) - K_2
    dw_r = P_c - E_i - D_c

    return (; dw_1, dw_2, dw_r, dT_v, dT_s, dT_2, dT_m, de_m, res_ζ,
        λE, H, G, R_n, LW_up, λE_t, λE_i, λE_s, H_v, H_s, r_aa, ustar, ζ)
end

function cas_rhs(c::CASConfig)
    n_e = n_energy(c)
    return function rhs!(du, u, p, t)
        d = cas_diagnostics(u, p.tunable, t, EM.current_forcing(p), c)
        du[1], du[2], du[3] = d.dw_1, d.dw_2, d.dw_r
        du[4], du[5], du[6], du[7], du[8] = d.dT_v, d.dT_s, d.dT_2, d.dT_m, d.de_m
        if n_e == 6
            du[9] = d.res_ζ
        end
        for (i, name) in enumerate(ACCUMULATED)
            du[3 + n_e + i] = d[name]
        end
        return nothing
    end
end

"""
    cas_problem(case, c::CASConfig)

`ODEProblem` of the prognostic CAS model; with a singular mass matrix (ζ algebraic) for
`stability = :most`.
"""
function cas_problem(case, c::CASConfig)
    f1 = case.forcings
    T_a0, VPD_a0 = f1.T_a[1], f1.VPD_a[1]
    u0_energy = [T_a0, T_a0, T_a0, T_a0, esat(T_a0) - VPD_a0] # T_v, T_s, T_2, T_m, e_m
    c.stability == :most && push!(u0_energy, 0.0) # ζ = 0 is consistent with H = 0 (T_m = T_a)
    u0 = vcat(case.u0, u0_energy, zeros(length(ACCUMULATED)))

    window_starts = EM.forcing_window_starts(case.tspan, case.saveat)
    p = EM.ModelParameters(case.p, EM.forcing_table(case.forcings, window_starts), window_starts)
    n_phys = 3 + n_energy(c)
    mass = ones(length(u0))
    c.stability == :most && (mass[9] = 0.0)
    f = ODEFunction(cas_rhs(c); mass_matrix=Diagonal(mass))
    abstol = vcat(fill(TOL, n_phys), fill(Inf, length(ACCUMULATED))) # accumulators: no error control
    # DAE: re-solve ζ at the start and after each forcing window change (the default only checks)
    init = c.stability == :most ? (; initializealg=BrownFullBasicInit()) : (;)
    return ODEProblem(
        f, u0, case.tspan, p; callback=EM.window_callback(), abstol, reltol=TOL, init...
    )
end

## Case

function cas_case()
    p = site_parameters(SITE)
    forcings, times, ds = site_forcing(site_ec_file(SITE), EVAL_START - SPINUP, EVAL_END)
    w_init = 0.6 * p.w_fc
    u0 = [w_init, w_init, 1e-4]
    ds_soil = open_dataset(site_soil_file(SITE))
    C_Gsat = c_gsat(ds_soil.mean_sand_percentage[1], ds_soil.mean_clay_percentage[1])
    α = site_albedo(ds)
    return (; forcings, p, u0, tspan=times.span, saveat=times.bounds, times, ds, C_Gsat, α)
end

# Median observed albedo SWup/SWdown over the daytime windows (SW_in > 200 W m⁻², where the
# ratio is well defined) of the dataset `ds`
function site_albedo(ds; sw_min=200)
    sw_in, sw_out = Float64.(ds.SWdown[:]), Float64.(ds.SWup[:])
    is_day = (sw_in .> sw_min) .& .!isnan.(sw_out)
    return median(sw_out[is_day] ./ sw_in[is_day])
end

"""
    run_cas(case; kwargs...)

Solve the prognostic CAS model with Rodas5P. Returns `(sol, means, steps, time)` with `means` the
window means of `ACCUMULATED`.
"""
function run_cas(case; stability=:neutral, h_cas=case.p.h, α=case.α, composite_C_T=true)
    c = CASConfig(; stability, h_cas, C_Gsat=case.C_Gsat, α, composite_C_T)
    prob = cas_problem(case, c)
    time = @elapsed sol = solve(
        prob, Rodas5P(; autodiff=AutoForwardDiff()); saveat=case.saveat, maxiters=10^7
    )
    means = SciMLBase.successful_retcode(sol) ? EM.window_means(sol, ACCUMULATED) : nothing
    return (; sol, means, steps=sol.stats.naccept, rejects=sol.stats.nreject, time, c)
end

function run_sw(case)
    model = ProcessBasedModel{Float64}(;
        forcings=case.forcings, parameters=case.p, t_span=case.tspan, u0=copy(case.u0),
        saveat=case.saveat, accumulated=(:λE_tot, :H_tot, :G),
    )
    EM.initialize!(model)
    # Not `solve!`: it passes a per-state `reltol` vector (`state_tolerances`), which Rosenbrock
    # methods forward to `LinearSolve.init`, which only takes a scalar (MethodError
    # `Float64(::Vector)`). Scalar reltol here, as in the CAS runs; abstol stays per state.
    time = @elapsed sol = solve(
        model.prob, Rodas5P(; autodiff=AutoForwardDiff());
        saveat=case.saveat, reltol=TOL, maxiters=10^7,
    )
    d = EM.window_means(sol, model.accumulated)
    means = (; λE=d.λE_tot, H=d.H_tot, G=d.G, R_n=case.forcings.R_n, LW_up=fill(NaN, length(d.G)))
    return (; sol, means, steps=sol.stats.naccept, rejects=sol.stats.nreject, time)
end

## Runs: `julia --project notebooks/explorative/prognostic_cas_energy_balance.jl`, or `main()`
## after `include` for interactive use

function main()
    case = cas_case()
    runs = Dict{String,Any}()
    runs["SW"] = run_sw(case)
    for stability in (:neutral, :richardson, :most)
        runs["CAS $stability"] = run_cas(case; stability)
    end
    for frac in (10, 100)
        runs["CAS neutral h/$frac"] = run_cas(case; h_cas=case.p.h / frac)
    end

    # Observations over the evaluation period (window means stamped at the window starts)
    ds = case.ds
    t_stamps = unix2datetime.(case.times.stamps)
    is_eval = t_stamps .>= EVAL_START
    obs = (;
        λE=Float64.(ds.Qle[:]), H=Float64.(ds.Qh[:]), G=Float64.(ds.Qg[:]),
        R_n=Float64.(ds.Rnet[:]),
        LW_up=Float64.(ds.SWdown[:] .- ds.SWup[:] .+ ds.LWdown[:] .- ds.Rnet[:]),
    )
    rmse(a, b) = (m = .!isnan.(a) .& .!isnan.(b); sqrt(mean((a[m] .- b[m]) .^ 2)))

    names = ["SW", "CAS neutral", "CAS richardson", "CAS most", "CAS neutral h/10",
        "CAS neutral h/100"]
    println(rpad("run", 20), rpad("retcode", 10), rpad("steps", 8), rpad("rejects", 9),
        rpad("time [s]", 10), join(rpad.(string.("RMSE ", keys(obs)), 12)))
    for name in names
        r = runs[name]
        row = rpad(name, 20) * rpad(string(r.sol.retcode), 10) * rpad(r.steps, 8) *
              rpad(r.rejects, 9) * rpad(round(r.time; digits=1), 10)
        if r.means !== nothing
            for v in keys(obs)
                row *= rpad(round(rmse(r.means[v][is_eval], obs[v][is_eval]); digits=1), 12)
            end
        end
        println(row)
    end

    # Mean diurnal cycles over the evaluation period
    hours = hour.(t_stamps[is_eval]) .+ minute.(t_stamps[is_eval]) ./ 60
    hgrid = sort(unique(hours))
    diurnal(x) = [mean(filter(!isnan, x[is_eval][hours.==hh])) for hh in hgrid]
    fig = Figure(; size=(1100, 750))
    for (i, v) in enumerate(keys(obs))
        ax = CairoMakie.Axis(fig[fldmod1(i, 3)...]; title=string(v), xlabel="hour (local standard time)",
            ylabel="W m⁻²")
        lines!(ax, hgrid, diurnal(obs[v]); color=:black, linewidth=3, label="obs")
        for (j, name) in enumerate(names) # fixed colour per run: SW has no LW_up
            m = runs[name].means
            m === nothing || all(isnan, m[v]) ||
                lines!(ax, hgrid, diurnal(m[v]); label=name, color=Makie.wong_colors()[j])
        end
        i == 1 && axislegend(ax; position=:lt, labelsize=9)
    end
    ax = CairoMakie.Axis(fig[2, 3]; title="T_s - T_a, T_m - T_a (CAS neutral)", ylabel="K")
    r = runs["CAS neutral"]
    T_a = case.forcings.T_a
    lines!(ax, hgrid, diurnal([u[5] for u in r.sol.u[1:end-1]] .- T_a); label="T_s")
    lines!(ax, hgrid, diurnal([u[4] for u in r.sol.u[1:end-1]] .- T_a); label="T_v")
    lines!(ax, hgrid, diurnal([u[7] for u in r.sol.u[1:end-1]] .- T_a); label="T_m")
    axislegend(ax; position=:lt)
    mkpath(plotsdir("exp_DAE"))
    save(plotsdir("exp_DAE", "diurnal_cycles.png"), fig)

    # AD through the stiff ODE: ForwardDiff derivative of the λE loss to r_smin (first week)
    t_end_ad = case.tspan[1] + 7 * 86400.0
    saveat_ad = filter(t -> t <= t_end_ad, case.saveat)
    n_w_ad = length(saveat_ad) - 1
    forcings_ad = map(f -> f isa AbstractVector ? f[1:n_w_ad] : f, case.forcings)
    case_ad = merge(case, (; tspan=(case.tspan[1], t_end_ad), saveat=saveat_ad, forcings=forcings_ad))
    for stability in (:neutral, :most)
        c = CASConfig(; stability, h_cas=case.p.h, C_Gsat=case.C_Gsat, α=case.α)
        prob = cas_problem(case_ad, c)
        n_w = length(case_ad.saveat) - 1
        function loss(r_smin)
            θ = similar(case.p, typeof(r_smin))
            θ .= case.p
            θ.r_smin = r_smin
            prob_θ = remake(EM.with_parameters(prob, θ); u0=typeof(r_smin).(prob.u0))
            sol = solve(prob_θ, Rodas5P(; autodiff=AutoForwardDiff()); saveat=case_ad.saveat)
            λE = EM.window_means(sol, ACCUMULATED).λE
            m = .!isnan.(obs.λE[1:n_w])
            return mean((λE[m] .- obs.λE[1:n_w][m]) .^ 2)
        end
        r0 = case.p.r_smin
        g_ad = ForwardDiff.derivative(loss, r0)
        g_fd = (loss(r0 * 1.001) - loss(r0 * 0.999)) / (0.002r0)
        println("CAS $stability: dloss/dr_smin ForwardDiff = $g_ad, central FD = $g_fd")
    end
    return runs, case
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
