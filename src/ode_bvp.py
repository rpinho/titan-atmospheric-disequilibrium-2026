"""Model A: Steady-state 1D spherical-shell eddy + molecular diffusion ODE/BVP solver.

Solves the 1D steady-state continuity equation on Titan (0 - 1250 km):
    (1 / r^2) d/dz (r^2 Phi_i(z)) = P_i(z) - L_i(z) n(z) f_i(z) - L_cond(z)
where:
    Phi_i(z) = -n(z) (K_zz(z) + D_i(z)) df_i/dz
               -n(z) D_i(z) (1/H_i - 1/H_a + alpha_T/T dT/dz) f_i(z)

Implements:
1. Conservative Scharfetter-Gummel finite-volume tridiagonal solver (fast, positivity-preserving).
2. Independent scipy.integrate.solve_bvp verification solver.
3. Exact analytical constant-K_zz benchmark solution.
4. Profile-likelihood / nonlinear least-squares inversion for surface sink flux Phi_sink.
"""

from __future__ import annotations

from dataclasses import dataclass
import numpy as np
from scipy.integrate import solve_bvp
from scipy.linalg import solve_banded
from scipy.optimize import least_squares

from .atmosphere import (
    R_TITAN_CM,
    SPECIES,
    TitanAtmosphere,
    eddy_diffusivity_profile,
)


def _bernoulli(x: np.ndarray) -> np.ndarray:
    """Stable Bernoulli function B(x) = x / (exp(x) - 1)."""
    x = np.asarray(x, dtype=np.float64)
    out = np.empty_like(x)
    small = np.abs(x) < 1e-5
    xs = x[small]
    out[small] = 1.0 - 0.5 * xs + (xs ** 2) / 12.0 - (xs ** 4) / 720.0

    # For large positive x, B(x) -> 0; for large negative x, B(x) -> -x
    big = ~small
    xb = x[big]
    pos = xb > 50.0
    neg = xb < -50.0
    mid = ~(pos | neg)

    res = np.empty_like(xb)
    res[pos] = 0.0
    res[neg] = -xb[neg]
    xm = xb[mid]
    res[mid] = xm / np.expm1(xm)
    out[big] = res
    return out


def default_photochem_profiles(
    atm: TitanAtmosphere,
    species_name: str,
    prod_col_surf: float,
) -> tuple[np.ndarray, np.ndarray]:
    """Parameterized 1D photochemical production P(z) [cm^-3 s^-1] and chemical loss L(z) [s^-1].

    Normalized so that column-integrated production referenced to Titan's surface equals
    prod_col_surf [cm^-2 s^-1]:
        int_0^{z_top} (r/R_T)^2 P(z) dz = prod_col_surf.

    Vertical production kernels follow Titan photochemical models (Wilson & Atreya 2004;
    Lavvas et al. 2008; Krasnopolsky 2009; Strobel 2010; Vuitton et al. 2019):
    - H2: broad methane-photolysis production peaking in mesosphere/thermosphere (600-950 km)
          with secondary stratospheric tail (~250-500 km); negligible net chemical loss.
    - C2H2: produced in upper stratosphere/mesosphere/thermosphere (400-900 km);
          mild photochemical loss (polymerization/haze) in lower-mid stratosphere.
    - C2H6: produced via CH3+CH3 recombination in stratosphere/mesosphere (200-700 km);
          very long chemical lifetime (minimal chemical loss, dominated by condensation).
    """
    z = atm.z_km
    r_ratio2 = (atm.r_cm / R_TITAN_CM) ** 2

    if species_name == "H2":
        # Two-layer CH4 photolysis kernel: main mesosphere/thermosphere + stratospheric tail
        kernel = (
            0.80 * np.exp(-0.5 * ((z - 750.0) / 170.0) ** 2)
            + 0.20 * np.exp(-0.5 * ((z - 350.0) / 110.0) ** 2)
        )
        # Negligible chemical loss below thermosphere
        L = np.zeros_like(z)
    elif species_name == "C2H2":
        kernel = (
            0.70 * np.exp(-0.5 * ((z - 620.0) / 150.0) ** 2)
            + 0.30 * np.exp(-0.5 * ((z - 300.0) / 90.0) ** 2)
        )
        # Photochemical polymerization/haze loss rate in stratosphere/mesosphere [s^-1]
        L = 2.0e-11 * np.exp(-0.5 * ((z - 350.0) / 180.0) ** 2)
    elif species_name == "C2H6":
        kernel = (
            0.65 * np.exp(-0.5 * ((z - 450.0) / 160.0) ** 2)
            + 0.35 * np.exp(-0.5 * ((z - 220.0) / 80.0) ** 2)
        )
        # Very long lifetime (~10^11 - 10^12 s)
        L = 1.0e-12 * np.exp(-0.5 * ((z - 400.0) / 200.0) ** 2)
    else:
        raise ValueError(f"Unknown species: {species_name}")

    # Normalize kernel so int (r/R_T)^2 P(z) dz = prod_col_surf
    integral = float(np.trapezoid(r_ratio2 * kernel, atm.z_cm))
    P = kernel * (prod_col_surf / integral)
    return P, L


@dataclass
class SteadyStateSolution:
    z_km: np.ndarray
    f_vmr: np.ndarray               # Mixing ratio profile f_i(z)
    flux_cm2s: np.ndarray           # Local vertical flux Phi_i(z) [cm^-2 s^-1]
    flux_surf_equiv: np.ndarray     # (r/R_T)^2 Phi_i(z) [cm^-2 s^-1]
    phi_sink_actual: float          # -Phi_i(0) [cm^-2 s^-1] (positive = downward sink)
    phi_esc_actual: float           # (r_top/R_T)^2 Phi_i(z_top) [cm^-2 s^-1]
    phi_cond_col: float             # Column-integrated condensation sink [cm^-2 s^-1]
    valid: bool
    mass_balance_rel_err: float


def solve_steady_state_fv(
    atm: TitanAtmosphere,
    species_name: str,
    K_zz: np.ndarray,
    P_vol: np.ndarray,
    L_rate: np.ndarray,
    phi_sink_surf: float = 0.0,
    v_dep_surf: float | None = None,
    v_esc_top: float = 0.0,
    lambda_cond: float = 0.0,
    max_cond_iter: int = 30,
) -> SteadyStateSolution:
    """Solve 1D steady-state diffusion-photochemistry equation via Scharfetter-Gummel FV.

    Parameters
    ----------
    atm : TitanAtmosphere
        Background atmosphere on uniform altitude grid.
    species_name : str
        'H2', 'C2H2', or 'C2H6'.
    K_zz : np.ndarray
        Eddy diffusivity profile [cm^2/s].
    P_vol : np.ndarray
        Volumetric photochemical production rate [cm^-3 s^-1].
    L_rate : np.ndarray
        First-order chemical loss frequency [s^-1].
    phi_sink_surf : float
        Prescribed downward surface sink flux [cm^-2 s^-1] (used if v_dep_surf is None).
    v_dep_surf : float | None
        Optional surface deposition velocity [cm/s] (Robin BC: Phi(0) = -v_dep * n(0) * f(0)).
        If provided, overrides phi_sink_surf and guarantees strict positivity.
    v_esc_top : float
        Upper-boundary effusion/escape velocity [cm/s] (Phi(z_top) = v_esc * n_top * f_top).
    lambda_cond : float
        Condensation relaxation frequency [s^-1] when f(z) > f_sat(z) (for condensable species).
    """
    sp = SPECIES[species_name]
    N = len(atm.z_cm)
    dz = float(atm.z_cm[1] - atm.z_cm[0])
    r2 = atm.r_cm ** 2
    n = atm.n_cm3

    D = atm.molecular_diffusion(species_name)
    H_i = atm.species_scale_height(species_name)
    beta = (1.0 / H_i) - (1.0 / atm.H_a_cm) + sp.alpha_T * atm.dlnT_dz

    # Interface coefficients (geometric/arithmetic averages at j+1/2)
    A_node = r2 * n * (K_zz + D)
    B_node = r2 * n * D * beta
    A_half = np.sqrt(A_node[:-1] * A_node[1:])
    # Ratio B/A = D*beta / (K+D) interpolated arithmetically for stability
    ratio_node = (D * beta) / (K_zz + D)
    ratio_half = 0.5 * (ratio_node[:-1] + ratio_node[1:])
    Pe_half = ratio_half * dz

    # Flux at interface j+1/2: F_{j+1/2} = c_plus[j] * f[j+1] - c_minus[j] * f[j]
    # where F = -A/dz * [B(-Pe)*f_{j+1} - B(+Pe)*f_j]
    scale_half = A_half / dz
    c_plus = -scale_half * _bernoulli(-Pe_half)   # coeff of f[j+1] in F_{j+1/2}
    c_minus = -scale_half * _bernoulli(Pe_half)   # coeff of -f[j] in F_{j+1/2} -> +(-c_minus)*f[j]

    # Cell volume weights (trapezoidal: half-cells at boundaries)
    w = np.full(N, dz, dtype=np.float64)
    w[0] = 0.5 * dz
    w[-1] = 0.5 * dz
    vol = r2 * w

    f_sat = atm.saturation_vmr(species_name)
    cond_active = np.zeros(N, dtype=bool)

    def _assemble_and_solve(active_mask: np.ndarray) -> np.ndarray:
        # Banded matrix ab for solve_banded((1, 1), ab, rhs)
        # ab[0, j+1] = upper diag (row j, col j+1)
        # ab[1, j]   = main diag  (row j, col j)
        # ab[2, j-1] = lower diag (row j, col j-1)
        ab = np.zeros((3, N), dtype=np.float64)
        rhs = vol * P_vol

        # Equation for row j: F_{j+1/2} - F_{j-1/2} + vol[j] * L_eff[j] * n[j] * f[j] = rhs[j]
        # F_{j+1/2} = c_plus[j] * f[j+1] - c_minus[j] * f[j]
        # -F_{j-1/2} = -c_plus[j-1] * f[j] + c_minus[j-1] * f[j-1]

        # Interior + boundary contributions from F_{j+1/2} (j = 0 .. N-2)
        ab[0, 1:] += c_plus
        ab[1, :-1] -= c_minus

        # Contributions from -F_{j-1/2} (j = 1 .. N-1)
        ab[1, 1:] -= c_plus
        ab[2, :-1] += c_minus

        # Chemical loss
        ab[1, :] += vol * L_rate * n

        # Condensation sink: L_cond = lambda_cond * n * (f - f_sat) where active
        if lambda_cond > 0.0 and sp.condensable and np.any(active_mask):
            ab[1, active_mask] += vol[active_mask] * lambda_cond * n[active_mask]
            rhs[active_mask] += vol[active_mask] * lambda_cond * n[active_mask] * f_sat[active_mask]

        # Bottom BC: -F_bot on LHS, where F_bot = r0^2 * Phi(0)
        if v_dep_surf is not None:
            # Phi(0) = -v_dep * n(0) * f(0) => -F_bot = +r0^2 * v_dep * n(0) * f(0)
            ab[1, 0] += r2[0] * v_dep_surf * n[0]
        else:
            # Phi(0) = -phi_sink_surf => -F_bot = +r0^2 * phi_sink_surf -> move to RHS
            rhs[0] -= r2[0] * phi_sink_surf

        # Top BC: +F_top on LHS, where F_top = r_top^2 * v_esc_top * n_top * f_top
        ab[1, -1] += r2[-1] * v_esc_top * n[-1]

        return solve_banded((1, 1), ab, rhs)

    f = _assemble_and_solve(cond_active)
    if lambda_cond > 0.0 and sp.condensable:
        for _ in range(max_cond_iter):
            new_active = f > f_sat
            if np.array_equal(new_active, cond_active):
                break
            cond_active = new_active
            f = _assemble_and_solve(cond_active)

    # Reconstruct fluxes at interfaces and nodes
    F_half = c_plus * f[1:] - c_minus * f[:-1]
    if v_dep_surf is not None:
        F_bot = -r2[0] * v_dep_surf * n[0] * f[0]
    else:
        F_bot = -r2[0] * phi_sink_surf
    F_top = r2[-1] * v_esc_top * n[-1] * f[-1]

    F_node = np.empty(N, dtype=np.float64)
    F_node[0] = F_bot
    F_node[-1] = F_top
    F_node[1:-1] = 0.5 * (F_half[:-1] + F_half[1:])

    flux_cm2s = F_node / r2
    flux_surf_equiv = F_node / (R_TITAN_CM ** 2)

    phi_sink_actual = float(-F_bot / (R_TITAN_CM ** 2))
    phi_esc_actual = float(F_top / (R_TITAN_CM ** 2))
    cond_rate = np.where(cond_active, lambda_cond * n * np.maximum(0.0, f - f_sat), 0.0)
    phi_cond_col = float(np.sum(vol * cond_rate) / (R_TITAN_CM ** 2))

    # Global mass balance check
    prod_col = float(np.sum(vol * P_vol) / (R_TITAN_CM ** 2))
    loss_col = float(np.sum(vol * L_rate * n * f) / (R_TITAN_CM ** 2))
    denom = max(abs(prod_col), abs(phi_esc_actual), abs(phi_sink_actual), 1.0)
    mass_err = abs((phi_esc_actual + phi_sink_actual + loss_col + phi_cond_col) - prod_col) / denom

    valid = bool(np.all(np.isfinite(f)) and np.all(f > 0.0))

    return SteadyStateSolution(
        z_km=atm.z_km,
        f_vmr=f,
        flux_cm2s=flux_cm2s,
        flux_surf_equiv=flux_surf_equiv,
        phi_sink_actual=phi_sink_actual,
        phi_esc_actual=phi_esc_actual,
        phi_cond_col=phi_cond_col,
        valid=valid,
        mass_balance_rel_err=mass_err,
    )


def solve_steady_state_bvp_crosscheck(
    atm: TitanAtmosphere,
    species_name: str,
    K_zz: np.ndarray,
    P_vol: np.ndarray,
    L_rate: np.ndarray,
    phi_sink_surf: float = 0.0,
    v_esc_top: float = 0.0,
) -> np.ndarray:
    """Independent scipy.integrate.solve_bvp solver for numerical verification (non-condensable)."""
    sp = SPECIES[species_name]
    D = atm.molecular_diffusion(species_name)
    H_i = atm.species_scale_height(species_name)
    beta = (1.0 / H_i) - (1.0 / atm.H_a_cm) + sp.alpha_T * atm.dlnT_dz

    z_cm = atm.z_cm
    r2 = atm.r_cm ** 2
    A_arr = r2 * atm.n_cm3 * (K_zz + D)
    B_arr = r2 * atm.n_cm3 * D * beta
    P_arr = r2 * P_vol
    Ln_arr = r2 * L_rate * atm.n_cm3

    # State y = [f, F_scaled], where F_scaled = (r^2 * Phi) / F_ref
    F_ref = (R_TITAN_CM ** 2) * 1.0e10

    def ode(z, y):
        f_val, F_sc = y[0], y[1]
        A_z = np.interp(z, z_cm, A_arr)
        B_z = np.interp(z, z_cm, B_arr)
        P_z = np.interp(z, z_cm, P_arr)
        Ln_z = np.interp(z, z_cm, Ln_arr)
        df_dz = -(F_sc * F_ref + B_z * f_val) / A_z
        dF_sc_dz = (P_z - Ln_z * f_val) / F_ref
        return np.vstack([df_dz, dF_sc_dz])

    def bc(ya, yb):
        bc_bot = ya[1] + (r2[0] * phi_sink_surf) / F_ref
        bc_top = yb[1] - (r2[-1] * v_esc_top * atm.n_cm3[-1] * yb[0]) / F_ref
        return np.array([bc_bot, bc_top])

    # Initial guess from FV solver
    fv = solve_steady_state_fv(
        atm, species_name, K_zz, P_vol, L_rate,
        phi_sink_surf=phi_sink_surf, v_esc_top=v_esc_top,
    )
    y_init = np.vstack([fv.f_vmr, (fv.flux_cm2s * r2) / F_ref])
    res = solve_bvp(ode, bc, z_cm, y_init, tol=1e-4, max_nodes=3000)
    if not res.success:
        raise RuntimeError(f"solve_bvp failed: {res.message}")
    return res.sol(z_cm)[0]


def forward_model_profile(
    atm: TitanAtmosphere,
    species_name: str,
    phi_sink_1e10: float,
    log10_K0: float = 4.0,
    gamma: float = 0.50,
    log10_K_trop: float = 3.5,
    log10_K_max: float = 8.2,
    prod_col_1e10: float = 2.2,
    v_esc_top: float | None = None,
    log10_lambda_cond: float = -6.0,
) -> SteadyStateSolution:
    """High-level forward model mapping physical parameters -> steady-state vertical profile.

    Note on H2 escape velocity:
    At z_top = 1250 km, typical Jeans + suprathermal H2 escape velocity is ~2.0-3.5e4 cm/s,
    yielding escape flux ~1.0-1.3e10 cm^-2 s^-1 (referenced to surface) when f_H2(1250) ~ 4e-3.
    For C2H2 and C2H6, escape is negligible (v_esc_top = 0), and condensation operates in the
    tropopause cold trap with relaxation frequency lambda_cond = 10^log10_lambda_cond [s^-1].
    """
    K_zz = eddy_diffusivity_profile(
        atm,
        log10_K0=log10_K0,
        gamma=gamma,
        log10_K_trop=log10_K_trop,
        log10_K_max=log10_K_max,
    )
    P_vol, L_rate = default_photochem_profiles(atm, species_name, prod_col_1e10 * 1.0e10)

    if v_esc_top is None:
        v_esc_top = 2.5e4 if species_name == "H2" else 0.0

    lambda_cond = (10.0 ** log10_lambda_cond) if SPECIES[species_name].condensable else 0.0

    return solve_steady_state_fv(
        atm=atm,
        species_name=species_name,
        K_zz=K_zz,
        P_vol=P_vol,
        L_rate=L_rate,
        phi_sink_surf=phi_sink_1e10 * 1.0e10,
        v_esc_top=v_esc_top,
        lambda_cond=lambda_cond,
    )


def fit_profile_model_a(
    atm: TitanAtmosphere,
    species_name: str,
    z_obs_km: np.ndarray,
    f_obs: np.ndarray,
    sigma_ln_f: np.ndarray,
    is_upper_inst: np.ndarray,
    fix_Kzz: bool = False,
    allow_cal_offset: bool = True,
    fixed_K0: float = 4.5,
    fixed_gamma: float = 0.50,
) -> dict[str, float]:
    """Model A profile-likelihood / NLLS fit comparing H0 (Phi_sink=0) vs H1 (Phi_sink>=0).

    Parameters
    ----------
    is_upper_inst : np.ndarray of bool
        Mask identifying upper-atmosphere instrument points (e.g. Cassini INMS) that may carry
        a cross-instrument multiplicative calibration offset delta_cal in ln(f).
    """
    ln_f_obs = np.log(f_obs)

    def _predict_ln_f(theta: np.ndarray, free_sink: bool) -> tuple[np.ndarray, bool]:
        idx = 0
        if free_sink:
            phi_sink = theta[idx]; idx += 1
        else:
            phi_sink = 0.0

        if fix_Kzz:
            log10_K0, gamma = fixed_K0, fixed_gamma
        else:
            log10_K0, gamma = theta[idx], theta[idx + 1]; idx += 2

        prod_extra = theta[idx]; idx += 1  # prod_col = phi_sink + prod_extra (guarantees balance)
        if species_name == "H2":
            log10_vesc = theta[idx]; idx += 1
            v_esc = 10.0 ** log10_vesc
            log10_lcond = -6.0
        else:
            v_esc = 0.0
            log10_lcond = theta[idx]; idx += 1

        if allow_cal_offset:
            delta_cal = theta[idx]; idx += 1
        else:
            delta_cal = 0.0

        sol = forward_model_profile(
            atm=atm,
            species_name=species_name,
            phi_sink_1e10=phi_sink,
            log10_K0=log10_K0,
            gamma=gamma,
            prod_col_1e10=phi_sink + prod_extra,
            v_esc_top=v_esc,
            log10_lambda_cond=log10_lcond,
        )
        if not sol.valid:
            return np.full_like(z_obs_km, -1e6), False
        ln_pred = np.log(np.interp(z_obs_km, atm.z_km, sol.f_vmr))
        ln_pred = ln_pred + np.where(is_upper_inst, delta_cal, 0.0)
        return ln_pred, True

    def _fit_hypothesis(free_sink: bool, x0_h0_hint: np.ndarray | None = None) -> dict[str, float]:
        x0, lb, ub = [], [], []
        if free_sink:
            x0.append(0.01); lb.append(0.0); ub.append(5.0)
        if not fix_Kzz:
            x0.extend([4.0, 0.50]); lb.extend([3.0, 0.30]); ub.extend([5.6, 0.75])
        if species_name == "H2":
            x0.append(1.1); lb.append(0.3); ub.append(3.5)
            x0.append(np.log10(2.5e4)); lb.append(3.4); ub.append(5.2)
        else:
            x0.append(0.5); lb.append(0.02); ub.append(5.0)
            x0.append(-6.0); lb.append(-10.0); ub.append(-3.0)
        if allow_cal_offset:
            x0.append(0.0); lb.append(-0.45); ub.append(0.45)

        starts = [np.asarray(x0, dtype=np.float64)]
        if free_sink and x0_h0_hint is not None:
            s_from_h0 = np.concatenate([[1e-4], x0_h0_hint])
            starts.append(np.clip(s_from_h0, np.asarray(lb) + 1e-6, np.asarray(ub) - 1e-6))
            if not fix_Kzz:
                s_hi = s_from_h0.copy()
                s_hi[0] = 1.2
                s_hi[1] = min(5.0, ub[1] - 0.05)
                starts.append(np.clip(s_hi, np.asarray(lb) + 1e-6, np.asarray(ub) - 1e-6))

        def residuals(theta):
            ln_pred, ok = _predict_ln_f(theta, free_sink)
            if not ok:
                return np.full(len(z_obs_km) + (1 if allow_cal_offset else 0) + (0 if fix_Kzz else 2), 1e3)
            res_list = [(ln_pred - ln_f_obs) / sigma_ln_f]
            idx = 1 if free_sink else 0
            if not fix_Kzz:
                res_list.append(np.array([(theta[idx] - 4.5) / 0.55, (theta[idx + 1] - 0.50) / 0.08]))
                idx += 2
            if allow_cal_offset:
                res_list.append(np.array([theta[-1] / 0.15]))
            return np.concatenate(res_list)

        best_res = None
        for st in starts:
            r = least_squares(residuals, st, bounds=(lb, ub), method="trf", ftol=1e-6, xtol=1e-6, max_nfev=300)
            if best_res is None or r.cost < best_res.cost:
                best_res = r
        res = best_res
        ln_pred, ok = _predict_ln_f(res.x, free_sink)
        chi2_data = float(np.sum(((ln_pred - ln_f_obs) / sigma_ln_f) ** 2)) if ok else 1e9
        chi2_tot = float(np.sum(res.fun ** 2))
        k_params = len(x0)
        n_obs = len(z_obs_km)
        return {
            "chi2_data": chi2_data,
            "chi2_tot": chi2_tot,
            "aic": chi2_tot + 2.0 * k_params,
            "bic": chi2_tot + k_params * np.log(max(n_obs, 1)),
            "phi_sink_1e10": float(res.x[0]) if free_sink else 0.0,
            "k_params": k_params,
            "x_best": res.x,
            "success": bool(res.success and ok),
        }

    r0 = _fit_hypothesis(free_sink=False)
    r1 = _fit_hypothesis(free_sink=True, x0_h0_hint=r0["x_best"])
    delta_chi2 = max(0.0, r0["chi2_tot"] - r1["chi2_tot"])
    delta_bic = r0["bic"] - r1["bic"]  # positive favors H1
    return {
        "phi_sink_hat_1e10": r1["phi_sink_1e10"],
        "chi2_h0": r0["chi2_tot"],
        "chi2_h1": r1["chi2_tot"],
        "chi2_data_h0": r0["chi2_data"],
        "chi2_data_h1": r1["chi2_data"],
        "delta_chi2": delta_chi2,
        "delta_bic": delta_bic,
        "approx_ln_bf_bic": 0.5 * delta_bic,
    }
