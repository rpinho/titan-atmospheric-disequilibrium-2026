"""Model C: Non-parametric smoothing-spline vertical gradient + flux-uncertainty propagator.

Completely independent of photochemical production/loss assumptions P_i(z), L_i(z).
Directly estimates the local vertical diffusive flux from observed vertical profiles
f_i(z) by fitting regularized cubic smoothing splines (or weighted polynomial fallback
for sparse altitude sampling) to ln(f_i(z)) and propagating observational uncertainties,
eddy-diffusivity K_zz(z) prior uncertainty, and cross-instrument calibration offsets
via Monte Carlo resampling.
"""

from __future__ import annotations

import numpy as np
from scipy.interpolate import UnivariateSpline

from .atmosphere import (
    R_TITAN_CM,
    SPECIES,
    TitanAtmosphere,
    eddy_diffusivity_profile,
)


def _fit_smooth_ln_profile(
    z_obs_km: np.ndarray,
    ln_f: np.ndarray,
    sigma_ln_f: np.ndarray,
    z_eval_km: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    """Fit regularized spline to (z_obs_km, ln_f) and return (ln_f, d(ln_f)/dz_cm) at z_eval_km."""
    # Sort and average duplicate altitudes with inverse-variance weights
    order = np.argsort(z_obs_km)
    z_s = z_obs_km[order]
    y_s = ln_f[order]
    w_s = 1.0 / np.maximum(sigma_ln_f[order], 1e-4)

    # Collapse nearly identical altitudes (< 2 km apart) to avoid spline singularities
    z_u, y_u, w_u = [], [], []
    i = 0
    while i < len(z_s):
        j = i + 1
        while j < len(z_s) and (z_s[j] - z_s[i]) < 2.0:
            j += 1
        iv = w_s[i:j] ** 2
        z_u.append(float(np.sum(iv * z_s[i:j]) / np.sum(iv)))
        y_u.append(float(np.sum(iv * y_s[i:j]) / np.sum(iv)))
        w_u.append(float(np.sqrt(np.sum(iv))))
        i = j

    z_arr = np.asarray(z_u, dtype=np.float64)
    y_arr = np.asarray(y_u, dtype=np.float64)
    w_arr = np.asarray(w_u, dtype=np.float64)
    n_pts = len(z_arr)

    if n_pts >= 4:
        k = min(3, n_pts - 1)
        # Smoothing factor s = n_pts (chi2 ~ N) prevents overfitting noise
        spl = UnivariateSpline(z_arr, y_arr, w=w_arr, k=k, s=float(n_pts) * 1.5)
        ln_f_eval = spl(z_eval_km)
        dlnf_dz_km = spl.derivative(1)(z_eval_km)
    elif n_pts >= 2:
        deg = 1 if n_pts == 2 else 2
        coeffs = np.polyfit(z_arr, y_arr, deg=deg, w=w_arr)
        p = np.poly1d(coeffs)
        dp = np.polyder(p)
        ln_f_eval = p(z_eval_km)
        dlnf_dz_km = dp(z_eval_km)
    else:
        ln_f_eval = np.full_like(z_eval_km, y_arr[0])
        dlnf_dz_km = np.zeros_like(z_eval_km)

    # Convert d/dz from km^-1 to cm^-1
    dlnf_dz_cm = dlnf_dz_km * 1.0e-5
    return ln_f_eval, dlnf_dz_cm


def estimate_flux_spline_mc(
    atm: TitanAtmosphere,
    species_name: str,
    z_obs_km: np.ndarray,
    f_obs: np.ndarray,
    sigma_ln_f: np.ndarray,
    is_upper_inst: np.ndarray,
    z_eval_km: np.ndarray | None = None,
    fix_Kzz: bool = False,
    allow_cal_offset: bool = True,
    fixed_K0: float = 4.5,
    fixed_gamma: float = 0.50,
    log10_K0_mean: float = 4.5,
    log10_K0_std: float = 0.55,
    gamma_mean: float = 0.50,
    gamma_std: float = 0.08,
    delta_cal_std: float = 0.15,
    n_mc: int = 300,
    seed: int = 101,
) -> dict[str, float]:
    """Non-parametric Monte Carlo diffusive-flux estimator (Model C).

    Evaluates surface-equivalent downward flux:
        Phi_down(z) = (r/R_T)^2 * n(z) * [(K_zz + D) * df/dz + D * beta * f]
    averaged over z_eval_km (default: 200-450 km, below main photolysis peak and above
    tropopause cold trap, where steady-state downward transport flux is cleanest).
    """
    if z_eval_km is None:
        z_eval_km = np.array([200.0, 250.0, 300.0, 350.0, 400.0], dtype=np.float64)

    rng = np.random.default_rng(seed)
    sp = SPECIES[species_name]
    ln_f_base = np.log(f_obs)

    # Pre-interpolate background properties at z_eval_km
    r_eval = np.interp(z_eval_km, atm.z_km, atm.r_cm)
    r_ratio2 = (r_eval / R_TITAN_CM) ** 2
    n_eval = np.interp(z_eval_km, atm.z_km, atm.n_cm3)
    D_eval = np.interp(z_eval_km, atm.z_km, atm.molecular_diffusion(species_name))
    H_i_eval = np.interp(z_eval_km, atm.z_km, atm.species_scale_height(species_name))
    H_a_eval = np.interp(z_eval_km, atm.z_km, atm.H_a_cm)
    dlnT_eval = np.interp(z_eval_km, atm.z_km, atm.dlnT_dz)
    beta_eval = (1.0 / H_i_eval) - (1.0 / H_a_eval) + sp.alpha_T * dlnT_eval

    phi_down_draws = np.empty(n_mc, dtype=np.float64)
    grad_draws = np.empty(n_mc, dtype=np.float64)

    for m in range(n_mc):
        noise = rng.normal(0.0, sigma_ln_f)
        cal = rng.normal(0.0, delta_cal_std) if allow_cal_offset else 0.0
        ln_f_m = ln_f_base + noise - np.where(is_upper_inst, cal, 0.0)

        ln_f_ev, dlnf_dz_cm = _fit_smooth_ln_profile(z_obs_km, ln_f_m, sigma_ln_f, z_eval_km)
        f_ev = np.exp(np.clip(ln_f_ev, -40.0, 0.0))
        df_dz = f_ev * dlnf_dz_cm

        if fix_Kzz:
            K0_m, gam_m = fixed_K0, fixed_gamma
        else:
            K0_m = float(np.clip(rng.normal(log10_K0_mean, log10_K0_std), 2.8, 5.8))
            gam_m = float(np.clip(rng.normal(gamma_mean, gamma_std), 0.25, 0.80))

        K_full = eddy_diffusivity_profile(atm, log10_K0=K0_m, gamma=gam_m)
        K_ev = np.interp(z_eval_km, atm.z_km, K_full)

        # Surface-equivalent downward flux [1e10 cm^-2 s^-1]
        phi_down_z = r_ratio2 * n_eval * ((K_ev + D_eval) * df_dz + D_eval * beta_eval * f_ev)
        # Use median across evaluation altitudes for robustness against local spline kinks
        phi_down_draws[m] = float(np.median(phi_down_z)) / 1.0e10
        grad_draws[m] = float(np.median(dlnf_dz_cm)) * 1.0e7  # per 100 km

    p_downward = float(np.mean(phi_down_draws > 0.0))
    med = float(np.median(phi_down_draws))
    q025 = float(np.percentile(phi_down_draws, 2.5))
    q975 = float(np.percentile(phi_down_draws, 97.5))
    iqr = float(np.percentile(phi_down_draws, 75.0) - np.percentile(phi_down_draws, 25.0))
    z_score = med / (iqr / 1.349 + 1e-12)

    return {
        "phi_down_median_1e10": med,
        "phi_down_ci95_low_1e10": q025,
        "phi_down_ci95_high_1e10": q975,
        "p_downward": p_downward,
        "z_score_robust": float(z_score),
        "dlnf_per_100km_median": float(np.median(grad_draws)),
    }
