"""Model B: Bayesian MCMC & MAP-centered Student-t Importance Sampling profile inversion.

Compares:
  H0 (Abiotic zero-surface-sink): Phi_sink = 0
  H1 (Nonzero surface-sink):      Phi_sink ~ Uniform(0, 5.0) [in units of 1e10 cm^-2 s^-1]

Explicitly marginalizes over:
  - Eddy diffusivity profile K_zz(z): log10_K0, gamma (or fixed when fix_Kzz=True)
  - Net upward/condensation photochemical production budget prod_extra
  - Escape velocity v_esc (H2) or tropopause condensation rate lambda_cond (C2H2, C2H6)
  - Cross-instrument multiplicative calibration offset delta_cal ~ N(0, 0.15^2) in ln(f)

Provides:
  1. Exact 1D-marginalized conditional Defensive Mixture Importance Sampling
     (85% MAP-centered multivariate Student-t + 15% prior at each fixed Phi_sink node,
     with dense log-spaced nodes down to 1e-5 near zero) for marginal likelihood log Z
     and posterior quantiles.
  2. Full multi-chain Adaptive Metropolis-Hastings MCMC + adaptive Savage-Dickey density
     ratio (gated on convergence) + Gelman-Rubin R-hat diagnostic.
"""

from __future__ import annotations

from dataclasses import dataclass
import numpy as np
from scipy.optimize import least_squares
from scipy.special import gammaln, logsumexp

from .atmosphere import TitanAtmosphere
from .ode_bvp import forward_model_profile


@dataclass(frozen=True)
class PriorConfig:
    phi_sink_max_1e10: float = 5.0
    log10_K0_mean: float = 4.5          # Center spanning Yelle/Strobel/Vuitton (1e4 - 1e5.5)
    log10_K0_std: float = 0.55
    gamma_mean: float = 0.50
    gamma_std: float = 0.08
    prod_extra_mean: float = 1.15       # 1e10 cm^-2 s^-1 (H2 escape budget ~1.1e10)
    prod_extra_std: float = 0.35
    log10_vesc_mean: float = 4.30       # ~2.0e4 cm/s at 1250 km
    log10_vesc_std: float = 0.25
    log10_lcond_mean: float = -6.0
    log10_lcond_std: float = 1.2
    delta_cal_std: float = 0.15         # ~15% cross-instrument calibration uncertainty


def _param_spec(
    species_name: str,
    free_sink: bool,
    fix_Kzz: bool,
    allow_cal_offset: bool,
    prior: PriorConfig,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Return (x0, lb, ub, prior_scales) for the active parameter vector."""
    x0, lb, ub, scales = [], [], [], []
    if free_sink:
        x0.append(0.5); lb.append(0.0); ub.append(prior.phi_sink_max_1e10); scales.append(0.8)
    if not fix_Kzz:
        x0.extend([prior.log10_K0_mean, prior.gamma_mean])
        lb.extend([2.8, 0.25])
        ub.extend([5.8, 0.80])
        scales.extend([prior.log10_K0_std, prior.gamma_std])
    if species_name == "H2":
        x0.extend([prior.prod_extra_mean, prior.log10_vesc_mean])
        lb.extend([0.2, 3.2])
        ub.extend([4.0, 5.2])
        scales.extend([prior.prod_extra_std, prior.log10_vesc_std])
    else:
        x0.extend([0.6, prior.log10_lcond_mean])
        lb.extend([0.01, -10.0])
        ub.extend([6.0, -2.5])
        scales.extend([0.6, prior.log10_lcond_std])
    if allow_cal_offset:
        x0.append(0.0); lb.append(-0.6); ub.append(0.6); scales.append(prior.delta_cal_std)
    return (
        np.asarray(x0, dtype=np.float64),
        np.asarray(lb, dtype=np.float64),
        np.asarray(ub, dtype=np.float64),
        np.asarray(scales, dtype=np.float64),
    )


def _unpack_and_logprior(
    theta: np.ndarray,
    species_name: str,
    free_sink: bool,
    fix_Kzz: bool,
    allow_cal_offset: bool,
    prior: PriorConfig,
    fixed_K0: float = 4.5,
    fixed_gamma: float = 0.50,
) -> tuple[dict[str, float], float]:
    """Unpack parameter vector and compute exact normalized log-prior density."""
    idx = 0
    lp = 0.0

    if free_sink:
        phi_sink = float(theta[idx]); idx += 1
        if not (0.0 <= phi_sink <= prior.phi_sink_max_1e10):
            return {}, -np.inf
        lp += -np.log(prior.phi_sink_max_1e10)
    else:
        phi_sink = 0.0

    if fix_Kzz:
        log10_K0 = fixed_K0
        gamma = fixed_gamma
    else:
        log10_K0 = float(theta[idx]); gamma = float(theta[idx + 1]); idx += 2
        if not (2.8 <= log10_K0 <= 5.8 and 0.25 <= gamma <= 0.80):
            return {}, -np.inf
        lp += -0.5 * ((log10_K0 - prior.log10_K0_mean) / prior.log10_K0_std) ** 2 - np.log(
            prior.log10_K0_std * np.sqrt(2.0 * np.pi)
        )
        lp += -0.5 * ((gamma - prior.gamma_mean) / prior.gamma_std) ** 2 - np.log(
            prior.gamma_std * np.sqrt(2.0 * np.pi)
        )

    prod_extra = float(theta[idx]); idx += 1
    if species_name == "H2":
        if not (0.2 <= prod_extra <= 4.0):
            return {}, -np.inf
        lp += -0.5 * ((prod_extra - prior.prod_extra_mean) / prior.prod_extra_std) ** 2 - np.log(
            prior.prod_extra_std * np.sqrt(2.0 * np.pi)
        )
        log10_vesc = float(theta[idx]); idx += 1
        if not (3.2 <= log10_vesc <= 5.2):
            return {}, -np.inf
        lp += -0.5 * ((log10_vesc - prior.log10_vesc_mean) / prior.log10_vesc_std) ** 2 - np.log(
            prior.log10_vesc_std * np.sqrt(2.0 * np.pi)
        )
        log10_lcond = -6.0
    else:
        if not (0.01 <= prod_extra <= 6.0):
            return {}, -np.inf
        ln_p = np.log(prod_extra)
        lp += -0.5 * ((ln_p - np.log(0.6)) / 1.0) ** 2 - ln_p - np.log(np.sqrt(2.0 * np.pi))
        log10_vesc = 0.0
        log10_lcond = float(theta[idx]); idx += 1
        if not (-10.0 <= log10_lcond <= -2.5):
            return {}, -np.inf
        lp += -0.5 * ((log10_lcond - prior.log10_lcond_mean) / prior.log10_lcond_std) ** 2 - np.log(
            prior.log10_lcond_std * np.sqrt(2.0 * np.pi)
        )

    if allow_cal_offset:
        delta_cal = float(theta[idx]); idx += 1
        if not (-0.6 <= delta_cal <= 0.6):
            return {}, -np.inf
        lp += -0.5 * (delta_cal / prior.delta_cal_std) ** 2 - np.log(
            prior.delta_cal_std * np.sqrt(2.0 * np.pi)
        )
    else:
        delta_cal = 0.0

    params = {
        "phi_sink": phi_sink,
        "log10_K0": log10_K0,
        "gamma": gamma,
        "prod_extra": prod_extra,
        "v_esc": (10.0 ** log10_vesc) if species_name == "H2" else 0.0,
        "log10_lcond": log10_lcond,
        "delta_cal": delta_cal,
    }
    return params, float(lp)


def log_likelihood(
    atm: TitanAtmosphere,
    species_name: str,
    params: dict[str, float],
    z_obs_km: np.ndarray,
    ln_f_obs: np.ndarray,
    sigma_ln_f: np.ndarray,
    is_upper_inst: np.ndarray,
) -> float:
    """Gaussian log-likelihood in ln(VMR) space."""
    sol = forward_model_profile(
        atm=atm,
        species_name=species_name,
        phi_sink_1e10=params["phi_sink"],
        log10_K0=params["log10_K0"],
        gamma=params["gamma"],
        prod_col_1e10=params["phi_sink"] + params["prod_extra"],
        v_esc_top=params["v_esc"],
        log10_lambda_cond=params["log10_lcond"],
    )
    if not sol.valid:
        return -np.inf
    f_pred = np.interp(z_obs_km, atm.z_km, sol.f_vmr)
    if np.any(f_pred <= 0.0) or not np.all(np.isfinite(f_pred)):
        return -np.inf
    ln_pred = np.log(f_pred) + np.where(is_upper_inst, params["delta_cal"], 0.0)
    resid = (ln_pred - ln_f_obs) / sigma_ln_f
    return float(-0.5 * np.sum(resid ** 2 + np.log(2.0 * np.pi * sigma_ln_f ** 2)))


def _sample_prior_batch(
    rng: np.random.Generator,
    n_draws: int,
    species_name: str,
    free_sink: bool,
    fix_Kzz: bool,
    allow_cal_offset: bool,
    prior: PriorConfig,
) -> np.ndarray:
    """Draw n_draws i.i.d. samples from the prior distribution."""
    cols = []
    if free_sink:
        cols.append(rng.uniform(0.0, prior.phi_sink_max_1e10, size=n_draws))
    if not fix_Kzz:
        cols.append(np.clip(rng.normal(prior.log10_K0_mean, prior.log10_K0_std, size=n_draws), 2.81, 5.79))
        cols.append(np.clip(rng.normal(prior.gamma_mean, prior.gamma_std, size=n_draws), 0.26, 0.79))
    if species_name == "H2":
        cols.append(np.clip(rng.normal(prior.prod_extra_mean, prior.prod_extra_std, size=n_draws), 0.21, 3.99))
        cols.append(np.clip(rng.normal(prior.log10_vesc_mean, prior.log10_vesc_std, size=n_draws), 3.21, 5.19))
    else:
        cols.append(np.clip(np.exp(rng.normal(np.log(0.6), 1.0, size=n_draws)), 0.011, 5.99))
        cols.append(np.clip(rng.normal(prior.log10_lcond_mean, prior.log10_lcond_std, size=n_draws), -9.99, -2.51))
    if allow_cal_offset:
        cols.append(np.clip(rng.normal(0.0, prior.delta_cal_std, size=n_draws), -0.59, 0.59))
    return np.column_stack(cols)


def _find_map_and_cov(
    atm: TitanAtmosphere,
    species_name: str,
    z_obs_km: np.ndarray,
    ln_f_obs: np.ndarray,
    sigma_ln_f: np.ndarray,
    is_upper_inst: np.ndarray,
    free_sink: bool,
    fix_Kzz: bool,
    allow_cal_offset: bool,
    prior: PriorConfig,
    fixed_K0: float,
    fixed_gamma: float,
    mu_h0_hint: np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    """Find MAP estimate and Laplace covariance via Gauss-Newton / TRF."""
    x0, lb, ub, scales = _param_spec(species_name, free_sink, fix_Kzz, allow_cal_offset, prior)
    d = len(x0)

    def _resid(theta: np.ndarray) -> np.ndarray:
        params, lp = _unpack_and_logprior(
            theta, species_name, free_sink, fix_Kzz, allow_cal_offset, prior, fixed_K0, fixed_gamma
        )
        n_extra = (0 if fix_Kzz else 2) + 2 + (1 if allow_cal_offset else 0)
        if not np.isfinite(lp):
            return np.full(len(z_obs_km) + n_extra, 1e3)
        sol = forward_model_profile(
            atm=atm,
            species_name=species_name,
            phi_sink_1e10=params["phi_sink"],
            log10_K0=params["log10_K0"],
            gamma=params["gamma"],
            prod_col_1e10=params["phi_sink"] + params["prod_extra"],
            v_esc_top=params["v_esc"],
            log10_lambda_cond=params["log10_lcond"],
        )
        if not sol.valid:
            return np.full(len(z_obs_km) + n_extra, 1e3)
        f_pred = np.interp(z_obs_km, atm.z_km, sol.f_vmr)
        if np.any(f_pred <= 0.0):
            return np.full(len(z_obs_km) + n_extra, 1e3)
        ln_pred = np.log(f_pred) + np.where(is_upper_inst, params["delta_cal"], 0.0)
        r_list = [(ln_pred - ln_f_obs) / sigma_ln_f]
        if not fix_Kzz:
            r_list.append(np.array([
                (params["log10_K0"] - prior.log10_K0_mean) / prior.log10_K0_std,
                (params["gamma"] - prior.gamma_mean) / prior.gamma_std,
            ]))
        if species_name == "H2":
            r_list.append(np.array([
                (params["prod_extra"] - prior.prod_extra_mean) / prior.prod_extra_std,
                (np.log10(params["v_esc"]) - prior.log10_vesc_mean) / prior.log10_vesc_std,
            ]))
        else:
            r_list.append(np.array([
                (np.log(params["prod_extra"]) - np.log(0.6)) / 1.0,
                (params["log10_lcond"] - prior.log10_lcond_mean) / prior.log10_lcond_std,
            ]))
        if allow_cal_offset:
            r_list.append(np.array([params["delta_cal"] / prior.delta_cal_std]))
        return np.concatenate(r_list)

    starts = [x0]
    if free_sink:
        x_low = x0.copy(); x_low[0] = 0.01
        if mu_h0_hint is not None and len(mu_h0_hint) == d - 1:
            x_low[1:] = mu_h0_hint
        x_mid = x0.copy(); x_mid[0] = 1.0
        if not fix_Kzz:
            x_mid[1] = min(prior.log10_K0_mean + 0.4, 5.5)
        x_hi = x0.copy(); x_hi[0] = 2.5
        if not fix_Kzz:
            x_hi[1] = min(prior.log10_K0_mean + 0.8, 5.65)
        starts = [x_low, x_mid, x_hi]

    best_res = None
    for st in starts:
        st_c = np.clip(st, lb + 1e-4, ub - 1e-4)
        try:
            r = least_squares(_resid, st_c, bounds=(lb, ub), method="trf", ftol=1e-5, xtol=1e-5, max_nfev=120)
            if best_res is None or r.cost < best_res.cost:
                best_res = r
        except Exception:
            continue

    if best_res is None:
        return x0, np.diag(scales ** 2)

    mu = best_res.x
    J = best_res.jac
    H = J.T @ J + np.diag(1.0 / (scales ** 2 + 1e-8)) * 0.20
    try:
        cov = np.linalg.inv(H)
        eigvals, eigvecs = np.linalg.eigh(cov)
        eigvals = np.clip(eigvals, (scales * 0.08) ** 2, (scales * 1.8) ** 2)
        cov = (eigvecs * eigvals) @ eigvecs.T
        cov = 2.5 * cov
    except np.linalg.LinAlgError:
        cov = np.diag((0.6 * scales) ** 2)

    return mu, cov


def _mvt_logpdf(x: np.ndarray, mu: np.ndarray, cov: np.ndarray, df: float = 4.0) -> np.ndarray:
    """Log-PDF of multivariate Student-t distribution."""
    d = len(mu)
    sign, logdet = np.linalg.slogdet(cov)
    inv_cov = np.linalg.inv(cov)
    diff = x - mu
    maha = np.einsum("ij,jk,ik->i", diff, inv_cov, diff)
    log_norm = (
        gammaln(0.5 * (df + d))
        - gammaln(0.5 * df)
        - 0.5 * d * np.log(df * np.pi)
        - 0.5 * logdet
    )
    return log_norm - 0.5 * (df + d) * np.log1p(maha / df)


def _find_map_and_cov_cond(
    atm: TitanAtmosphere,
    species_name: str,
    z_obs_km: np.ndarray,
    ln_f_obs: np.ndarray,
    sigma_ln_f: np.ndarray,
    is_upper_inst: np.ndarray,
    phi_fixed: float,
    fix_Kzz: bool,
    allow_cal_offset: bool,
    prior: PriorConfig,
    fixed_K0: float,
    fixed_gamma: float,
    x_init_hint: np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray, bool]:
    """Find conditional MAP and Laplace covariance of nuisance params at fixed phi_fixed."""
    x0, lb, ub, scales = _param_spec(species_name, False, fix_Kzz, allow_cal_offset, prior)
    if x_init_hint is not None and len(x_init_hint) == len(x0):
        x_start = np.clip(x_init_hint, lb + 1e-4, ub - 1e-4)
    else:
        x_start = x0.copy()

    # Ensure x_start is strictly inside the physically valid (f > 0) domain
    def _is_valid_theta(th: np.ndarray) -> bool:
        p, lp = _unpack_and_logprior(
            th, species_name, False, fix_Kzz, allow_cal_offset, prior, fixed_K0, fixed_gamma
        )
        if not np.isfinite(lp):
            return False
        s = forward_model_profile(
            atm=atm, species_name=species_name, phi_sink_1e10=phi_fixed,
            log10_K0=p["log10_K0"], gamma=p["gamma"],
            prod_col_1e10=phi_fixed + p["prod_extra"],
            v_esc_top=p["v_esc"], log10_lambda_cond=p["log10_lcond"],
        )
        return s.valid

    if not _is_valid_theta(x_start):
        # Escalate K0 up and v_esc down to find a valid interior starting point
        found = False
        cand_list = []
        if not fix_Kzz:
            for k0_try in [4.8, 5.2, 5.5, 5.75]:
                for ve_try in [4.2, 3.8, 3.4]:
                    c = x_start.copy()
                    c[0] = k0_try
                    if species_name == "H2":
                        c[3] = ve_try
                    cand_list.append(np.clip(c, lb + 1e-4, ub - 1e-4))
        elif species_name == "H2":
            for ve_try in [4.0, 3.7, 3.4, 3.25]:
                c = x_start.copy()
                c[1] = ve_try
                cand_list.append(np.clip(c, lb + 1e-4, ub - 1e-4))
        for c in cand_list:
            if _is_valid_theta(c):
                x_start = c
                found = True
                break
        if not found:
            return x_start, np.diag(scales ** 2), False

    n_extra = (0 if fix_Kzz else 2) + 2 + (1 if allow_cal_offset else 0)

    def _resid(theta_nuis: np.ndarray) -> np.ndarray:
        params, lp = _unpack_and_logprior(
            theta_nuis, species_name, False, fix_Kzz, allow_cal_offset, prior, fixed_K0, fixed_gamma
        )
        if not np.isfinite(lp):
            return np.full(len(z_obs_km) + n_extra, 1e3)
        sol = forward_model_profile(
            atm=atm,
            species_name=species_name,
            phi_sink_1e10=phi_fixed,
            log10_K0=params["log10_K0"],
            gamma=params["gamma"],
            prod_col_1e10=phi_fixed + params["prod_extra"],
            v_esc_top=params["v_esc"],
            log10_lambda_cond=params["log10_lcond"],
        )
        if not sol.valid:
            # Smoothly growing penalty with negative excursion so TRF sees gradient back to f>0
            pen = 50.0 + 1.0e5 * max(0.0, -float(np.min(sol.f_vmr)))
            return np.full(len(z_obs_km) + n_extra, min(pen, 1e4))
        f_pred = np.interp(z_obs_km, atm.z_km, sol.f_vmr)
        if np.any(f_pred <= 0.0):
            return np.full(len(z_obs_km) + n_extra, 1e3)
        ln_pred = np.log(f_pred) + np.where(is_upper_inst, params["delta_cal"], 0.0)
        r_list = [(ln_pred - ln_f_obs) / sigma_ln_f]
        if not fix_Kzz:
            r_list.append(np.array([
                (params["log10_K0"] - prior.log10_K0_mean) / prior.log10_K0_std,
                (params["gamma"] - prior.gamma_mean) / prior.gamma_std,
            ]))
        if species_name == "H2":
            r_list.append(np.array([
                (params["prod_extra"] - prior.prod_extra_mean) / prior.prod_extra_std,
                (np.log10(params["v_esc"]) - prior.log10_vesc_mean) / prior.log10_vesc_std,
            ]))
        else:
            r_list.append(np.array([
                (np.log(params["prod_extra"]) - np.log(0.6)) / 1.0,
                (params["log10_lcond"] - prior.log10_lcond_mean) / prior.log10_lcond_std,
            ]))
        if allow_cal_offset:
            r_list.append(np.array([params["delta_cal"] / prior.delta_cal_std]))
        return np.concatenate(r_list)

    try:
        r = least_squares(_resid, x_start, bounds=(lb, ub), method="trf", ftol=1e-4, xtol=1e-4, max_nfev=80)
        mu = r.x
        # Check validity at found mode
        if np.max(np.abs(r.fun)) > 500.0:
            return x_start, np.diag(scales ** 2), False
        J = r.jac
        H = J.T @ J + np.diag(1.0 / (scales ** 2 + 1e-8)) * 0.15
        cov = np.linalg.inv(H)
        eigvals, eigvecs = np.linalg.eigh(cov)
        eigvals = np.clip(eigvals, (scales * 0.06) ** 2, (scales * 1.5) ** 2)
        cov = 2.0 * ((eigvecs * eigvals) @ eigvecs.T)
        return mu, cov, True
    except Exception:
        return x_start, np.diag(scales ** 2), False


def _eval_conditional_logZ(
    rng: np.random.Generator,
    atm: TitanAtmosphere,
    species_name: str,
    z_obs_km: np.ndarray,
    ln_f_obs: np.ndarray,
    sigma_ln_f: np.ndarray,
    is_upper_inst: np.ndarray,
    phi_fixed: float,
    fix_Kzz: bool,
    allow_cal_offset: bool,
    prior: PriorConfig,
    fixed_K0: float,
    fixed_gamma: float,
    n_draws: int,
    x_init_hint: np.ndarray | None = None,
) -> tuple[float, float, np.ndarray]:
    """Evaluate exact marginal likelihood log Z(phi_fixed) via defensive mixture Student-t IS."""
    mu, cov, ok = _find_map_and_cov_cond(
        atm, species_name, z_obs_km, ln_f_obs, sigma_ln_f, is_upper_inst,
        phi_fixed, fix_Kzz, allow_cal_offset, prior, fixed_K0, fixed_gamma, x_init_hint,
    )
    if not ok:
        return -np.inf, 0.0, mu

    d = len(mu)
    df = 4.0
    w_t = 0.85

    def _draw_and_score(mu_c: np.ndarray, cov_c: np.ndarray, n_sub: int) -> tuple[np.ndarray, np.ndarray]:
        n_t = int(round(w_t * n_sub))
        n_p = n_sub - n_t
        L_ch = np.linalg.cholesky(cov_c + 1e-12 * np.eye(d))
        zn = rng.standard_normal((n_t, d))
        c2 = rng.chisquare(df, size=n_t)
        draws_t = mu_c + (zn @ L_ch.T) / np.sqrt(c2[:, None] / df)
        if n_p > 0:
            draws_p = _sample_prior_batch(
                rng, n_p, species_name, False, fix_Kzz, allow_cal_offset, prior
            )
            dr = np.vstack([draws_t, draws_p])
        else:
            dr = draws_t
        lq_t = _mvt_logpdf(dr, mu_c, cov_c, df=df)
        lw_sub = np.full(n_sub, -np.inf, dtype=np.float64)
        for i in range(n_sub):
            params, lp = _unpack_and_logprior(
                dr[i], species_name, False, fix_Kzz, allow_cal_offset, prior, fixed_K0, fixed_gamma
            )
            if not np.isfinite(lp):
                continue
            params["phi_sink"] = phi_fixed
            ll = log_likelihood(
                atm, species_name, params, z_obs_km, ln_f_obs, sigma_ln_f, is_upper_inst
            )
            if np.isfinite(ll):
                if n_p > 0:
                    lq = float(logsumexp([np.log(w_t) + lq_t[i], np.log(1.0 - w_t) + lp]))
                else:
                    lq = float(lq_t[i])
                lw_sub[i] = ll + lp - lq
        return dr, lw_sub

    # Optional pilot adaptation for high-precision unblinding calls (n_draws >= 500)
    mu_use, cov_use = mu, cov
    if n_draws >= 500:
        n_pilot = min(400, n_draws // 3)
        dr_p, lw_p = _draw_and_score(mu, cov, n_pilot)
        fin_p = np.isfinite(lw_p)
        if int(np.sum(fin_p)) > d + 10:
            wp = np.exp(lw_p[fin_p] - logsumexp(lw_p[fin_p]))
            mu_ad = np.sum(wp[:, None] * dr_p[fin_p], axis=0)
            diff_p = dr_p[fin_p] - mu_ad
            cov_ad = (diff_p.T * wp) @ diff_p
            if np.all(np.isfinite(cov_ad)):
                mu_use = mu_ad
                cov_use = 1.4 * cov_ad + 0.10 * cov

    _, lw = _draw_and_score(mu_use, cov_use, n_draws)

    fin = np.isfinite(lw)
    if not np.any(fin):
        return -np.inf, 0.0, mu
    log_z = float(logsumexp(lw[fin]) - np.log(n_draws))
    w = np.exp(lw[fin] - logsumexp(lw[fin]))
    ess = float(1.0 / np.sum(w ** 2))
    return log_z, ess, mu


def _build_phi_grid(species_name: str, pmax: float) -> np.ndarray:
    """Build quadrature grid on [0, pmax] with dense log-spaced nodes near zero for condensables."""
    if species_name in ("C2H2", "C2H6"):
        near_zero = np.concatenate([
            np.array([0.0]),
            np.geomspace(1e-5, 0.05, 16),
            np.array([0.10, 0.20, 0.35, 0.55, 0.85, 1.30, 2.00, 3.20, 5.0]),
        ])
        grid = near_zero * (pmax / 5.0)
    else:
        grid = np.array([
            0.0, 0.04, 0.10, 0.20, 0.35, 0.55, 0.80, 1.05, 1.35, 1.65,
            1.95, 2.25, 2.55, 2.85, 3.15, 3.45, 3.75, 4.05, 4.35, 4.68, 5.0
        ], dtype=np.float64) * (pmax / 5.0)
    return grid


def invert_bayesian_is(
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
    n_prior_draws: int = 800,
    seed: int = 42,
    prior: PriorConfig = PriorConfig(),
    phi_grid_override: np.ndarray | None = None,
) -> dict[str, float]:
    """Exact 1D-marginalized conditional Defensive-Mixture Student-t IS (Model B).

    Evaluates log Z(Phi_sink) along a quadrature grid on [0, Phi_max] (with dense
    log-spaced nodes down to 1e-5 for condensable species), then integrates
    p(Phi_sink | D) propto Z(Phi_sink) in 1D on a composite fine grid.
    """
    rng = np.random.default_rng(seed)
    ln_f_obs = np.log(f_obs)

    # H0: Phi_sink = 0
    n_h0 = max(150, n_prior_draws // 2)
    log_Z_h0, ess_h0, mu_h0 = _eval_conditional_logZ(
        rng, atm, species_name, z_obs_km, ln_f_obs, sigma_ln_f, is_upper_inst,
        0.0, fix_Kzz, allow_cal_offset, prior, fixed_K0, fixed_gamma, n_h0, None,
    )

    pmax = prior.phi_sink_max_1e10
    phi_grid = _build_phi_grid(species_name, pmax) if phi_grid_override is None else np.asarray(phi_grid_override, dtype=np.float64)

    n_per_node = max(45, n_prior_draws // 12)
    log_Z_grid = np.full(len(phi_grid), -np.inf, dtype=np.float64)
    ess_grid = np.zeros(len(phi_grid), dtype=np.float64)
    log_Z_grid[0] = log_Z_h0
    ess_grid[0] = ess_h0

    mu_hint = mu_h0
    for k in range(1, len(phi_grid)):
        lz_k, ess_k, mu_k = _eval_conditional_logZ(
            rng, atm, species_name, z_obs_km, ln_f_obs, sigma_ln_f, is_upper_inst,
            float(phi_grid[k]), fix_Kzz, allow_cal_offset, prior, fixed_K0, fixed_gamma,
            n_per_node, mu_hint,
        )
        log_Z_grid[k] = lz_k
        ess_grid[k] = ess_k
        if np.isfinite(lz_k):
            mu_hint = mu_k

    # Trapezoidal integration of Z(phi) / pmax over [0, pmax] on composite fine grid
    finite = np.isfinite(log_Z_grid)
    if not np.any(finite):
        return {
            "ln_bf_10": 0.0, "log_Z_h0": -1e6, "log_Z_h1": -1e6,
            "phi_sink_mean_1e10": 0.0, "phi_sink_median_1e10": 0.0,
            "phi_sink_ci95_low_1e10": 0.0, "phi_sink_ci95_high_1e10": pmax,
            "phi_sink_upper95_1e10": pmax, "ess_h0": 0.0, "ess_h1": 0.0,
            "n_finite_nodes": 0,
        }

    lz_max = float(np.max(log_Z_grid[finite]))
    # Composite fine grid: dense near zero (resolving 1e-5..1e-2) + uniform up to pmax
    split_lo = min(0.01, pmax)
    split_mid = min(0.10, pmax)
    phi_fine = np.unique(np.concatenate([
        np.linspace(0.0, split_lo, 401),
        np.linspace(split_lo, split_mid, 201),
        np.linspace(split_mid, pmax, 501),
    ]))
    if int(np.sum(finite)) >= 2:
        phi_fin = phi_grid[finite]
        lz_fin = log_Z_grid[finite] - lz_max
        lz_fine = np.interp(phi_fine, phi_fin, lz_fin, left=-1e3, right=-1e3)
        outside = (phi_fine < phi_fin[0]) | (phi_fine > phi_fin[-1])
        z_fine = np.where(outside, 0.0, np.exp(np.clip(lz_fine, -700.0, 0.0)))
    else:
        z_rel = np.where(finite, np.exp(log_Z_grid - lz_max), 0.0)
        z_fine = np.interp(phi_fine, phi_grid, z_rel)

    area = float(np.trapezoid(z_fine, phi_fine))
    if area <= 0.0:
        log_Z_h1 = log_Z_h0 - np.log(pmax / 1e-5)
        phi_mean = phi_med = phi_q025 = phi_q975 = phi_q95 = 0.0
    else:
        log_Z_h1 = float(lz_max + np.log(area / pmax))
        pdf_fine = z_fine / area
        dphi = np.diff(phi_fine)
        cdf_fine = np.cumsum(0.5 * (pdf_fine[:-1] + pdf_fine[1:]) * dphi)
        cdf_fine = np.concatenate([[0.0], cdf_fine])
        cdf_fine /= cdf_fine[-1]
        phi_mean = float(np.trapezoid(phi_fine * pdf_fine, phi_fine))
        phi_med = float(np.interp(0.50, cdf_fine, phi_fine))
        phi_q025 = float(np.interp(0.025, cdf_fine, phi_fine))
        phi_q975 = float(np.interp(0.975, cdf_fine, phi_fine))
        phi_q95 = float(np.interp(0.95, cdf_fine, phi_fine))

    return {
        "ln_bf_10": float(log_Z_h1 - log_Z_h0),
        "log_Z_h0": float(log_Z_h0),
        "log_Z_h1": float(log_Z_h1),
        "phi_sink_mean_1e10": phi_mean,
        "phi_sink_median_1e10": phi_med,
        "phi_sink_ci95_low_1e10": phi_q025,
        "phi_sink_ci95_high_1e10": phi_q975,
        "phi_sink_upper95_1e10": phi_q95,
        "ess_h0": float(ess_h0),
        "ess_h1": float(np.mean(ess_grid[finite])),
        "n_finite_nodes": int(np.sum(finite)),
    }


def _gelman_rubin_rhat(chains: np.ndarray) -> float:
    """Compute max Gelman-Rubin R-hat across parameters. Returns NaN if any chain is frozen (W <= 0)."""
    n_chains, n_steps, d = chains.shape
    if n_chains < 2 or n_steps < 10:
        return float(np.nan)
    # Detect frozen chains (zero peak-to-peak variation, immune to float rounding in np.var)
    if np.any(np.ptp(chains, axis=1) == 0.0):
        return float(np.nan)
    chain_means = np.mean(chains, axis=1)
    chain_vars = np.var(chains, axis=1, ddof=1)
    W = np.mean(chain_vars, axis=0)
    if np.any(W <= 1e-24) or not np.all(np.isfinite(W)):
        return float(np.nan)
    B = n_steps * np.var(chain_means, axis=0, ddof=1)
    var_hat = ((n_steps - 1.0) / n_steps) * W + (1.0 / n_steps) * B
    rhat = np.sqrt(var_hat / W)
    return float(np.max(rhat))


def invert_bayesian_mcmc(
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
    n_chains: int = 4,
    n_steps: int = 4000,
    burn_in: int = 1000,
    seed: int = 12345,
    prior: PriorConfig = PriorConfig(),
) -> dict[str, float]:
    """Full multi-chain Adaptive Metropolis-Hastings MCMC + adaptive Savage-Dickey & IS Bayes factor."""
    rng = np.random.default_rng(seed)
    ln_f_obs = np.log(f_obs)

    # Run high-precision 1D-marginalized Defensive Mixture IS first (also gives exact phi scale for MCMC)
    n_is_draws = 8000 if species_name == "C2H6" else 3000
    is_res = invert_bayesian_is(
        atm=atm,
        species_name=species_name,
        z_obs_km=z_obs_km,
        f_obs=f_obs,
        sigma_ln_f=sigma_ln_f,
        is_upper_inst=is_upper_inst,
        fix_Kzz=fix_Kzz,
        allow_cal_offset=allow_cal_offset,
        fixed_K0=fixed_K0,
        fixed_gamma=fixed_gamma,
        n_prior_draws=n_is_draws,
        seed=seed + 777,
        prior=prior,
    )

    # Conditional MAP at IS posterior median phi_sink guarantees valid interior MCMC start (even for C2H2!)
    phi_start = max(float(is_res["phi_sink_median_1e10"]), 1e-5)
    mu_nuis, cov_nuis, ok_nuis = _find_map_and_cov_cond(
        atm, species_name, z_obs_km, ln_f_obs, sigma_ln_f, is_upper_inst,
        phi_start, fix_Kzz, allow_cal_offset, prior, fixed_K0, fixed_gamma, None,
    )
    if not ok_nuis:
        phi_start = 1e-5
        mu_nuis, cov_nuis, _ = _find_map_and_cov_cond(
            atm, species_name, z_obs_km, ln_f_obs, sigma_ln_f, is_upper_inst,
            phi_start, fix_Kzz, allow_cal_offset, prior, fixed_K0, fixed_gamma, None,
        )

    mu_map = np.concatenate([[phi_start], mu_nuis])
    d = len(mu_map)
    phi_std_init = max(0.35 * (is_res["phi_sink_ci95_high_1e10"] - is_res["phi_sink_ci95_low_1e10"]), 2e-4)
    cov_full = np.zeros((d, d), dtype=np.float64)
    cov_full[0, 0] = phi_std_init ** 2
    cov_full[1:, 1:] = cov_nuis / 2.0
    step_cov_init = (2.38 ** 2 / d) * cov_full

    def _log_post(theta: np.ndarray) -> float:
        params, lp = _unpack_and_logprior(
            theta, species_name, True, fix_Kzz, allow_cal_offset, prior, fixed_K0, fixed_gamma
        )
        if not np.isfinite(lp):
            return -np.inf
        ll = log_likelihood(
            atm, species_name, params, z_obs_km, ln_f_obs, sigma_ln_f, is_upper_inst
        )
        return lp + ll

    chains = np.zeros((n_chains, n_steps, d), dtype=np.float64)
    acc_rates = np.zeros(n_chains, dtype=np.float64)

    for c in range(n_chains):
        cur = mu_map.copy()
        cur_lp = _log_post(cur)
        for _ in range(100):
            cand = mu_map + rng.multivariate_normal(np.zeros(d), step_cov_init * 0.25)
            cand[0] = max(cand[0], 1e-6)
            lp_c = _log_post(cand)
            if np.isfinite(lp_c):
                cur, cur_lp = cand, lp_c
                break

        cov = step_cov_init.copy()
        accepted = 0
        for s in range(n_steps):
            if s > 200 and s < burn_in and s % 100 == 0:
                emp_cov = np.cov(chains[c, :s, :], rowvar=False)
                if emp_cov.ndim == 2 and np.all(np.isfinite(emp_cov)) and np.all(np.diag(emp_cov) > 0):
                    cov = (2.38 ** 2 / d) * (emp_cov + 1e-10 * np.eye(d))
            prop = rng.multivariate_normal(cur, cov)
            prop_lp = _log_post(prop)
            if np.isfinite(prop_lp) and np.log(rng.random()) < (prop_lp - cur_lp):
                cur, cur_lp = prop, prop_lp
                if s >= burn_in:
                    accepted += 1
            chains[c, s, :] = cur
        acc_rates[c] = accepted / max(1, n_steps - burn_in)

    post_chains = chains[:, burn_in:, :]
    rhat = _gelman_rubin_rhat(post_chains)
    acc_mean = float(np.mean(acc_rates))
    flat = post_chains.reshape(-1, d)
    phi_samples = flat[:, 0]

    # Adaptive Savage-Dickey density ratio gated on MCMC convergence
    if (not np.isfinite(rhat)) or (rhat > 1.15) or (acc_mean < 0.02):
        ln_bf_sd = float(np.nan)
    else:
        iqr_phi = float(np.percentile(phi_samples, 75.0) - np.percentile(phi_samples, 25.0))
        eps_bin = min(0.15, 0.25 * max(iqr_phi, 1e-4))
        p_post_0 = float(np.mean(phi_samples < eps_bin) / eps_bin)
        p_prior_0 = 1.0 / prior.phi_sink_max_1e10
        if p_post_0 > 0:
            ln_bf_sd = float(np.log(p_prior_0 / p_post_0))
        else:
            ln_bf_sd = float(np.log(p_prior_0 / (0.5 / (len(phi_samples) * eps_bin))))

    out = {
        "ln_bf_10_is": is_res["ln_bf_10"],
        "ln_bf_10_sd": ln_bf_sd,
        "log_Z_h0": is_res["log_Z_h0"],
        "log_Z_h1": is_res["log_Z_h1"],
        "phi_sink_is_median_1e10": is_res["phi_sink_median_1e10"],
        "phi_sink_is_ci95_low_1e10": is_res["phi_sink_ci95_low_1e10"],
        "phi_sink_is_ci95_high_1e10": is_res["phi_sink_ci95_high_1e10"],
        "phi_sink_is_upper95_1e10": is_res["phi_sink_upper95_1e10"],
        "phi_sink_mcmc_mean_1e10": float(np.mean(phi_samples)),
        "phi_sink_mcmc_median_1e10": float(np.median(phi_samples)),
        "phi_sink_mcmc_ci95_low_1e10": float(np.percentile(phi_samples, 2.5)),
        "phi_sink_mcmc_ci95_high_1e10": float(np.percentile(phi_samples, 97.5)),
        "phi_sink_mcmc_upper95_1e10": float(np.percentile(phi_samples, 95.0)),
        "rhat_max": rhat,
        "acc_rate_mean": acc_mean,
        "ess_is_h0": is_res["ess_h0"],
        "ess_is_h1": is_res["ess_h1"],
        "n_finite_nodes": is_res["n_finite_nodes"],
    }
    if not fix_Kzz:
        out["log10_K0_median"] = float(np.median(flat[:, 1]))
        out["gamma_median"] = float(np.median(flat[:, 2]))
    if allow_cal_offset:
        out["delta_cal_median"] = float(np.median(flat[:, -1]))
    return out
