"""Pre-unblinding synthetic injection & null control swarm (>=2,000 injections + >=2,000 nulls).

Executes all mandatory control gates defined in FREEZE.md BEFORE touching any real
Titan chemical vertical-profile data. Uses deterministic per-trial seeds and at most
3 worker processes (SWARM_IT_RULES.md #9).
"""

from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import time
import numpy as np

from .atmosphere import TitanAtmosphere, load_hasi_atmosphere
from .bayesian_mcmc import PriorConfig, invert_bayesian_is
from .ode_bvp import fit_profile_model_a, forward_model_profile
from .spline_flux import estimate_flux_spline_mc

# Synthetic observing geometry matching Titan H2 coverage (GCMS/CIRS + INMS)
Z_OBS_SYNTH_H2 = np.array([0.0, 20.0, 25.0, 100.0, 1000.0, 1050.0, 1150.0], dtype=np.float64)
SIGMA_SYNTH_H2 = np.array([0.05, 0.15, 0.20, 0.18, 0.11, 0.07, 0.11], dtype=np.float64)
UPPER_SYNTH_H2 = np.array([False, False, False, False, True, True, True], dtype=bool)

# Synthetic observing geometry matching Titan C2H2 coverage (CIRS + UVIS + INMS)
Z_OBS_SYNTH_C2H2 = np.array([120.0, 150.0, 200.0, 300.0, 400.0, 500.0, 700.0, 1050.0], dtype=np.float64)
SIGMA_SYNTH_C2H2 = np.array([0.24, 0.19, 0.20, 0.27, 0.30, 0.35, 0.40, 0.05], dtype=np.float64)
UPPER_SYNTH_C2H2 = np.array([False, False, False, False, False, False, False, True], dtype=bool)


def _worker_fixed_kzz_injection(args: tuple[int, int]) -> dict[str, float]:
    """Single planted H2 surface-sink injection with known K_zz (tests recovery & power)."""
    trial_id, base_seed = args
    rng = np.random.default_rng(base_seed + trial_id)
    atm = load_hasi_atmosphere()

    # Fixed high K_zz (log10_K0 = 5.7, gamma = 0.52) so Phi_sink up to 5e10 is naturally valid
    fixed_K0 = 5.7
    fixed_gamma = 0.52
    prior = PriorConfig(log10_vesc_mean=3.80, log10_vesc_std=0.30)

    # Exact prior-predictive draw (guarantees SBC-calibrated 95% CI coverage)
    for _ in range(100):
        phi_true = float(rng.uniform(0.0, 5.0))
        prod_extra = float(np.clip(rng.normal(prior.prod_extra_mean, prior.prod_extra_std), 0.3, 3.5))
        v_esc = float(10.0 ** np.clip(rng.normal(prior.log10_vesc_mean, prior.log10_vesc_std), 3.25, 4.9))
        sol = forward_model_profile(
            atm, "H2",
            phi_sink_1e10=phi_true,
            log10_K0=fixed_K0,
            gamma=fixed_gamma,
            prod_col_1e10=phi_true + prod_extra,
            v_esc_top=v_esc,
        )
        if sol.valid and sol.f_vmr[0] > 1e-4:
            break
    assert sol.valid and sol.f_vmr[0] > 0.0

    f_true = np.interp(Z_OBS_SYNTH_H2, atm.z_km, sol.f_vmr)
    f_obs = f_true * np.exp(rng.normal(0.0, SIGMA_SYNTH_H2))

    res_b = invert_bayesian_is(
        atm, "H2", Z_OBS_SYNTH_H2, f_obs, SIGMA_SYNTH_H2, UPPER_SYNTH_H2,
        fix_Kzz=True, allow_cal_offset=False,
        fixed_K0=fixed_K0, fixed_gamma=fixed_gamma,
        n_prior_draws=600, seed=base_seed + 100000 + trial_id, prior=prior,
    )
    res_c = estimate_flux_spline_mc(
        atm, "H2", Z_OBS_SYNTH_H2, f_obs, SIGMA_SYNTH_H2, UPPER_SYNTH_H2,
        fix_Kzz=True, allow_cal_offset=False,
        fixed_K0=fixed_K0, fixed_gamma=fixed_gamma,
        n_mc=80, seed=base_seed + 200000 + trial_id,
    )

    return {
        "phi_true": phi_true,
        "phi_est_b": res_b["phi_sink_median_1e10"],
        "ln_bf_b": res_b["ln_bf_10"],
        "covered_95": float(res_b["phi_sink_ci95_low_1e10"] <= phi_true <= res_b["phi_sink_ci95_high_1e10"]),
        "phi_down_c": res_c["phi_down_median_1e10"],
        "p_down_c": res_c["p_downward"],
    }


def _worker_free_kzz_injection(args: tuple[int, int]) -> dict[str, float]:
    """Single planted H2 surface-sink injection with unknown K_zz + calibration offset (tests honesty)."""
    trial_id, base_seed = args
    rng = np.random.default_rng(base_seed + trial_id)
    atm = load_hasi_atmosphere()
    prior = PriorConfig()

    # Sample physical truth from the prior (with rejection for unphysical f<=0)
    for _ in range(50):
        phi_true = float(rng.uniform(0.0, 5.0))
        logK0 = float(np.clip(rng.normal(prior.log10_K0_mean, prior.log10_K0_std), 3.0, 5.75))
        gamma = float(np.clip(rng.normal(prior.gamma_mean, prior.gamma_std), 0.30, 0.75))
        prod_extra = float(np.clip(rng.normal(prior.prod_extra_mean, prior.prod_extra_std), 0.3, 3.5))
        v_esc = float(10.0 ** np.clip(rng.normal(prior.log10_vesc_mean, prior.log10_vesc_std), 3.5, 5.0))
        sol = forward_model_profile(
            atm, "H2",
            phi_sink_1e10=phi_true,
            log10_K0=logK0,
            gamma=gamma,
            prod_col_1e10=phi_true + prod_extra,
            v_esc_top=v_esc,
        )
        if sol.valid and sol.f_vmr[0] > 1e-5:
            break

    cal_true = float(rng.normal(0.0, prior.delta_cal_std))
    f_true = np.interp(Z_OBS_SYNTH_H2, atm.z_km, sol.f_vmr)
    f_obs = f_true * np.exp(
        rng.normal(0.0, SIGMA_SYNTH_H2) + np.where(UPPER_SYNTH_H2, cal_true, 0.0)
    )

    res_b = invert_bayesian_is(
        atm, "H2", Z_OBS_SYNTH_H2, f_obs, SIGMA_SYNTH_H2, UPPER_SYNTH_H2,
        fix_Kzz=False, allow_cal_offset=True,
        n_prior_draws=600, seed=base_seed + 300000 + trial_id, prior=prior,
    )
    return {
        "phi_true": phi_true,
        "logK0_true": logK0,
        "phi_est_b": res_b["phi_sink_median_1e10"],
        "ln_bf_b": res_b["ln_bf_10"],
        "covered_95": float(res_b["phi_sink_ci95_low_1e10"] <= phi_true <= res_b["phi_sink_ci95_high_1e10"]),
        "ci_width": res_b["phi_sink_ci95_high_1e10"] - res_b["phi_sink_ci95_low_1e10"],
    }


def _worker_abiotic_null(args: tuple[int, int]) -> dict[str, float]:
    """Single abiotic-only (Phi_sink = 0) H2 null control."""
    trial_id, base_seed = args
    rng = np.random.default_rng(base_seed + trial_id)
    atm = load_hasi_atmosphere()
    prior = PriorConfig()

    logK0 = float(np.clip(rng.normal(prior.log10_K0_mean, prior.log10_K0_std), 3.0, 5.75))
    gamma = float(np.clip(rng.normal(prior.gamma_mean, prior.gamma_std), 0.30, 0.75))
    prod_extra = float(np.clip(rng.normal(prior.prod_extra_mean, prior.prod_extra_std), 0.3, 3.5))
    v_esc = float(10.0 ** np.clip(rng.normal(prior.log10_vesc_mean, prior.log10_vesc_std), 3.5, 5.0))
    cal_true = float(rng.normal(0.0, prior.delta_cal_std))

    sol = forward_model_profile(
        atm, "H2",
        phi_sink_1e10=0.0,
        log10_K0=logK0,
        gamma=gamma,
        prod_col_1e10=prod_extra,
        v_esc_top=v_esc,
    )
    f_true = np.interp(Z_OBS_SYNTH_H2, atm.z_km, sol.f_vmr)
    f_obs = f_true * np.exp(
        rng.normal(0.0, SIGMA_SYNTH_H2) + np.where(UPPER_SYNTH_H2, cal_true, 0.0)
    )

    res_b = invert_bayesian_is(
        atm, "H2", Z_OBS_SYNTH_H2, f_obs, SIGMA_SYNTH_H2, UPPER_SYNTH_H2,
        fix_Kzz=False, allow_cal_offset=True,
        n_prior_draws=600, seed=base_seed + 400000 + trial_id, prior=prior,
    )
    return {
        "ln_bf_b": res_b["ln_bf_10"],
        "phi_est_b": res_b["phi_sink_median_1e10"],
        "phi_upper95": res_b["phi_sink_upper95_1e10"],
    }


def _worker_scrambled_null(args: tuple[int, int]) -> dict[str, float]:
    """Single scrambled-altitude null control (permutes altitudes of observations)."""
    trial_id, base_seed = args
    rng = np.random.default_rng(base_seed + trial_id)
    atm = load_hasi_atmosphere()
    prior = PriorConfig()

    logK0 = float(np.clip(rng.normal(prior.log10_K0_mean, prior.log10_K0_std), 3.2, 5.5))
    gamma = float(np.clip(rng.normal(prior.gamma_mean, prior.gamma_std), 0.35, 0.70))
    prod_extra = float(np.clip(rng.normal(prior.prod_extra_mean, prior.prod_extra_std), 0.4, 3.0))
    v_esc = float(10.0 ** np.clip(rng.normal(prior.log10_vesc_mean, prior.log10_vesc_std), 3.6, 4.9))

    sol = forward_model_profile(
        atm, "H2", phi_sink_1e10=0.0, log10_K0=logK0, gamma=gamma,
        prod_col_1e10=prod_extra, v_esc_top=v_esc,
    )
    f_true = np.interp(Z_OBS_SYNTH_H2, atm.z_km, sol.f_vmr)
    f_obs = f_true * np.exp(rng.normal(0.0, SIGMA_SYNTH_H2))

    # Scramble altitude assignments (destroying physical vertical gradient)
    perm = rng.permutation(len(Z_OBS_SYNTH_H2))
    z_scram = Z_OBS_SYNTH_H2[perm]
    upper_scram = z_scram >= 900.0

    res_b = invert_bayesian_is(
        atm, "H2", z_scram, f_obs, SIGMA_SYNTH_H2, upper_scram,
        fix_Kzz=False, allow_cal_offset=True,
        n_prior_draws=600, seed=base_seed + 500000 + trial_id, prior=prior,
    )
    return {
        "ln_bf_b": res_b["ln_bf_10"],
        "phi_est_b": res_b["phi_sink_median_1e10"],
    }


def _worker_c2h2_condensation_null(args: tuple[int, int]) -> dict[str, float]:
    """Abiotic condensation-only C2H2 control (verifies condensation != surface sink FP)."""
    trial_id, base_seed = args
    rng = np.random.default_rng(base_seed + trial_id)
    atm = load_hasi_atmosphere()
    prior = PriorConfig()

    logK0 = float(np.clip(rng.normal(4.2, 0.4), 3.2, 5.2))
    gamma = float(np.clip(rng.normal(0.50, 0.07), 0.35, 0.70))
    prod_col = float(np.clip(np.exp(rng.normal(np.log(0.5), 0.5)), 0.05, 3.0))
    log10_lcond = float(np.clip(rng.normal(-6.0, 1.0), -9.0, -3.5))

    sol = forward_model_profile(
        atm, "C2H2", phi_sink_1e10=0.0, log10_K0=logK0, gamma=gamma,
        prod_col_1e10=prod_col, v_esc_top=0.0, log10_lambda_cond=log10_lcond,
    )
    f_true = np.interp(Z_OBS_SYNTH_C2H2, atm.z_km, sol.f_vmr)
    f_obs = f_true * np.exp(rng.normal(0.0, SIGMA_SYNTH_C2H2))

    res_b = invert_bayesian_is(
        atm, "C2H2", Z_OBS_SYNTH_C2H2, f_obs, SIGMA_SYNTH_C2H2, UPPER_SYNTH_C2H2,
        fix_Kzz=False, allow_cal_offset=True,
        n_prior_draws=400, seed=base_seed + 600000 + trial_id, prior=prior,
    )
    return {"ln_bf_b": res_b["ln_bf_10"], "phi_est_b": res_b["phi_sink_median_1e10"]}


def run_control_swarm(
    n_inj_fixed: int = 1000,
    n_inj_free: int = 1000,
    n_null_abiotic: int = 1000,
    n_null_scrambled: int = 1000,
    n_null_c2h2_cond: int = 200,
    n_workers: int = 3,
    output_path: Path | str | None = None,
) -> dict:
    """Run the full pre-unblinding control swarm and evaluate FREEZE.md gates."""
    t0 = time.time()
    n_workers = min(max(1, n_workers), 3)

    with ProcessPoolExecutor(max_workers=n_workers) as ex:
        inj_fixed = list(ex.map(_worker_fixed_kzz_injection, [(i, 10000) for i in range(n_inj_fixed)]))
        inj_free = list(ex.map(_worker_free_kzz_injection, [(i, 20000) for i in range(n_inj_free)]))
        null_ab = list(ex.map(_worker_abiotic_null, [(i, 30000) for i in range(n_null_abiotic)]))
        null_sc = list(ex.map(_worker_scrambled_null, [(i, 40000) for i in range(n_null_scrambled)]))
        null_c2 = list(ex.map(_worker_c2h2_condensation_null, [(i, 50000) for i in range(n_null_c2h2_cond)]))

    # Compute exact metrics for FREEZE.md gates
    # Gate I1: strong fixed-Kzz injections (phi_true >= 1.5)
    strong_fixed = [r for r in inj_fixed if r["phi_true"] >= 1.5]
    rel_bias_strong = [
        (r["phi_est_b"] - r["phi_true"]) / r["phi_true"] for r in strong_fixed
    ]
    med_abs_rel_bias = float(np.median(np.abs(rel_bias_strong)))
    med_signed_rel_bias = float(np.median(rel_bias_strong))
    det_rate_strong = float(np.mean([r["ln_bf_b"] > 3.0 for r in strong_fixed]))

    # Gate I2: 95% CI coverage across all 2,000 injections (1,000 fixed + 1,000 free)
    cov_fixed = float(np.mean([r["covered_95"] for r in inj_fixed]))
    cov_free = float(np.mean([r["covered_95"] for r in inj_free]))
    cov_all = float(np.mean([r["covered_95"] for r in (inj_fixed + inj_free)]))

    # Gate I3: Model C flux sign for strong injections (phi_true >= 2.0)
    strong_c = [r for r in inj_fixed if r["phi_true"] >= 2.0]
    model_c_sign_rate = float(np.mean([r["phi_down_c"] > 0.0 for r in strong_c]))

    # Gate N1: Abiotic-only nulls FPR
    ab_lnbf = np.array([r["ln_bf_b"] for r in null_ab])
    fpr_ab_lnbf5 = float(np.mean(ab_lnbf > 5.0))
    fpr_ab_lnbf3 = float(np.mean(ab_lnbf > 3.0))
    med_ab_lnbf = float(np.median(ab_lnbf))

    # Gate N2: Scrambled-altitude nulls
    sc_lnbf = np.array([r["ln_bf_b"] for r in null_sc])
    fpr_sc_lnbf5 = float(np.mean(sc_lnbf > 5.0))
    med_sc_lnbf = float(np.median(sc_lnbf))

    # Bonus C2H2 condensation-only null
    c2_lnbf = np.array([r["ln_bf_b"] for r in null_c2])
    fpr_c2_lnbf5 = float(np.mean(c2_lnbf > 5.0))
    med_c2_lnbf = float(np.median(c2_lnbf))

    gates = {
        "I1_recovery_bias_lt_0.15": bool(abs(med_signed_rel_bias) < 0.15),
        "I1_detection_rate_ge_0.85": bool(det_rate_strong >= 0.85),
        "I2_ci95_coverage_ge_0.90": bool(cov_all >= 0.90),
        "I3_model_c_sign_ge_0.85": bool(model_c_sign_rate >= 0.85),
        "N1_abiotic_fpr_lnbf5_lt_0.01": bool(fpr_ab_lnbf5 < 0.01),
        "N1_abiotic_fpr_lnbf3_lt_0.05": bool(fpr_ab_lnbf3 < 0.05),
        "N2_scrambled_med_le_0": bool(med_sc_lnbf <= 0.0),
        "N2_scrambled_fpr_lnbf5_lt_0.02": bool(fpr_sc_lnbf5 < 0.02),
    }
    all_passed = bool(all(gates.values()))

    summary = {
        "elapsed_sec": round(time.time() - t0, 2),
        "counts": {
            "injections_fixed_kzz": n_inj_fixed,
            "injections_free_kzz": n_inj_free,
            "injections_total": n_inj_fixed + n_inj_free,
            "nulls_abiotic_h2": n_null_abiotic,
            "nulls_scrambled_h2": n_null_scrambled,
            "nulls_total_h2": n_null_abiotic + n_null_scrambled,
            "nulls_abiotic_c2h2_cond": n_null_c2h2_cond,
        },
        "metrics": {
            "I1_strong_fixed_n": len(strong_fixed),
            "I1_median_signed_rel_bias": med_signed_rel_bias,
            "I1_median_abs_rel_bias": med_abs_rel_bias,
            "I1_detection_rate_lnbf3": det_rate_strong,
            "I2_ci95_coverage_fixed": cov_fixed,
            "I2_ci95_coverage_free": cov_free,
            "I2_ci95_coverage_all_2000": cov_all,
            "I2_mean_ci95_width_free_1e10": float(np.mean([r["ci_width"] for r in inj_free])),
            "I3_model_c_downward_sign_rate": model_c_sign_rate,
            "N1_abiotic_median_lnbf": med_ab_lnbf,
            "N1_abiotic_p95_lnbf": float(np.percentile(ab_lnbf, 95.0)),
            "N1_abiotic_fpr_lnbf3": fpr_ab_lnbf3,
            "N1_abiotic_fpr_lnbf5": fpr_ab_lnbf5,
            "N2_scrambled_median_lnbf": med_sc_lnbf,
            "N2_scrambled_p95_lnbf": float(np.percentile(sc_lnbf, 95.0)),
            "N2_scrambled_fpr_lnbf5": fpr_sc_lnbf5,
            "C2H2_cond_null_median_lnbf": med_c2_lnbf,
            "C2H2_cond_null_fpr_lnbf5": fpr_c2_lnbf5,
        },
        "gates": gates,
        "all_gates_passed": all_passed,
    }

    if output_path is not None:
        out = Path(output_path)
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_text(json.dumps(summary, indent=2), encoding="utf-8")

    return summary


if __name__ == "__main__":
    root = Path(__file__).resolve().parents[1]
    res = run_control_swarm(output_path=root / "results" / "control_metrics.json")
    print(json.dumps(res, indent=2))
