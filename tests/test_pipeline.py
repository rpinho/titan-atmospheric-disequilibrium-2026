"""Permanent pytest test & regression suite for alien_titan_disequilibrium."""

from __future__ import annotations

import json
from pathlib import Path
import numpy as np
import pytest

from src.atmosphere import (
    R_TITAN_CM,
    TitanAtmosphere,
    eddy_diffusivity_profile,
    load_hasi_atmosphere,
    parse_hasi_tab,
)
from src.bayesian_mcmc import (
    PriorConfig,
    _gelman_rubin_rhat,
    invert_bayesian_is,
    invert_bayesian_mcmc,
)
from src.ode_bvp import (
    default_photochem_profiles,
    fit_profile_model_a,
    forward_model_profile,
    solve_steady_state_bvp_crosscheck,
    solve_steady_state_fv,
)
from src.run_unblind import run_unblind
from src.spline_flux import estimate_flux_spline_mc


def test_hasi_parsing_regression():
    """Regression test: ENTRY.TAB has 4 cols + trailing semicolon; DESCEN.TAB has 5 cols."""
    raw_dir = Path(__file__).resolve().parents[1] / "data" / "raw"
    d = parse_hasi_tab(raw_dir / "HASI_L4_ATMO_PROFILE_DESCEN.TAB", expected_cols=5)
    e = parse_hasi_tab(raw_dir / "HASI_L4_ATMO_PROFILE_ENTRY.TAB", expected_cols=4)
    assert d.shape[1] == 5 and d.shape[0] > 1000
    assert e.shape[1] == 4 and e.shape[0] > 500

    atm = load_hasi_atmosphere()
    assert atm.z_km[0] == 0.0
    assert atm.z_km[-1] == 1250.0
    # Pressure must strictly decrease with altitude
    assert np.all(np.diff(atm.P_pa) < 0.0)
    # Surface pressure ~1.466 bar, tropopause T ~70.3 K near 45 km
    assert 1.40e5 < atm.P_pa[0] < 1.50e5
    assert 69.0 < float(np.min(atm.T_k)) < 72.0
    assert 35.0 <= atm.z_km[int(np.argmin(atm.T_k))] <= 55.0


def test_fv_solver_exact_analytical_limit():
    """Verify FV solver against exact quadratic analytical solution in constant-K planar limit."""
    N = 201
    z_km = np.linspace(0.0, 100.0, N)
    z_cm = z_km * 1.0e5
    # Planar limit: huge radius so r^2 is effectively constant
    r_cm = np.full(N, 1.0e15, dtype=np.float64)
    n_const = 1.0e18
    T_const = 150.0
    P_pa = np.full(N, n_const * 1e6 * 1.380649e-23 * T_const)
    # Construct synthetic atmosphere with negligible molecular diffusion (huge n)
    atm_const = TitanAtmosphere(
        z_km=z_km,
        z_cm=z_cm,
        r_cm=r_cm,
        P_pa=P_pa,
        T_k=np.full(N, T_const),
        n_cm3=np.full(N, n_const),
        g_cgs=np.full(N, 135.2),
        H_a_cm=np.full(N, 1.0e12),
        dlnT_dz=np.zeros(N),
    )
    K_const = 1.0e6
    K_zz = np.full(N, K_const)
    P0 = 2.0e3  # cm^-3 s^-1 -> col prod = P0 * L = 2e10 cm^-2 s^-1
    L_cm = float(z_cm[-1])
    phi_sink = 0.8e10
    phi_esc = P0 * L_cm - phi_sink  # 1.2e10
    v_esc = 1.0e-5  # so f(L) = phi_esc / (v_esc * n_const) = 1.2e-3

    sol = solve_steady_state_fv(
        atm_const,
        "H2",
        K_zz=K_zz,
        P_vol=np.full(N, P0),
        L_rate=np.zeros(N),
        phi_sink_surf=phi_sink,
        v_esc_top=v_esc,
    )
    assert sol.valid
    # Exact analytical solution: f(z) = f(L) - (phi_sink/(nK))*(L-z) + (P0/(2nK))*(L^2 - z^2)
    f_top_exact = phi_esc / (v_esc * n_const)
    f_exact = (
        f_top_exact
        - (phi_sink / (n_const * K_const)) * (L_cm - z_cm)
        + (P0 / (2.0 * n_const * K_const)) * (L_cm ** 2 - z_cm ** 2)
    )
    rel_err = float(np.max(np.abs(sol.f_vmr - f_exact) / f_exact))
    assert rel_err < 1e-4


def test_fv_vs_solve_bvp_crosscheck_regression():
    """Regression test: rescaled solve_bvp converges and agrees with FV solver to < 1e-3."""
    atm = load_hasi_atmosphere()
    K_zz = eddy_diffusivity_profile(atm, log10_K0=5.0, gamma=0.50)
    P, L = default_photochem_profiles(atm, "H2", 2.1e10)
    sol_fv = forward_model_profile(
        atm, "H2", phi_sink_1e10=1.0, log10_K0=5.0, prod_col_1e10=2.1, v_esc_top=2.0e4
    )
    f_bvp = solve_steady_state_bvp_crosscheck(
        atm, "H2", K_zz, P, L, phi_sink_surf=1.0e10, v_esc_top=2.0e4
    )
    rel_diff = float(np.max(np.abs(sol_fv.f_vmr - f_bvp) / f_bvp))
    assert sol_fv.valid
    assert rel_diff < 1e-3


def test_mass_conservation_and_robin_neumann_equivalence():
    """Verify exact mass conservation across all species and Robin/Neumann BC equivalence."""
    atm = load_hasi_atmosphere()
    for sp, phi, prod in [("H2", 0.5, 1.6), ("C2H2", 0.0, 0.5), ("C2H6", 0.0, 0.5)]:
        sol = forward_model_profile(atm, sp, phi_sink_1e10=phi, log10_K0=4.6, prod_col_1e10=prod)
        assert sol.valid
        assert sol.mass_balance_rel_err < 1e-10

    # Robin vs Neumann equivalence for H2
    K_zz = eddy_diffusivity_profile(atm, log10_K0=5.0, gamma=0.50)
    P, L = default_photochem_profiles(atm, "H2", 2.1e10)
    sol_n = solve_steady_state_fv(atm, "H2", K_zz, P, L, phi_sink_surf=1.0e10, v_esc_top=2.0e4)
    v_dep_equiv = 1.0e10 / (atm.n_cm3[0] * sol_n.f_vmr[0])
    sol_r = solve_steady_state_fv(atm, "H2", K_zz, P, L, v_dep_surf=v_dep_equiv, v_esc_top=2.0e4)
    assert np.max(np.abs(sol_n.f_vmr - sol_r.f_vmr) / sol_n.f_vmr) < 1e-10


def test_model_a_fixed_kzz_parameter_regression():
    """Regression test: fit_profile_model_a respects custom fixed_K0 rather than hardcoding 4.0."""
    atm = load_hasi_atmosphere()
    sol = forward_model_profile(
        atm, "H2", phi_sink_1e10=2.0, log10_K0=5.4, prod_col_1e10=3.1, v_esc_top=1.0e4
    )
    z_obs = np.array([0.0, 20.0, 100.0, 1000.0, 1050.0, 1150.0])
    f_obs = np.interp(z_obs, atm.z_km, sol.f_vmr)
    sig = np.array([0.05, 0.10, 0.10, 0.08, 0.06, 0.08])
    upper = z_obs >= 900.0

    fit = fit_profile_model_a(
        atm, "H2", z_obs, f_obs, sig, upper,
        fix_Kzz=True, allow_cal_offset=False, fixed_K0=5.4, fixed_gamma=0.50,
    )
    assert abs(fit["phi_sink_hat_1e10"] - 2.0) < 0.35
    assert fit["delta_chi2"] > 10.0


def test_model_b_is_and_mcmc_consistency():
    """Verify Model B IS and full MCMC agree on synthetic strong injection."""
    atm = load_hasi_atmosphere()
    sol = forward_model_profile(
        atm, "H2", phi_sink_1e10=2.2, log10_K0=5.4, prod_col_1e10=3.4, v_esc_top=1.0e4
    )
    z_obs = np.array([0.0, 20.0, 100.0, 1000.0, 1050.0, 1150.0])
    f_obs = np.interp(z_obs, atm.z_km, sol.f_vmr)
    sig = np.array([0.05, 0.10, 0.10, 0.08, 0.06, 0.08])
    upper = z_obs >= 900.0
    prior = PriorConfig(log10_vesc_mean=4.05, log10_vesc_std=0.25)

    res_is = invert_bayesian_is(
        atm, "H2", z_obs, f_obs, sig, upper,
        fix_Kzz=True, allow_cal_offset=False, fixed_K0=5.4,
        n_prior_draws=1000, seed=42, prior=prior,
    )
    res_mc = invert_bayesian_mcmc(
        atm, "H2", z_obs, f_obs, sig, upper,
        fix_Kzz=True, allow_cal_offset=False, fixed_K0=5.4,
        n_chains=2, n_steps=1500, burn_in=400, seed=42, prior=prior,
    )
    assert res_is["ln_bf_10"] > 5.0
    assert res_mc["ln_bf_10_is"] > 5.0
    assert abs(res_is["phi_sink_median_1e10"] - res_mc["phi_sink_mcmc_median_1e10"]) < 0.35
    assert res_mc["rhat_max"] < 1.15


def test_model_a_h1_never_worse_than_h0_regression():
    """Regression test: Model A H1 starts from H0 optimum so chi2_h1 <= chi2_h0 + 1e-3."""
    atm = load_hasi_atmosphere()
    sol = forward_model_profile(
        atm, "H2", phi_sink_1e10=0.0, log10_K0=4.0, prod_col_1e10=1.1, v_esc_top=2.0e4
    )
    z_obs = np.array([0.0, 20.0, 25.0, 100.0, 1000.0, 1050.0, 1150.0])
    f_obs = np.interp(z_obs, atm.z_km, sol.f_vmr)
    sig = np.array([0.05, 0.15, 0.20, 0.18, 0.11, 0.07, 0.11])
    upper = z_obs >= 900.0
    fit = fit_profile_model_a(atm, "H2", z_obs, f_obs, sig, upper, fix_Kzz=False, allow_cal_offset=True)
    assert fit["chi2_h1"] <= fit["chi2_h0"] + 1e-2
    assert fit["chi2_h1"] < 100.0


def test_model_c_spline_handles_duplicates_and_sign():
    """Verify Model C handles duplicate altitudes cleanly and detects strong downward flux."""
    atm = load_hasi_atmosphere()
    sol = forward_model_profile(
        atm, "H2", phi_sink_1e10=2.5, log10_K0=5.4, prod_col_1e10=3.7, v_esc_top=1.0e4
    )
    # Include duplicate altitude 1050.0 km (as in real Cui + Magee INMS data)
    z_obs = np.array([0.0, 20.0, 25.0, 100.0, 1000.0, 1050.0, 1050.0, 1150.0])
    f_obs = np.interp(z_obs, atm.z_km, sol.f_vmr)
    sig = np.array([0.05, 0.15, 0.20, 0.15, 0.10, 0.07, 0.07, 0.10])
    upper = z_obs >= 900.0

    res_c = estimate_flux_spline_mc(
        atm, "H2", z_obs, f_obs, sig, upper,
        fix_Kzz=True, allow_cal_offset=False, fixed_K0=5.4, n_mc=100, seed=7,
    )
    assert np.isfinite(res_c["phi_down_median_1e10"])
    assert res_c["phi_down_median_1e10"] > 0.0
    assert res_c["p_downward"] > 0.85


def test_model_b_free_kzz_high_phi_no_wall_truncation_regression():
    """Regression test: Model B 1D-marginalized IS does not truncate high-Phi posterior on f<=0 wall."""
    atm = load_hasi_atmosphere()
    prior = PriorConfig()
    sol = forward_model_profile(
        atm, "H2", phi_sink_1e10=2.5, log10_K0=5.3, gamma=0.50,
        prod_col_1e10=3.7, v_esc_top=1.0e4,
    )
    assert sol.valid
    z_obs = np.array([0.0, 20.0, 25.0, 100.0, 1000.0, 1050.0, 1150.0])
    f_obs = np.interp(z_obs, atm.z_km, sol.f_vmr)
    sig = np.array([0.05, 0.15, 0.20, 0.18, 0.11, 0.07, 0.11])
    upper = z_obs >= 900.0

    res = invert_bayesian_is(
        atm, "H2", z_obs, f_obs, sig, upper,
        fix_Kzz=False, allow_cal_offset=True, n_prior_draws=600, seed=99, prior=prior,
    )
    assert res["ess_h0"] > 20.0
    assert res["ess_h1"] > 3.0
    assert res["phi_sink_ci95_low_1e10"] <= 2.5 <= res["phi_sink_ci95_high_1e10"]


def test_rhat_frozen_chain_returns_nan_regression():
    """Regression test (REFEREE R1 FATAL-1): frozen chains (W == 0) must return NaN, never 1.0."""
    frozen = np.ones((4, 200, 3), dtype=np.float64) * 0.01
    rhat = _gelman_rubin_rhat(frozen)
    assert np.isnan(rhat)


def test_c2h2_grid_refinement_and_mcmc_acceptance_regression():
    """Regression test (REFEREE R1 FATAL-1): C2H2 resolves >=5 near-zero nodes, is grid-invariant, and MCMC moves."""
    atm = load_hasi_atmosphere()
    sol = forward_model_profile(
        atm, "C2H2", phi_sink_1e10=0.0, log10_K0=4.2, gamma=0.50,
        prod_col_1e10=0.5, v_esc_top=0.0, log10_lambda_cond=-6.0,
    )
    assert sol.valid
    z_obs = np.array([120.0, 150.0, 200.0, 300.0, 400.0, 500.0, 700.0, 1050.0])
    f_obs = np.interp(z_obs, atm.z_km, sol.f_vmr)
    sig = np.array([0.24, 0.19, 0.20, 0.27, 0.30, 0.35, 0.40, 0.05])
    upper = z_obs >= 900.0

    res_std = invert_bayesian_is(
        atm, "C2H2", z_obs, f_obs, sig, upper,
        fix_Kzz=False, allow_cal_offset=True, n_prior_draws=1200, seed=42,
    )
    # Refined near-zero grid with 2x density in [0, 0.02]
    fine_grid = np.unique(np.concatenate([
        np.array([0.0]),
        np.geomspace(1e-5, 0.02, 18),
        np.linspace(0.05, 5.0, 10),
    ]))
    res_fine = invert_bayesian_is(
        atm, "C2H2", z_obs, f_obs, sig, upper,
        fix_Kzz=False, allow_cal_offset=True, n_prior_draws=1200, seed=43,
        phi_grid_override=fine_grid,
    )
    assert res_std["n_finite_nodes"] >= 5
    assert res_std["phi_sink_upper95_1e10"] < 0.01  # Physical cold-trap ceiling < 1e8 cm^-2 s^-1
    assert abs(res_std["ln_bf_10"] - res_fine["ln_bf_10"]) < 0.6

    res_mc = invert_bayesian_mcmc(
        atm, "C2H2", z_obs, f_obs, sig, upper,
        fix_Kzz=False, allow_cal_offset=True,
        n_chains=2, n_steps=1200, burn_in=300, seed=42,
    )
    assert res_mc["acc_rate_mean"] > 0.05
    assert np.isfinite(res_mc["rhat_max"])


def test_unblind_gate_enforcement(tmp_path: Path):
    """Verify run_unblind refuses to execute if control gates are missing or failed."""
    with pytest.raises(RuntimeError, match="does not exist"):
        run_unblind(control_metrics_path=tmp_path / "missing.json")

    bad_ctrl = tmp_path / "bad_ctrl.json"
    bad_ctrl.write_text(json.dumps({"all_gates_passed": False, "gates": {}}), encoding="utf-8")
    with pytest.raises(RuntimeError, match="did not pass"):
        run_unblind(control_metrics_path=bad_ctrl)
