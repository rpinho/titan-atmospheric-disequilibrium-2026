"""Post-freeze unblinding script for real Titan H2, C2H2, and C2H6 vertical profiles.

Enforces the FREEZE.md gate: refuses to execute unless results/control_metrics.json
exists and all_gates_passed == True.
"""

from __future__ import annotations

import json
from pathlib import Path
import time

from .atmosphere import load_hasi_atmosphere
from .bayesian_mcmc import PriorConfig, invert_bayesian_mcmc
from .ode_bvp import fit_profile_model_a
from .spline_flux import estimate_flux_spline_mc
from .titan_data import (
    ProfileDataset,
    get_titan_c2h2_profile,
    get_titan_c2h6_profile,
    get_titan_h2_profile,
)


def _run_all_models_on_dataset(
    atm,
    ds: ProfileDataset,
    fix_Kzz: bool = False,
    allow_cal_offset: bool = True,
    fixed_K0: float = 4.5,
    fixed_gamma: float = 0.50,
    seed: int = 2026,
) -> dict:
    res_a = fit_profile_model_a(
        atm=atm,
        species_name=ds.species,
        z_obs_km=ds.z_km,
        f_obs=ds.f_vmr,
        sigma_ln_f=ds.sigma_ln_f,
        is_upper_inst=ds.is_upper_inst,
        fix_Kzz=fix_Kzz,
        allow_cal_offset=allow_cal_offset,
        fixed_K0=fixed_K0,
        fixed_gamma=fixed_gamma,
    )
    res_b = invert_bayesian_mcmc(
        atm=atm,
        species_name=ds.species,
        z_obs_km=ds.z_km,
        f_obs=ds.f_vmr,
        sigma_ln_f=ds.sigma_ln_f,
        is_upper_inst=ds.is_upper_inst,
        fix_Kzz=fix_Kzz,
        allow_cal_offset=allow_cal_offset,
        fixed_K0=fixed_K0,
        fixed_gamma=fixed_gamma,
        n_chains=4,
        n_steps=4000,
        burn_in=1000,
        seed=seed,
        prior=PriorConfig(),
    )
    res_c = estimate_flux_spline_mc(
        atm=atm,
        species_name=ds.species,
        z_obs_km=ds.z_km,
        f_obs=ds.f_vmr,
        sigma_ln_f=ds.sigma_ln_f,
        is_upper_inst=ds.is_upper_inst,
        fix_Kzz=fix_Kzz,
        allow_cal_offset=allow_cal_offset,
        fixed_K0=fixed_K0,
        fixed_gamma=fixed_gamma,
        n_mc=500,
        seed=seed + 100,
    )
    return {
        "n_obs": int(len(ds.z_km)),
        "model_a": res_a,
        "model_b": res_b,
        "model_c": res_c,
    }


def run_unblind(
    control_metrics_path: Path | str | None = None,
    output_path: Path | str | None = None,
) -> dict:
    root = Path(__file__).resolve().parents[1]
    if control_metrics_path is None:
        control_metrics_path = root / "results" / "control_metrics.json"
    else:
        control_metrics_path = Path(control_metrics_path)

    if not control_metrics_path.exists():
        raise RuntimeError(
            f"Pre-unblinding gate violation: {control_metrics_path} does not exist. "
            "Run src/run_controls.py first."
        )
    ctrl = json.loads(control_metrics_path.read_text(encoding="utf-8"))
    if not ctrl.get("all_gates_passed", False):
        raise RuntimeError(
            f"Pre-unblinding gate violation: control gates did not pass: {ctrl.get('gates')}"
        )

    t0 = time.time()
    atm = load_hasi_atmosphere()

    h2_comb = get_titan_h2_profile("combined")
    h2_cui = get_titan_h2_profile("strobel_cui")
    h2_magee = get_titan_h2_profile("magee")
    c2h2 = get_titan_c2h2_profile()
    c2h6 = get_titan_c2h6_profile()

    results = {
        "H2_combined_freeKzz_freeCal": _run_all_models_on_dataset(
            atm, h2_comb, fix_Kzz=False, allow_cal_offset=True, seed=1001
        ),
        "H2_combined_freeKzz_noCal": _run_all_models_on_dataset(
            atm, h2_comb, fix_Kzz=False, allow_cal_offset=False, seed=1002
        ),
        "H2_combined_fixedHighKzz_noCal_StrobelRegime": _run_all_models_on_dataset(
            atm, h2_comb, fix_Kzz=True, allow_cal_offset=False, fixed_K0=5.0, fixed_gamma=0.50, seed=1003
        ),
        "H2_combined_fixedLowKzz_noCal": _run_all_models_on_dataset(
            atm, h2_comb, fix_Kzz=True, allow_cal_offset=False, fixed_K0=4.0, fixed_gamma=0.50, seed=1004
        ),
        "H2_strobelCui_freeKzz_freeCal": _run_all_models_on_dataset(
            atm, h2_cui, fix_Kzz=False, allow_cal_offset=True, seed=1005
        ),
        "H2_magee_freeKzz_freeCal": _run_all_models_on_dataset(
            atm, h2_magee, fix_Kzz=False, allow_cal_offset=True, seed=1006
        ),
        "C2H2_freeKzz_freeCal": _run_all_models_on_dataset(
            atm, c2h2, fix_Kzz=False, allow_cal_offset=True, seed=2001
        ),
        "C2H6_freeKzz_freeCal": _run_all_models_on_dataset(
            atm, c2h6, fix_Kzz=False, allow_cal_offset=True, seed=3001
        ),
        "elapsed_sec": round(time.time() - t0, 2),
    }

    if output_path is not None:
        out = Path(output_path)
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_text(json.dumps(results, indent=2), encoding="utf-8")

    return results


if __name__ == "__main__":
    root = Path(__file__).resolve().parents[1]
    res = run_unblind(output_path=root / "results" / "unblind_results.json")
    print(json.dumps(res, indent=2))
