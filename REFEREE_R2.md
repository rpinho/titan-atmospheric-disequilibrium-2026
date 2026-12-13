# REFEREE_R2.md — Scoped R2 Verification & Final Verdict

**Target Repository:** `titan-atmospheric-disequilibrium-2026`  
**Audited Commit:** `d888205` (`HEAD -> main`)  
**Audit Date (UTC):** 2026-12-13  
**VERDICT:** **ACCEPT**

---

## 1. Item-by-Item Resolution Verification

| R1 Item | Status | Independent R2 Verification Receipt |
|---|---|---|
| **FATAL-1** ($\text{C}_2\text{H}_2$ grid-spacing artifact `-5.521`, frozen 0%-acc MCMC, `W==0 -> rhat=1.0`) | **RESOLVED** | `C2H2_freeKzz_freeCal` now resolves **13 finite near-zero nodes** (`n_finite_nodes = 13`): `ln_bf_10_is = -8.021` (agreeing with converged SD `-7.420`), `phi_sink_is_median = 0.00083` (`8.3e6 cm^-2 s^-1`), `u95 = 0.00154` (`1.54e7 cm^-2 s^-1`, consistent with the physical cold-trap ceiling). 200-trial $\text{C}_2\text{H}_2$ null controls rerun yields `median = -8.069`, `p95 = -6.321`, `FPR = 0.00%`. MCMC moves cleanly (`acc_rate_mean = 0.1681`, `rhat_max = 1.029`). Both `_gelman_rubin_rhat` NaN-on-frozen-chain and $\text{C}_2\text{H}_2$ grid-refinement invariance / MCMC acceptance are locked by permanent pytest regression tests (`test_rhat_frozen_chain_returns_nan_regression`, `test_c2h2_grid_refinement_and_mcmc_acceptance_regression`). |
| **MINOR-1** ($\text{C}_2\text{H}_6$ low IS ESS `7.96/5.60` & docstring/code mismatch) | **RESOLVED** | 85%/15% defensive Student-$t$ + prior mixture and pilot covariance adaptation implemented in `_eval_conditional_logZ` (matching updated docstring). `C2H6_freeKzz_freeCal` `ess_is_h0` increased from `7.96` to **`110.0`**, `ess_is_h1` from `5.60` to **`20.7`** across 23 finite nodes (`C2H2` `ess_is_h0 = 83.7`; free-$K_{zz}$ $\text{H}_2$ `ess_is_h0 = 238–294`). |
| **MINOR-2** (Broken Savage-Dickey `eps_bin = 0.15` sign flip & unconverged clamp) | **RESOLVED** | Adaptive `eps_bin` + `rhat <= 1.15` convergence gate eliminates the `fixedLowKzz` sign flip (`ln_bf_10_sd = +2.970` vs IS `+1.787`) and unconverged false-positive clamp (`NaN` when `rhat_max > 1.15`). Converged $\text{C}_2\text{H}_2$ (`-7.42` vs `-8.02`) and $\text{C}_2\text{H}_6$ (`-2.57` vs `-2.44`) SD and IS Bayes factors agree closely. |
| **MINOR-3** (Prior drift across Models A/B/C & unpinned `ASSUMPTIONS.md` inputs) | **RESOLVED** | Models A, B, and C aligned to `log10_K0_mean = 4.5`, `gamma_std = 0.08`. Exact parameters pinned in `ASSUMPTIONS.md` and independently reproduced verbatim: Assumption 1 abiotic `1.015e-3 / 1.017e-3 / 3.204e-3` & sink `1.279e-3 / 1.280e-3 / 3.138e-3`; Assumption 2 cold-trap screening `3.93e-15` ($\text{C}_2\text{H}_2$) and `8.15e-12` ($\text{C}_2\text{H}_6$). |
| **MINOR-4** (Undisclosed post-freeze edits) | **RESOLVED** | Full blinding & post-freeze change log disclosed in `STATUS.md` Section 3 (`c370a06` -> `cbc8755` -> `d888205`). |

---

## 2. Test Suite & Bit-for-Bit Reproducibility Receipts

- **Bare pytest (`python -m pytest -v`, no `PYTHONPATH` override):** **12/12 PASSED in 9.38s**.
- **Unblinding bit-for-bit reproduction:** Clean execution of `src.run_unblind.run_unblind(output_path=None)` against committed `results/unblind_results.json` yields **`max_diff = 0.000e+00`, `0` mismatches** (including NaN positions) across all 8 configurations $\times$ 3 models.

---

## 3. Final Verdict

**VERDICT: ACCEPT**

All R1 FATAL and MINOR items are cleanly resolved, regression-tested, and independently verified bit-for-bit. The scientific conclusions — no statistically significant evidence for a biological or catalytic surface sink in Titan's atmospheric $\text{H}_2$ ($\ln B_{10} = -0.344$), $\text{C}_2\text{H}_2$ ($\ln B_{10} = -8.021$), or $\text{C}_2\text{H}_6$ ($\ln B_{10} = -2.444$) vertical profiles once $K_{zz}(z)$ uncertainty, tropopause condensation, and calibration offsets are marginalized — are mathematically, numerically, and statistically sound, with caveats honestly disclosed in `GRIEF.md`.
