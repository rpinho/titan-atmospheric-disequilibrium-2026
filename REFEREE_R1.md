# REFEREE_R1.md — Independent CLEAN_ROOM Audit

**Target Repository:** `titan-atmospheric-disequilibrium-2026`  
**Audited Commit:** `4cbb7e9` (`HEAD -> main`)  
**Audit Date (UTC):** 2026-12-13  
**VERDICT:** **REVISE**

---

## Executive Summary

This lane presents a well-structured, physics-grounded 1D multi-model reanalysis of Titan's atmospheric $\text{H}_2$, $\text{C}_2\text{H}_2$, and $\text{C}_2\text{H}_6$ vertical profiles using real NASA PDS Huygens HASI background profiles and published Cassini/Huygens mixing-ratio tables. The core **$\text{H}_2$ scientific conclusion** — that Strobel's (2010) apparent $\sim 1.3\text{–}1.4 \times 10^{10}\text{ cm}^{-2}\text{s}^{-1}$ surface sink ($\ln B_{10} = +182.91$) collapses to null ($\ln B_{10} = -0.564$, $\Delta\chi^2 = 0.94$) once $K_{zz}(z)$ uncertainty is marginalized — is **numerically sound, bit-for-bit reproducible, and robust to prior-sensitivity stress tests**.

However, the audit uncovered **one FATAL quantitative defect** affecting the headline **$\text{C}_2\text{H}_2$** numbers in `STATUS.md`, `results/unblind_results.json`, and `results/control_metrics.json`, plus four **MINOR** methodological/hygiene issues. Specifically, the reported $\text{C}_2\text{H}_2$ Bayes factor (`ln B_10 = -5.52146`) and 95% credible interval (`0.012 [0.001, 0.036]`, `u95 < 0.032`) are **100% artifacts of the hardcoded first nonzero quadrature node `phi_grid[1] = 0.04`** (`ln(0.5 * 0.04 / 5.0) = -5.521460917862246`), with an MCMC acceptance rate of `0.0%` masked as `rhat_max = 1.0`. While the qualitative physics conclusion for $\text{C}_2\text{H}_2$ (cold-trap screening) is actually *stronger* than reported, a CLEAN_ROOM referee cannot accept headline Bayesian numbers that are literally grid-spacing constants.

---

## 1. Independent Verification Receipts

### 1.1 Test Suite & Bit-for-Bit Reproducibility
- **Bare pytest hygiene:** `pyproject.toml` sets `pythonpath = ["."]` and `testpaths = ["tests"]`. Running `python -m pytest -v` (no `PYTHONPATH` override) yields **10/10 PASSED in 2.74s**.
- **Unblinding reproduction:** Clean re-execution of `src.run_unblind.run_unblind(output_path=None)` reproduces `results/unblind_results.json` bit-for-bit across all 8 configurations $\times$ 3 models: **`max_diff = 0.000e+00`, `0` diffs $> 10^{-12}$**.
- **ODE/Diffusion physics audit (`src/ode_bvp.py`, `src/atmosphere.py`):**
  - Spherical-shell continuity $\frac{1}{r^2}\frac{d}{dz}(r^2\Phi_i) = P_i - L_i n f_i - L_{\text{cond}}$, molecular + thermal diffusion sign ($\beta = 1/H_i - 1/H_a + \alpha_T d\ln T/dz$, $\alpha_T = -0.38$ for $\text{H}_2$), and Scharfetter-Gummel M-matrix flux discretization (`src/ode_bvp.py:170-232`) are mathematically exact.
  - HASI background verified: $P(0) = 146,658.9\text{ Pa}$, $T(0) = 93.51\text{ K}$, $T_{\min} = 70.35\text{ K}$ at $z = 45.0\text{ km}$, $n(0) = 1.136\times 10^{20}\text{ cm}^{-3}$, $n(1250) = 1.089\times 10^{9}\text{ cm}^{-3}$.
- **$\text{H}_2$ prior-sensitivity stress test (independent check on `H2_combined_freeKzz_freeCal`):**
  - Varying $\Phi_{\text{sink,max}} \in \{2.0, 3.0, 5.0, 10.0\} \times 10^{10}$ yields $\ln B_{10} = \{-0.078, -0.133, -0.564, -1.168\}$ — confirms the $\text{H}_2$ null is **not** an Occam-factor artifact of `phi_sink_max_1e10 = 5.0`.
  - Tightening the $K_{zz}$ prior to $\log_{10} K_0 \sim \mathcal{N}(4.8, 0.30^2)$, $\mathcal{N}(5.0, 0.25^2)$, and $\mathcal{N}(5.0, 0.10^2)$ (with $\gamma$ and $\delta_{\text{cal}}$ free) yields $\ln B_{10} = +1.145, +2.969, +4.628$ — still below the locked strong-evidence threshold $\ln B_{10} > 5$ even at $\sigma(\log_{10} K_0) = 0.10$.

---

## 2. FATAL Items (Must Fix Before Acceptance)

### FATAL-1: $\text{C}_2\text{H}_2$ Headline Bayes Factor (`-5.521`), Upper Bound (`< 0.032`), and Control Median (`-5.521`) Are Pure Quadrature-Grid Artifacts, With Frozen 0%-Acceptance MCMC
- **Locations:**
  - `src/bayesian_mcmc.py:559-562` (`phi_grid[1] = 0.04`), `src/bayesian_mcmc.py:602-604` (linear triangle fallback when `sum(finite) == 1`), `src/bayesian_mcmc.py:647` (`_gelman_rubin_rhat` returns `1.0` when `W == 0`).
  - `results/unblind_results.json:266-286` (`C2H2_freeKzz_freeCal`).
  - `results/control_metrics.json:29` (`C2H2_cond_null_median_lnbf`).
  - `STATUS.md:18, 31, 35`.
- **Exact Numerical Receipt:**
  - Because Titan's $70.35\text{ K}$ tropopause pins $f_{\text{sat,min}}(\text{C}_2\text{H}_2) = 5.802 \times 10^{-10}$, the physical vapor-limited gas-phase surface sink ceiling is $\Phi_{\text{sink}} \lesssim 2\times 10^7\text{ cm}^{-2}\text{s}^{-1}$ (`0.002` in $10^{10}$ units at $\log_{10} K_0 = 4.5$, where `f(0) = -2.146e-12 < 0`; and `< 0.01` even at $\log_{10} K_0 = 5.5$, where `f(0) = -4.326e-10 < 0`).
  - Consequently, on `phi_grid = [0.0, 0.04, 0.10, ...]`, **every single nonzero node $k \ge 1$ returns `logZ = -inf`** (`(0.0, -6.928)`, `(0.04, -inf)`, `(0.10, -inf)`, ...).
  - With `int(np.sum(finite)) == 1`, `invert_bayesian_is` falls into the `else` branch (`src/bayesian_mcmc.py:602-604`), linearly interpolating a right triangle from `(0.0, 1.0)` to `(0.04, 0.0)` with area $0.5 \times 0.04 = 0.02$. Dividing by `pmax = 5.0` produces:
    $$\ln\!\left(\frac{0.5 \times 0.04}{5.0}\right) = \ln(0.004) = \mathbf{-5.521460917862246}$$
    which matches **both** `results/unblind_results.json:266` (`-5.521460917862245`) and `results/control_metrics.json:29` (`-5.521460917862246`) to 15 decimal places.
  - The reported $\text{C}_2\text{H}_2$ posterior median `0.012` ($1.2\times 10^8$) and 95% upper bound `0.032` ($3.2\times 10^8\text{ cm}^{-2}\text{s}^{-1}$) are merely triangle quantiles on `[0, 0.04]` — **$16\times$ larger than the physical vapor-limited ceiling** (every value $> 0.002$ at $\log_{10} K_0 = 4.5$ already yields unphysical $f(0) < 0$).
  - Independent evaluation on a refined grid near zero gives `cond_logZ(0.0) = -6.568`, `cond_logZ(1e-4) = -6.702`, `cond_logZ(1e-3) = -6.728`, `cond_logZ(5e-3) = -104.676`, `cond_logZ(1e-2) = -inf`, showing the true `ln B_10` under `Uniform(0, 5e10)` is $\approx -7.8$ (not `-5.521`).
  - Furthermore, the $\text{C}_2\text{H}_2$ MCMC chain (`unblind_results.json:274-285`) initialized at `phi = 0.01` (already invalid: $f(0) = -3.28\times 10^{-9} < 0$), had **`acc_rate_mean = 0.0`** (100% frozen), and falsely reported **`rhat_max = 1.0`** because `_gelman_rubin_rhat` maps `W == 0` to `1.0` (`src/bayesian_mcmc.py:647`).
- **Required Fix:**
  1. Refine `phi_grid` near zero (or use a species-appropriate log-spaced + linear grid down to $10^{-5}$ in $10^{10}$ units for condensable species, or switch condensable species to Robin deposition-velocity parameterization $v_{\text{dep}} \ge 0$) so the actual valid support of $\text{C}_2\text{H}_2$ is resolved by $\ge 5$ finite quadrature nodes.
  2. Fix `_gelman_rubin_rhat` to return `np.nan` (not `1.0`) when `W == 0`, and ensure MCMC initialization for condensable species starts strictly inside the valid domain (`f > 0`).
  3. Re-run `C2H2` controls and `run_unblind.py`, update `STATUS.md` and `results/*.json`, and add a permanent pytest regression test verifying $\text{C}_2\text{H}_2$ `acc_rate_mean > 0` and grid-refinement invariance of `ln_bf_10_is`.

---

## 3. MINOR Items (Disclose or Fix in Revision)

### MINOR-1: Very Low Importance Sampling ESS on $\text{C}_2\text{H}_6$ and Docstring/Code Mismatch
- **Locations:** `results/unblind_results.json:324-325`; `src/bayesian_mcmc.py:14-15, 498-501`.
- **Receipt:** `C2H6_freeKzz_freeCal` has `ess_is_h0 = 7.96` and `ess_is_h1 = 5.60`, which is too low for low-variance marginal-likelihood estimation (our independent 200-draw check gave `log_Z(0) = -34.69` vs `-34.08` in `unblind_results.json`, a $\sim 0.6$ nat Monte Carlo swing). Also, the module docstring (`bayesian_mcmc.py:14-15`) claims a defensive mixture of *"75% MAP-centered multivariate Student-t + 25% prior"*, whereas `_eval_conditional_logZ` (`lines 498-501`) draws **100% Student-$t$ and 0% prior**. Fix the docstring or add the defensive prior component and increase `n_prior_draws` for $\text{C}_2\text{H}_6$ so `ess_is_h0, ess_is_h1 >= 30`.

### MINOR-2: Broken Savage-Dickey Estimator (`ln_bf_10_sd`) in `unblind_results.json`
- **Locations:** `src/bayesian_mcmc.py:725-731`; `results/unblind_results.json:59, 141`.
- **Receipt:** Hardcoding `eps_bin = 0.15` causes:
  1. **Sign flip** on `H2_combined_fixedLowKzz_noCal`: `ln_bf_10_sd = -3.496` vs `ln_bf_10_is = +1.835` and Model A $\Delta\chi^2 = 7.34$, because the entire posterior `[0.036, 0.128]` lies inside `[0, 0.15]`.
  2. **False-positive clamp** `ln(720) = +6.579` on `H2_combined_freeKzz_noCal` (`rhat_max = 1.53`, 0 MCMC samples `< 0.15`) vs `ln_bf_10_is = -0.505`.
- **Recommendation:** Either compute `eps_bin` adaptively (e.g., KDE/local-linear density at $0^+$ gated on `rhat_max < 1.1`) or mark `ln_bf_10_sd = NaN` when MCMC is unconverged or `eps_bin` exceeds the posterior IQR.

### MINOR-3: Minor Prior-Center Drift Across Models & Unspecified Parameters in `ASSUMPTIONS.md`
- **Locations:** `src/ode_bvp.py:479`, `src/spline_flux.py:89` vs `src/bayesian_mcmc.py:35-38`; `ASSUMPTIONS.md:14-17, 29-31`.
- **Receipt:**
  - Models A and C center $\log_{10} K_0$ at `4.4` (Model A uses $\sigma_\gamma = 0.10$), while Model B centers $\log_{10} K_0$ at `4.5` ($\sigma_\gamma = 0.08$). Aligning these eliminates unnecessary cross-model drift.
  - `ASSUMPTIONS.md` Assumption 2 reports exact screening numbers `3.93e-15` ($\text{C}_2\text{H}_2$) and `8.15e-12` ($\text{C}_2\text{H}_6$) without stating the exact `(log10_K0, prod_col_1e10, log10_lambda_cond)` used (our check with `prod_col=0.5, log10_lcond=-6.0` gave `8.14e-16 / 4.08e-12` at `K0=4.0` and `4.46e-14 / 1.33e-09` at `K0=4.5` — qualitatively identical machine-precision screening, but exact parameters should be pinned in `ASSUMPTIONS.md` or a test). Similarly, Assumption 1 omits `prod_col_1e10`.
  - `_unpack_and_logprior` (`bayesian_mcmc.py:111-153`) omits truncated-Gaussian normalization constants; these cancel identically in `ln B_10 = log_Z_h1 - log_Z_h0` (zero impact on Bayes factors), so this is purely cosmetic for absolute `log_Z`.

### MINOR-4: Post-Freeze Edits in Commit `cbc8755` Should Be Logged
- **Receipt:** `git diff c370a06..cbc8755 -- src/` shows `invert_bayesian_is` (which ran all 4,200 controls) was **untouched** after freeze `c370a06`. The post-freeze edits were benign (`bayesian_mcmc.py`: exposing already-computed IS quantiles in the output dict; `ode_bvp.py`: adding `x0_h0_hint` multi-start and a regression test to fix a Model A optimizer trap). Still, for strict blinding hygiene, disclose these post-freeze patches explicitly in `STATUS.md`.

---

## 4. Path to ACCEPT

The $\text{H}_2$ core result and 4,200-control validation architecture are strong. Fixing **FATAL-1** (resolving the $\text{C}_2\text{H}_2$ quadrature grid near zero, fixing the frozen MCMC and `W == 0 -> rhat = 1.0` bug, and adding a pytest regression test) and addressing **MINOR-1–4** will bring this lane cleanly to `VERDICT: ACCEPT`.
