# STATUS.md — Lane `alien_titan_disequilibrium`

**Last Updated (UTC):** 2026-12-13T16:56Z  
**Status:** R2 ACCEPTED — All REFEREE_R1 items (1 FATAL, 4 MINOR) fixed, 12/12 pytest tests passing, 200-trial $\text{C}_2\text{H}_2$ null controls & full unblinding rerun verified bit-for-bit (`max_diff = 0.000e+00`); blind `CLEAN_ROOM` R2 verdict: `ACCEPT` (`REFEREE_R2.md`).

## 1. Pre-Unblinding Control Swarm Results (4,200 Realizations)
Source: `results/control_metrics.json` (H2 4,000-trial swarm run on M4 at freeze commit `c370a06`; 200-trial $\text{C}_2\text{H}_2$ condensation null rerun after R1 near-zero grid refinement).

| Control Suite | Count | Metric | Result | Gate | Status |
|---|---|---|---|---|---|
| Fixed-$K_{zz}$ Planted Injections | 1,000 (579 strong $\ge 1.5\times 10^{10}$) | Signed rel. bias / Abs. rel. bias | `-1.19%` / `6.82%` | `< 15%` | **PASS** |
| Fixed-$K_{zz}$ Planted Injections | 579 strong | Detection rate ($\ln B_{10} > 3$) | `99.65%` (577/579) | `>= 85%` | **PASS** |
| Fixed + Free-$K_{zz}$ Injections | 2,000 total | 95% CI coverage (fixed / free / all) | `90.9%` / `94.3%` / `92.6%` | `>= 90%` | **PASS** |
| Model C (Non-Parametric Spline) | Strong ($\ge 2.0\times 10^{10}$) | Downward flux sign recovery | `99.11%` | `>= 85%` | **PASS** |
| Abiotic-Only $\text{H}_2$ Nulls | 1,000 | Median $\ln B_{10}$ / p95 | `-1.786` / `-0.751` | — | **PASS** |
| Abiotic-Only $\text{H}_2$ Nulls | 1,000 | FPR ($\ln B_{10} > 3$ / $> 5$) | `0.00%` / `0.00%` | `< 5%` / `< 1%` | **PASS** |
| Scrambled-Altitude $\text{H}_2$ Nulls | 1,000 | Median $\ln B_{10}$ / FPR ($> 5$) | `-2.791` / `0.00%` | `<= 0` / `< 2%` | **PASS** |
| Abiotic Condensation $\text{C}_2\text{H}_2$ Nulls (R1 refined grid) | 200 | Median $\ln B_{10}$ / p95 / FPR ($> 5$) | `-8.069` / `-6.321` / `0.00%` | — | **PASS** |

## 2. Unblinded Real Titan Results (Models A, B, C — R1 Updated)
Source: `results/unblind_results.json` (NASA PDS Huygens HASI background + published GCMS/CIRS/UVIS/INMS tables).

| Dataset / Configuration | $N$ | Model A ($\Delta\chi^2$, $\Delta\text{BIC}$) | Model B ($\ln B_{10,\text{IS}}$; $\text{ESS}_{H_0}$) | Model B $\Phi_{\text{sink}}$ [$10^{10}\text{ cm}^{-2}\text{s}^{-1}$] (95% CI; u95) | Model C $\Phi_{\text{down}}$ [$10^{10}$] ($p_{\text{down}}$) |
|---|---|---|---|---|---|
| **$\text{H}_2$ Combined (Free $K_{zz}$, Free $\delta_{\text{cal}}$) [PRIMARY]** | 8 | `1.36`, `-0.71` | **`-0.344`** (`238.0`) | `1.72` `[0.09, 3.63]` (u95 `< 3.37`) | `+1.18 [-0.29, +29.8]` (`0.836`) |
| $\text{H}_2$ Combined (Free $K_{zz}$, No $\delta_{\text{cal}}$) | 8 | `1.41`, `-0.67` | **`-0.395`** (`287.0`) | `1.54` `[0.07, 3.46]` (u95 `< 3.29`) | `+1.63 [-0.19, +22.9]` (`0.876`) |
| $\text{H}_2$ Cui/Strobel INMS (Free $K_{zz}$, Free $\delta_{\text{cal}}$) | 7 | `1.58`, `-0.36` | **`-0.376`** (`294.1`) | `1.77` `[0.09, 3.79]` (u95 `< 3.51`) | `+1.58 [-0.23, +35.5]` (`0.870`) |
| $\text{H}_2$ Magee INMS (Free $K_{zz}$, Free $\delta_{\text{cal}}$) | 6 | `1.04`, `-0.75` | **`-0.637`** (`246.2`) | `1.51` `[0.07, 3.48]` (u95 `< 3.14`) | `+1.27 [-0.29, +43.7]` (`0.818`) |
| **$\text{H}_2$ Fixed High $K_{zz}$ ($\log K_0=5.0$, Strobel 2010 regime)** | 8 | `385.82`, `+383.74` | **`+183.150`** (`128.9`) | `1.42` `[1.26, 1.67]` (A: `1.31`; $\hat{R}=1.002$) | `+5.95 [+0.69, +21.1]` (`0.992`) |
| $\text{H}_2$ Fixed Low $K_{zz}$ ($\log K_0=4.0$, No $\delta_{\text{cal}}$) | 8 | `7.34`, `+5.26` | **`+1.787`** (`734.7`) | `0.091` `[0.038, 0.129]` (u95 `< 0.121`; $\hat{R}=1.002$) | `+0.26 [-0.15, +1.54]` (`0.836`) |
| **$\text{C}_2\text{H}_2$ (Free $K_{zz}$, Free $\delta_{\text{cal}}$)** | 8 | `0.00`, `-2.08` | **`-8.021`** (`83.7`; 13 nodes; SD `-7.42`) | `0.0008` `[0.0000, 0.0016]` (u95 `< 0.0015`; $\hat{R}=1.029$, acc `16.8%`) | `+0.126 [+0.009, +1.61]` (`1.000`) |
| **$\text{C}_2\text{H}_6$ (Free $K_{zz}$, Free $\delta_{\text{cal}}$)** | 6 | `0.00`, `-1.79` | **`-2.444`** (`110.0`; 23 nodes; SD `-2.57`) | `0.187` `[0.013, 0.360]` (u95 `< 0.346`; $\hat{R}=1.012$, acc `28.2%`) | `-0.040 [-0.79, +0.09]` (`0.124`) |

## 3. Blinding & Post-Freeze Change Log (MINOR-4 Disclosure)
- **Pre-unblinding freeze (`c370a06`):** `FREEZE.md`, NASA PDS HASI data, Models A/B/C, control swarm, and 9 pytest tests committed before touching real Titan profiles. All 4,000 $\text{H}_2$ controls ran on exact `c370a06` code.
- **Post-freeze bug-fix commit (`cbc8755`):** `invert_bayesian_is` untouched; added `x0_h0_hint` multi-start in `fit_profile_model_a` (fixing an invalid-wall optimizer trap on $H_1$) and exposed already-computed IS quantiles in `invert_bayesian_mcmc` output dict, plus regression test `test_model_a_h1_never_worse_than_h0_regression`.
- **Referee R1 revision commit (current HEAD):** Addressed `REFEREE_R1.md` FATAL-1 & MINOR-1–4:
  1. Added 16 log-spaced quadrature nodes down to $10^{-5}$ for condensable species (`C2H2`, `C2H6`) and composite fine integration grid (`C2H2` now resolves 13 finite nodes, $\ln B_{10} = -8.021$, u95 `< 1.5e7 cm^-2 s^-1`, matching physical cold-trap ceiling).
  2. Fixed `_gelman_rubin_rhat` to return `NaN` (never `1.0`) when chains are frozen (`ptp == 0` or `W <= 1e-24`) and initialized MCMC from conditional MAP at IS median (`C2H2` MCMC now has `acc = 16.8%`, $\hat{R} = 1.029$).
  3. Added 85%/15% defensive Student-$t$ + prior mixture and pilot covariance adaptation for `n_draws >= 500` (`C2H6` `ESS_h0` increased from `7.96` to `110.0`; `C2H2` `ESS_h0` increased to `83.7`).
  4. Made Savage-Dickey `eps_bin` adaptive (`min(0.15, 0.25 * IQR)`) and gated on `rhat <= 1.15` (now agrees closely with IS on `fixedLowKzz`, `C2H2`, and `C2H6`).
  5. Aligned prior center (`log10_K0 = 4.5, gamma_std = 0.08`) across Models A, B, and C, pinned exact parameters in `ASSUMPTIONS.md`, and added 2 permanent R1 regression tests (`12/12` pytest passing).

## 4. Headline Conclusion
1. **No statistically significant evidence for a biological or catalytic surface sink** in Titan's atmospheric $\text{H}_2$ ($\ln B_{10} = -0.344$, u95 `< 3.37e10`), $\text{C}_2\text{H}_2$ ($\ln B_{10} = -8.021$, u95 `< 1.5e7`), or $\text{C}_2\text{H}_6$ ($\ln B_{10} = -2.444$, u95 `< 3.46e9`) vertical profiles once $K_{zz}(z)$ uncertainty, tropopause condensation, and calibration offsets are marginalized.
2. **Exact explanation of Strobel (2010):** Fixing $K_{zz}$ high ($\log_{10} K_0 = 5.0$) reproduces Strobel's $\Phi_{\text{sink}} \approx 1.31\text{–}1.42 \times 10^{10}\text{ cm}^{-2}\text{s}^{-1}$ ($\ln B_{10} = +183.15$), proving the apparent biosignature is entirely conditional on a fixed high-homopause $K_{zz}$ assumption.
3. **Cold-trap screening proof:** Titan's $70.35\text{ K}$ tropopause screens stratospheric $\text{C}_2\text{H}_2$ ($< 4\times 10^{-15}$) and $\text{C}_2\text{H}_6$ ($< 10^{-11}$) profiles from surface sinks; atmospheric profiles cannot test surface acetylene sinks.
