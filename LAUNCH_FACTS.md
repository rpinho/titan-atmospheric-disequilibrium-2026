# LAUNCH_FACTS.md — Canonical Verified Numbers & Claim Boundaries

**Repository:** `https://github.com/rpinho/titan-atmospheric-disequilibrium-2026`  
**Zenodo DOI (v1.0.0):** `https://doi.org/10.5281/zenodo.25161034` (Concept DOI: `https://doi.org/10.5281/zenodo.25161033`; Record: `https://zenodo.org/records/25161034`)  
**Author:** Ricardo Pinho (ORCID: `0009-0006-2744-2599`)  
**Referee Status:** Blind `CLEAN_ROOM` R2 `ACCEPT` (all R1 1 FATAL + 4 MINOR items resolved and regression-tested; `12/12` pytest passing; `max_diff = 0.000e+00` bit-for-bit reproduction).  
**Disclosure:** Directed by Ricardo Pinho; analysis and independent blind CLEAN_ROOM refereeing performed by AI agents; numbers reproduced bit-for-bit from a fresh clone. Not externally peer-reviewed.

---

## 1. Verified Headline Numbers (`results/unblind_results.json`)

- **Primary $\text{H}_2$ result (Combined GCMS + CIRS + INMS, $N=8$, Free $K_{zz}$, Free $\delta_{\text{cal}}$):**
  - Model B (1D-marginalized Student-$t$ IS): $\ln B_{10} = -0.344$ ($\text{ESS}_{H_0} = 238.0$)
  - Posterior $\Phi_{\text{sink}}$: median $1.72 \times 10^{10}\text{ cm}^{-2}\text{s}^{-1}$, 95% CI $[0.09, 3.63] \times 10^{10}$, 95% upper bound $< 3.37 \times 10^{10}\text{ cm}^{-2}\text{s}^{-1}$
  - Model A (NLLS/BIC): $\Delta\chi^2 = 1.36$, $\Delta\text{BIC} = -0.71$
  - Model C (non-parametric spline): $\Phi_{\text{down}} = +1.18\ [-0.29, +29.8] \times 10^{10}\text{ cm}^{-2}\text{s}^{-1}$ ($p_{\text{down}} = 0.836$)
- **Strobel (2010) fixed high-$K_{zz}$ regime ($\log_{10} K_0 = 5.0$, $N=8$):**
  - Model B: $\ln B_{10} = +183.150$ ($\text{ESS}_{H_0} = 128.9$, $\hat{R} = 1.002$)
  - Posterior $\Phi_{\text{sink}}$: $1.42\ [1.26, 1.67] \times 10^{10}\text{ cm}^{-2}\text{s}^{-1}$ (Model A: $1.31 \times 10^{10}$, $\Delta\chi^2 = 385.82$, $\Delta\text{BIC} = +383.74$)
  - Model C: $+5.95\ [+0.69, +21.1] \times 10^{10}$ ($p_{\text{down}} = 0.992$)
- **$\text{C}_2\text{H}_2$ (acetylene, Free $K_{zz}$, Free $\delta_{\text{cal}}$, $N=8$):**
  - Model B: $\ln B_{10} = -8.021$ ($\text{ESS}_{H_0} = 83.7$, 13 resolved near-zero nodes; converged Savage-Dickey $-7.420$; MCMC $\hat{R} = 1.029$, acceptance $16.8\%$)
  - Posterior $\Phi_{\text{sink}}$: median $8.3 \times 10^{6}\text{ cm}^{-2}\text{s}^{-1}$, 95% upper bound $< 1.54 \times 10^{7}\text{ cm}^{-2}\text{s}^{-1}$
  - Model A: $\Delta\chi^2 = 0.00$, $\Delta\text{BIC} = -2.08$
  - Cold-trap screening ratio at $70.35\text{ K}$ tropopause: $< 3.93 \times 10^{-15}$
- **$\text{C}_2\text{H}_6$ (ethane, Free $K_{zz}$, Free $\delta_{\text{cal}}$, $N=6$):**
  - Model B: $\ln B_{10} = -2.444$ ($\text{ESS}_{H_0} = 110.0$, 23 nodes; Savage-Dickey $-2.57$; MCMC $\hat{R} = 1.012$, acceptance $28.2\%$)
  - Posterior $\Phi_{\text{sink}}$: median $1.87 \times 10^{9}\text{ cm}^{-2}\text{s}^{-1}$, 95% upper bound $< 3.46 \times 10^{9}\text{ cm}^{-2}\text{s}^{-1}$
  - Model A: $\Delta\chi^2 = 0.00$, $\Delta\text{BIC} = -1.79$
  - Cold-trap screening ratio at $70.35\text{ K}$ tropopause: $< 8.15 \times 10^{-12}$

---

## 2. Pre-Unblinding Control Verification (`results/control_metrics.json`)

- **4,200 synthetic realizations total** (4,000 $\text{H}_2$ + 200 $\text{C}_2\text{H}_2$ condensation nulls):
  - Strong fixed-$K_{zz}$ injections ($N=579$): `-1.19%` signed rel. bias (`6.82%` abs.), `99.65%` (577/579) detection at $\ln B_{10} > 3$.
  - 95% CI coverage ($N=2,000$): `90.9%` fixed-$K_{zz}$, `94.3%` free-$K_{zz}$, `92.6%` overall.
  - Model C strong-injection flux sign recovery: `99.11%`.
  - Abiotic-only $\text{H}_2$ nulls ($N=1,000$): `0.00%` FPR at both $\ln B_{10} > 3$ and $\ln B_{10} > 5$.
  - Scrambled-altitude $\text{H}_2$ nulls ($N=1,000$): median $\ln B_{10} = -2.791$, `0.00%` FPR at $> 5$.
  - Abiotic condensation $\text{C}_2\text{H}_2$ nulls ($N=200$): median $\ln B_{10} = -8.069$, p95 $-6.321$, `0.00%` FPR at $> 5$.

---

## 3. Strict Claim Boundaries

- **What IS proven:** Existing global-mean Cassini-Huygens vertical profiles of $\text{H}_2$, $\text{C}_2\text{H}_2$, and $\text{C}_2\text{H}_6$ do **not** provide statistically significant evidence for a biological or catalytic surface sink once $K_{zz}(z)$ uncertainty, tropopause condensation, and calibration offsets are marginalized. Strobel (2010)'s apparent downward $\text{H}_2$ flux is reproduced quantitatively ($\ln B_{10} = +183.15$) only when $K_{zz}$ is fixed high ($\log_{10} K_0 = 5.0$).
- **What is NOT proven:** This study does **not** prove $\Phi_{\text{sink}} = 0$ or rule out methanogenic life on Titan. The 95% credible interval on $\text{H}_2$ surface flux ($[0.09, 3.63] \times 10^{10}\text{ cm}^{-2}\text{s}^{-1}$) still permits a Strobel-scale flux because $K_{zz}$ and $\Phi_{\text{sink}}$ are strongly degenerate; breaking the degeneracy requires direct lower-tropospheric/boundary-layer $\text{H}_2$ gradient measurements (e.g., Dragonfly) or joint multi-species ($\text{H}_2 + \text{CH}_4 + {}^{40}\text{Ar}$) inversions.
