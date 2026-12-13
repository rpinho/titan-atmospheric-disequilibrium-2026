# FREEZE.md — Pre-Unblinding Analysis Protocol

**Lane:** `alien_titan_disequilibrium`  
**Status:** FROZEN BEFORE UNBLINDING REAL TITAN CHEMICAL PROFILES  
**Date (UTC):** 2026-12-13  

## 1. Scientific Question
Independent multi-model reanalysis of Titan's atmospheric $\text{H}_2$, $\text{C}_2\text{H}_2$ (acetylene), and $\text{C}_2\text{H}_6$ (ethane) vertical-profile chemical-disequilibrium / surface-sink biosignature hypothesis (McKay & Smith 2005; Strobel 2010; Clark et al. 2010).

Specifically, we test whether public Cassini (CIRS, INMS, UVIS) and Huygens (HASI, GCMS) vertical-profile observations require a nonzero downward surface sink flux $\Phi_{\text{sink}} > 0$ (in $\text{cm}^{-2}\text{s}^{-1}$, referenced to Titan's surface $R_T = 2575\text{ km}$) relative to an abiotic zero-surface-sink baseline ($\Phi_{\text{sink}} = 0$ for non-condensable $\text{H}_2$; condensation-only cold-trap sink for $\text{C}_2\text{H}_2$ and $\text{C}_2\text{H}_6$), once eddy-diffusivity $K_{zz}(z)$ uncertainty, stratospheric condensation/aerosol loss, and cross-instrument calibration offsets are explicitly marginalized.

## 2. Allowed Raw Data Inputs
1. **Background atmosphere ($z, P, T, n$):** NASA PDS Huygens HASI Level-4 profiles downloaded directly from `pds-atmospheres.nmsu.edu` (`HASI_L4_ATMO_PROFILE_DESCEN.TAB`, 0–146.8 km; `HASI_L4_ATMO_PROFILE_ENTRY.TAB`, 146.8–1380.2 km; Fulchignoni et al. 2005).
2. **Published Titan chemical vertical profiles (locked for post-freeze unblinding only):**
   - **$\text{H}_2$:** Huygens GCMS surface & troposphere (Niemann et al. 2010, JGR 115, E12006), Cassini CIRS troposphere (Courtin et al. 2008, 2012), Cassini INMS thermosphere (Cui et al. 2008, 2009; Magee et al. 2009; Strobel 2010).
   - **$\text{C}_2\text{H}_2$:** Cassini CIRS low-latitude stratosphere (Vinatier et al. 2007, 2010; Coustenis et al. 2007, 2010; Teanby et al. 2008), Cassini UVIS mesosphere (Koskinen et al. 2011), Cassini INMS thermosphere (Magee et al. 2009), Huygens GCMS / VIMS lower-atmosphere constraints (Niemann et al. 2010; Clark et al. 2010).
   - **$\text{C}_2\text{H}_6$:** Cassini CIRS low-latitude stratosphere (Vinatier et al. 2007, 2010; Coustenis et al. 2007, 2010), Cassini INMS thermosphere (Magee et al. 2009), Huygens GCMS surface/troposphere constraints (Niemann et al. 2010).

## 3. Three Independent Models (Swarm Architecture)
All three models operate on the same HASI background atmosphere $n(z), T(z), P(z), g(z)$ on $z \in [0, 1250]\text{ km}$:

1. **Model A — Steady-State 1D Spherical-Shell Boundary-Value ODE Solver (`src/ode_bvp.py`):**
   - Solves $\frac{1}{r^2}\frac{d}{dz}(r^2 \Phi_i) = P_i(z) - L_i(z) n_i - L_{\text{cond},i}(z)$ with eddy diffusion $K_{zz}(z)$ and molecular + thermal diffusion $D_i(z), \alpha_{T,i}$ using a conservative finite-volume tridiagonal steady-state solver, cross-checked against `scipy.integrate.solve_bvp` to $<10^{-3}$ relative error and against an exact analytical constant-$K_{zz}$ solution to $<10^{-5}$.
   - Profile-likelihood / nonlinear least-squares inversion for $\Phi_{\text{sink}}$ under both fixed-$K_{zz}$ and free-$K_{zz}$ parameterizations, computing $\Delta \chi^2$ and AIC/BIC.

2. **Model B — Bayesian MCMC Profile Inversion (`src/bayesian_mcmc.py`):**
   - Compares $H_0$ ($\Phi_{\text{sink}} = 0$, abiotic) vs $H_1$ ($\Phi_{\text{sink}} \in [0, 5\times 10^{10}]\text{ cm}^{-2}\text{s}^{-1}$, nonzero surface sink) using adaptive Metropolis-Hastings MCMC with explicit marginalization over:
     - Eddy diffusivity profile parameters: $\log_{10} K_0$ (lower stratosphere), power-law exponent $\gamma$ (so $K_{zz}(z) = K_0 (n_0/n(z))^\gamma$ capped at $K_{\max}$), and tropospheric $K_{\text{trop}}$.
     - Photochemical production scale $\alpha_P$ and upper-boundary escape flux $\Phi_{\text{esc}}$ (for $\text{H}_2$) or stratospheric condensation/aerosol sink rate $\lambda_{\text{cond}}$ (for $\text{C}_2\text{H}_2, \text{C}_2\text{H}_6$).
     - Cross-instrument multiplicative calibration offset $\delta_{\text{cal}}$ (INMS vs GCMS/CIRS; prior $\mathcal{N}(0, 0.15^2)$ in $\ln f$, plus a zero-offset sensitivity test).
   - Computes Bayes factor $\ln B_{10}$ via Savage-Dickey density ratio (cross-checked against importance-sampled / Laplace marginal likelihood) and 95% credible intervals for $\Phi_{\text{sink}}$.

3. **Model C — Non-Parametric Smoothing-Spline Gradient & Flux-Uncertainty Propagator (`src/spline_flux.py`):**
   - Completely independent of photochemical production/loss assumptions $P_i(z), L_i(z)$.
   - Fits regularized cubic smoothing splines to $\ln f_i(z)$ (with bootstrap/Monte Carlo propagation of observational errors, $K_{zz}(z)$ prior draws, and calibration offsets), directly evaluating the local diffusive flux $\Phi_i(z) = -n(z) K_{zz}(z) df_i/dz - \text{mol. diff.}$ in the lower atmosphere and stratosphere/mesosphere.

## 4. Pre-Unblinding Injection & Null Control Gates (MANDATORY)
Before running ANY statistic on real Titan chemical profiles, the pipeline MUST pass all gates on synthetic data:
1. **Synthetic Planted-Injection Swarm ($N \ge 2,000$ realizations):**
   - Sweep planted surface sink flux $\Phi_{\text{sink}}^{\text{true}} \in [0, 5\times 10^{10}]\text{ cm}^{-2}\text{s}^{-1}$ and varying $K_{zz}(z)$ profiles (spanning $10^3$ to $10^7\text{ cm}^2\text{s}^{-1}$).
   - **Pass Gate I1 (Recovery):** For strong planted $\text{H}_2$ sinks ($\Phi_{\text{sink}}^{\text{true}} \ge 1.5\times 10^{10}\text{ cm}^{-2}\text{s}^{-1}$) with known $K_{zz}$, Model A and Model B recover $\Phi_{\text{sink}}$ with median relative bias $< 15\%$ and detection rate ($\ln B_{10} > 3$ or $\Delta\chi^2 > 9$) $\ge 85\%$.
   - **Pass Gate I2 (Degeneracy Honesty):** When $K_{zz}$ and $\delta_{\text{cal}}$ are marginalized freely, the pipeline MUST accurately reflect broadened credible intervals (95% CI coverage $\ge 90\%$ across all $2,000$ injections, not overconfident).
   - **Pass Gate I3 (Model C Flux Sign):** Model C recovers the correct flux sign (downward) in $\ge 85\%$ of strong-sink injections ($\Phi_{\text{sink}}^{\text{true}} \ge 2\times 10^{10}$).
2. **Abiotic-Only & Scrambled-Altitude Null Swarm ($N \ge 2,000$ realizations):**
   - 1,000 abiotic-only ($\Phi_{\text{sink}}^{\text{true}} = 0$) synthetic profiles across random $K_{zz}$, $\Phi_{\text{esc}}$, and $\delta_{\text{cal}}$ draws.
   - 1,000 scrambled-altitude null profiles (permuting vertical measurement residuals/altitudes).
   - **Pass Gate N1 (False Positive Rate):** Under abiotic-only nulls, false-positive rate for strong biosignature claim ($\ln B_{10} > 5$, i.e. $B_{10} > 148$) MUST be $< 1.0\%$, and for moderate claim ($\ln B_{10} > 3$) MUST be $< 5.0\%$.
   - **Pass Gate N2 (Scrambled Nulls):** Scrambled-altitude nulls produce $\text{median}(\ln B_{10}) \le 0$ and false-positive rate ($\ln B_{10} > 5$) $< 2.0\%$.

## 5. Decision Thresholds (Locked)
- **$\ln B_{10} > 5$** (and consistent across Models A, B, C, surviving $K_{zz}$ and calibration marginalization): Strong evidence for a nonzero surface sink.
- **$1 < \ln B_{10} \le 5$**: Weak/ambiguous evidence; degenerate with transport or calibration.
- **$\ln B_{10} \le 1$**: No evidence for a nonzero surface sink beyond abiotic transport/condensation/escape; report 95% upper bound on $\Phi_{\text{sink}}$.
