# ASSUMPTIONS.md — Explicit Assumptions, Proofs & Counterexamples

Per `SWARM_IT_RULES.md` (#3), every implicit assumption in our 1D multi-model reanalysis of Titan's $\text{H}_2$, $\text{C}_2\text{H}_2$, and $\text{C}_2\text{H}_6$ vertical profiles is listed below with either a mathematical/numerical proof or a concrete counterexample computed on NASA PDS Huygens HASI data.

---

## Assumption 1: Identifiability of $\text{H}_2$ Surface Sink Flux $\Phi_{\text{sink}}$ Without Independently Fixed $K_{zz}(z)$
- **Claim tested:** Does a measured thermosphere-to-troposphere $\text{H}_2$ ratio $f_{\text{H}_2}(1050\text{ km}) / f_{\text{H}_2}(0\text{ km}) \approx 3.2\text{–}3.9$ uniquely identify a nonzero surface sink $\Phi_{\text{sink}} > 0$?
- **Verdict:** **DISPROVEN — Concrete Counterexample.**
- **Mathematical mechanism:** Above the homopause ($z_h$, defined by $K_{zz}(z_h) \approx D_{\text{H}_2}(z_h)$), molecular diffusive separation enriches light $\text{H}_2$ ($m = 2.016\text{ amu} \ll m_a = 27.8\text{ amu}$) exponentially with scale height $(1/H_a - 1/H_{\text{H}_2})^{-1} \approx 1.08 H_a$:
  $$\frac{f_{\text{H}_2}(z_{\text{top}})}{f_{\text{H}_2}(z_h)} \approx \exp\!\left(\int_{z_h}^{z_{\text{top}}} \frac{D_{\text{H}_2}}{K_{zz}+D_{\text{H}_2}} \left|\beta_{\text{H}_2}\right| dz\right) - \mathcal{O}\!\left(\frac{\Phi_{\text{esc}}}{n D_{\text{H}_2}}\right).$$
  Lowering $K_{zz}$ lowers the homopause $z_h$, increasing the diffusive-enrichment ratio $f(1050)/f(0)$ **even when $\Phi_{\text{sink}} = 0$**. Conversely, raising $K_{zz}$ raises $z_h$, flattening the abiotic profile so that reproducing the same $f(1050)/f(0)$ requires a large downward flux $\Phi_{\text{sink}} > 0$ across the stratosphere/mesosphere.
- **Exact numerical counterexample (NASA PDS HASI atmosphere, `src/ode_bvp.py`):**
  - **Abiotic state** ($\Phi_{\text{sink}} = 0.0$, $\log_{10} K_0 = 4.0$, $\gamma = 0.50$, $P_{\text{col}} = 1.1\times 10^{10}\text{ cm}^{-2}\text{s}^{-1}$, $v_{\text{esc}} = 2.0\times 10^4\text{ cm s}^{-1}$):
    $f_{\text{H}_2}(0\text{ km}) = 1.015 \times 10^{-3}$, $f_{\text{H}_2}(100\text{ km}) = 1.017 \times 10^{-3}$, $f_{\text{H}_2}(1050\text{ km}) = 3.204 \times 10^{-3}$ (ratio $3.16$).
  - **Surface-sink state** ($\Phi_{\text{sink}} = 0.80 \times 10^{10}\text{ cm}^{-2}\text{s}^{-1}$, $\log_{10} K_0 = 5.0$, $\gamma = 0.50$, $P_{\text{col}} = 1.9\times 10^{10}\text{ cm}^{-2}\text{s}^{-1}$, $v_{\text{esc}} = 2.0\times 10^4\text{ cm s}^{-1}$):
    $f_{\text{H}_2}(0\text{ km}) = 1.279 \times 10^{-3}$, $f_{\text{H}_2}(100\text{ km}) = 1.280 \times 10^{-3}$, $f_{\text{H}_2}(1050\text{ km}) = 3.138 \times 10^{-3}$ (ratio $2.45$; at $\Phi_{\text{sink}} = 1.15 \times 10^{10}, P_{\text{col}} = 2.25\times 10^{10}$, $f(0) = 1.01 \times 10^{-3}$ and ratio $= 3.10$, matching the abiotic state to $< 2\%$ at every observed altitude!).
- **Consequence:** Any model that fixes $K_{zz}(z)$ high (e.g., Strobel 2010's high-homopause regime) artificially inflates evidence for $\Phi_{\text{sink}} > 0$. Marginalizing over $K_{zz}(z)$ uncertainty (aligned prior center $\log_{10} K_0 \sim \mathcal{N}(4.5, 0.55^2)$, $\gamma \sim \mathcal{N}(0.50, 0.08^2)$ across Models A, B, and C) is mandatory.

---

## Assumption 2: Gas-Phase Vertical Profiles of $\text{C}_2\text{H}_2$ and $\text{C}_2\text{H}_6$ Can Distinguish a Surface Catalytic/Biotic Sink from Stratospheric Condensation / Aerosol Haze Loss
- **Claim tested:** Can Cassini CIRS/UVIS/INMS vertical profiles ($z \ge 100\text{ km}$) of $\text{C}_2\text{H}_2$ or $\text{C}_2\text{H}_6$ distinguish an abiotic tropopause condensation + aerosol haze sink from a surface catalytic/biological sink?
- **Verdict:** **DISPROVEN — Machine-Precision Screening Proof.**
- **Proof:** In Titan's HASI temperature profile, the tropopause reaches $T_{\min} = 70.35\text{ K}$ at $z = 45\text{ km}$ ($P = 1.1\times 10^4\text{ Pa}$). At $70.35\text{ K}$, the saturation vapor mixing ratios are:
  - $f_{\text{sat,min}}(\text{C}_2\text{H}_2) = 5.80 \times 10^{-10}$ (vs stratospheric CIRS $\sim 3\times 10^{-6}$: $> 5,000\times$ supersaturated),
  - $f_{\text{sat,min}}(\text{C}_2\text{H}_6) = 1.85 \times 10^{-7}$ (vs stratospheric CIRS $\sim 1.5\times 10^{-5}$: $\sim 80\times$ supersaturated).
  When condensation operates at $\lambda_{\text{cond}} \ge 10^{-8}\text{ s}^{-1}$, the cold trap pins $f(z_{\text{trop}}) \approx f_{\text{sat}}(z_{\text{trop}})$, creating an effective Dirichlet boundary condition at $z \approx 45\text{–}80\text{ km}$ that removes $\Phi_{\text{cond}} \approx 4.8\text{–}5.0 \times 10^9\text{ cm}^{-2}\text{s}^{-1}$ into precipitating condensate.
- **Exact numerical check (`src/ode_bvp.py`, parameters: $\log_{10} K_0 = 4.2$, $\gamma = 0.50$, $P_{\text{col}} = 0.5\times 10^{10}\text{ cm}^{-2}\text{s}^{-1}$, $\log_{10} \lambda_{\text{cond}} = -6.0$, $v_{\text{esc}} = 0$):** Comparing $\Phi_{\text{sink}} = 0$ vs $\Phi_{\text{sink}} = 10^6\text{ cm}^{-2}\text{s}^{-1}$ (near the maximum vapor-limited tropospheric supply), the maximum relative difference in $f(z)$ across the entire observed stratosphere/mesosphere/thermosphere ($z \ge 100\text{ km}$) is:
  - **$\text{C}_2\text{H}_2$:** $3.93 \times 10^{-15}$ (machine precision),
  - **$\text{C}_2\text{H}_6$:** $8.15 \times 10^{-12}$.
- **Consequence:** Stratospheric downward fluxes of $\text{C}_2\text{H}_2$ and $\text{C}_2\text{H}_6$ are 100% explained by abiotic tropopause condensation + aerosol rainout. Testing a surface sink for $\text{C}_2\text{H}_2$ requires surface compositional mapping (e.g., VIMS/Dragonfly), NOT atmospheric gas-phase vertical profiles.

---

## Assumption 3: Cross-Instrument Calibration Consistency Between Huygens GCMS, Cassini CIRS, and Cassini INMS
- **Claim tested:** Are lower-atmosphere (Huygens GCMS, Cassini CIRS) and thermospheric (Cassini INMS) $\text{H}_2$ mole fractions free of systematic multiplicative calibration offsets?
- **Verdict:** **DISPROVEN — Empirical Counterexample in Published Literature.**
- **Evidence:** Two peer-reviewed reductions of the *same* Cassini INMS dataset at 1050 km report systematically different $\text{H}_2$ mole fractions:
  - Cui et al. (2008) / Strobel (2010): $(3.90 \pm 0.30) \times 10^{-3}$,
  - Magee et al. (2009, Table 5): $(3.38 \pm 0.23) \times 10^{-3}$ — a **15.4% systematic offset** ($1.4\sigma$ difference from the same instrument due to thruster/wall-adsorption and cracking-pattern corrections!).
- **Numerical impact:** On our HASI atmosphere at $\log_{10} K_0 = 4.5$, an abiotic profile has true ratio $f(1050)/f(0) = 1.952$. A $+30\%$ multiplicative INMS calibration bias inflates the apparent ratio to $2.537$, mimicking a $\sim 0.5\times 10^{10}\text{ cm}^{-2}\text{s}^{-1}$ surface sink if $\delta_{\text{cal}} = 0$ is assumed.
- **Consequence:** Our primary Bayesian model explicitly includes a nuisance calibration offset $\delta_{\text{cal}} \sim \mathcal{N}(0, 0.15^2)$ in $\ln f$ on INMS data, and we report both Cui-only and Magee-only sensitivity runs.

---

## Assumption 4: Spherical-Shell Geometry vs Planar 1D Approximation
- **Claim tested:** Can Titan's 0–1250 km atmosphere be modeled with planar 1D continuity $d\Phi/dz = P - L n$ instead of spherical-shell continuity $\frac{1}{r^2}\frac{d}{dz}(r^2 \Phi) = P - L n$?
- **Verdict:** **DISPROVEN — Proof of $>2\times$ Error.**
- **Proof:** Titan's radius is $R_T = 2575\text{ km}$. At $z = 1250\text{ km}$, $r = 3825\text{ km}$, so the spherical area expansion factor is $(r/R_T)^2 = (3825/2575)^2 = \mathbf{2.2065}$. A planar 1D solver underestimates the surface-referenced escape flux by a factor of $2.21\times$ and violates global mass conservation. All three of our models use exact spherical-shell $(r/R_T)^2$ weighting.

---

## Assumption 5: 1D Global-Mean Steady State vs 2D/3D Meridional Circulation & Seasonal Cycles
- **Claim tested:** Does a 1D steady-state model capture Titan's global vertical profiles without bias from 2D/3D seasonal advection?
- **Verdict:** **APPROXIMATION WITH KNOWN LIMITATIONS (Disclosed).**
- **Evidence:** Cassini CIRS observations (Coustenis et al. 2010; Vinatier et al. 2010, 2020; Courtin et al. 2012) show strong pole-to-pole meridional circulation and winter polar vortex enrichment of $\text{C}_2\text{H}_2, \text{C}_2\text{H}_6$, and even modest latitudinal variations in tropospheric $\text{H}_2$ (Courtin et al. 2012).
- **Mitigation:** We restrict CIRS stratospheric profiles to **low-latitude / equatorial global-mean** retrievals ($15^\circ\text{S}$ to equator, where seasonal polar subsidence is minimal), and we test sensitivity to the global-mean INMS reductions. A full 3D GCM coupling thermospheric escape to tropospheric $\text{H}_2$ remains beyond 1D scope and is flagged in `GRIEF.md`.

---

## Assumption 6: Positivity & Exact Mass Balance of the Discretized Steady-State PDE
- **Claim tested:** Does our finite-volume discretization preserve positivity and global mass conservation across 10 orders of magnitude in density ($n(0) = 1.14\times 10^{20}\text{ cm}^{-3}$ to $n(1250) = 1.5\times 10^8\text{ cm}^{-3}$)?
- **Verdict:** **PROVEN — Analytical & Numerical Verification.**
- **Proof:** Our Scharfetter-Gummel exponential-fitting finite-volume scheme (`src/ode_bvp.py`) produces an M-matrix under Robin boundary conditions, guarantees exact telescoping flux cancellation (verified in `tests/test_pipeline.py` to $< 10^{-10}$ relative mass-balance error for $\text{H}_2$, $\text{C}_2\text{H}_2$, and $\text{C}_2\text{H}_6$), matches the exact quadratic analytical solution in the constant-$K_{zz}$ planar limit to $< 10^{-4}$, and matches an independent `scipy.integrate.solve_bvp` solver to $5.08 \times 10^{-4}$ max relative error across $0\text{–}1250\text{ km}$.
