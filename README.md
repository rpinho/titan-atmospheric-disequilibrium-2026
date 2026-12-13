# Titan Atmospheric Disequilibrium Reanalysis (2026)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25161034.svg)](https://doi.org/10.5281/zenodo.25161034)

Independent, pre-registered multi-model Bayesian reanalysis of Titan's atmospheric $\text{H}_2$, $\text{C}_2\text{H}_2$ (acetylene), and $\text{C}_2\text{H}_6$ (ethane) vertical profiles from Cassini (CIRS, INMS, UVIS) and Huygens (HASI, GCMS), testing the catalytic/biological surface-sink hypothesis (McKay & Smith 2005; Strobel 2010; Clark et al. 2010).

## Key Findings

1. **No statistically significant evidence for a biological or catalytic surface sink** once eddy-diffusivity $K_{zz}(z)$ uncertainty, tropopause condensation, and cross-instrument calibration offsets are marginalized:
   - **$\text{H}_2$ (primary free-$K_{zz}$, free-$\delta_{\text{cal}}$):** $\ln B_{10} = -0.344$, $\Delta\chi^2 = 1.36$, $\Delta\text{BIC} = -0.71$, 95% upper bound $\Phi_{\text{sink}} < 3.37 \times 10^{10}\text{ cm}^{-2}\text{s}^{-1}$.
   - **$\text{C}_2\text{H}_2$ (free-$K_{zz}$, free-$\delta_{\text{cal}}$):** $\ln B_{10} = -8.021$, $\Delta\chi^2 = 0.00$, 95% upper bound $\Phi_{\text{sink}} < 1.54 \times 10^{7}\text{ cm}^{-2}\text{s}^{-1}$.
   - **$\text{C}_2\text{H}_6$ (free-$K_{zz}$, free-$\delta_{\text{cal}}$):** $\ln B_{10} = -2.444$, $\Delta\chi^2 = 0.00$, 95% upper bound $\Phi_{\text{sink}} < 3.46 \times 10^{9}\text{ cm}^{-2}\text{s}^{-1}$.
2. **Exact explanation of Strobel (2010):** Fixing $K_{zz}$ high ($\log_{10} K_0 = 5.0$, high-homopause regime) reproduces Strobel's apparent downward $\text{H}_2$ flux ($\Phi_{\text{sink}} \approx 1.31\text{–}1.42 \times 10^{10}\text{ cm}^{-2}\text{s}^{-1}$, $\Delta\chi^2 = 385.82$, $\ln B_{10} = +183.15$). The apparent biosignature is conditional on a fixed high-$K_{zz}$ assumption.
3. **Cold-trap screening of $\text{C}_2\text{H}_2$ and $\text{C}_2\text{H}_6$:** Titan's $70.35\text{ K}$ tropopause cold trap screens stratospheric $\text{C}_2\text{H}_2$ ($< 3.93 \times 10^{-15}$ relative sensitivity) and $\text{C}_2\text{H}_6$ ($< 8.15 \times 10^{-12}$) from surface fluxes; atmospheric vertical profiles cannot test surface acetylene sinks.
4. **Honest scope caveat (see [`GRIEF.md`](GRIEF.md)):** Absence of evidence is not evidence of absence. Because $K_{zz}$ and $\Phi_{\text{sink}}$ are degenerate, current global-mean $\text{H}_2$ profiles do not *require* a surface sink, but their 95% credible interval ($[0.09, 3.63] \times 10^{10}\text{ cm}^{-2}\text{s}^{-1}$) does not rule out a Strobel-scale sink either. Direct boundary-layer $\text{H}_2$ gradient measurements (e.g., Dragonfly) or joint multi-species ($\text{H}_2 + \text{CH}_4 + {}^{40}\text{Ar}$) inversions are needed to break the degeneracy.

---

## Summary of Results

### Unblinded Real Titan Profiles (`results/unblind_results.json`)

| Dataset / Configuration | $N$ | Model A ($\Delta\chi^2$, $\Delta\text{BIC}$) | Model B ($\ln B_{10,\text{IS}}$; $\text{ESS}_{H_0}$) | Model B $\Phi_{\text{sink}}$ [$10^{10}\text{ cm}^{-2}\text{s}^{-1}$] (95% CI; u95) | Model C $\Phi_{\text{down}}$ [$10^{10}$] ($p_{\text{down}}$) |
|---|---|---|---|---|---|
| **$\text{H}_2$ Combined (Free $K_{zz}$, Free $\delta_{\text{cal}}$) [PRIMARY]** | 8 | `1.36`, `-0.71` | **`-0.344`** (`238.0`) | `1.72` `[0.09, 3.63]` (u95 `< 3.37`) | `+1.18 [-0.29, +29.8]` (`0.836`) |
| $\text{H}_2$ Combined (Free $K_{zz}$, No $\delta_{\text{cal}}$) | 8 | `1.41`, `-0.67` | **`-0.395`** (`287.0`) | `1.54` `[0.07, 3.46]` (u95 `< 3.29`) | `+1.63 [-0.19, +22.9]` (`0.876`) |
| $\text{H}_2$ Cui/Strobel INMS (Free $K_{zz}$, Free $\delta_{\text{cal}}$) | 7 | `1.58`, `-0.36` | **`-0.376`** (`294.1`) | `1.77` `[0.09, 3.79]` (u95 `< 3.51`) | `+1.58 [-0.23, +35.5]` (`0.870`) |
| $\text{H}_2$ Magee INMS (Free $K_{zz}$, Free $\delta_{\text{cal}}$) | 6 | `1.04`, `-0.75` | **`-0.637`** (`246.2`) | `1.51` `[0.07, 3.48]` (u95 `< 3.14`) | `+1.27 [-0.29, +43.7]` (`0.818`) |
| **$\text{H}_2$ Fixed High $K_{zz}$ ($\log_{10} K_0=5.0$, Strobel 2010 regime)** | 8 | `385.82`, `+383.74` | **`+183.150`** (`128.9`) | `1.42` `[1.26, 1.67]` (A: `1.31`; $\hat{R}=1.002$) | `+5.95 [+0.69, +21.1]` (`0.992`) |
| $\text{H}_2$ Fixed Low $K_{zz}$ ($\log_{10} K_0=4.0$, No $\delta_{\text{cal}}$) | 8 | `7.34`, `+5.26` | **`+1.787`** (`734.7`) | `0.091` `[0.038, 0.129]` (u95 `< 0.121`; $\hat{R}=1.002$) | `+0.26 [-0.15, +1.54]` (`0.836`) |
| **$\text{C}_2\text{H}_2$ (Free $K_{zz}$, Free $\delta_{\text{cal}}$)** | 8 | `0.00`, `-2.08` | **`-8.021`** (`83.7`; 13 nodes; SD `-7.42`) | `0.0008` `[0.0000, 0.0016]` (u95 `< 0.0015`; $\hat{R}=1.029$) | `+0.126 [+0.009, +1.61]` (`1.000`) |
| **$\text{C}_2\text{H}_6$ (Free $K_{zz}$, Free $\delta_{\text{cal}}$)** | 6 | `0.00`, `-1.79` | **`-2.444`** (`110.0`; 23 nodes; SD `-2.57`) | `0.187` `[0.013, 0.360]` (u95 `< 0.346`; $\hat{R}=1.012$) | `-0.040 [-0.79, +0.09]` (`0.124`) |

### Pre-Unblinding Validation Controls (`results/control_metrics.json`, 4,200 Realizations)

| Control Suite | Count | Metric | Result | Pre-Registered Gate | Status |
|---|---|---|---|---|---|
| Fixed-$K_{zz}$ Planted Injections | 1,000 (579 strong $\ge 1.5\times 10^{10}$) | Signed / Abs. rel. bias | `-1.19%` / `6.82%` | `< 15%` | **PASS** |
| Fixed-$K_{zz}$ Planted Injections | 579 strong | Detection rate ($\ln B_{10} > 3$) | `99.65%` (577/579) | `>= 85%` | **PASS** |
| Fixed + Free-$K_{zz}$ Injections | 2,000 | 95% CI coverage (fixed / free / all) | `90.9%` / `94.3%` / `92.6%` | `>= 90%` | **PASS** |
| Model C (Non-Parametric Spline) | Strong ($\ge 2.0\times 10^{10}$) | Downward flux sign recovery | `99.11%` | `>= 85%` | **PASS** |
| Abiotic-Only $\text{H}_2$ Nulls | 1,000 | FPR ($\ln B_{10} > 3$ / $> 5$) | `0.00%` / `0.00%` | `< 5%` / `< 1%` | **PASS** |
| Scrambled-Altitude $\text{H}_2$ Nulls | 1,000 | Median $\ln B_{10}$ / FPR ($> 5$) | `-2.791` / `0.00%` | `<= 0` / `< 2%` | **PASS** |
| Abiotic Condensation $\text{C}_2\text{H}_2$ Nulls | 200 | Median $\ln B_{10}$ / FPR ($> 5$) | `-8.069` / `0.00%` | — | **PASS** |

---

## Repository Structure

- [`FREEZE.md`](FREEZE.md) — Pre-unblinding analysis protocol, models, and mandatory control gates.
- [`ASSUMPTIONS.md`](ASSUMPTIONS.md) — Pinned physical/statistical assumptions and analytical proofs (including cold-trap screening bounds).
- [`GRIEF.md`](GRIEF.md) — Self-audit and harsh-referee critique of model limitations and caveats.
- [`REFEREE_R1.md`](REFEREE_R1.md) & [`REFEREE_R2.md`](REFEREE_R2.md) — Independent blind `CLEAN_ROOM` referee reports (R1 findings resolved; R2 final verdict: `ACCEPT`).
- [`LAUNCH_FACTS.md`](LAUNCH_FACTS.md) — Canonical verified numbers, provenance, and claim boundaries.
- [`data/raw/`](data/raw/) — NASA PDS Huygens HASI Level-4 entry and descent atmospheric profiles (`HASI_L4_ATMO_PROFILE_DESCEN.TAB`, `HASI_L4_ATMO_PROFILE_ENTRY.TAB`, plus `.LBL` headers; Fulchignoni et al. 2005).
- [`src/`](src/) — 1D spherical-shell finite-volume ODE solver (`ode_bvp.py`), 1D-marginalized Student-$t$ importance sampler & MCMC (`bayesian_mcmc.py`), non-parametric smoothing-spline flux estimator (`spline_flux.py`), HASI loader (`atmosphere.py`), published Titan tables (`titan_data.py`), and control/unblinding runners (`run_controls.py`, `run_unblind.py`).
- [`tests/test_pipeline.py`](tests/test_pipeline.py) — 12 unit, solver cross-check, and R1 regression tests.
- [`results/`](results/) — Exact JSON outputs (`control_metrics.json`, `unblind_results.json`).

---

## Reproduction

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -e ".[dev]"

# Run all 12 unit & regression tests (~10s)
python -m pytest -v

# Reproduce unblinded real Titan results bit-for-bit against results/unblind_results.json
python -m src.run_unblind

# (Optional) Re-run the full 4,200-trial synthetic control swarm
python -m src.run_controls
```

---

## Data & Prior Work Attribution

- **Background atmosphere:** NASA PDS Atmospheres Node, Huygens HASI Level-4 profiles (Fulchignoni et al. 2005).
- **Chemical vertical profiles:** Niemann et al. (2010, Huygens GCMS), Courtin et al. (2008, 2012, Cassini CIRS), Cui et al. (2008, 2009, Cassini INMS), Magee et al. (2009, Cassini INMS), Strobel (2010), Vinatier et al. (2007, 2010, Cassini CIRS), Coustenis et al. (2007, 2010, Cassini CIRS), Teanby et al. (2008), Koskinen et al. (2011, Cassini UVIS), Clark et al. (2010, Cassini VIMS).
- **Original biosignature & transport literature:** McKay & Smith (2005), Strobel (2010), Clark et al. (2010), Wilson & Atreya (2004), Lavvas et al. (2008), Krasnopolsky (2009), Vuitton et al. (2019).

---

## Citation

If you use this software, data bundle, or analysis, please cite:

> Pinho, R. (2026). *Titan Atmospheric Disequilibrium Reanalysis (2026): Marginalizing Eddy Diffusion and Cold-Trap Condensation in H2, C2H2, and C2H6 Vertical Profiles* (Version 1.0.0). Zenodo. https://doi.org/10.5281/zenodo.25161034 (Concept DOI: https://doi.org/10.5281/zenodo.25161033)

Machine-readable citation metadata is provided in [`CITATION.cff`](CITATION.cff).

## Authorship & AI-Assistance Disclosure

Directed by Ricardo Pinho; analysis and independent blind CLEAN_ROOM refereeing performed by AI agents; numbers reproduced bit-for-bit from a fresh clone. Not externally peer-reviewed.

## License

Code (`src/`, `tests/`, `pyproject.toml`) is licensed under the MIT License. Documentation and derived results (`*.md`, `results/*.json`) are licensed under [CC-BY-4.0](https://creativecommons.org/licenses/by/4.0/). Raw NASA PDS HASI data (`data/raw/`) are public domain. See [`LICENSE`](LICENSE).
