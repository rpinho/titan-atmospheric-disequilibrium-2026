"""Background Titan atmosphere from NASA PDS Huygens HASI Level-4 profiles.

Loads HASI_L4_ATMO_PROFILE_DESCEN.TAB (0 - 146.8 km) and
HASI_L4_ATMO_PROFILE_ENTRY.TAB (146.8 - 1380.2 km) directly from NASA PDS
Atmospheres Node archives, constructs a monotonic 1D altitude grid in CGS
units (cm), and provides physical transport & saturation properties for
H2, C2H2, and C2H6.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
import numpy as np
from scipy.interpolate import interp1d

# Physical constants (CGS)
K_B_SI = 1.380649e-23          # J / K
K_B_CGS = 1.380649e-16         # erg / K
AMU_CGS = 1.66053906660e-24    # g
R_TITAN_CM = 2575.0e5          # 2575 km in cm
G0_TITAN_CGS = 135.2           # cm / s^2 at surface (1.352 m/s^2)
MEAN_MOL_MASS_AMU = 27.8       # N2 (~95-98%) + CH4 (~1.5-5%)


@dataclass(frozen=True)
class SpeciesProps:
    name: str
    mass_amu: float
    diff_A: float          # D(z) = diff_A * T^diff_s / n(z)  [cm^2/s]
    diff_s: float
    alpha_T: float         # Thermal diffusion factor
    condensable: bool
    psat_A: float = 0.0    # log10(P_sat [bar]) = psat_A - psat_B / T
    psat_B: float = 0.0


SPECIES: dict[str, SpeciesProps] = {
    "H2": SpeciesProps(
        name="H2",
        mass_amu=2.016,
        diff_A=1.88e17,     # Mason & Marrero (1970); Strobel (2010)
        diff_s=0.82,
        alpha_T=-0.38,      # Light species thermal diffusion factor
        condensable=False,
    ),
    "C2H2": SpeciesProps(
        name="C2H2",
        mass_amu=26.038,
        diff_A=7.40e16,     # Binary diffusion in N2 (Wilson & Atreya 2004)
        diff_s=0.75,
        alpha_T=0.0,
        condensable=True,
        psat_A=6.097,       # Lara et al. (1996) / Fray & Schmitt (2009) solid C2H2
        psat_B=1140.0,
    ),
    "C2H6": SpeciesProps(
        name="C2H6",
        mass_amu=30.070,
        diff_A=6.20e16,     # Binary diffusion in N2
        diff_s=0.75,
        alpha_T=0.0,
        condensable=True,
        psat_A=4.660,       # Lara et al. (1996) / Fray & Schmitt (2009) C2H6
        psat_B=860.0,
    ),
}


@dataclass(frozen=True)
class TitanAtmosphere:
    z_km: np.ndarray        # Altitude grid [km], shape (N,)
    z_cm: np.ndarray        # Altitude grid [cm], shape (N,)
    r_cm: np.ndarray        # Radial distance R_T + z [cm], shape (N,)
    P_pa: np.ndarray        # Pressure [Pa], shape (N,)
    T_k: np.ndarray         # Temperature [K], shape (N,)
    n_cm3: np.ndarray       # Total number density [cm^-3], shape (N,)
    g_cgs: np.ndarray       # Gravity [cm/s^2], shape (N,)
    H_a_cm: np.ndarray      # Background scale height [cm], shape (N,)
    dlnT_dz: np.ndarray     # (1/T) dT/dz [cm^-1], shape (N,)

    def molecular_diffusion(self, species_name: str) -> np.ndarray:
        sp = SPECIES[species_name]
        return sp.diff_A * (self.T_k ** sp.diff_s) / self.n_cm3

    def species_scale_height(self, species_name: str) -> np.ndarray:
        sp = SPECIES[species_name]
        return (K_B_CGS * self.T_k) / (sp.mass_amu * AMU_CGS * self.g_cgs)

    def saturation_vmr(self, species_name: str) -> np.ndarray:
        sp = SPECIES[species_name]
        if not sp.condensable:
            return np.full_like(self.T_k, np.inf)
        p_sat_bar = 10.0 ** (sp.psat_A - sp.psat_B / self.T_k)
        p_sat_pa = p_sat_bar * 1.0e5
        return np.clip(p_sat_pa / self.P_pa, 1e-30, 1.0)


def parse_hasi_tab(path: Path, expected_cols: int) -> np.ndarray:
    """Parse semicolon-delimited NASA PDS HASI ASCII table (handles trailing ';')."""
    rows: list[list[float]] = []
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            parts = [p.strip() for p in line.strip().split(";") if p.strip()]
            if len(parts) >= expected_cols:
                rows.append([float(x) for x in parts[:expected_cols]])
    if not rows:
        raise ValueError(f"No valid rows parsed from {path}")
    return np.asarray(rows, dtype=np.float64)


def load_hasi_atmosphere(
    data_dir: Path | str | None = None,
    z_max_km: float = 1250.0,
    n_grid: int = 251,
) -> TitanAtmosphere:
    """Load and merge Huygens HASI descent + entry profiles onto uniform grid."""
    if data_dir is None:
        data_dir = Path(__file__).resolve().parents[1] / "data" / "raw"
    else:
        data_dir = Path(data_dir)

    descen = parse_hasi_tab(data_dir / "HASI_L4_ATMO_PROFILE_DESCEN.TAB", expected_cols=5)
    entry = parse_hasi_tab(data_dir / "HASI_L4_ATMO_PROFILE_ENTRY.TAB", expected_cols=4)

    # Columns: 0=Time(ms), 1=Altitude(m), 2=Pressure(Pa), 3=Temp(K)
    z_d = descen[:, 1] / 1.0e3
    p_d = descen[:, 2]
    t_d = descen[:, 3]

    z_e = entry[:, 1] / 1.0e3
    p_e = entry[:, 2]
    t_e = entry[:, 3]

    # Keep entry strictly above descent max altitude to avoid overlap discontinuity
    z_d_max = float(np.max(z_d))
    mask_e = z_e > (z_d_max + 0.5)

    z_raw = np.concatenate([z_d, z_e[mask_e]])
    p_raw = np.concatenate([p_d, p_e[mask_e]])
    t_raw = np.concatenate([t_d, t_e[mask_e]])

    # Sort ascending by altitude and deduplicate
    order = np.argsort(z_raw)
    z_raw, p_raw, t_raw = z_raw[order], p_raw[order], t_raw[order]
    z_uniq, uniq_idx = np.unique(z_raw, return_index=True)
    p_uniq = p_raw[uniq_idx]
    t_uniq = t_raw[uniq_idx]

    # Interpolate log(P) and T onto uniform altitude grid
    z_km = np.linspace(0.0, z_max_km, n_grid)
    interp_lnp = interp1d(
        z_uniq, np.log(p_uniq), kind="linear", fill_value="extrapolate"
    )
    interp_t = interp1d(
        z_uniq, t_uniq, kind="linear", fill_value="extrapolate"
    )
    P_pa = np.exp(interp_lnp(z_km))
    T_k = np.clip(interp_t(z_km), 65.0, 250.0)

    z_cm = z_km * 1.0e5
    r_cm = R_TITAN_CM + z_cm
    n_cm3 = (P_pa / (K_B_SI * T_k)) * 1.0e-6
    g_cgs = G0_TITAN_CGS * (R_TITAN_CM / r_cm) ** 2
    H_a_cm = (K_B_CGS * T_k) / (MEAN_MOL_MASS_AMU * AMU_CGS * g_cgs)
    dlnT_dz = np.gradient(np.log(T_k), z_cm)

    return TitanAtmosphere(
        z_km=z_km,
        z_cm=z_cm,
        r_cm=r_cm,
        P_pa=P_pa,
        T_k=T_k,
        n_cm3=n_cm3,
        g_cgs=g_cgs,
        H_a_cm=H_a_cm,
        dlnT_dz=dlnT_dz,
    )


def eddy_diffusivity_profile(
    atm: TitanAtmosphere,
    log10_K0: float = 4.0,
    gamma: float = 0.50,
    log10_K_trop: float = 3.5,
    log10_K_max: float = 8.2,
) -> np.ndarray:
    """Standard Titan 1D eddy diffusion profile K_zz(z) [cm^2/s].

    Parameterized following Yelle et al. (2008), Strobel (2010), Vuitton et al. (2019):
    - Troposphere (z < 45 km): smooth transition from K_trop at surface to K0 at 100 km.
    - Stratosphere / Mesosphere / Thermosphere: K_zz(z) = K0 * (n_100 / n(z))^gamma,
      capped smoothly at K_max (typically 1e7 - 1e8 cm^2/s near the homopause).
    """
    K0 = 10.0 ** log10_K0
    K_trop = 10.0 ** log10_K_trop
    K_max = 10.0 ** log10_K_max

    n_100 = float(np.interp(100.0, atm.z_km, atm.n_cm3))
    # Upper-atmosphere power law with smooth harmonic cap at K_max
    K_upper_raw = K0 * (n_100 / atm.n_cm3) ** gamma
    K_upper = K_upper_raw / (1.0 + K_upper_raw / K_max)

    # Smooth sigmoid transition across tropopause (z ~ 45 km, width 15 km)
    w = 1.0 / (1.0 + np.exp(-(atm.z_km - 45.0) / 15.0))
    K_zz = (1.0 - w) * K_trop + w * K_upper
    return K_zz
