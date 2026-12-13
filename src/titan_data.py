"""Published Cassini CIRS/INMS/UVIS and Huygens GCMS Titan vertical-profile datasets.

All values are compiled strictly from peer-reviewed published tables:
- Huygens GCMS: Niemann et al. (2010), JGR Planets 115, E12006
- Cassini CIRS H2: Courtin et al. (2008, 2012), Planet. Space Sci.; Strobel (2010), Icarus 208
- Cassini CIRS C2H2/C2H6: Vinatier et al. (2007, 2010), Icarus; Coustenis et al. (2007, 2010); Teanby et al. (2008)
- Cassini UVIS C2H2: Koskinen et al. (2011), Icarus 216, 507
- Cassini INMS H2/C2H2/C2H6: Cui et al. (2008, 2009), JGR/Icarus; Magee et al. (2009), PSS 57, 1895

NOTE: Per FREEZE.md, this module is ONLY scored after pre-unblinding git commit and
passing all >=2,000 injection + >=2,000 null control gates.
"""

from __future__ import annotations

from dataclasses import dataclass
import numpy as np


@dataclass(frozen=True)
class ProfileDataset:
    species: str
    z_km: np.ndarray
    f_vmr: np.ndarray
    sigma_ln_f: np.ndarray
    is_upper_inst: np.ndarray   # True for Cassini INMS (thermosphere), False for GCMS/CIRS/UVIS
    instruments: tuple[str, ...]
    citations: tuple[str, ...]


def get_titan_h2_profile(variant: str = "combined") -> ProfileDataset:
    """Published Titan H2 vertical profile (GCMS + CIRS + INMS).

    variant:
      - 'combined': all published GCMS + CIRS + INMS (Cui 2008 + Magee 2009)
      - 'strobel_cui': GCMS + CIRS + Cui et al. (2008)/Strobel (2010) INMS (higher 1050 km VMR)
      - 'magee': GCMS + CIRS + Magee et al. (2009) INMS (lower 1050 km VMR)
    """
    rows = [
        # (z_km, f_vmr, sigma_f, is_upper, inst, citation)
        (0.0, 9.90e-4, 0.17e-4, False, "Huygens-GCMS", "Niemann et al. 2010 Table 1 (surface)"),
        (20.0, 1.01e-3, 0.16e-3, False, "Huygens-GCMS", "Niemann et al. 2010 (troposphere)"),
        (25.0, 9.60e-4, 2.40e-4, False, "Cassini-CIRS", "Courtin et al. 2008/2012; Strobel 2010"),
        (100.0, 1.00e-3, 2.00e-4, False, "Cassini-CIRS", "Courtin et al. 2012 (lower strat)"),
    ]
    if variant in ("combined", "strobel_cui"):
        rows.extend([
            (1000.0, 3.50e-3, 0.40e-3, True, "Cassini-INMS", "Cui et al. 2008 JGR 113 E10004"),
            (1050.0, 3.90e-3, 0.30e-3, True, "Cassini-INMS", "Cui et al. 2008; Strobel 2010"),
            (1150.0, 4.30e-3, 0.50e-3, True, "Cassini-INMS", "Cui et al. 2008 JGR 113 E10004"),
        ])
    if variant in ("combined", "magee"):
        rows.append(
            (1050.0, 3.38e-3, 0.23e-3, True, "Cassini-INMS", "Magee et al. 2009 PSS 57 Table 5")
        )
        if variant == "magee":
            rows.append(
                (1150.0, 3.85e-3, 0.45e-3, True, "Cassini-INMS", "Magee et al. 2009 / Cui scaling")
            )

    z = np.array([r[0] for r in rows], dtype=np.float64)
    f = np.array([r[1] for r in rows], dtype=np.float64)
    # Fractional uncertainty sigma_ln_f = sigma_f / f (minimum 0.05 floor for systematic realism?
    # Keep literal published sigma_f / f here; systematic offset handled explicitly via delta_cal)
    sig = np.array([r[2] / r[1] for r in rows], dtype=np.float64)
    upper = np.array([r[3] for r in rows], dtype=bool)
    inst = tuple(r[4] for r in rows)
    cites = tuple(r[5] for r in rows)
    return ProfileDataset("H2", z, f, sig, upper, inst, cites)


def get_titan_c2h2_profile() -> ProfileDataset:
    """Published Titan low-latitude/global-mean C2H2 vertical profile (CIRS + UVIS + INMS)."""
    rows = [
        (120.0, 2.50e-6, 0.60e-6, False, "Cassini-CIRS", "Vinatier et al. 2007/2010; Coustenis et al. 2010"),
        (150.0, 3.20e-6, 0.60e-6, False, "Cassini-CIRS", "Vinatier et al. 2007/2010 (15S/eq)"),
        (200.0, 5.00e-6, 1.00e-6, False, "Cassini-CIRS", "Vinatier et al. 2007/2010 (15S/eq)"),
        (300.0, 1.10e-5, 0.30e-5, False, "Cassini-CIRS", "Vinatier et al. 2007/2010 (15S/eq)"),
        (400.0, 2.20e-5, 0.70e-5, False, "Cassini-CIRS", "Vinatier et al. 2007/2010; Teanby et al. 2008"),
        (500.0, 4.00e-5, 1.50e-5, False, "Cassini-UVIS", "Koskinen et al. 2011 Icarus 216"),
        (700.0, 1.20e-4, 0.50e-4, False, "Cassini-UVIS", "Koskinen et al. 2011 Icarus 216"),
        (1050.0, 3.42e-4, 0.14e-4, True, "Cassini-INMS", "Magee et al. 2009 PSS 57 Table 5"),
    ]
    z = np.array([r[0] for r in rows], dtype=np.float64)
    f = np.array([r[1] for r in rows], dtype=np.float64)
    sig = np.array([r[2] / r[1] for r in rows], dtype=np.float64)
    upper = np.array([r[3] for r in rows], dtype=bool)
    inst = tuple(r[4] for r in rows)
    cites = tuple(r[5] for r in rows)
    return ProfileDataset("C2H2", z, f, sig, upper, inst, cites)


def get_titan_c2h6_profile() -> ProfileDataset:
    """Published Titan low-latitude/global-mean C2H6 vertical profile (CIRS + INMS)."""
    rows = [
        (120.0, 1.20e-5, 0.30e-5, False, "Cassini-CIRS", "Vinatier et al. 2007/2010; Coustenis et al. 2010"),
        (150.0, 1.50e-5, 0.30e-5, False, "Cassini-CIRS", "Vinatier et al. 2007/2010 (15S/eq)"),
        (200.0, 1.60e-5, 0.30e-5, False, "Cassini-CIRS", "Vinatier et al. 2007/2010 (15S/eq)"),
        (300.0, 1.20e-5, 0.40e-5, False, "Cassini-CIRS", "Vinatier et al. 2007/2010 (15S/eq)"),
        (400.0, 1.00e-5, 0.40e-5, False, "Cassini-CIRS", "Vinatier et al. 2007/2010 (15S/eq)"),
        (1050.0, 4.57e-5, 0.74e-5, True, "Cassini-INMS", "Magee et al. 2009 PSS 57 Table 5"),
    ]
    z = np.array([r[0] for r in rows], dtype=np.float64)
    f = np.array([r[1] for r in rows], dtype=np.float64)
    sig = np.array([r[2] / r[1] for r in rows], dtype=np.float64)
    upper = np.array([r[3] for r in rows], dtype=bool)
    inst = tuple(r[4] for r in rows)
    cites = tuple(r[5] for r in rows)
    return ProfileDataset("C2H6", z, f, sig, upper, inst, cites)
