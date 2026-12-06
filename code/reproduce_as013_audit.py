"""Standalone reproduction script for AS-013: Gaia DR4 vari_microlensing Dual-Trap Audit & 105-Lens Census.
Runs directly against the bundled ESA Gaia DR4, IRSA dust, and NASA HEASARC tables with zero external dependencies beyond numpy/pandas.
"""
from __future__ import annotations
import json
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"


def main() -> None:
    ml = pd.read_csv(DATA / "dr4_vari_microlensing_1359_audit.csv", dtype={"source_id": str})
    v106 = pd.read_csv(DATA / "dr4_microlensing_105_clean_and_ghosts.csv", dtype={"source_id": str})
    bh25 = pd.read_csv(DATA / "dr4_microlensing_25_honest_2d_masses.csv", dtype={"source_id": str})

    pe = pd.to_numeric(ml["paczynski2_parallax_east_error"], errors="coerce")
    pn = pd.to_numeric(ml["paczynski2_parallax_north_error"], errors="coerce")
    th = pd.to_numeric(ml["paczynski3_einstein_radius"], errors="coerce")
    the = pd.to_numeric(ml["paczynski3_einstein_radius_error"], errors="coerce")
    c2 = pd.to_numeric(ml["paczynski3_chi2_dof"], errors="coerce")
    snr_raw = th / the
    snr_resc = th / (the * np.sqrt(np.maximum(c2.fillna(1.0), 1.0)))

    out = {
        "n_total": int(len(ml)),
        "trap1_raw_snr5": int((snr_raw >= 5.0).sum()),
        "trap1_raw_snr5_gt15mas": int(((snr_raw >= 5.0) & (th > 15.0)).sum()),
        "trap1_raw_snr_le_m5": int((snr_raw <= -5.0).sum()),
        "trap1_dropped_below3": int(((snr_raw >= 5.0) & (snr_resc < 3.0)).sum()),
        "trap2_desert_count": int((((pe > 1e-12) & (pe <= 1e-4)).sum()) + (((pn > 1e-12) & (pn <= 1e-4)).sum())),
        "trap2_any_pegged": int(((pe <= 1e-4) | (pn <= 1e-4)).sum()),
        "trap2_both_honest": int(((pe > 1e-4) & (pn > 1e-4)).sum()),
        "clean_both_branches": int(v106["is_clean_astro_lens"].sum()),
        "clean_both_honest_2d": int(len(bh25)),
        "dark_contrast_lt0": int((bh25["dark_lens_contrast_mag"] < 0).sum()),
    }
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
