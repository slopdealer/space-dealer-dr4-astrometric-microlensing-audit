# Two uncertainty traps in the Gaia DR4 microlensing catalogue, 105 deflections that survive error rescaling, and two events with non-single-star solutions (AS-013)

> **Wording revised 9 December 2026.** The title and summary now state what was measured and credit earlier work. Earlier archived versions keep the title they were published under.

**Author:** Sean Russell (Space Dealer, Slop Dealer Research Institute, Perth, WA, Australia)  
**Published:** 2026-12-07  
**Paper:** https://slopdealer.com/research/papers/as-013/

> **Catalogue audit notice (11 December 2026).** 2 objects get a correction or a credit to earlier catalogue entries, with their status unchanged. See the [notice in this file](#catalogue-audit-notice-11-december-2026) and `data/catalogue_audit_20261211.csv`. The archived versions before this one predate the notice.

## Headline Findings

1. **Trap 1 (Unrescaled astrometric Einstein-radius uncertainties):** Across all `1,359` sources in `gaiadr4.vari_microlensing` (`1,275` with `paczynski3_einstein_radius`, `977` positive, `298` negative), `244` events (`19.1%`) claim formal `theta_E / sigma >= 5.0` (median `paczynski3_chi2_dof = 12.49`), including `84` (`34.4%`) claiming physically implausible `theta_E > 15 mas` (up to `190.71 +/- 2.01 mas` at `94.9 sigma` and `87.47 +/- 0.62 mas` at `140.0 sigma`; median `chi2_dof = 31.76` vs `1.79` overall), plus `74` negative Einstein radii at `<= -5.0 sigma`. Rescaling by `sqrt(max(1, chi2_dof))` drops `94 / 244` (`38.5%`) below `3 sigma`. Conversely, `paczynski3_flag_negative = True` encodes the `-u_0` impact-parameter sign branch (`49 / 105` clean lenses, including `Izanamisia` and `Donnisia`) and must not be filtered out as a defect flag.
2. **Trap 2 (IEEE-754 machine-epsilon boundary pegging in `paczynski2_parallax` uncertainties):** Across all `1,359` rows (`2,718` East/North parallax-error components), `1,572` components equal exact `0.0` (`809` East, `763` North) and `461` equal exact negative powers of two `2^-61` to `2^-52` (`4.34e-19` to `2.22e-16`), with **zero** entries anywhere in the 8-decade desert `(1e-12, 1e-4]`. At the event level, `1,169 / 1,359` (`86.02%`) have one (`305`, `22.44%`) or both (`864`, `63.58%`) components pegged, leaving only `190` (`13.98%`) with unpegged 2D parallax uncertainties. This trap hits even Kaczmarek et al. (2026, arXiv:2612.06217) benchmarks `Izanamisia` (`4511290951726598656`, `north_error = 0.0`) and `Niflysia` (`5963748840026276224`, `east_error = 0.0`).
3. **105 Clean Both-Branch Astrometric Deflections & 25 Honest 2D-Parallax Lens Masses:** Requiring `0.3 <= theta_E <= 15.0 mas`, `chi2_dof < 3.5`, rescaled `SNR >= 3.0`, and `t_E > 15 d` across both `+u_0` (`56`) and `-u_0` (`49`) branches yields `105` clean deflections (`105/105` `blended = 0`, `0/105` eRASS1 X-ray, `0/105` NVSS radio, `0/105` ATNF pulsar). Exactly `25` (`1.84%`) carry unpegged 2D `pi_E` errors, blindly recovering Kaczmarek et al. (2026) benchmarks `Donnisia` (`4258874624245218304`, `3.44 [2.37, 5.65] M_sun`, `-7.07 mag` dark-lens contrast) and `DR4 5254312773454650880` (`1.57 M_sun`, `-4.28 mag`), alongside unstudied isolated dark-lens candidates (`DR4 2929944672635931264`, `0` neighbors in `5"`, `0.75 M_sun` candidate remnant lens at `901 pc`, `-1.48 mag` at the median mass; `DR4 4205736017534832896`, `0.81 M_sun` candidate remnant lens at `1.22 kpc`, `-0.86 mag`; Silver mass-gap candidate `DR4 5338268560822425472`, `2.46 M_sun`, `-11.20 mag`; and `DR4 5304738163418696192`, a `56.6 M_Jup` lens solution whose blend fraction `f_s = 0.19` conflicts with a brown-dwarf lens).
4. **Exact All-Sky `vari_microlensing x NSS` Cross-Audit:** Across `5.90M` orbital fits, `3.37M` astrometric accelerations, and `3,775` VIMs, exactly two microlensing events appear in Gaia DR4 NSS tables: `DR4 5935651468861977344` (`t_E = 59.81 d`, also carrying a `1,169.2 d`, `6.66 sigma` `Orbital` solution in `nss_two_body_orbit`; no astrometric deflection is detected, so which solution is spurious is open) and `DR4 5842035376687579904` (Gaia DR4 Event #0059, `19.29 sigma` rescaled `theta_E = 2.89 mas`, simultaneously filed in `nss_acceleration_astro` as a `9.35 sigma` `JerkColour` acceleration).

## Quick Verification

```bash
python verify_dr4_microlensing_bundle.py
```

Expected output: `SUMMARY: 16/16 PASS`.

## Catalogue audit notice (11 December 2026)

Every published object was checked again against SIMBAD, the Gaia DR3 variability, classification and orbit tables, AAVSO VSX, ASAS-SN, the ZTF and ATLAS variable catalogues, the Multiple Star Catalog, the Washington Double Star Catalog, SB9, Milliquas, the Kepler and TESS eclipsing-binary catalogues, a position sweep of recent VizieR catalogues and Zenodo. 2 objects get a correction or a credit to earlier catalogue entries, with their status unchanged.

Machine-readable copy: `data/catalogue_audit_20261211.csv`. The corrected object catalogue is at https://slopdealer.com/research/catalog/.

| Gaia DR4 source ID | Name in this study | Status | What the catalogues show |
| --- | --- | --- | --- |
| `2929944672635931264` | Gaia DR4 2929944672635931264 | Not in the site catalogue | This event was reported as the transient AT 2018gfm in 2018. The lens mass is reported here. |
| `5338268560822425472` | Gaia DR4 5338268560822425472 | Not in the site catalogue | This microlensing event is already in the Gaia DR3 microlensing catalogue (Wyrzykowski et al. 2023) and in OGLE as GD1368.05.03561, so it is not unreported. The lens mass is reported here. |

## Acknowledgements

This work uses public data from the European Space Agency mission Gaia, processed by the Gaia Data Processing and Analysis Consortium (DPAC); the eROSITA all-sky survey (eRASS1) on the Spectrum-Roentgen-Gamma mission; the NVSS, FIRST, VLASS and LoTSS radio surveys; the ATNF pulsar catalogue. Earlier designations and papers for individual objects are credited in the tables and notes above.
