"""Zero-dependency standalone verifier for AS-013: Gaia DR4 Astrometric Microlensing Audit (16 checks)."""
from __future__ import annotations

import csv
import hashlib
import json
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def load_csv(p: Path) -> list[dict[str, str]]:
    with p.open("r", encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def main() -> int:
    checks: list[tuple[str, bool, str]] = []
    manifest = json.loads((ROOT / "SHA256_MANIFEST.json").read_text(encoding="utf-8"))
    summary = json.loads((ROOT / "data" / "dr4_microlensing_audit_summary.json").read_text(encoding="utf-8"))
    ml = load_csv(ROOT / "data" / "dr4_vari_microlensing_1359_audit.csv")
    v106 = load_csv(ROOT / "data" / "dr4_microlensing_105_clean_and_ghosts.csv")
    bh25 = load_csv(ROOT / "data" / "dr4_microlensing_25_honest_2d_masses.csv")
    tbo = load_csv(ROOT / "data" / "dr4_microlensing_x_nss_tbo.csv")
    acc = load_csv(ROOT / "data" / "dr4_microlensing_x_nss_accel.csv")

    # C01: SHA-256 manifest verification
    bad = [rel for rel, h in manifest["files"].items() if not (ROOT / rel).is_file() or sha256_file(ROOT / rel) != h]
    checks.append(("C01_sha256_manifest", len(bad) == 0, f"verified {len(manifest['files'])} files, mismatches={len(bad)}"))

    # C02: Complete all-sky vari_microlensing row count
    checks.append(("C02_allsky_row_count", len(ml) == 1359, f"rows={len(ml)}"))

    # C03: Trap 1 raw >=5 sigma & >15 mas counts
    raw5 = 0
    raw5_gt15 = 0
    raw_m5 = 0
    dropped_lt3 = 0
    for r in ml:
        try:
            th = float(r["paczynski3_einstein_radius"])
            te = float(r["paczynski3_einstein_radius_error"])
            c2 = float(r["paczynski3_chi2_dof"])
        except (ValueError, TypeError):
            continue
        if te <= 0:
            continue
        sr = th / te
        sc = th / (te * math.sqrt(max(c2, 1.0)))
        if sr >= 5.0:
            raw5 += 1
            if th > 15.0:
                raw5_gt15 += 1
            if sc < 3.0:
                dropped_lt3 += 1
        if sr <= -5.0:
            raw_m5 += 1
    checks.append(("C03_trap1_raw_snr5_counts", raw5 == 244 and raw5_gt15 == 84 and raw_m5 == 74, f"raw5={raw5}, gt15={raw5_gt15}, neg5={raw_m5}"))

    # C04: Trap 1 chi2_dof rescaling collapse
    checks.append(("C04_trap1_rescale_collapse", dropped_lt3 == 94, f"dropped_below_3sigma={dropped_lt3}/244"))

    # C05: Trap 2 8-decade empty desert (0 / 2,718 components in (1e-12, 1e-4])
    desert = 0
    any_peg = 0
    both_hon = 0
    zero_tot = 0
    eps_tot = 0
    for r in ml:
        pe = float(r["paczynski2_parallax_east_error"])
        pn = float(r["paczynski2_parallax_north_error"])
        for v in (pe, pn):
            if v == 0.0:
                zero_tot += 1
            elif 0.0 < v <= 1e-12:
                eps_tot += 1
            elif 1e-12 < v <= 1e-4:
                desert += 1
        if pe <= 1e-4 or pn <= 1e-4:
            any_peg += 1
        else:
            both_hon += 1
    checks.append(("C05_trap2_empty_desert", desert == 0 and zero_tot == 1572 and eps_tot == 461, f"desert={desert}, zero={zero_tot}, eps={eps_tot}"))

    # C06: Trap 2 86.02% catalog pegging rate
    checks.append(("C06_trap2_pegging_rate", any_peg == 1169 and both_hon == 190, f"pegged={any_peg}/1359 ({100*any_peg/1359:.2f}%), honest={both_hon}"))

    # C07: Izanamisia (4511290951726598656) & Niflysia (5963748840026276224) benchmark presence and Trap 2 status
    by_id = {r["source_id"]: r for r in ml}
    iz = by_id.get("4511290951726598656")
    nf = by_id.get("5963748840026276224")
    c7 = (
        iz is not None and nf is not None
        and float(iz["paczynski2_parallax_north_error"]) == 0.0
        and iz["paczynski3_flag_negative"].lower() == "true"
        and float(nf["paczynski2_parallax_east_error"]) == 0.0
    )
    checks.append(("C07_izanamisia_niflysia_benchmarks", c7, "Izanamisia (-u0, N_err=0) & Niflysia (E_err=0) verified"))

    # C08: Clean both-branch astrometric catalog size (105 = 56 +u0 + 49 -u0)
    c105 = [r for r in v106 if r["is_clean_astro_lens"].lower() == "true"]
    n_neg = sum(1 for r in c105 if r["paczynski3_flag_negative"].lower() == "true")
    checks.append(("C08_clean_105_both_branches", len(c105) == 105 and n_neg == 49, f"clean={len(c105)} (+u0={len(c105)-n_neg}, -u0={n_neg})"))

    # C09: Clean catalog astrometric & multi-wavelength vetting (105/105 blended=0, 0 X-ray/radio/pulsar)
    b0 = sum(1 for r in c105 if int(float(r["blended"])) == 0)
    x0 = sum(1 for r in c105 if int(float(r["erass1"])) > 0 or int(float(r["nvss"])) > 0 or int(float(r["pulsar"])) > 0)
    checks.append(("C09_clean_105_multiwavelength", b0 == 105 and x0 == 0, f"blended0={b0}/105, high_energy_hits={x0}"))

    # C10: 25 BOTH-HONEST 2D parallax clean lenses
    checks.append(("C10_25_honest_2d_lenses", len(bh25) == 25, f"both_honest_clean={len(bh25)}"))

    # C11: Donnisia (4258874624245218304) blind Rank-1 recovery in 25 honest lenses
    c11 = len(bh25) > 0 and bh25[0]["source_id"] == "4258874624245218304" and float(bh25[0]["ML_p50"]) > 3.0 and float(bh25[0]["dark_lens_contrast_mag"]) < -6.0
    checks.append(("C11_donnisia_rank1_recovery", c11, f"rank1={bh25[0]['source_id']}, ML={bh25[0]['ML_p50']} M_sun"))

    # C12: Dark-lens photometric contrast count (6 events < 0 mag) & clean zero-neighbor WD lens 2929944672635931264
    dark = [r for r in bh25 if float(r["dark_lens_contrast_mag"]) < 0.0]
    wd29 = next((r for r in bh25 if r["source_id"] == "2929944672635931264"), None)
    c12 = len(dark) == 6 and wd29 is not None and int(float(wd29["n_nbr_5as"])) == 0 and float(wd29["dark_lens_contrast_mag"]) < -1.0
    checks.append(("C12_dark_lens_contrast_and_wd2929", c12, f"dark_contrast_lt0={len(dark)}, DR4_2929_nbr5={wd29['n_nbr_5as'] if wd29 else 'N/A'}"))

    # C13: Exact NSS cross-audit ("Ghosts Filed as Binaries": 1 TBO + 1 Accel + 0 VIM)
    c13 = (
        len(tbo) == 1 and tbo[0]["source_id"] == "5935651468861977344"
        and len(acc) == 1 and acc[0]["source_id"] == "5842035376687579904"
    )
    checks.append(("C13_nss_ghosts_exact_2", c13, f"TBO={tbo[0]['source_id']}, ACCEL={acc[0]['source_id']}"))

    # C14: Summary JSON consistency
    c14 = (
        summary["catalog_audit"]["n_total_vari_microlensing"] == 1359
        and summary["trap2_pegged_pi_e_errors"]["events_any_pegged"] == 1169
        and summary["clean_astrometric_catalog"]["n_clean_both_branches"] == 105
    )
    checks.append(("C14_summary_json_consistent", c14, "all summary counts match CSVs"))

    # C15: Both 300-DPI figures present and non-trivial
    f1 = ROOT / "figures" / "fig1_dr4_microlensing_dual_traps.png"
    f2 = ROOT / "figures" / "fig2_dr4_clean_lenses_mass_and_dark_contrast.png"
    checks.append(("C15_figures_present", f1.is_file() and f2.is_file() and f1.stat().st_size > 100000 and f2.stat().st_size > 100000, f"fig1={f1.stat().st_size}B, fig2={f2.stat().st_size}B"))

    # C16: Public-hygiene leak scan across text files
    bad_toks = ["H:" + chr(92) + "Projects", "C:" + chr(92) + "Users", "/opt/" + "zkgolf", "Astro" + "Core", "Astro" + "Guard", "GPU" + "ceratops", chr(8212)]
    leaks = []
    for p in [q for q in ROOT.rglob("*") if ".git" not in q.parts]:
        if p.is_file() and p.suffix.lower() in {".md", ".py", ".json", ".csv", ".txt"} and p.name != Path(__file__).name:
            txt = p.read_text(encoding="utf-8", errors="ignore")
            for tok in bad_toks:
                if tok in txt:
                    leaks.append(f"{p.name}:{repr(tok)}")
    checks.append(("C16_public_hygiene_scan", len(leaks) == 0, f"leaks={len(leaks)}"))

    passed = sum(1 for _, ok, _ in checks if ok)
    for name, ok, detail in checks:
        print(f"[{'PASS' if ok else 'FAIL'}] {name}: {detail}")
    print(f"\nSUMMARY: {passed}/{len(checks)} PASS")
    return 0 if passed == len(checks) else 1


if __name__ == "__main__":
    sys.exit(main())
