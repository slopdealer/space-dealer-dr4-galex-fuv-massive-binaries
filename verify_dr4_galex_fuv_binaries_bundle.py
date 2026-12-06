#!/usr/bin/env python3
"""Zero-dependency 16-check standalone verifier for AS-021 (Space Dealer Astronomy).

Verifies every quantitative claim in AS-021 directly from the bundled CSV and JSON tables:
  1-4:   File inventory, SHA-256 manifest, PNG headers, and schema completeness
  5-8:   1,017-star Gaia DR4 x MAST GALEX sweep counts, NUV/FUV detections, and bright-star saturation audit
  9-12:  Post-mass-transfer circularization odds ratios (P >= 30 d, P >= 50 d, unsaturated, FUV-det, NUV-det)
  13-16: 4-modal AstroSpectroSB1 fluxratio dissection, Jensen convexity 2+1 MS bound (6/23), relativistic WD
         FUV thermometer (DR4 1106573382943852032 vs DR4 5446310318525312768), and stripped-He exclusion (22/23)
"""
import csv
import hashlib
import json
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"
FIGS = ROOT / "figures"

CHECKS_PASSED = 0
CHECKS_TOTAL = 16


def check(num: int, label: str, cond: bool, detail: str = "") -> None:
    global CHECKS_PASSED
    status = "PASS" if cond else "FAIL"
    print(f"[{num:02d}/16] {status}: {label}" + (f" ({detail})" if detail else ""))
    if cond:
        CHECKS_PASSED += 1
    else:
        sys.exit(1)


def read_csv(name: str):
    with (DATA / name).open("r", encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def ffloat(v, default=math.nan):
    try:
        return float(v) if v not in ("", None, "nan", "NaN") else default
    except Exception:
        return default


def fbool(v):
    return str(v).strip().lower() in ("true", "1", "yes")


def fisher_two_sided_exact(a: int, b: int, c: int, d: int) -> float:
    n = a + b + c + d
    r1 = a + b
    c1 = a + c

    def hypergeom(k: int) -> float:
        return (math.comb(r1, k) * math.comb(n - r1, c1 - k)) / math.comb(n, c1)

    p_obs = hypergeom(a)
    lo = max(0, c1 - (n - r1))
    hi = min(r1, c1)
    return sum(hypergeom(k) for k in range(lo, hi + 1) if hypergeom(k) <= p_obs * (1.0 + 1e-12))


def main() -> None:
    # 01. Required files present
    req_data = [
        "dr4_high_fm_1017_galex_sweep.csv",
        "dr4_galex_fuv_excess_31_vetted.csv",
        "dr4_dark23_jensen_fuv_thermometer.csv",
        "dr4_jensen6_proven_compact_remnants.csv",
        "as021_summary.json",
    ]
    req_figs = [
        "fig1_as021_circularization_and_fluxratio.png",
        "fig2_as021_jensen_bound_and_fuv_thermometer.png",
    ]
    ok_files = all((DATA / f).exists() for f in req_data) and all((FIGS / f).exists() for f in req_figs)
    check(1, "All required CSV, JSON, and 300-DPI PNG assets exist", ok_files, f"{len(req_data)} data + {len(req_figs)} figs")

    # 02. SHA-256 manifest integrity
    sha_file = ROOT / "SHA256SUMS.txt"
    sha_ok = sha_file.exists()
    checked_hashes = 0
    if sha_ok:
        for line in sha_file.read_text(encoding="utf-8").splitlines():
            line = line.strip()
            if not line:
                continue
            expected, rel = line.split(None, 1)
            rel = rel.strip().lstrip("*")
            fp = ROOT / rel
            if not fp.exists():
                sha_ok = False
                break
            actual = hashlib.sha256(fp.read_bytes()).hexdigest()
            if actual != expected:
                sha_ok = False
                break
            checked_hashes += 1
    check(2, "SHA256SUMS.txt matches every bundled file byte-for-byte", sha_ok and checked_hashes >= 7, f"{checked_hashes} files verified")

    # 03. PNG signatures & non-trivial file size
    png_ok = True
    for fn in req_figs:
        b = (FIGS / fn).read_bytes()
        if not b.startswith(b"\x89PNG\r\n\x1a\n") or len(b) < 100_000:
            png_ok = False
    check(3, "Both figures are valid high-resolution PNG files (>100 KB)", png_ok)

    # 04. Summary JSON parses & matches study metadata
    summary = json.loads((DATA / "as021_summary.json").read_text(encoding="utf-8"))
    check(4, "as021_summary.json schema & pool counts match", summary.get("study_id") == "AS-021" and summary.get("pool_total_high_b_bright") == 16795)

    # Load CSVs
    r1017 = read_csv("dr4_high_fm_1017_galex_sweep.csv")
    rc31 = read_csv("dr4_galex_fuv_excess_31_vetted.csv")
    rd23 = read_csv("dr4_dark23_jensen_fuv_thermometer.csv")
    rj6 = read_csv("dr4_jensen6_proven_compact_remnants.csv")

    # 05. 1,017-star sweep counts & unique source_ids
    n_astro = sum(1 for r in r1017 if r["solution_type"] == "AstroSpectroSB1")
    n_sb1 = sum(1 for r in r1017 if r["solution_type"] == "SB1")
    uniq = len({r["source_id"] for r in r1017})
    check(5, "Swept Gaia DR4 high-f(M) sample has 1,017 unique binaries (474 AstroSpectroSB1 + 543 SB1)",
          len(r1017) == 1017 and uniq == 1017 and n_astro == 474 and n_sb1 == 543,
          f"{n_astro} + {n_sb1} = {len(r1017)}")

    # 06. MAST GALEX detection counts
    n_nuv = sum(1 for r in r1017 if 0 < ffloat(r["galex_nuv"]) < 30)
    n_fuv = sum(1 for r in r1017 if 0 < ffloat(r["galex_fuv"]) < 30)
    n_exc = sum(1 for r in r1017 if fbool(r["is_fuv_excess"]))
    check(6, "MAST GALEX detections match (809 NUV, 224 FUV, 31 FUV-excess)",
          n_nuv == 809 and n_fuv == 224 and n_exc == 31 and len(rc31) == 31,
          f"NUV={n_nuv}, FUV={n_fuv}, exc={n_exc}")

    # 07. GALEX bright-star saturation audit (< 13.5 mag)
    n_sat_all = sum(1 for r in r1017 if fbool(r["galex_sat_risk"]))
    n_sat_exc = sum(1 for r in r1017 if fbool(r["galex_sat_risk"]) and fbool(r["is_fuv_excess"]))
    check(7, "GALEX bright-star saturation audit identifies 25 flagged stars (8 in FUV-excess)",
          n_sat_all == 25 and n_sat_exc == 8, f"all={n_sat_all}, exc={n_sat_exc}")

    # 08. BD+45 234 (377975921124343808) saturation catch
    bd45 = [r for r in rc31 if r["source_id"] == "377975921124343808"]
    check(8, "DR4 377975921124343808 (A0+G0, FUV-NUV = -0.767) caught as GALEX bright-star saturation risk",
          len(bd45) == 1 and fbool(bd45[0]["galex_sat_risk"]) and ffloat(bd45[0]["galex_nuv"]) < 13.5,
          f"FUV={bd45[0]['galex_fuv']}, NUV={bd45[0]['galex_nuv']}")

    # 09. Circularization P >= 30 d (all)
    p30 = [r for r in r1017 if ffloat(r["period"]) >= 30.0]
    a = sum(1 for r in p30 if fbool(r["is_fuv_excess"]) and ffloat(r["eccentricity"]) <= 0.05)
    b = sum(1 for r in p30 if fbool(r["is_fuv_excess"]) and ffloat(r["eccentricity"]) > 0.05)
    c = sum(1 for r in p30 if not fbool(r["is_fuv_excess"]) and ffloat(r["eccentricity"]) <= 0.05)
    d = sum(1 for r in p30 if not fbool(r["is_fuv_excess"]) and ffloat(r["eccentricity"]) > 0.05)
    or30 = (a * d) / (b * c)
    pf30 = fisher_two_sided_exact(a, b, c, d)
    check(9, "P >= 30 d post-mass-transfer circularization excess: 14/26 (53.8%) vs 136/855 (15.9%), OR=6.17",
          a == 14 and b == 12 and c == 136 and d == 719 and abs(or30 - 6.1679) < 0.01 and pf30 < 2e-5,
          f"OR={or30:.4f}, Fisher p={pf30:.3e}")

    # 10. Circularization P >= 50 d (all)
    p50 = [r for r in r1017 if ffloat(r["period"]) >= 50.0]
    a5 = sum(1 for r in p50 if fbool(r["is_fuv_excess"]) and ffloat(r["eccentricity"]) <= 0.05)
    b5 = sum(1 for r in p50 if fbool(r["is_fuv_excess"]) and ffloat(r["eccentricity"]) > 0.05)
    c5 = sum(1 for r in p50 if not fbool(r["is_fuv_excess"]) and ffloat(r["eccentricity"]) <= 0.05)
    d5 = sum(1 for r in p50 if not fbool(r["is_fuv_excess"]) and ffloat(r["eccentricity"]) > 0.05)
    or50 = (a5 * d5) / (b5 * c5)
    pf50 = fisher_two_sided_exact(a5, b5, c5, d5)
    check(10, "P >= 50 d circularization excess strengthens to OR = 7.30 (12/24 vs 96/797)",
          a5 == 12 and b5 == 12 and c5 == 96 and d5 == 701 and abs(or50 - 7.3021) < 0.01 and pf50 < 2e-5,
          f"OR={or50:.4f}, Fisher p={pf50:.3e}")

    # 11. Unsaturated sensitivity check (FUV, NUV >= 13.5 mag)
    p30u = [r for r in p30 if not fbool(r["galex_sat_risk"])]
    au = sum(1 for r in p30u if fbool(r["is_fuv_excess"]) and ffloat(r["eccentricity"]) <= 0.05)
    bu = sum(1 for r in p30u if fbool(r["is_fuv_excess"]) and ffloat(r["eccentricity"]) > 0.05)
    cu = sum(1 for r in p30u if not fbool(r["is_fuv_excess"]) and ffloat(r["eccentricity"]) <= 0.05)
    du = sum(1 for r in p30u if not fbool(r["is_fuv_excess"]) and ffloat(r["eccentricity"]) > 0.05)
    oru = (au * du) / (bu * cu)
    pfu = fisher_two_sided_exact(au, bu, cu, du)
    check(11, "Unsaturated GALEX circularization survives at OR = 6.06 (10/19 vs 130/839, p = 2.43e-4)",
          au == 10 and bu == 9 and cu == 130 and du == 709 and abs(oru - 6.0598) < 0.01 and pfu < 3e-4,
          f"OR={oru:.4f}, Fisher p={pfu:.3e}")

    # 12. FUV-detected footprint-controlled circularization check
    p30f = [r for r in p30 if 0 < ffloat(r["galex_fuv"]) < 30]
    af = sum(1 for r in p30f if fbool(r["is_fuv_excess"]) and ffloat(r["eccentricity"]) <= 0.05)
    bf = sum(1 for r in p30f if fbool(r["is_fuv_excess"]) and ffloat(r["eccentricity"]) > 0.05)
    cf = sum(1 for r in p30f if not fbool(r["is_fuv_excess"]) and ffloat(r["eccentricity"]) <= 0.05)
    df_n = sum(1 for r in p30f if not fbool(r["is_fuv_excess"]) and ffloat(r["eccentricity"]) > 0.05)
    orf = (af * df_n) / (bf * cf)
    pff = fisher_two_sided_exact(af, bf, cf, df_n)
    check(12, "Footprint-controlled FUV-detected circularization holds at OR = 3.42 (14/26 vs 42/165)",
          af == 14 and bf == 12 and cf == 42 and df_n == 123 and abs(orf - 3.4167) < 0.01 and pff < 0.01,
          f"OR={orf:.4f}, Fisher p={pff:.3e}")

    # 13. 4-modal AstroSpectroSB1 optical fluxratio dissection
    astro = [r for r in r1017 if r["solution_type"] == "AstroSpectroSB1" and not math.isnan(ffloat(r["fluxratio"]))]
    fe_fr = sorted(ffloat(r["fluxratio"]) for r in astro if fbool(r["is_fuv_excess"]))
    fn_fr = sorted(ffloat(r["fluxratio"]) for r in astro if not fbool(r["is_fuv_excess"]))
    med_fe = 0.5 * (fe_fr[len(fe_fr) // 2 - 1] + fe_fr[len(fe_fr) // 2])
    med_fn = 0.5 * (fn_fr[len(fn_fr) // 2 - 1] + fn_fr[len(fn_fr) // 2])
    ge_fe = sum(1 for x in fe_fr if x >= 0.10)
    ge_fn = sum(1 for x in fn_fr if x >= 0.10)
    check(13, "AstroSpectroSB1 optical fluxratio separates composites (med 0.238, 13/16 >= 0.10) from FUV-normal (med 0.096)",
          len(astro) == 474 and len(fe_fr) == 16 and ge_fe == 13 and ge_fn == 221 and abs(med_fe - 0.2384) < 0.002 and abs(med_fn - 0.0963) < 0.002,
          f"med_fe={med_fe:.4f}, med_fn={med_fn:.4f}")

    # 14. Dark-23 Jensen convexity twin-MS bound & stripped-He exclusion
    n_single_out = sum(1 for r in rd23 if fbool(r["rules_out_single_ms"]))
    n_twin_out = sum(1 for r in rd23 if fbool(r["rules_out_twin_ms"]))
    n_he_out = sum(1 for r in rd23 if fbool(r["rules_out_stripped_he"]))
    check(14, "Dark-23 audit: 22/23 exclude single MS, 22/23 exclude stripped-He (M_FUV0 > 2.5), 6/23 beat Jensen 2+1 MS floor",
          len(rd23) == 23 and n_single_out == 22 and n_twin_out == 6 and n_he_out == 22 and len(rj6) == 6,
          f"single={n_single_out}/23, twin_Jensen={n_twin_out}/23, He_out={n_he_out}/23")

    # 15. Chandrasekhar Far-UV thermometer dichotomy (1106... hot WD vs 5446... cold WD/NS)
    r_hot = [r for r in rd23 if r["source_id"] == "1106573382943852032"][0]
    r_cold = [r for r in rd23 if r["source_id"] == "5446310318525312768"][0]
    ok_dich = (
        abs(ffloat(r_hot["m2"]) - 1.3486) < 0.002
        and abs(ffloat(r_hot["M_FUV0"]) - 11.3415) < 0.01
        and abs(ffloat(r_hot["teff_wd_max_k"]) - 32260) < 300
        and ffloat(r_hot["fluxratio_upper"]) < ffloat(r_hot["fr_twin_ms"])
        and abs(ffloat(r_cold["m2"]) - 1.3598) < 0.002
        and abs(ffloat(r_cold["M_FUV0"]) - 13.7407) < 0.01
        and abs(ffloat(r_cold["teff_wd_max_k"]) - 19021) < 300
        and ffloat(r_cold["fluxratio_upper"]) < 0
    )
    check(15, "Chandrasekhar FUV dichotomy verified (1106... T~32,260 K hot WD vs 5446... <=19,021 K cold WD/NS)",
          ok_dich, f"dM_FUV0={ffloat(r_cold['M_FUV0']) - ffloat(r_hot['M_FUV0']):.2f} mag")

    # 16. Super-Chandrasekhar Jensen-proven systems (HIP 22757 & brand-new DR4 1874164131285937408)
    r_hip = [r for r in rj6 if r["source_id"] == "4880141987191199232"][0]
    r_new = [r for r in rj6 if r["source_id"] == "1874164131285937408"][0]
    ok_super = (
        ffloat(r_hip["m2"]) > 1.70
        and ffloat(r_hip["fluxratio_upper"]) < ffloat(r_hip["fr_twin_ms"])
        and ffloat(r_hip["M_FUV0"]) > 14.5
        and ffloat(r_new["m2"]) > 1.50
        and ffloat(r_new["fluxratio_upper"]) < ffloat(r_new["fr_twin_ms"])
        and r_new["dr3_sol_all"].strip() == ""
    )
    check(16, "Super-Chandrasekhar Jensen-proven dark binaries verified (HIP 22757 1.74 M_sun & brand-new DR4 1874... 1.51 M_sun)",
          ok_super, f"HIP={ffloat(r_hip['m2']):.3f}, NEW={ffloat(r_new['m2']):.3f}")

    print(f"\nALL {CHECKS_PASSED}/{CHECKS_TOTAL} VERIFICATION CHECKS PASSED.")


if __name__ == "__main__":
    main()
