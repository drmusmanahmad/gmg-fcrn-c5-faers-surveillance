#!/usr/bin/env python3
"""Reproducible OpenFDA FAERS active-comparator analysis: FcRn antagonists vs. C5 inhibitors in gMG."""

from __future__ import annotations

import argparse
import csv
from datetime import datetime, timezone
import json
import math
from pathlib import Path
import time
from typing import Any
import urllib.error
import urllib.parse
import urllib.request

REPO_ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = REPO_ROOT / "data"
FDA_EVENT_URL = "https://api.fda.gov/drug/event.json"

GMG_CLASSES: dict[str, list[str]] = {
    "FcRn": ["EFGARTIGIMOD", "ROZANOLIXIZUMAB", "NIPOCALIMAB"],
    "C5": ["ZILUCOPLAN", "RAVULIZUMAB", "ECULIZUMAB"],
}

GMG_KEY_PTS = [
    "MYASTHENIA GRAVIS",
    "HEADACHE",
    "PNEUMONIA",
    "SEPSIS",
    "URINARY TRACT INFECTION",
    "NASOPHARYNGITIS",
    "UPPER RESPIRATORY TRACT INFECTION",
    "COVID-19",
    "DIARRHOEA",
    "NAUSEA",
    "FATIGUE",
    "ASTHENIA",
    "DYSPNOEA",
    "FALL",
    "INFUSION RELATED REACTION",
    "INJECTION SITE PAIN",
    "DEATH",
]


def chi2_2x2(a: float, b: float, c: float, d: float) -> tuple[float, float]:
    """Return Yates-corrected chi-square statistic and two-sided p-value for 2x2 table."""
    total = a + b + c + d
    r1, r2 = a + b, c + d
    c1, c2 = a + c, b + d
    if total <= 0 or r1 <= 0 or r2 <= 0 or c1 <= 0 or c2 <= 0:
        return 0.0, 1.0
    diff = abs(a * d - b * c) - 0.5 * total
    if diff <= 0.0:
        return 0.0, 1.0
    chi2 = (total * (diff**2)) / (r1 * r2 * c1 * c2)
    p_val = math.erfc(math.sqrt(max(0.0, chi2) / 2.0))
    return float(chi2), float(p_val)


def ror_prr(a: float, b: float, c: float, d: float) -> dict[str, float]:
    """Compute Reporting Odds Ratio (95% CI), PRR, and Yates chi-square/p-value."""
    chi2, p_val = chi2_2x2(a, b, c, d)
    aa, bb, cc, dd = float(a), float(b), float(c), float(d)
    if min(aa, bb, cc, dd) <= 0.0:
        aa += 0.5
        bb += 0.5
        cc += 0.5
        dd += 0.5
    ror = (aa * dd) / (bb * cc)
    se = math.sqrt(1.0 / aa + 1.0 / bb + 1.0 / cc + 1.0 / dd)
    ci_low = math.exp(math.log(ror) - 1.96 * se)
    ci_high = math.exp(math.log(ror) + 1.96 * se)
    prr = (aa / (aa + bb)) / (cc / (cc + dd))
    return {
        "ror": round(ror, 3),
        "ror_ci_low": round(ci_low, 3),
        "ror_ci_high": round(ci_high, 3),
        "prr": round(prr, 3),
        "chi2": round(chi2, 3),
        "p_value": p_val,
    }


def fmt_p(p: float) -> str:
    """Format p-value consistently."""
    if p < 0.0001:
        return "<0.0001"
    if p < 0.001:
        return f"{p:.4f}"
    return f"{p:.3f}"


def _drug_clause(drug: str) -> str:
    return f'(patient.drug.openfda.generic_name:"{drug}" OR patient.drug.medicinalproduct:"{drug}")'


def _class_clause(drugs: list[str]) -> str:
    return "(" + " OR ".join(_drug_clause(d) for d in drugs) + ")"


def _get_json(params: dict[str, Any]) -> dict[str, Any]:
    qs = urllib.parse.urlencode(params)
    req = urllib.request.Request(
        f"{FDA_EVENT_URL}?{qs}",
        headers={"User-Agent": "gmg-fcrn-c5-faers-surveillance/1.0"},
    )
    for attempt in range(4):
        try:
            time.sleep(0.20)
            with urllib.request.urlopen(req, timeout=25.0) as resp:
                return json.loads(resp.read().decode("utf-8"))
        except urllib.error.HTTPError as exc:
            if exc.code == 404:
                return {}
            if exc.code in (429, 500, 502, 503, 504) and attempt < 3:
                time.sleep(1.5 * (attempt + 1))
                continue
            raise
    return {}


def _fda_total(search_expr: str | None = None) -> int:
    params: dict[str, Any] = {"limit": 1}
    if search_expr:
        params["search"] = search_expr
    data = _get_json(params)
    return int(data.get("meta", {}).get("results", {}).get("total", 0))


def _fda_count(search_expr: str | None, count_field: str, limit: int = 40) -> list[dict[str, Any]]:
    params: dict[str, Any] = {"count": count_field, "limit": limit}
    if search_expr:
        params["search"] = search_expr
    data = _get_json(params)
    return list(data.get("results", []))


def _profile_cohort(base_filter: str) -> dict[str, Any]:
    total = _fda_total(base_filter)
    serious = _fda_total(f"({base_filter}) AND serious:1")
    death = _fda_total(f"({base_filter}) AND seriousnessdeath:1")
    hosp = _fda_total(f"({base_filter}) AND seriousnesshospitalization:1")
    life_th = _fda_total(f"({base_filter}) AND seriousnesslifethreatening:1")
    disab = _fda_total(f"({base_filter}) AND seriousnessdisabling:1")
    sex_raw = _fda_count(base_filter, "patient.patientsex", limit=10)
    sex_map = {str(item.get("term")): int(item.get("count", 0)) for item in sex_raw}
    top_pts = _fda_count(base_filter, "patient.reaction.reactionmeddrapt.exact", limit=35)
    return {
        "total": total,
        "serious": serious,
        "death": death,
        "hospitalization": hosp,
        "life_threatening": life_th,
        "disability": disab,
        "male": sex_map.get("1", 0),
        "female": sex_map.get("2", 0),
        "sex_unknown": sex_map.get("0", 0),
        "top_pts": top_pts,
    }


def _recompute_signals(
    fcrn_prof: dict[str, Any],
    c5_prof: dict[str, Any],
    pt_counts: list[tuple[str, int, int]],
) -> list[dict[str, Any]]:
    fcrn_tot = int(fcrn_prof["total"])
    c5_tot = int(c5_prof["total"])
    rows: list[dict[str, Any]] = []

    for metric_label, key in (
        ("Serious Report (Any)", "serious"),
        ("Hospitalization", "hospitalization"),
        ("Death", "death"),
        ("Life-Threatening Event", "life_threatening"),
        ("Disability", "disability"),
    ):
        a = int(fcrn_prof[key])
        b = max(0, fcrn_tot - a)
        c = int(c5_prof[key])
        d = max(0, c5_tot - c)
        rows.append({
            "category": "Outcome",
            "term": metric_label,
            "fcrn_count": a,
            "fcrn_pct": round(100.0 * a / max(fcrn_tot, 1), 2),
            "c5_count": c,
            "c5_pct": round(100.0 * c / max(c5_tot, 1), 2),
            **ror_prr(a, b, c, d),
        })

    for term, a, c in pt_counts:
        if a + c < 10:
            continue
        b = max(0, fcrn_tot - a)
        d = max(0, c5_tot - c)
        rows.append({
            "category": "MedDRA PT",
            "term": term,
            "fcrn_count": a,
            "fcrn_pct": round(100.0 * a / max(fcrn_tot, 1), 2),
            "c5_count": c,
            "c5_pct": round(100.0 * c / max(c5_tot, 1), 2),
            **ror_prr(a, b, c, d),
        })
    return rows


def run_from_snapshot() -> int:
    raw_path = DATA_DIR / "gmg_faers_raw.json"
    csv_sig_path = DATA_DIR / "gmg_ror_signals.csv"
    csv_drug_path = DATA_DIR / "gmg_drug_summary.csv"

    raw = json.loads(raw_path.read_text(encoding="utf-8"))
    fcrn_prof = raw["class_profiles"]["FcRn"]
    c5_prof = raw["class_profiles"]["C5"]
    pt_counts = [
        (r["term"], int(r["fcrn_count"]), int(r["c5_count"]))
        for r in raw["ror_signals"]
        if r["category"] == "MedDRA PT"
    ]
    recomputed = _recompute_signals(fcrn_prof, c5_prof, pt_counts)

    # Cross-check against committed CSV
    with csv_sig_path.open("r", encoding="utf-8") as fh:
        expected = list(csv.DictReader(fh))
    assert len(recomputed) == len(expected), f"Row count mismatch: {len(recomputed)} vs {len(expected)}"
    for calc, exp in zip(recomputed, expected):
        assert calc["term"] == exp["term"], f"Term mismatch: {calc['term']} vs {exp['term']}"
        assert abs(calc["ror"] - float(exp["ror_fcrn_vs_c5"])) < 1e-6
        assert abs(calc["ror_ci_low"] - float(exp["ci_low"])) < 1e-6
        assert abs(calc["ror_ci_high"] - float(exp["ci_high"])) < 1e-6
        assert abs(calc["prr"] - float(exp["prr"])) < 1e-6
        assert abs(calc["chi2"] - float(exp["chi2"])) < 1e-6
        assert abs(calc["p_value"] - float(exp["p_value"])) < 1e-12

    with csv_drug_path.open("r", encoding="utf-8") as fh:
        drug_rows = list(csv.DictReader(fh))
    for dr in drug_rows:
        prof = raw["drug_profiles"][dr["drug"]]
        assert int(dr["total_reports"]) == int(prof["total"])
        assert int(dr["serious"]) == int(prof["serious"])
        assert int(dr["death"]) == int(prof["death"])
        assert int(dr["hospitalization"]) == int(prof["hospitalization"])

    fcrn_sk = fcrn_prof["female"] + fcrn_prof["male"]
    c5_sk = c5_prof["female"] + c5_prof["male"]
    print("=== gMG FcRn vs. C5 OpenFDA FAERS Verification (Snapshot Mode) ===")
    print(f"Snapshot UTC: {raw['generated_utc']}")
    print(
        f"FcRn Class: n={fcrn_prof['total']:,} | Serious={fcrn_prof['serious']:,} ({100*fcrn_prof['serious']/fcrn_prof['total']:.2f}%) | "
        f"Death={fcrn_prof['death']:,} ({100*fcrn_prof['death']/fcrn_prof['total']:.2f}%) | Female={100*fcrn_prof['female']/fcrn_sk:.1f}%"
    )
    print(
        f"C5 Class:   n={c5_prof['total']:,} | Serious={c5_prof['serious']:,} ({100*c5_prof['serious']/c5_prof['total']:.2f}%) | "
        f"Death={c5_prof['death']:,} ({100*c5_prof['death']/c5_prof['total']:.2f}%) | Female={100*c5_prof['female']/c5_sk:.1f}%"
    )
    print(f"Verified {len(recomputed)} outcome/MedDRA rows against {csv_sig_path.name} and 6 drugs against {csv_drug_path.name}.")
    print("\nKey Head-to-Head Signals (FcRn vs. C5):")
    for r in recomputed[:12]:
        print(f"  {r['category']:9s} | {r['term']:30s} | ROR {r['ror']:.2f} ({r['ror_ci_low']:.2f}-{r['ror_ci_high']:.2f}) | p={fmt_p(r['p_value'])}")
    return 0


def run_live_refresh() -> int:
    now_str = datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
    print("[Live OpenFDA Refresh] Querying FcRn vs. C5 FAERS counts for Myasthenia Gravis...")
    drug_profiles: dict[str, dict[str, Any]] = {}
    for cls_name, drugs in GMG_CLASSES.items():
        for d in drugs:
            filt = f'{_drug_clause(d)} AND patient.drug.drugindication:"MYASTHENIA GRAVIS"'
            prof = _profile_cohort(filt)
            prof["drug"] = d
            prof["drug_class"] = cls_name
            drug_profiles[d] = prof
            print(f"  {cls_name:4s} | {d:16s} -> total={prof['total']}, serious={prof['serious']}, death={prof['death']}")

    class_profiles: dict[str, dict[str, Any]] = {}
    class_filters: dict[str, str] = {}
    for cls_name, drugs in GMG_CLASSES.items():
        filt = f'{_class_clause(drugs)} AND patient.drug.drugindication:"MYASTHENIA GRAVIS"'
        class_filters[cls_name] = filt
        class_profiles[cls_name] = _profile_cohort(filt)

    pt_set = list(GMG_KEY_PTS)
    for cls_name in ("FcRn", "C5"):
        for item in class_profiles[cls_name]["top_pts"][:20]:
            term = str(item.get("term") or "").strip()
            if term and term not in pt_set:
                pt_set.append(term)

    pt_counts = [
        (
            pt,
            _fda_total(f'({class_filters["FcRn"]}) AND patient.reaction.reactionmeddrapt.exact:"{pt}"'),
            _fda_total(f'({class_filters["C5"]}) AND patient.reaction.reactionmeddrapt.exact:"{pt}"'),
        )
        for pt in pt_set
    ]
    signal_rows = _recompute_signals(class_profiles["FcRn"], class_profiles["C5"], pt_counts)

    DATA_DIR.mkdir(parents=True, exist_ok=True)
    raw_payload = {
        "generated_utc": now_str,
        "drug_profiles": drug_profiles,
        "class_profiles": class_profiles,
        "ror_signals": signal_rows,
    }
    (DATA_DIR / "gmg_faers_raw.json").write_text(json.dumps(raw_payload, indent=2), encoding="utf-8")

    with (DATA_DIR / "gmg_drug_summary.csv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["drug_class", "drug", "total_reports", "serious", "serious_pct", "death", "death_pct", "hospitalization", "hosp_pct", "female", "male"])
        for d_name, prof in drug_profiles.items():
            tot = max(prof["total"], 1)
            w.writerow([
                prof["drug_class"], d_name, prof["total"], prof["serious"],
                round(100.0 * prof["serious"] / tot, 2),
                prof["death"], round(100.0 * prof["death"] / tot, 2),
                prof["hospitalization"], round(100.0 * prof["hospitalization"] / tot, 2),
                prof["female"], prof["male"],
            ])

    with (DATA_DIR / "gmg_ror_signals.csv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["category", "term", "fcrn_count", "fcrn_pct", "c5_count", "c5_pct", "ror_fcrn_vs_c5", "ci_low", "ci_high", "prr", "chi2", "p_value"])
        for r in signal_rows:
            w.writerow([
                r["category"], r["term"], r["fcrn_count"], r["fcrn_pct"],
                r["c5_count"], r["c5_pct"], r["ror"], r["ror_ci_low"], r["ror_ci_high"],
                r["prr"], r["chi2"], r["p_value"],
            ])
    print("Updated snapshot files in data/.")
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description="Analyze FcRn vs. C5 gMG FAERS disproportionality.")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--from-snapshot", action="store_true", default=True, help="Recompute and verify from local data/ snapshot (default)")
    mode.add_argument("--live", action="store_true", help="Fetch fresh counts from live OpenFDA FAERS API")
    args = parser.parse_args()
    if args.live:
        return run_live_refresh()
    return run_from_snapshot()


if __name__ == "__main__":
    raise SystemExit(main())
