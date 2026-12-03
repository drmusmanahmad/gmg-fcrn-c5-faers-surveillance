# Real-World Safety and Loss-of-Control Profiles of Neonatal Fc Receptor Antagonists Versus Complement C5 Inhibitors in Generalized Myasthenia Gravis

**Author:** Muhammad Usman Ahmad ([ORCID: 0009-0002-8391-9532](https://orcid.org/0009-0002-8391-9532))  
**Affiliation:** Shihezi University (石河子大学), Shihezi, Xinjiang, China  
**Contact:** `20203114024@stu.shzu.edu.cn` · `m_usman_ahmad@icloud.com`  
**Repository:** `https://github.com/drmusmanahmad/gmg-fcrn-c5-faers-surveillance`

## Overview

This repository contains the standalone, reproducible Python codebase, derived summary tables, raw OpenFDA API snapshot, and READUS-PV reporting checklist for an active-comparator class-wide pharmacovigilance analysis of all six FDA-approved targeted biologics for generalized myasthenia gravis (`n = 13,383` deduplicated indication-restricted FAERS reports through December 2026):

- **Neonatal Fc receptor (FcRn) antagonists (`n = 1,661`):** rozanolixizumab (`962`), efgartigimod (`561`), and nipocalimab (`156`).
- **Terminal complement C5 inhibitors (`n = 11,722`):** eculizumab (`6,293`), ravulizumab (`5,413`), and zilucoplan (`396`).

## Principal Quantitative Findings

- **Higher serious, hospitalization, and crisis/flare reporting under FcRn blockade:** Serious outcome share `79.47%` vs. `51.86%` (`ROR 3.59`, `95% CI 3.17–4.07`, `p < 0.0001`), hospitalization `38.47%` vs. `21.16%` (`ROR 2.33`), myasthenia gravis exacerbation (`ROR 3.81`), myasthenic crisis (`ROR 2.84`), and shortened therapeutic response (`ROR 1.76`).
- **Inverse all-cause fatal reporting share:** `3.13%` (`52/1,661`) in FcRn reports vs. `5.39%` (`632/11,722`) in C5 reports (`ROR 0.57`, `95% CI 0.43–0.76`, `p = 0.0001`).

## Repository Contents

```text
.
├── LICENSE
├── README.md
├── requirements.txt
├── checklists/
│   └── reporting_checklist_READUS_PV.md
├── data/
│   ├── gmg_drug_summary.csv
│   ├── gmg_faers_raw.json
│   └── gmg_ror_signals.csv
└── scripts/
    └── analyze_gmg_faers.py
```

## Query Architecture & Disproportionality Equations

- **API Endpoint:** U.S. FDA OpenFDA Drug Adverse Event API (`https://api.fda.gov/drug/event.json`).
- **Indication Restriction:** Every agent and deduplicated class-level Boolean OR query is filtered by `patient.drug.drugindication:"MYASTHENIA GRAVIS"`.
- **Disproportionality:** Two-sided 2×2 Reporting Odds Ratios (`ROR = (a * d) / (b * c)`, Wald 95% CI on `log(ROR)`), Proportional Reporting Ratios (`PRR`), and Yates continuity-corrected `chi^2` with `erfc(sqrt(chi^2 / 2))` two-sided p-values (with 0.5 Haldane continuity correction if any contingency cell is zero).

## Reproducibility Usage

Python ≥ 3.10 standard library only (no third-party packages needed):

```bash
# 1. Recompute and verify all 39 outcome/MedDRA rows & 6 drugs against snapshot
python3 scripts/analyze_gmg_faers.py --from-snapshot

# 2. (Optional) Refresh live counts directly from OpenFDA FAERS API
python3 scripts/analyze_gmg_faers.py --live
```

## License

Analysis code is licensed under the **MIT License** ([LICENSE](LICENSE)). Derived aggregate FAERS summary tables are shared under **CC BY 4.0**; original underlying safety reports remain public domain U.S. FDA OpenFDA records.
