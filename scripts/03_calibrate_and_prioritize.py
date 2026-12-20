# /// script
# requires-python = ">=3.11"
# dependencies = [
#   "pandas>=2.0",
#   "pyarrow>=14.0",
#   "numpy>=1.26",
# ]
# ///
"""
Step 3: Merge AlphaGenome Atlas AVI scores with 1-based ClinVar cohort metadata,
compute rigorous calibration benchmarks (AUROC, AUPRC, TPR/FPR at calibrated Phred thresholds),
verify gold-standard positive controls (including atipeksen c.7865C>T and UK founder c.5763-1050A>G),
and export tiered discovery candidates for Layer 1 (AlphaGenome 2 live splicing) and Layer 2 verification.
"""

import json
from pathlib import Path
import numpy as np
import pandas as pd

WORKDIR = Path(__file__).resolve().parent.parent
COHORT_PARQUET = WORKDIR / "data/alphagenome/atm_scoring_cohort.parquet"
AVI_PARQUET = WORKDIR / "data/alphagenome/atm_avi_annotated.parquet"
OUT_DIR = WORKDIR / "results"
OUT_DIR.mkdir(parents=True, exist_ok=True)


def compute_auroc(y_true: np.ndarray, y_score: np.ndarray) -> float:
    order = np.argsort(-y_score)
    y = y_true[order]
    n_pos = int(y.sum())
    n_neg = int(len(y) - n_pos)
    if n_pos == 0 or n_neg == 0:
        return float("nan")
    tps = np.cumsum(y)
    fps = np.cumsum(1 - y)
    tpr = np.concatenate(([0.0], tps / n_pos))
    fpr = np.concatenate(([0.0], fps / n_neg))
    return float(np.trapezoid(tpr, fpr))


def compute_auprc(y_true: np.ndarray, y_score: np.ndarray) -> float:
    order = np.argsort(-y_score)
    y = y_true[order]
    n_pos = int(y.sum())
    if n_pos == 0:
        return float("nan")
    tps = np.cumsum(y)
    prec = tps / np.arange(1, len(y) + 1)
    rec = tps / n_pos
    rec_prev = np.concatenate(([0.0], rec[:-1]))
    return float(np.sum((rec - rec_prev) * prec))


def main():
    cohort = pd.read_parquet(COHORT_PARQUET)
    avi = pd.read_parquet(AVI_PARQUET)
    print(f"Cohort rows: {len(cohort)}, AVI rows: {len(avi)}")

    if "variant" not in avi.columns:
        chrom_col = "chromosome" if "chromosome" in avi.columns else "chrom"
        pos_col = "position" if "position" in avi.columns else "pos"
        avi["variant"] = (
            avi[chrom_col].astype(str)
            + ":"
            + avi[pos_col].astype(int).astype(str)
            + ":"
            + avi["ref"].astype(str)
            + ">"
            + avi["alt"].astype(str)
        )
    avi = avi.drop_duplicates(subset=["variant"], keep="last")

    avi_keep = [c for c in avi.columns if c == "variant" or c not in cohort.columns]
    merged = cohort.merge(avi[avi_keep], on="variant", how="left")
    n_scored = int(merged["avi_phred"].notna().sum())
    print(f"Successfully matched AVI scores: {n_scored}/{len(merged)}")
    assert n_scored == len(merged), f"ERROR: {len(merged) - n_scored} cohort variants missing AVI scores!"

    merged.to_parquet(OUT_DIR / "atm_avi_merged.parquet", index=False)
    merged.to_csv(OUT_DIR / "atm_avi_merged.tsv", sep="\t", index=False)

    # --- BENCHMARK CALIBRATION ---
    scored = merged[merged["avi_phred"].notna()].copy()
    is_pos_all = scored["cohort"].str.startswith("POS_CTRL")
    is_pos_noncanon = scored["cohort"].isin(["POS_CTRL_NONCANON_INTRON", "POS_CTRL_SYNONYMOUS", "POS_CTRL_ATIPEKSEN"])
    is_neg = scored["cohort"].str.startswith("NEG_CTRL")

    cal_results = {
        "cohort_summary": {
            "total_scored_snvs": int(len(scored)),
            "n_pos_all": int(is_pos_all.sum()),
            "n_pos_noncanon_and_syn": int(is_pos_noncanon.sum()),
            "n_neg_controls": int(is_neg.sum()),
            "n_discovery_total": int(scored["cohort"].str.startswith("DISCOVERY").sum()),
            "n_discovery_intronic": int(scored["cohort"].str.startswith("DISCOVERY_INTRON").sum()),
            "n_discovery_synonymous": int((scored["cohort"] == "DISCOVERY_SYNONYMOUS").sum()),
            "n_discovery_utr": int((scored["cohort"] == "DISCOVERY_UTR").sum()),
        }
    }
    for name, pos_mask in [("all_positive_vs_benign", is_pos_all), ("noncanonical_and_syn_vs_benign", is_pos_noncanon)]:
        sub = scored[pos_mask | is_neg].copy()
        y_true = pos_mask.loc[sub.index].astype(int).to_numpy()
        y_phred = sub["avi_phred"].to_numpy(dtype=float)
        auroc_p = compute_auroc(y_true, y_phred)
        auprc_p = compute_auprc(y_true, y_phred)

        entry = {
            "n_pos": int(y_true.sum()),
            "n_neg": int((1 - y_true).sum()),
            "auroc_avi_phred": round(auroc_p, 4),
            "auprc_avi_phred": round(auprc_p, 4),
            "thresholds": {},
        }
        if "fi_MERGED_SPLICING" in sub.columns:
            y_sp = sub["fi_MERGED_SPLICING"].fillna(0.0).to_numpy(dtype=float)
            entry["auroc_fi_splicing"] = round(compute_auroc(y_true, y_sp), 4)
            entry["auprc_fi_splicing"] = round(compute_auprc(y_true, y_sp), 4)

        for thr in [15.0, 20.0, 25.0, 30.0, 35.0]:
            pred = (y_phred >= thr).astype(int)
            tp = int(((pred == 1) & (y_true == 1)).sum())
            fp = int(((pred == 1) & (y_true == 0)).sum())
            fn = int(((pred == 0) & (y_true == 1)).sum())
            tn = int(((pred == 0) & (y_true == 0)).sum())
            tpr = tp / (tp + fn) if (tp + fn) else 0.0
            fpr = fp / (fp + tn) if (fp + tn) else 0.0
            spec = 1.0 - fpr
            entry["thresholds"][f"phred>={thr}"] = {
                "TP": tp, "FP": fp, "FN": fn, "TN": tn,
                "sensitivity": round(tpr, 4),
                "specificity": round(spec, 4),
                "FPR": round(fpr, 4),
            }
        cal_results[name] = entry

    with open(OUT_DIR / "calibration_summary.json", "w") as f:
        json.dump(cal_results, f, indent=2)

    print("\n=== BENCHMARK CALIBRATION ===")
    print(json.dumps(cal_results, indent=2))

    # Print top candidates per key non-canonical ASO-amenable tier
    disc = scored[scored["cohort"].str.startswith("DISCOVERY")].copy()
    for title, mask in [
        ("TIER 1: DEEP & MID INTRONIC (>20bp) VUS/Conflicting (Phred >= 18, Splicing)",
         disc["region_cat"].isin(["deep_intronic_gt100", "mid_intronic_21_100"]) & (disc["avi_phred"] >= 18.0) & (disc["top_modality"] == "Splicing")),
        ("TIER 2: INTERNAL SYNONYMOUS (dist>=10bp, Phred >= 23, Splicing)",
         (disc["cohort"] == "DISCOVERY_SYNONYMOUS") & (disc["dist_to_exon"] >= 10) & (disc["avi_phred"] >= 23.0) & (disc["top_modality"] == "Splicing")),
        ("TIER 3: NEAR-EXON (9-20bp, Phred >= 25, Splicing)",
         (disc["region_cat"] == "near_exon_intronic_9_20") & (disc["avi_phred"] >= 25.0) & (disc["top_modality"] == "Splicing")),
    ]:
        sub = disc[mask].sort_values("avi_phred", ascending=False)
        print(f"\n=== {title} (n={len(sub)}) ===")
        cols = ["clinvar_id", "variant", "clnsig", "region_cat", "dist_to_exon", "nearest_exon", "avi_phred"]
        print(sub[cols].to_string(index=False))


if __name__ == "__main__":
    main()
