# /// script
# requires-python = ">=3.11"
# dependencies = [
#   "pandas>=2.0",
#   "pyarrow>=14.0",
# ]
# ///
"""
Step 2: Construct the unbiased, strictly 1-based transcribed ATM discovery cohort
and calibrated benchmark controls (within NM_000051.4, chr11:108223067-108369102):
  - Positive Controls (POS_CTRL):
      * ALL deep/mid/near/extended intronic Pathogenic/LP SNVs in ATM
      * ALL synonymous Pathogenic/LP SNVs in ATM
      * Expert-panel / multi-submitter canonical +-1-2 splice Pathogenic SNVs (stratified sample, n=40, seed=42)
      * Atipeksen target c.7865C>T (ClinVar ID 449346) - exonic cryptic donor positive control
  - Negative Controls (NEG_CTRL):
      * ClinVar Benign / Likely_benign / Benign/Likely_benign SNVs with multiple submitters or expert panel review,
        strictly within transcribed NM_000051.4 (excluding upstream_promoter / downstream_intergenic):
        - ALL deep_intronic_gt100 and mid_intronic_21_100
        - Stratified sample (seed=42) of near_exon_intronic_9_20 (up to 60), extended_splice_3_8 (up to 60), synonymous (up to 60)
  - Discovery Cohort (DISCOVERY):
      * 100% EXHAUSTIVE non-missense VUS & Conflicting SNVs strictly within transcribed NM_000051.4:
        - ALL intronic VUS/Conflicting SNVs (canonical +-1-2, extended 3-8, near 9-20, mid 21-100, deep >100)
        - ALL synonymous VUS/Conflicting SNVs
        - ALL 5'/3' UTR VUS/Conflicting SNVs
"""

from pathlib import Path
import pandas as pd

WORKDIR = Path(__file__).resolve().parent.parent
IN_PARQUET = WORKDIR / "data/clinvar/atm_clinvar_all.parquet"
OUT_DIR = WORKDIR / "data/alphagenome"
OUT_DIR.mkdir(parents=True, exist_ok=True)

INTRONIC_CATS = [
    "canonical_splice_1_2",
    "extended_splice_3_8",
    "near_exon_intronic_9_20",
    "mid_intronic_21_100",
    "deep_intronic_gt100",
]


def main():
    df = pd.read_parquet(IN_PARQUET)
    snv = df[df["is_snv"]].copy()

    # Verify atipeksen control (ClinVar 449346)
    atip = snv[snv["clinvar_id"].astype(str) == "449346"].copy()
    assert len(atip) == 1, "Atipeksen control 449346 missing!"
    print(f"Atipeksen control found: {atip[['clinvar_id','variant','clnsig','mc','region_cat']].to_dict('records')}")

    path_sigs = {"Pathogenic", "Likely_pathogenic", "Pathogenic/Likely_pathogenic"}
    ben_sigs = {"Benign", "Likely_benign", "Benign/Likely_benign"}
    vus_mask = snv["clnsig"].str.contains("Uncertain_significance|Conflicting", case=False, na=False)

    # 1. Positive Controls
    p = snv[snv["clnsig"].isin(path_sigs)].copy()
    pos_noncanon = p[p["region_cat"].isin(["deep_intronic_gt100", "mid_intronic_21_100", "near_exon_intronic_9_20", "extended_splice_3_8"])].copy()
    pos_noncanon["cohort"] = "POS_CTRL_NONCANON_INTRON"

    pos_syn = p[p["mc"].str.contains("synonymous", case=False, na=False) & (p["region_cat"] == "exonic")].copy()
    pos_syn["cohort"] = "POS_CTRL_SYNONYMOUS"

    pos_canon_ep = p[(p["region_cat"] == "canonical_splice_1_2") & p["clnrevstat"].str.contains("expert_panel|multiple_submitters", case=False, na=False)]
    pos_canon = pos_canon_ep.sample(n=min(40, len(pos_canon_ep)), random_state=42).copy()
    pos_canon["cohort"] = "POS_CTRL_CANONICAL"

    atip["cohort"] = "POS_CTRL_ATIPEKSEN"

    # 2. Negative Controls (strictly inside transcribed NM_000051.4!)
    b = snv[snv["clnsig"].isin(ben_sigs) & snv["clnrevstat"].str.contains("expert_panel|multiple_submitters", case=False, na=False)].copy()
    neg_parts = []
    for cat, cap in [("deep_intronic_gt100", None), ("mid_intronic_21_100", None), ("near_exon_intronic_9_20", 60), ("extended_splice_3_8", 60)]:
        sub = b[b["region_cat"] == cat].copy()
        if cap is not None and len(sub) > cap:
            sub = sub.sample(n=cap, random_state=42)
        sub["cohort"] = f"NEG_CTRL_{cat.upper()}"
        neg_parts.append(sub)

    neg_syn = b[b["mc"].str.contains("synonymous", case=False, na=False) & (b["region_cat"] == "exonic")].copy()
    if len(neg_syn) > 60:
        neg_syn = neg_syn.sample(n=60, random_state=42)
    neg_syn["cohort"] = "NEG_CTRL_SYNONYMOUS"
    neg_parts.append(neg_syn)

    # 3. Exhaustive Non-Missense Discovery Cohort strictly within transcribed NM_000051.4
    v = snv[vus_mask].copy()
    n_flank_excluded = int(v["region_cat"].isin(["upstream_promoter", "downstream_intergenic"]).sum())
    disc_intron = v[v["region_cat"].isin(INTRONIC_CATS)].copy()
    disc_intron["cohort"] = "DISCOVERY_INTRON_" + disc_intron["region_cat"].str.upper()

    disc_syn = v[(v["region_cat"] == "exonic") & v["mc"].str.contains("synonymous", case=False, na=False) & ~v["mc"].str.contains("missense|nonsense", case=False, na=False)].copy()
    disc_syn["cohort"] = "DISCOVERY_SYNONYMOUS"

    disc_utr = v[(v["region_cat"] == "exonic") & v["mc"].str.contains("UTR_variant", case=False, na=False) & ~v["mc"].str.contains("missense|nonsense|synonymous", case=False, na=False)].copy()
    disc_utr["cohort"] = "DISCOVERY_UTR"

    combined = pd.concat([pos_noncanon, pos_syn, pos_canon, atip] + neg_parts + [disc_intron, disc_syn, disc_utr], ignore_index=True)
    combined = combined.drop_duplicates(subset=["variant"], keep="first").sort_values(["position", "ref", "alt"]).reset_index(drop=True)

    # Hard assertions: ZERO upstream/downstream flank variants inside cohort; ALL 7 -1 acceptors + 1686476 included!
    assert not combined["region_cat"].isin(["upstream_promoter", "downstream_intergenic"]).any()
    assert "302233" not in set(combined["clinvar_id"].astype(str))
    for req_id in ["224517", "802723", "556721", "2749968", "482651", "1452214", "1361736", "1686476"]:
        assert req_id in set(combined["clinvar_id"].astype(str)), f"Missing required variant {req_id}!"

    combined.to_parquet(OUT_DIR / "atm_scoring_cohort.parquet", index=False)
    combined.to_csv(OUT_DIR / "atm_scoring_cohort.tsv", sep="\t", index=False)

    vcf_path = OUT_DIR / "atm_scoring_cohort.vcf"
    with open(vcf_path, "w") as f:
        f.write("##fileformat=VCFv4.2\n")
        f.write("##contig=<ID=chr11,length=135086622>\n")
        f.write("##INFO=<ID=CLNID,Number=1,Type=String,Description=\"ClinVar Variation ID\">\n")
        f.write("##INFO=<ID=COHORT,Number=1,Type=String,Description=\"Study cohort\">\n")
        f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for _, r in combined.iterrows():
            f.write(f"{r['chromosome']}\t{int(r['position'])}\t{r['clinvar_id']}\t{r['ref']}\t{r['alt']}\t.\tPASS\tCLNID={r['clinvar_id']};COHORT={r['cohort']}\n")

    print(f"\nExcluded non-transcribed upstream/downstream flank VUS: {n_flank_excluded}")
    print(f"Total unique transcribed NM_000051.4 variants prepared for AVI scoring: {len(combined)}")
    print(combined["cohort"].value_counts().to_string())


if __name__ == "__main__":
    main()
