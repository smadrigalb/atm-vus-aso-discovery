# /// script
# requires-python = ">=3.11"
# dependencies = [
#   "pysam>=0.22",
#   "pandas>=2.0",
#   "pyarrow>=14.0",
#   "requests>=2.31",
# ]
# ///
"""
Step 1: Extract ALL ATM variants from the official NCBI ClinVar GRCh38 VCF
using remote tabix streaming over the exact 1-based closed GRCh38 ATM MANE Select
locus (ENST00000675843.1 / NM_000051.4, chr11:108223067-108369102, + strand),
and classify every variant accurately in 1-based closed coordinates.
"""

import argparse
import json
import os
from pathlib import Path
import pandas as pd
import pysam
import requests

WORKDIR = Path(__file__).resolve().parent.parent
REF_JSON = WORKDIR / "data/reference/atm_mane_select_grch38.json"
OUT_DIR = WORKDIR / "data/clinvar"
OUT_DIR.mkdir(parents=True, exist_ok=True)

DEFAULT_CLINVAR_VCF_URL = os.environ.get(
    "CLINVAR_VCF_URL",
    "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz",
)
ENSEMBL_MANE_URL = "https://rest.ensembl.org/lookup/id/ENST00000675843?expand=1;content-type=application/json"


def ensure_reference_json() -> dict:
    """Load verified 1-based closed ATM MANE Select reference JSON (auto-download from Ensembl REST if missing)."""
    if REF_JSON.exists():
        ref = json.load(open(REF_JSON))
        assert ref.get("coordinate_system") == "GRCh38_1based_closed"
        return ref

    REF_JSON.parent.mkdir(parents=True, exist_ok=True)
    r = requests.get(ENSEMBL_MANE_URL, timeout=30)
    r.raise_for_status()
    ens = r.json()
    exons_1b = []
    for idx, e in enumerate(ens["Exon"], 1):
        s1, e1 = int(e["start"]), int(e["end"])
        exons_1b.append({
            "exon_number": idx,
            "exon_id": e["id"],
            "chromosome": "chr11",
            "start_1b": s1,
            "end_1b": e1,
            "length_bp": e1 - s1 + 1,
        })
    tr = ens["Translation"]
    cds_s, cds_e = int(tr["start"]), int(tr["end"])
    cds_1b = []
    for ex in exons_1b:
        s, e = max(ex["start_1b"], cds_s), min(ex["end_1b"], cds_e)
        if s <= e:
            cds_1b.append({
                "cds_exon_idx": len(cds_1b) + 1,
                "transcript_exon_number": ex["exon_number"],
                "chromosome": "chr11",
                "start_1b": s,
                "end_1b": e,
                "length_bp": e - s + 1,
            })
    ref = {
        "coordinate_system": "GRCh38_1based_closed",
        "source": "Ensembl GRCh38 REST lookup/id/ENST00000675843",
        "gene_name": "ATM",
        "gene_id": "ENSG00000149311.22",
        "transcript_id": "ENST00000675843.1",
        "refseq_mane": "NM_000051.4",
        "uniprot_id": "Q13315",
        "chromosome": "chr11",
        "strand": "+",
        "start_1b": int(ens["start"]),
        "end_1b": int(ens["end"]),
        "cds_start_1b": cds_s,
        "cds_end_1b": cds_e,
        "total_cds_nt_with_stop": sum(c["length_bp"] for c in cds_1b),
        "expected_protein_aa": 3056,
        "num_exons": len(exons_1b),
        "exons": exons_1b,
        "cds": cds_1b,
    }
    REF_JSON.write_text(json.dumps(ref, indent=2) + "\n")
    return ref


def parse_info(info_str: str) -> dict[str, str]:
    info = {}
    for item in info_str.split(";"):
        if "=" in item:
            k, v = item.split("=", 1)
            info[k] = v
        else:
            info[item] = "True"
    return info


def classify_exon_distance_1b(
    pos: int, exons: list[dict], tx_start_1b: int, tx_end_1b: int
) -> tuple[str, int, int]:
    """
    Strictly 1-based closed GRCh38 classification for ATM (+ strand):
      - pos < tx_start_1b: 'upstream_promoter'
      - pos > tx_end_1b:   'downstream_intergenic'
      - Inside any exon [start_1b, end_1b]: 'exonic'
      - Strictly intronic inside NM_000051.4:
          dist <= 2:    'canonical_splice_1_2'
          3 <= dist <= 8:   'extended_splice_3_8'
          9 <= dist <= 20:  'near_exon_intronic_9_20'
          21 <= dist <= 100:'mid_intronic_21_100'
          > 100:            'deep_intronic_gt100'
    """
    if pos < tx_start_1b:
        return ("upstream_promoter", tx_start_1b - pos, 1)
    if pos > tx_end_1b:
        return ("downstream_intergenic", pos - tx_end_1b, len(exons))

    for ex in exons:
        s1, e1 = int(ex["start_1b"]), int(ex["end_1b"])
        if s1 <= pos <= e1:
            return ("exonic", min(pos - s1, e1 - pos), int(ex["exon_number"]))

    best_dist = 10**9
    best_exon = 1
    for ex in exons:
        s1, e1 = int(ex["start_1b"]), int(ex["end_1b"])
        if pos < s1:
            d = s1 - pos
            if d < best_dist:
                best_dist = d
                best_exon = int(ex["exon_number"])
        elif pos > e1:
            d = pos - e1
            if d < best_dist:
                best_dist = d
                best_exon = int(ex["exon_number"])

    if best_dist <= 2:
        cat = "canonical_splice_1_2"
    elif best_dist <= 8:
        cat = "extended_splice_3_8"
    elif best_dist <= 20:
        cat = "near_exon_intronic_9_20"
    elif best_dist <= 100:
        cat = "mid_intronic_21_100"
    else:
        cat = "deep_intronic_gt100"
    return (cat, best_dist, best_exon)


def main():
    ap = argparse.ArgumentParser(description="Extract all ATM variants from a GRCh38 ClinVar VCF (live or archived URL).")
    ap.add_argument(
        "--vcf-url",
        default=DEFAULT_CLINVAR_VCF_URL,
        help="ClinVar GRCh38 bgzipped+tabix VCF URL (default: rolling live NCBI URL; pass an archived weekly snapshot URL for exact historical reproduction).",
    )
    args = ap.parse_args()
    vcf_url = args.vcf_url

    ref = ensure_reference_json()
    chrom_gtf = ref["chromosome"]  # 'chr11'
    chrom_vcf = chrom_gtf.replace("chr", "")
    tx_start_1b = int(ref["start_1b"])
    tx_end_1b = int(ref["end_1b"])
    assert tx_start_1b == 108223067 and tx_end_1b == 108369102
    exons = ref["exons"]

    fetch_start_1b = tx_start_1b - 2000
    fetch_end_1b = tx_end_1b + 2000

    print(
        f"ATM MANE Select: {ref['transcript_id']} / {ref['refseq_mane']} "
        f"({chrom_gtf}:{tx_start_1b}-{tx_end_1b} 1-based closed, strand=+, {len(exons)} exons)"
    )
    print(f"Streaming ClinVar GRCh38 VCF ({vcf_url}) region {chrom_vcf}:{fetch_start_1b}-{fetch_end_1b} ...")

    tbx = pysam.TabixFile(vcf_url)
    header_lines = list(tbx.header)
    file_date_hdr = next((h for h in header_lines if h.startswith("##fileDate=")), "unknown")
    file_date = file_date_hdr.replace("##fileDate=", "").strip()
    print(f"ClinVar VCF fileDate={file_date}")

    rows = []
    for line in tbx.fetch(chrom_vcf, fetch_start_1b - 1, fetch_end_1b):
        parts = line.split("\t")
        chrom, pos_s, vid, ref_a, alt_a, _qual, _flt, info_s = parts[:8]
        pos = int(pos_s)
        info = parse_info(info_s)

        geneinfo = info.get("GENEINFO", "")
        genes = [g.split(":")[0] for g in geneinfo.split("|") if g]
        if "ATM" not in genes:
            continue

        clnsig = info.get("CLNSIG", "")
        clnrevstat = info.get("CLNREVSTAT", "")
        mc = info.get("MC", "")
        clnvc = info.get("CLNVC", "")
        clndn = info.get("CLNDN", "")
        rs = info.get("RS", "")
        clnhgvs = info.get("CLNHGVS", "")

        is_snv = (len(ref_a) == 1 and len(alt_a) == 1 and ref_a in "ACGT" and alt_a in "ACGT")
        region_cat, dist_exon, nearest_exon = classify_exon_distance_1b(pos, exons, tx_start_1b, tx_end_1b)

        mc_labels = [m.split("|")[1] if "|" in m else m for m in mc.split(",") if m]
        mc_str = ";".join(sorted(set(mc_labels)))

        rows.append({
            "clinvar_id": vid,
            "variant": f"chr{chrom}:{pos}:{ref_a}>{alt_a}",
            "chromosome": f"chr{chrom}",
            "position": pos,
            "ref": ref_a,
            "alt": alt_a,
            "is_snv": is_snv,
            "clnvc": clnvc,
            "geneinfo": geneinfo,
            "single_gene_atm": (genes == ["ATM"]),
            "clnsig": clnsig,
            "clnrevstat": clnrevstat,
            "mc": mc_str,
            "region_cat": region_cat,
            "dist_to_exon": dist_exon,
            "nearest_exon": nearest_exon,
            "rsid": f"rs{rs}" if rs else "",
            "clndn": clndn,
            "clnhgvs": clnhgvs,
        })

    df = pd.DataFrame(rows)

    # Hard 1-based coordinate assertions (guarantees zero 0-based regressions!)
    by_id = {str(r["clinvar_id"]): r for _, r in df.iterrows()}
    assert by_id["3068446"]["dist_to_exon"] == 260 and by_id["3068446"]["region_cat"] == "deep_intronic_gt100"
    assert by_id["3131071"]["dist_to_exon"] == 11 and by_id["3131071"]["region_cat"] == "near_exon_intronic_9_20"
    assert by_id["1686476"]["dist_to_exon"] == 21 and by_id["1686476"]["region_cat"] == "mid_intronic_21_100"
    assert by_id["302233"]["region_cat"] == "upstream_promoter"
    for minus1_id in ["224517", "802723", "556721", "2749968", "482651", "1452214", "1361736"]:
        assert by_id[minus1_id]["dist_to_exon"] == 1 and by_id[minus1_id]["region_cat"] == "canonical_splice_1_2", (
            f"1-based check failed for -1 acceptor {minus1_id}: {by_id[minus1_id]}"
        )

    df.to_parquet(OUT_DIR / "atm_clinvar_all.parquet", index=False)
    df.to_csv(OUT_DIR / "atm_clinvar_all.tsv", sep="\t", index=False)

    meta = {
        "clinvar_vcf_url": vcf_url,
        "clinvar_file_date": file_date,
        "clinvar_file_date_header": file_date_hdr,
        "coordinate_system": "GRCh38_1based_closed",
        "atm_transcript": ref["transcript_id"],
        "atm_refseq": ref["refseq_mane"],
        "atm_region": f"{chrom_gtf}:{tx_start_1b}-{tx_end_1b}",
        "total_atm_records": int(len(df)),
        "total_atm_snvs": int(df["is_snv"].sum()),
    }
    with open(OUT_DIR / "atm_clinvar_metadata.json", "w") as f:
        json.dump(meta, f, indent=2)

    print(f"Total ATM records extracted: {len(df)} (SNVs: {df['is_snv'].sum()}) — ALL 1-BASED ASSERTIONS PASSED!")
    print("\nBreakdown by region_cat (VUS & Conflicting SNVs):")
    vus_mask = df["is_snv"] & df["clnsig"].str.contains("Uncertain_significance|Conflicting", case=False, na=False)
    print(df[vus_mask]["region_cat"].value_counts().to_string())


if __name__ == "__main__":
    main()
