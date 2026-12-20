# /// script
# requires-python = ">=3.11"
# dependencies = [
#   "alphagenome>=2.1.0",
#   "grpcio",
#   "pandas>=2.0",
#   "pyarrow>=14.0",
#   "numpy>=1.26",
#   "python-dotenv",
#   "polite-http>=0.1.4",
# ]
# ///
"""
Step 4 (Layer 1 Deep Mechanistic Resolution):
Run live AlphaGenome 2 (`predict_variant`, 1 MB window) in observed human
cerebellum (UBERON:0002037) and venous blood (UBERON:0013756) across:
  - Gold-standard positive controls:
      * ClinVar 449346 (c.7865C>T, atipeksen cryptic donor in exon 53)
      * ClinVar 3021 (c.5763-1050A>G, UK founder deep-intronic pseudoexon in intron 38)
      * ClinVar 220483 (c.3994-159A>G, deep-intronic pseudoexon in intron 26)
  - Gold-standard negative control (deep-intronic Benign strictly inside NM_000051.4)
  - Top discovery candidates prioritized for ASO amenability (1-based closed GRCh38):
      * ALL deep & mid intronic (>20 bp) VUS/Conflicting with AVI Phred >= 18 and Top Modality == Splicing
      * Top internal synonymous VUS/Conflicting (dist_to_exon >= 10 bp, Phred >= 23, Splicing)
      * Top near-exon (9-20 bp) VUS/Conflicting (Phred >= 25, Splicing)
"""

import json
import os
from pathlib import Path
import dotenv
import numpy as np
import pandas as pd
from alphagenome.data import genome
from alphagenome.models.v2 import dna_client

WORKDIR = Path(__file__).resolve().parent.parent
MERGED_PARQUET = WORKDIR / "results/atm_avi_merged.parquet"
REF_JSON = WORKDIR / "data/reference/atm_mane_select_grch38.json"
OUT_DIR = WORKDIR / "data/alphagenome/v2_splicing"
OUT_DIR.mkdir(parents=True, exist_ok=True)

CONDITIONS = [
    ("cerebellum", "UBERON:0002037"),
    ("venous_blood", "UBERON:0013756"),
]


def select_candidates(df: pd.DataFrame) -> pd.DataFrame:
    ctrl_ids = {"449346", "3021", "220483"}
    ctrls = df[df["clinvar_id"].astype(str).isin(ctrl_ids)].copy()
    ctrls["selection_group"] = "POS_CONTROL"

    # Select 1 genuinely deep-intronic Benign negative control strictly inside NM_000051.4
    neg = df[
        (df["cohort"] == "NEG_CTRL_DEEP_INTRONIC_GT100")
        & (df["clnsig"] == "Benign")
        & (df["position"] > 108227700)
        & (df["position"] < 108365000)
        & (df["avi_phred"] < 3.0)
    ].sort_values(["avi_phred", "position"]).head(1).copy()
    assert len(neg) == 1, "Failed to find deep-intronic Benign negative control!"
    neg["selection_group"] = "NEG_CONTROL"

    disc = df[df["cohort"].str.startswith("DISCOVERY") & (df["top_modality"] == "Splicing")].copy()

    t1 = disc[disc["region_cat"].isin(["deep_intronic_gt100", "mid_intronic_21_100"]) & (disc["avi_phred"] >= 18.0)].copy()
    t1["selection_group"] = "TIER1_DEEP_MID_INTRONIC"

    t2 = disc[(disc["cohort"] == "DISCOVERY_SYNONYMOUS") & (disc["dist_to_exon"] >= 10) & (disc["avi_phred"] >= 23.0)].copy()
    t2["selection_group"] = "TIER2_INTERNAL_SYNONYMOUS"

    t3 = disc[(disc["region_cat"] == "near_exon_intronic_9_20") & (disc["avi_phred"] >= 25.0)].copy()
    t3["selection_group"] = "TIER3_NEAR_EXON_9_20"

    sel = pd.concat([ctrls, neg, t1, t2, t3], ignore_index=True)
    sel = sel.drop_duplicates(subset=["variant"], keep="first").reset_index(drop=True)
    assert "302233" not in set(sel["clinvar_id"].astype(str)), "Obsolete promoter control 302233 must not be selected!"
    return sel


def analyze_variant_output(var_out, variant: genome.Variant, exons: list[dict], canonical_junctions: set[tuple[int, int]]):
    pos = variant.position  # 1-based
    win = genome.Interval(variant.chromosome, max(0, pos - 2501), pos + 2500)

    # 1. Splice sites (+ strand)
    ss_ref = var_out.reference.splice_sites.slice_by_interval(win)
    ss_alt = var_out.alternate.splice_sites.slice_by_interval(win)
    ss_diff = ss_alt.values - ss_ref.values
    ss_meta = ss_ref.metadata

    plus_mask = (ss_meta["strand"].values == "+")
    ss_plus_names = ss_meta.loc[plus_mask, "name"].tolist()
    ss_plus_diff = ss_diff[:, plus_mask]
    ss_plus_ref = ss_ref.values[:, plus_mask]
    ss_plus_alt = ss_alt.values[:, plus_mask]

    site_events = []
    for j, name in enumerate(ss_plus_names):
        col = ss_plus_diff[:, j]
        max_idx = int(np.argmax(col))
        min_idx = int(np.argmin(col))
        if col[max_idx] >= 0.05:
            site_events.append({
                "type": "GAIN",
                "track": name,
                "pos_1b": int(win.start + max_idx + 1),
                "dist_from_var": int(win.start + max_idx + 1 - pos),
                "ref_prob": round(float(ss_plus_ref[max_idx, j]), 4),
                "alt_prob": round(float(ss_plus_alt[max_idx, j]), 4),
                "delta": round(float(col[max_idx]), 4),
            })
        if col[min_idx] <= -0.05:
            site_events.append({
                "type": "LOSS",
                "track": name,
                "pos_1b": int(win.start + min_idx + 1),
                "dist_from_var": int(win.start + min_idx + 1 - pos),
                "ref_prob": round(float(ss_plus_ref[min_idx, j]), 4),
                "alt_prob": round(float(ss_plus_alt[min_idx, j]), 4),
                "delta": round(float(col[min_idx]), 4),
            })

    # 2. Splice site usage (+ strand)
    su_ref = var_out.reference.splice_site_usage.slice_by_interval(win).filter_to_positive_strand()
    su_alt = var_out.alternate.splice_site_usage.slice_by_interval(win).filter_to_positive_strand()
    su_diff = su_alt.values - su_ref.values
    su_mean_diff = su_diff.mean(axis=1)
    su_mean_ref = su_ref.values.mean(axis=1)
    su_mean_alt = su_alt.values.mean(axis=1)
    su_max_i = int(np.argmax(su_mean_diff))
    su_min_i = int(np.argmin(su_mean_diff))
    usage_summary = {
        "max_gain_pos_1b": int(win.start + su_max_i + 1),
        "max_gain_delta": round(float(su_mean_diff[su_max_i]), 4),
        "max_gain_ref": round(float(su_mean_ref[su_max_i]), 4),
        "max_gain_alt": round(float(su_mean_alt[su_max_i]), 4),
        "max_loss_pos_1b": int(win.start + su_min_i + 1),
        "max_loss_delta": round(float(su_mean_diff[su_min_i]), 4),
        "max_loss_ref": round(float(su_mean_ref[su_min_i]), 4),
        "max_loss_alt": round(float(su_mean_alt[su_min_i]), 4),
    }

    # 3. Splice junctions (+ strand, +-20 kb)
    jwin = genome.Interval(variant.chromosome, max(0, pos - 20000), pos + 20000)
    j_ref = var_out.reference.splice_junctions.filter_to_strand("+").intersect_with_interval(jwin)
    j_alt = var_out.alternate.splice_junctions.filter_to_strand("+").intersect_with_interval(jwin)
    j_diff = j_alt - j_ref

    ref_map = {(int(j.start), int(j.end)): float(v.mean()) for j, v in zip(j_ref.junctions, j_ref.values)}
    alt_map = {(int(j.start), int(j.end)): float(v.mean()) for j, v in zip(j_alt.junctions, j_alt.values)}

    junc_changes = []
    for j, v in zip(j_diff.junctions, j_diff.values):
        key = (int(j.start), int(j.end))
        d = float(v.mean())
        rv = ref_map.get(key, 0.0)
        av = alt_map.get(key, 0.0)
        is_canon = any(abs(key[0] - cs) <= 2 and abs(key[1] - ce) <= 2 for cs, ce in canonical_junctions)
        if abs(d) >= 0.02 or (av >= 0.05 and rv < 0.01):
            junc_changes.append({
                "start_0b": key[0],
                "end_0b": key[1],
                "intron_len": key[1] - key[0],
                "is_canonical": is_canon,
                "ref_val": round(rv, 4),
                "alt_val": round(av, 4),
                "delta": round(d, 4),
            })
    junc_changes.sort(key=lambda x: -abs(x["delta"]))

    # Detect paired STRICTLY INTRONIC pseudoexon junctions (must NOT overlap any canonical exon!)
    gained_noncanon = [jc for jc in junc_changes if (not jc["is_canonical"]) and jc["delta"] > 0.03]
    exons_1b = [(int(ex["start_1b"]), int(ex["end_1b"])) for ex in exons]
    pseudoexon_pairs = []
    for j1 in gained_noncanon:
        for j2 in gained_noncanon:
            pe_s_1b = j1["end_0b"] + 1
            pe_e_1b = j2["start_0b"]
            pe_len = pe_e_1b - pe_s_1b + 1
            if 15 <= pe_len <= 500:
                if any(not (pe_e_1b < es or pe_s_1b > ee) for es, ee in exons_1b):
                    continue
                if (j1["end_0b"] - 150) <= pos <= (j2["start_0b"] + 150):
                    pseudoexon_pairs.append({
                        "pe_start_1b": pe_s_1b,
                        "pe_end_1b": pe_e_1b,
                        "pe_length_bp": pe_len,
                        "frameshift": (pe_len % 3 != 0),
                        "j1_up_to_pe": j1,
                        "j2_pe_to_down": j2,
                        "min_pair_delta": round(min(j1["delta"], j2["delta"]), 4),
                        "sum_pair_delta": round(j1["delta"] + j2["delta"], 4),
                    })
    pseudoexon_pairs.sort(key=lambda x: -x["min_pair_delta"])

    # Detect canonical exon skipping
    canon_donors = {int(ex["end_1b"]) for ex in exons}
    canon_acceptors = {int(ex["start_1b"]) - 1 for ex in exons}
    skip_juncs = [
        jc for jc in gained_noncanon
        if any(abs(jc["start_0b"] - d) <= 2 for d in canon_donors)
        and any(abs(jc["end_0b"] - a) <= 2 for a in canon_acceptors)
    ]
    max_skip_gain = max([jc["delta"] for jc in skip_juncs], default=0.0)

    # 4. ATM exonic RNA-seq LFC
    rna_ref = var_out.reference.rna_seq.filter_to_positive_strand()
    rna_alt = var_out.alternate.rna_seq.filter_to_positive_strand()
    iv = rna_ref.interval
    ref_sum = 0.0
    alt_sum = 0.0
    for ex in exons:
        s0 = max(iv.start, int(ex["start_1b"]) - 1)
        e0 = min(iv.end, int(ex["end_1b"]))
        if e0 > s0:
            i0 = (s0 - iv.start) // rna_ref.resolution
            i1 = max(i0 + 1, (e0 - iv.start) // rna_ref.resolution)
            ref_sum += float(rna_ref.values[i0:i1].mean(axis=1).sum())
            alt_sum += float(rna_alt.values[i0:i1].mean(axis=1).sum())
    rna_lfc = float(np.log2((alt_sum + 1e-6) / (ref_sum + 1e-6))) if ref_sum > 0 else 0.0

    max_j_gain = max([jc["delta"] for jc in gained_noncanon], default=0.0)
    lost_canon = [jc for jc in junc_changes if jc["is_canonical"] and jc["delta"] < -0.05]
    max_canon_loss = min([jc["delta"] for jc in lost_canon], default=0.0)
    top_pe_delta = pseudoexon_pairs[0]["min_pair_delta"] if pseudoexon_pairs else 0.0

    if max_skip_gain >= 0.5 and max_skip_gain >= 2.0 * top_pe_delta and max_canon_loss <= -0.5:
        mechanism = "CANONICAL_EXON_SKIPPING"
    elif pseudoexon_pairs and top_pe_delta >= 0.05:
        mechanism = "PSEUDOEXON_ACTIVATION"
    elif max_j_gain >= 0.15:
        mechanism = "CRYPTIC_SPLICE_GAIN"
    elif max_canon_loss <= -0.15:
        mechanism = "CANONICAL_LOSS_OR_SKIPPING"
    elif max_j_gain >= 0.05:
        mechanism = "WEAK_CRYPTIC_GAIN"
    else:
        mechanism = "MINIMAL_OR_UNCLEAR"

    return {
        "mechanism": mechanism,
        "rna_seq_atm_exon_lfc": round(rna_lfc, 4),
        "max_noncanon_junc_gain": round(max_j_gain, 4),
        "max_canon_junc_loss": round(max_canon_loss, 4),
        "top_pseudoexon": pseudoexon_pairs[0] if pseudoexon_pairs else None,
        "top_junction_changes": junc_changes[:8],
        "site_events": site_events,
        "usage_summary": usage_summary,
    }


def main():
    ref = json.load(open(REF_JSON))
    assert ref["coordinate_system"] == "GRCh38_1based_closed"
    exons = ref["exons"]
    canonical_junctions = {
        (int(exons[i]["end_1b"]), int(exons[i + 1]["start_1b"]) - 1)
        for i in range(len(exons) - 1)
    }

    df = pd.read_parquet(MERGED_PARQUET)
    sel = select_candidates(df)
    print(f"Selected {len(sel)} variants for AlphaGenome 2 splicing analysis (1-based closed):")
    print(sel["selection_group"].value_counts().to_string())

    # Load existing cached predictions so only newly selected variants invoke the live API
    out_json = OUT_DIR / "atm_v2_splicing_results.json"
    cached_by_var = {}
    if out_json.exists():
        for r in json.load(open(out_json)):
            cached_by_var[r["variant"]] = r

    client = None
    all_records = []
    for idx, row in sel.iterrows():
        vstr = row["variant"]
        cid = str(row["clinvar_id"])
        rec = {
            "clinvar_id": cid,
            "variant": vstr,
            "selection_group": row["selection_group"],
            "clnsig": row["clnsig"],
            "region_cat": row["region_cat"],
            "dist_to_exon": int(row["dist_to_exon"]),
            "nearest_exon": int(row["nearest_exon"]),
            "avi_phred": round(float(row["avi_phred"]), 3),
            "fi_MERGED_SPLICING": round(float(row.get("fi_MERGED_SPLICING", 0.0)), 4),
            "tissues": {},
        }

        if vstr in cached_by_var and set(cached_by_var[vstr].get("tissues", {}).keys()) == {"cerebellum", "venous_blood"}:
            rec["tissues"] = cached_by_var[vstr]["tissues"]
            status = "CACHED"
        else:
            if client is None:
                dotenv.load_dotenv(os.path.expanduser("~/.env"))
                client = dna_client.create(os.environ["ALPHAGENOME_API_KEY"], timeout=60)
            variant = genome.Variant.from_str(vstr)
            interval = variant.reference_interval.resize(dna_client.SEQUENCE_LENGTH_1MB)
            for tname, curie in CONDITIONS:
                var_out = client.predict_variant(
                    interval=interval,
                    variant=variant,
                    condition=curie,
                    requested_outputs=[
                        dna_client.OutputType.SPLICE_SITES,
                        dna_client.OutputType.SPLICE_SITE_USAGE,
                        dna_client.OutputType.SPLICE_JUNCTIONS,
                        dna_client.OutputType.RNA_SEQ,
                    ],
                )
                rec["tissues"][tname] = analyze_variant_output(var_out, variant, exons, canonical_junctions)
            status = "LIVE_API"

        cb = rec["tissues"]["cerebellum"]
        bl = rec["tissues"]["venous_blood"]
        pe_str = ""
        if cb.get("top_pseudoexon"):
            pe = cb["top_pseudoexon"]
            pe_str = f" | PE={pe['pe_start_1b']}-{pe['pe_end_1b']} ({pe['pe_length_bp']}bp)"
        print(f"  [{idx+1}/{len(sel)}] {cid:>8} {vstr:<23} ({status}) CB={cb['mechanism']} (+{cb['max_noncanon_junc_gain']} / {cb['max_canon_junc_loss']}){pe_str}", flush=True)
        all_records.append(rec)

    assert all(r["clinvar_id"] != "302233" for r in all_records), "302233 must be purged!"
    with open(out_json, "w") as f:
        json.dump(all_records, f, indent=2)

    flat = []
    for r in all_records:
        cb = r["tissues"]["cerebellum"]
        bl = r["tissues"]["venous_blood"]
        pe = cb.get("top_pseudoexon") or bl.get("top_pseudoexon")
        flat.append({
            "clinvar_id": r["clinvar_id"],
            "variant": r["variant"],
            "selection_group": r["selection_group"],
            "clnsig": r["clnsig"],
            "region_cat": r["region_cat"],
            "dist_to_exon": r["dist_to_exon"],
            "nearest_exon": r["nearest_exon"],
            "avi_phred": r["avi_phred"],
            "fi_splicing": r["fi_MERGED_SPLICING"],
            "cb_mechanism": cb["mechanism"],
            "cb_max_junc_gain": cb["max_noncanon_junc_gain"],
            "cb_canon_loss": cb["max_canon_junc_loss"],
            "cb_rna_lfc": cb["rna_seq_atm_exon_lfc"],
            "bl_mechanism": bl["mechanism"],
            "bl_max_junc_gain": bl["max_noncanon_junc_gain"],
            "bl_rna_lfc": bl["rna_seq_atm_exon_lfc"],
            "pe_coords": f"{pe['pe_start_1b']}-{pe['pe_end_1b']}" if pe else "",
            "pe_len_bp": pe["pe_length_bp"] if pe else 0,
            "pe_frameshift": pe["frameshift"] if pe else False,
            "pe_min_delta": pe["min_pair_delta"] if pe else 0.0,
        })
    fdf = pd.DataFrame(flat)
    fdf.to_csv(OUT_DIR / "atm_v2_splicing_summary.tsv", sep="\t", index=False)
    print(f"\nWrote clean {len(all_records)}-variant {out_json} and summary TSV!")


if __name__ == "__main__":
    main()
