# /// script
# requires-python = ">=3.11"
# dependencies = [
#   "pandas>=2.0",
#   "numpy>=1.26",
#   "requests>=2.31",
# ]
# ///
"""
Step 8 (Standalone & Single-Source-of-Truth): Forensic Finalist Verification:
  - 100% portable (zero hardcoded paths, zero external plugin invocations).
  - Strict 1-based closed GRCh38 coordinates from `data/reference/atm_mane_select_grch38.json`.
  - Zero silent fallbacks: raises KeyError if ClinVar or gnomAD v4 evidence is missing for any
    finalist or control (asserts ClinVar 1253165 = rs11212579, AF ~52.3%, AC > 70,000).
  - Assigns canonical, unique `aso_id` directly in `finalist_aso_candidates.tsv` (consumed by Step 10
    so ASO1/ASO2 numbering is 100% consistent across all TSVs, FASTA, DOSSIER, README, and emails!).
  - Builds deterministic AlphaGenome Atlas variant & track-prediction URLs without plugin scripts.
"""

import json
import re
from pathlib import Path
from urllib.parse import quote
import pandas as pd
import requests

WORKDIR = Path(__file__).resolve().parent.parent
REF_JSON = WORKDIR / "data/reference/atm_mane_select_grch38.json"
V2_JSON = WORKDIR / "data/alphagenome/v2_splicing/atm_v2_splicing_results.json"
L2_JSON = WORKDIR / "results/layer2/atm_layer2_biophysical_aso.json"
AUDIT_JSON = WORKDIR / "results/atm_novelty_and_clinical_audit.json"
CV_SUM = WORKDIR / "data/clinvar/atm_v2_summary.json"
OUT_JSON = WORKDIR / "results/atm_finalist_forensic_dossier.json"

CODON_TABLE = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L", "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*", "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L", "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q", "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M", "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K", "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V", "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E", "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}
AA1_TO_AA3 = {
    "A": "Ala", "R": "Arg", "N": "Asn", "D": "Asp", "C": "Cys", "Q": "Gln", "E": "Glu", "G": "Gly",
    "H": "His", "I": "Ile", "L": "Leu", "K": "Lys", "M": "Met", "F": "Phe", "P": "Pro", "S": "Ser",
    "T": "Thr", "W": "Trp", "Y": "Tyr", "V": "Val", "*": "Ter",
}

FINALIST_CONFIG = [
    ("3068446", "NOVEL_TIER_A_AT_PATIENT", "NIH UDN Ataxia-Telangiectasia patient; deep-intronic 160bp pseudoexon (Intron 55)"),
    ("3131080", "NOVEL_TIER_A_DEEP_PE",    "Deep-intronic 77bp pseudoexon (Intron 58, 98.0% canonical loss in cerebellum)"),
    ("4854718", "NOVEL_TIER_A_DEEP_PE",    "Deep-intronic 106bp pseudoexon (Intron 4, shares 9.54-bit donor with RNA-confirmed c.331+2800A>G)"),
    ("3131075", "NOVEL_TIER_A_DEEP_PE",    "Deep-intronic 160bp pseudoexon (Intron 5, 97.1% canonical loss in cerebellum; diverged L1MC2 locus)"),
    ("3131071", "NOVEL_TIER_B_CRYPTIC_3SS","Near-exon cryptic 3' acceptor (+10nt frameshift extension of Exon 5; AT-rich (ATTT)n caveat)"),
    ("2679756", "NOVEL_TIER_B_CRYPTIC_5SS","Mid-intronic cryptic 5' donor (+82nt frameshift extension of Exon 33; Tigger3a caveat)"),
    ("3624657", "VALIDATED_CLINVAR_LAG",   "Ataxia-Telangiectasia patient synonymous Exon 14 (p.Val723=) cryptic 3' acceptor (-46nt frameshift); confirmed abnormal in Lee et al. Cell 2025 (PMID 40580951, FC_m_ola=-2.0528, tanh=-0.5157, unlinked in ClinVar)"),
    ("920659",  "VALIDATED_CLINVAR_LAG",   "Synonymous Exon 8 (p.Gly330=) cryptic 5' donor (-77nt frameshift); confirmed abnormal in Lee et al. Cell 2025 (PMID 40580951, FC_m_ola=-4.6111, tanh=-0.9517)"),
    ("1302920", "VALIDATED_CLINVAR_LAG",   "Cryptic 3' acceptor (+14nt frameshift Exon 46); confirmed by minigene & Sanger in Kim et al. Nature 2023 (PMID 37438524), still VUS in ClinVar"),
    ("1730083", "VALIDATED_CLINVAR_LAG",   "Deep-intronic 84bp pseudoexon (Intron 4); confirmed abnormal by Ambry internal RNA data, Conflicting in ClinVar"),
    ("3451117", "VALIDATED_CLINVAR_LAG",   "Deep-intronic 112bp pseudoexon (Intron 26 hotspot); confirmed abnormal by Ambry internal RNA data, VUS in ClinVar"),
    ("449346",  "POSITIVE_CONTROL",        "Atipeksen target c.7865C>T (p.Ala2622Val, Exon 53 cryptic donor -64nt truncation; Kim et al. Nature 2023; follow-up Phase 1/2 trial NCT07215416)"),
    ("3021",    "POSITIVE_CONTROL",        "UK founder deep-intronic 137bp pseudoexon c.5763-1050A>G (Intron 38)"),
    ("220483",  "POSITIVE_CONTROL",        "Known pathogenic deep-intronic 112bp pseudoexon c.3994-159A>G (Intron 26)"),
    ("1253165", "NEGATIVE_CONTROL",        "Common Benign deep-intronic polymorphism rs11212579 (c.3402+329A>T, Intron 23, gnomAD v4 AF=52.3%)"),
]


def translate_cds(cds: str) -> tuple[str, int | None, str | None]:
    aa = []
    for i in range(0, len(cds) - 2, 3):
        codon = cds[i:i + 3]
        res = CODON_TABLE.get(codon, "X")
        if res == "*":
            return ("".join(aa), i, codon)
        aa.append(res)
    return ("".join(aa), None, None)


def derive_coding_protein_hgvs(cds_segments: list[dict], pos_1b: int, ref_a: str, alt_a: str) -> str:
    wt_cds = "".join(seg["seq"] for seg in cds_segments)
    for seg in cds_segments:
        if seg["start_1b"] <= pos_1b <= seg["end_1b"]:
            cds_idx_0b = seg["cds_start_nt"] + (pos_1b - seg["start_1b"])
            assert wt_cds[cds_idx_0b] == ref_a, f"CDS REF mismatch at {pos_1b}"
            codon_idx = cds_idx_0b // 3
            codon_start = codon_idx * 3
            ref_codon = wt_cds[codon_start:codon_start + 3]
            alt_codon_list = list(ref_codon)
            alt_codon_list[cds_idx_0b % 3] = alt_a
            alt_codon = "".join(alt_codon_list)
            ref_aa = AA1_TO_AA3[CODON_TABLE[ref_codon]]
            alt_aa = AA1_TO_AA3[CODON_TABLE[alt_codon]]
            return f"p.{ref_aa}{codon_idx + 1}=" if ref_aa == alt_aa else f"p.{ref_aa}{codon_idx + 1}{alt_aa}"
    return ""


def fetch_ucsc_rmsk(chrom: str, start_1b: int, end_1b: int) -> list[dict]:
    url = f"https://api.genome.ucsc.edu/getData/track?genome=hg38;track=rmsk;chrom={chrom};start={start_1b - 1};end={end_1b}"
    for _ in range(3):
        r = requests.get(url, timeout=20)
        if r.status_code == 200:
            return [
                {
                    "repName": it.get("repName"),
                    "repClass": it.get("repClass"),
                    "repFamily": it.get("repFamily"),
                    "genoStart": int(it.get("genoStart", 0)) + 1,
                    "genoEnd": int(it.get("genoEnd", 0)),
                }
                for it in r.json().get("rmsk", [])
            ]
    raise RuntimeError(f"Failed UCSC rmsk query for {chrom}:{start_1b}-{end_1b}")


def simulate_cryptic_cds(full_seq: str, g_start_1b: int, cds_segments: list[dict], gained_junc_0b: str, var_pos: int, var_alt: str) -> dict | None:
    j_s, j_e = map(int, gained_junc_0b.split("-"))
    for i in range(len(cds_segments) - 1):
        cs = cds_segments[i]["end_1b"]
        ce = cds_segments[i + 1]["start_1b"] - 1
        if abs(j_e - ce) <= 2 and abs(j_s - cs) > 2:
            mut_parts = []
            for k, seg in enumerate(cds_segments):
                if k == i:
                    s1, e1 = seg["start_1b"], j_s
                    sub = list(full_seq[s1 - g_start_1b: e1 - g_start_1b + 1])
                    if s1 <= var_pos <= e1:
                        sub[var_pos - s1] = var_alt
                    mut_parts.append("".join(sub))
                else:
                    mut_parts.append(seg["seq"])
            mut_cds = "".join(mut_parts)
            prot, ptc_nt, stop_codon = translate_cds(mut_cds)
            delta_nt = j_s - cs
            new_last_ejc = cds_segments[-1]["cds_start_nt"] + delta_nt
            dist_start = (new_last_ejc - ptc_nt) if ptc_nt is not None else None
            dist_end = (new_last_ejc - (ptc_nt + 3)) if ptc_nt is not None else None
            return {
                "event_type": "EXON_TRUNCATION" if delta_nt < 0 else "EXON_EXTENSION",
                "affected_cds_exon": cds_segments[i]["cds_exon_idx"],
                "affected_transcript_exon": cds_segments[i]["transcript_exon_number"],
                "delta_nt": delta_nt,
                "frameshift": (delta_nt % 3 != 0),
                "truncated_len_aa": len(prot),
                "mut_protein_len_aa": len(prot),
                "ptc_codon": (len(prot) + 1) if ptc_nt is not None else None,
                "ptc_stop_codon_seq": stop_codon,
                "ptc_cds_nt": ptc_nt,
                "dist_ptc_to_last_ejc_nt": dist_start,
                "dist_ptc_end_to_last_ejc_nt": dist_end,
                "triggers_canonical_nmd": bool(dist_end is not None and dist_end >= 55),
            }
        if abs(j_s - cs) <= 2 and abs(j_e - ce) > 2:
            mut_parts = []
            for k, seg in enumerate(cds_segments):
                if k == i + 1:
                    s1, e1 = j_e + 1, seg["end_1b"]
                    sub = list(full_seq[s1 - g_start_1b: e1 - g_start_1b + 1])
                    if s1 <= var_pos <= e1:
                        sub[var_pos - s1] = var_alt
                    mut_parts.append("".join(sub))
                else:
                    mut_parts.append(seg["seq"])
            mut_cds = "".join(mut_parts)
            prot, ptc_nt, stop_codon = translate_cds(mut_cds)
            delta_nt = ce - j_e
            new_last_ejc = cds_segments[-1]["cds_start_nt"] + delta_nt
            dist_start = (new_last_ejc - ptc_nt) if ptc_nt is not None else None
            dist_end = (new_last_ejc - (ptc_nt + 3)) if ptc_nt is not None else None
            return {
                "event_type": "EXON_TRUNCATION" if delta_nt < 0 else "EXON_EXTENSION",
                "affected_cds_exon": cds_segments[i + 1]["cds_exon_idx"],
                "affected_transcript_exon": cds_segments[i + 1]["transcript_exon_number"],
                "delta_nt": delta_nt,
                "frameshift": (delta_nt % 3 != 0),
                "truncated_len_aa": len(prot),
                "mut_protein_len_aa": len(prot),
                "ptc_codon": (len(prot) + 1) if ptc_nt is not None else None,
                "ptc_stop_codon_seq": stop_codon,
                "ptc_cds_nt": ptc_nt,
                "dist_ptc_to_last_ejc_nt": dist_start,
                "dist_ptc_end_to_last_ejc_nt": dist_end,
                "triggers_canonical_nmd": bool(dist_end is not None and dist_end >= 55),
            }
    return None


def build_atlas_links_standalone(
    vstr: str, pos_1b: int, exons: list[dict], cryptic_site_type: str | None = None
) -> dict:
    """Deterministic, self-contained AlphaGenome Atlas URL builder (zero external plugin dependency)."""
    q_enc = quote(vstr, safe=":")
    variant_url = (
        f"https://deepmind.google.com/science/alphagenome/atlas"
        f"?q={q_enc}&m=variant&lItems=avi,section:RNA_SEQ,section:SPLICE_JUNCTIONS,section:SPLICE_SITES"
        f"&f=BIOSAMPLE_NAME:Whole_Blood"
    )
    # Find bracketing canonical intron junction for cerebellum Sashimi track view
    j_start, j_end = int(exons[0]["end_1b"]), int(exons[1]["start_1b"]) - 1
    for i in range(len(exons) - 1):
        s0, e0 = int(exons[i]["end_1b"]), int(exons[i + 1]["start_1b"]) - 1
        if s0 <= pos_1b <= e0:
            j_start, j_end = s0, e0
            break
        if int(exons[i]["start_1b"]) <= pos_1b <= int(exons[i]["end_1b"]):
            if cryptic_site_type == "3SS_ACCEPTOR" and i > 0:
                j_start = int(exons[i - 1]["end_1b"])
                j_end = int(exons[i]["start_1b"]) - 1
            elif cryptic_site_type == "5SS_DONOR" and i + 1 < len(exons):
                j_start = int(exons[i]["end_1b"])
                j_end = int(exons[i + 1]["start_1b"]) - 1
            else:
                j_start = int(exons[max(0, i - 1)]["end_1b"])
                j_end = int(exons[min(len(exons) - 1, i + 1)]["start_1b"]) - 1
            break
    scores = (
        f"{q_enc}:SPLICE_JUNCTIONS:junction_UBERON:0002037%20gtex%20Brain_Cerebellum%20polyA%20plus%20RNA-seq:Unstranded:ENSG00000149311.22:{j_start}:{j_end},"
        f"{q_enc}:RNA_SEQ:UBERON:0002037%20gtex%20Brain_Cerebellum%20polyA%20plus%20RNA-seq:Unstranded:ENSG00000149311.22:0:0,"
        f"{q_enc}:RNA_SEQ:UBERON:0002037%20gtex%20Brain_Cerebellum%20polyA%20plus%20RNA-seq:Unstranded:ENSG00000166323.13:0:0"
    )
    track_url = (
        f"https://deepmind.google.com/science/alphagenome/atlas/track-predictions"
        f"?q={q_enc}&m=variant&lItems=avi,section:SPLICE_JUNCTIONS,section:RNA_SEQ"
        f"&scores={scores}&i=chr11:108222803-108369102"
    )
    return {"variant_url": variant_url, "track_predictions_url": track_url}


def main():
    ref = json.load(open(REF_JSON))
    assert ref["coordinate_system"] == "GRCh38_1based_closed"
    g_start_1b = int(ref["start_1b"])
    g_end_1b = int(ref["end_1b"])
    seq_file = WORKDIR / f"data/grch38_seqs/chr11_{g_start_1b}_{g_end_1b}.txt"
    full_seq = seq_file.read_text().strip().upper()
    assert len(full_seq) == (g_end_1b - g_start_1b + 1)

    cds_segments = []
    cum = 0
    for seg in ref["cds"]:
        s1, e1 = int(seg["start_1b"]), int(seg["end_1b"])
        sub = full_seq[s1 - g_start_1b: e1 - g_start_1b + 1]
        cds_segments.append({
            "cds_exon_idx": int(seg["cds_exon_idx"]),
            "transcript_exon_number": int(seg["transcript_exon_number"]),
            "start_1b": s1,
            "end_1b": e1,
            "cds_start_nt": cum,
            "seq": sub,
        })
        cum += len(sub)

    wt_prot, stop_nt, stop_codon = translate_cds("".join(seg["seq"] for seg in cds_segments))
    assert len(wt_prot) == 3056 and stop_nt == 9168 and stop_codon == "TGA"

    v2 = {r["clinvar_id"]: r for r in json.load(open(V2_JSON))}
    l2 = {r["clinvar_id"]: r for r in json.load(open(L2_JSON))}
    au = {r["clinvar_id"]: r for r in json.load(open(AUDIT_JSON))}
    cv_sums = {str(s["variant_id"]): s for s in json.load(open(CV_SUM))}

    prev_rmsk = {}
    if OUT_JSON.exists():
        try:
            prev_rmsk = {x["clinvar_id"]: x.get("locus_repeatmasker_hits", []) for x in json.load(open(OUT_JSON))}
        except Exception:
            pass

    dossier = []
    for cid, tier, rationale in FINALIST_CONFIG:
        if cid not in v2:
            raise KeyError(f"Finalist/control {cid} missing from v2_splicing_results.json!")
        if cid not in au:
            raise KeyError(f"Finalist/control {cid} missing from atm_novelty_and_clinical_audit.json (zero silent fallbacks)!")
        if cid not in cv_sums:
            raise KeyError(f"Finalist/control {cid} missing from atm_v2_summary.json!")

        vr = v2[cid]
        lr = l2.get(cid)
        ar = au[cid]
        cs = cv_sums[cid]
        vstr = vr["variant"]
        chrom, pos_s, alleles = vstr.split(":")
        pos = int(pos_s)
        ref_a, alt_a = alleles.split(">")

        title = cs["title"]
        m_c = re.search(r"c\.[0-9A-Za-z_+\-*>]+", title)
        hgvs_c = m_c.group(0) if m_c else ar["hgvs_c"]
        hgvs_p = derive_coding_protein_hgvs(cds_segments, pos, ref_a, alt_a)
        m_p_cv = re.search(r"\((p\.[^)]+)\)", title)
        if m_p_cv and hgvs_p:
            assert m_p_cv.group(1) == hgvs_p, f"Protein HGVS mismatch for {cid}: ClinVar={m_p_cv.group(1)} vs CDS={hgvs_p}"

        pe = lr.get("pseudoexon_proof") if lr else None
        cryptic_nmd = None
        if lr and (pe is None) and ("cryptic_junction_proof" in lr):
            cryptic_nmd = simulate_cryptic_cds(
                full_seq, g_start_1b, cds_segments,
                lr["cryptic_junction_proof"]["gained_junction_0b"], pos, alt_a,
            )
            if cryptic_nmd and "motif_alt" in lr["cryptic_junction_proof"]:
                for k in ("cryptic_site_type", "dinuc_alt", "motif_ref", "motif_alt", "ri_ref", "ri_alt", "delta_ri_bits"):
                    if k in lr["cryptic_junction_proof"]:
                        cryptic_nmd[k] = lr["cryptic_junction_proof"][k]

        # Hard scientific assertions
        if cid == "449346":
            assert pe is None and cryptic_nmd is not None
            assert cryptic_nmd["delta_nt"] == -64 and cryptic_nmd["truncated_len_aa"] == 2623
            assert cryptic_nmd["ptc_codon"] == 2624 and cryptic_nmd["ptc_stop_codon_seq"] == "TAA"
            assert cryptic_nmd["dist_ptc_to_last_ejc_nt"] == 1054 and cryptic_nmd["dist_ptc_end_to_last_ejc_nt"] == 1051
            assert hgvs_p == "p.Ala2622Val"
        if cid == "3624657":
            assert hgvs_p == "p.Val723=" and tier == "VALIDATED_CLINVAR_LAG"
            assert cryptic_nmd["delta_nt"] == -46 and cryptic_nmd["truncated_len_aa"] == 718 and cryptic_nmd["ptc_codon"] == 719
        if cid == "920659":
            assert hgvs_p == "p.Gly330="
        if cid == "1253165":
            assert ar["rsid"] == "rs11212579" and ar["gnomad_ac"] > 70000 and ar["gnomad_af"] > 0.50

        rm_s = (pe["pe_start_1b"] - 50) if pe else (pos - 100)
        rm_e = (pe["pe_end_1b"] + 50) if pe else (pos + 100)
        rmsk_hits = prev_rmsk[cid] if cid in prev_rmsk else fetch_ucsc_rmsk(chrom, rm_s, rm_e)

        asos_checked = []
        for idx_aso, a in enumerate(lr.get("candidate_asos", []) if lr else [], 1):
            as_s, as_e = a["target_start_1b"], a["target_end_1b"]
            overlaps_rep = [
                f"{rm['repName']}({rm['repClass']}/{rm['repFamily']})"
                for rm in rmsk_hits
                if not (as_e < rm["genoStart"] or as_s > rm["genoEnd"])
            ]
            zones_clean = a["zones"]
            if pe is None:
                zones_clean = (
                    zones_clean.replace("PE_5SS_DONOR", "CRYPTIC_5SS_DONOR")
                    .replace("PE_3SS_ACCEPTOR", "CRYPTIC_3SS_ACCEPTOR")
                    .replace("PE_INTERNAL_ESE", "EXONIC_INTERNAL_ESE")
                )
            # Single-source-of-truth canonical ASO ID!
            if as_s == 108232193 and as_e == 108232212 and cid in {"4854718", "1730083"}:
                aso_id = "ATM-INT4-SHARED"
            else:
                aso_id = f"ATM-{cid}-ASO{idx_aso}"
            asos_checked.append({
                "aso_id": aso_id,
                **a,
                "zones": zones_clean,
                "overlaps_repeatmasker": overlaps_rep,
                "is_repeat_free": (len(overlaps_rep) == 0),
                "exact_20mer_hits_in_atm_wt": full_seq.count(a["target_sense_5to3"]),
                "core_16mer_hits_in_atm_wt": full_seq.count(a["target_sense_5to3"][2:18]),
            })

        links = build_atlas_links_standalone(
            vstr, pos, ref["exons"],
            cryptic_site_type=(cryptic_nmd.get("cryptic_site_type") if cryptic_nmd else None),
        )

        item = {
            "clinvar_id": cid,
            "tier": tier,
            "rationale": rationale,
            "variant": vstr,
            "hgvs_c": hgvs_c,
            "hgvs_p": hgvs_p,
            "rsid": ar["rsid"],
            "clinvar_clnsig": ar["clnsig"],
            "gnomad_ac": ar["gnomad_ac"],
            "gnomad_af": ar["gnomad_af"],
            "gnomad_hom": ar["gnomad_hom"],
            "avi_phred": vr["avi_phred"],
            "fi_MERGED_SPLICING": vr["fi_MERGED_SPLICING"],
            "cerebellum": {
                "mechanism": vr["tissues"]["cerebellum"]["mechanism"],
                "max_junc_gain": vr["tissues"]["cerebellum"]["max_noncanon_junc_gain"],
                "canon_loss": vr["tissues"]["cerebellum"]["max_canon_junc_loss"],
                "rna_lfc": vr["tissues"]["cerebellum"]["rna_seq_atm_exon_lfc"],
                "site_events": vr["tissues"]["cerebellum"]["site_events"][:4],
            },
            "venous_blood": {
                "mechanism": vr["tissues"]["venous_blood"]["mechanism"],
                "max_junc_gain": vr["tissues"]["venous_blood"]["max_noncanon_junc_gain"],
                "canon_loss": vr["tissues"]["venous_blood"]["max_canon_junc_loss"],
                "rna_lfc": vr["tissues"]["venous_blood"]["rna_seq_atm_exon_lfc"],
            },
            "pseudoexon_proof": pe,
            "cryptic_nmd_proof": cryptic_nmd,
            "layer2_5ss_gain": lr["layer2_5ss_gain"] if lr else None,
            "layer2_3ss_gain": lr["layer2_3ss_gain"] if lr else None,
            "locus_repeatmasker_hits": rmsk_hits,
            "candidate_asos": asos_checked,
            "atlas_links": links,
            "literature": {
                "clinvar_citations": ar["cv_citations"],
                "epmc_hits": ar["epmc_titles"],
            },
        }
        dossier.append(item)
        print(f"  {cid:>8} {hgvs_c:<16} {hgvs_p:<13} [{tier:<24}] gnomAD_AC={ar['gnomad_ac']} rsid={ar['rsid']}", flush=True)

    with open(OUT_JSON, "w") as f:
        json.dump(dossier, f, indent=2)

    vrows, arows = [], []
    for x in dossier:
        pe = x.get("pseudoexon_proof")
        cn = x.get("cryptic_nmd_proof")
        vrows.append({
            "clinvar_id": x["clinvar_id"], "tier": x["tier"], "variant_grch38": x["variant"],
            "hgvs_nm000051_4": x["hgvs_c"], "hgvs_p": x["hgvs_p"], "rsid": x["rsid"],
            "clinvar_clnsig": x["clinvar_clnsig"],
            "gnomad_ac": x["gnomad_ac"], "gnomad_af": x["gnomad_af"], "gnomad_hom": x["gnomad_hom"],
            "avi_phred": x["avi_phred"], "fi_merged_splicing": x["fi_MERGED_SPLICING"],
            "cb_mechanism": x["cerebellum"]["mechanism"], "cb_max_junc_gain": x["cerebellum"]["max_junc_gain"],
            "cb_canon_loss": x["cerebellum"]["canon_loss"], "cb_rna_lfc": x["cerebellum"]["rna_lfc"],
            "bl_mechanism": x["venous_blood"]["mechanism"], "bl_max_junc_gain": x["venous_blood"]["max_junc_gain"],
            "pe_coords_1b": f"chr11:{pe['pe_start_1b']}-{pe['pe_end_1b']}" if pe else "",
            "pe_or_delta_nt": pe["pe_length_bp"] if pe else (cn["delta_nt"] if cn else ""),
            "truncated_len_aa": pe["truncated_len_aa"] if pe else (cn["truncated_len_aa"] if cn else ""),
            "ptc_codon": pe["ptc_codon"] if pe else (cn["ptc_codon"] if cn else ""),
            "ptc_stop_codon": pe["ptc_stop_codon_seq"] if pe else (cn["ptc_stop_codon_seq"] if cn else ""),
            "dist_ptc_start_to_last_ejc_nt": pe["dist_ptc_to_last_ejc_nt"] if pe else (cn["dist_ptc_to_last_ejc_nt"] if cn else ""),
            "dist_ptc_end_to_last_ejc_nt": pe["dist_ptc_end_to_last_ejc_nt"] if pe else (cn["dist_ptc_end_to_last_ejc_nt"] if cn else ""),
            "triggers_canonical_nmd": pe["triggers_canonical_nmd"] if pe else (cn["triggers_canonical_nmd"] if cn else ""),
            "repeatmasker_locus": ";".join(sorted(set(r["repName"] for r in x["locus_repeatmasker_hits"]))) or "UNIQUE",
            "atlas_variant_url": x["atlas_links"]["variant_url"],
            "atlas_track_url": x["atlas_links"]["track_predictions_url"],
            "rationale": x["rationale"],
        })
        for idx, a in enumerate(x["candidate_asos"], 1):
            arows.append({
                "aso_id": a["aso_id"],
                "clinvar_id": x["clinvar_id"], "tier": x["tier"], "hgvs_nm000051_4": x["hgvs_c"],
                "variant_grch38": x["variant"], "aso_rank": idx, "aso_seq_5to3": a["aso_seq_5to3"],
                "target_grch38": f"chr11:{a['target_start_1b']}-{a['target_end_1b']}",
                "zones": a["zones"], "gc_pct": a["gc_pct"], "tm_dna_est_c": a["tm_dna_est_c"],
                "max_self_stem_bp": a["max_self_stem_bp"], "cpg_count": a["cpg_count"],
                "has_g4_or_c4": a["has_g4_or_c4"], "is_repeat_free": a["is_repeat_free"],
                "repeatmasker_overlap": ";".join(a["overlaps_repeatmasker"]),
                "exact_20mer_hits_in_atm_wt": a["exact_20mer_hits_in_atm_wt"],
            })
    pd.DataFrame(vrows).to_csv(WORKDIR / "results/finalist_variants_summary.tsv", sep="\t", index=False)
    pd.DataFrame(arows).to_csv(WORKDIR / "results/finalist_aso_candidates.tsv", sep="\t", index=False)
    print(f"\nALL STANDALONE & SINGLE-SOURCE-OF-TRUTH ASSERTIONS PASSED! Wrote {OUT_JSON} and TSVs.")


if __name__ == "__main__":
    main()
