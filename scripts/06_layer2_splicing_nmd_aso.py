# /// script
# requires-python = ">=3.11"
# dependencies = [
#   "pandas>=2.0",
#   "pyarrow>=14.0",
#   "numpy>=1.26",
#   "requests>=2.31",
# ]
# ///
"""
Step 6 (Layer 2 Open Biophysical Verification, Reading-Frame/NMD Proof & Candidate ASO Design):
100% open, MIT-licensed, deterministic validation independent of AlphaGenome:
  - Uses strictly 1-based closed GRCh38 coordinates (`data/reference/atm_mane_select_grch38.json`).
  - Assembles WT ATM MANE Select (ENST00000675843.1 / NM_000051.4) full CDS from UCSC GRCh38 DNA
    and asserts exact 3,056 aa translation (UniProt Q13315, 9,168 nt + TGA = 9,171 nt).
  - Computes open 5'ss (9-mer) and 3'ss (23-mer) Information Content (Ri, bits) STRICTLY requiring
    canonical dinucleotides (GT/GC for 5'ss; AG for 3'ss) on the ALT allele (eliminating spurious
    non-GT/non-AG frames).
  - Splices exact pseudoexons or cryptic junctions into WT ATM CDS, translating base-by-base for
    truncated_len_aa, HGVS ptc_codon (N+1), stop triplet, and EJC start/end distances (NMD rule).
  - Designs top 3 20-nt steric-blocking ASOs avoiding canonical ATM splice sites (+-5 bp).
  - Writes pure Layer 2 open outputs (zero AlphaGenome Layer 1 fields embedded) to
    `results/layer2/atm_layer2_biophysical_aso.json`.
"""

import json
import math
import time
from pathlib import Path
import requests

WORKDIR = Path(__file__).resolve().parent.parent
REF_JSON = WORKDIR / "data/reference/atm_mane_select_grch38.json"
V2_JSON = WORKDIR / "data/alphagenome/v2_splicing/atm_v2_splicing_results.json"
CACHE_DIR = WORKDIR / "data/grch38_seqs"
OUT_DIR = WORKDIR / "results/layer2"
CACHE_DIR.mkdir(parents=True, exist_ok=True)
OUT_DIR.mkdir(parents=True, exist_ok=True)

COMP = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")

CODON_TABLE = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}

PWM_5SS = [
    {"A": 0.34, "C": 0.36, "G": 0.18, "T": 0.12},
    {"A": 0.60, "C": 0.11, "G": 0.12, "T": 0.17},
    {"A": 0.09, "C": 0.03, "G": 0.80, "T": 0.08},
    {"A": 0.002, "C": 0.002, "G": 0.994, "T": 0.002},
    {"A": 0.002, "C": 0.006, "G": 0.002, "T": 0.990},
    {"A": 0.58, "C": 0.03, "G": 0.35, "T": 0.04},
    {"A": 0.71, "C": 0.08, "G": 0.12, "T": 0.09},
    {"A": 0.08, "C": 0.05, "G": 0.81, "T": 0.06},
    {"A": 0.16, "C": 0.15, "G": 0.19, "T": 0.50},
]

PWM_3SS = [
    {"A": 0.15, "C": 0.31, "G": 0.14, "T": 0.40},
    {"A": 0.14, "C": 0.31, "G": 0.13, "T": 0.42},
    {"A": 0.13, "C": 0.32, "G": 0.12, "T": 0.43},
    {"A": 0.12, "C": 0.33, "G": 0.12, "T": 0.43},
    {"A": 0.12, "C": 0.33, "G": 0.11, "T": 0.44},
    {"A": 0.11, "C": 0.34, "G": 0.10, "T": 0.45},
    {"A": 0.10, "C": 0.35, "G": 0.09, "T": 0.46},
    {"A": 0.10, "C": 0.35, "G": 0.09, "T": 0.46},
    {"A": 0.09, "C": 0.36, "G": 0.08, "T": 0.47},
    {"A": 0.09, "C": 0.36, "G": 0.08, "T": 0.47},
    {"A": 0.08, "C": 0.37, "G": 0.07, "T": 0.48},
    {"A": 0.08, "C": 0.37, "G": 0.07, "T": 0.48},
    {"A": 0.08, "C": 0.38, "G": 0.07, "T": 0.47},
    {"A": 0.08, "C": 0.39, "G": 0.07, "T": 0.46},
    {"A": 0.08, "C": 0.39, "G": 0.07, "T": 0.46},
    {"A": 0.09, "C": 0.37, "G": 0.08, "T": 0.46},
    {"A": 0.25, "C": 0.28, "G": 0.22, "T": 0.25},
    {"A": 0.04, "C": 0.65, "G": 0.01, "T": 0.30},
    {"A": 0.994, "C": 0.002, "G": 0.002, "T": 0.002},
    {"A": 0.002, "C": 0.002, "G": 0.994, "T": 0.002},
    {"A": 0.24, "C": 0.14, "G": 0.50, "T": 0.12},
    {"A": 0.28, "C": 0.22, "G": 0.24, "T": 0.26},
    {"A": 0.25, "C": 0.25, "G": 0.25, "T": 0.25},
]

ESE_MOTIFS = {
    "GAAGAA", "AAGAAG", "AGAAGA", "GAAGAC", "AAGGAA", "GGAGGA", "CAGAAG",
    "TGGAAG", "GGAAGA", "AAGATG", "CTGCTG", "CGGAAG", "TGGAGG", "AGGAGG",
    "GAAGAT", "GAGAAG", "CAGCTG", "ACGACG", "GATGAA", "GAAGAG",
}


def revcomp(seq: str) -> str:
    return seq.translate(COMP)[::-1]


def fetch_grch38_seq(chrom: str, start_1b: int, end_1b: int) -> str:
    """Fetch exact 1-based closed GRCh38 DNA via UCSC Genome Browser REST API (disk-cached)."""
    cache_file = CACHE_DIR / f"{chrom}_{start_1b}_{end_1b}.txt"
    if cache_file.exists():
        seq = cache_file.read_text().strip().upper()
        assert len(seq) == (end_1b - start_1b + 1)
        return seq
    url = f"https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom={chrom};start={start_1b - 1};end={end_1b}"
    for attempt in range(4):
        r = requests.get(url, timeout=30)
        if r.status_code == 200:
            seq = r.json()["dna"].upper()
            assert len(seq) == (end_1b - start_1b + 1)
            cache_file.write_text(seq)
            time.sleep(0.15)
            return seq
        time.sleep(1.0 * (attempt + 1))
    raise RuntimeError(f"Failed to fetch UCSC GRCh38 sequence for {chrom}:{start_1b}-{end_1b}")


def score_5ss_ri(seq9: str) -> float:
    seq9 = seq9.upper()
    if len(seq9) != 9 or any(b not in "ACGT" for b in seq9):
        return float("nan")
    return round(sum(math.log2(PWM_5SS[i][b] / 0.25) for i, b in enumerate(seq9)), 2)


def score_3ss_ri(seq23: str) -> float:
    seq23 = seq23.upper()
    if len(seq23) != 23 or any(b not in "ACGT" for b in seq23):
        return float("nan")
    return round(sum(math.log2(PWM_3SS[i][b] / 0.25) for i, b in enumerate(seq23)), 2)


def translate_cds(cds: str) -> tuple[str, int | None, str | None]:
    aa = []
    for i in range(0, len(cds) - 2, 3):
        codon = cds[i:i + 3]
        res = CODON_TABLE.get(codon, "X")
        if res == "*":
            return ("".join(aa), i, codon)
        aa.append(res)
    return ("".join(aa), None, None)


def assemble_wt_atm_cds(ref: dict) -> tuple[str, int, list[dict]]:
    chrom = ref["chromosome"]
    g_start_1b = int(ref["start_1b"])
    g_end_1b = int(ref["end_1b"])
    full_seq = fetch_grch38_seq(chrom, g_start_1b, g_end_1b)

    cds_segments = []
    cds_parts = []
    cum_nt = 0
    for seg in ref["cds"]:
        s1, e1 = int(seg["start_1b"]), int(seg["end_1b"])
        sub = full_seq[s1 - g_start_1b: e1 - g_start_1b + 1]
        cds_segments.append({
            "cds_exon_idx": int(seg["cds_exon_idx"]),
            "transcript_exon_number": int(seg["transcript_exon_number"]),
            "start_1b": s1,
            "end_1b": e1,
            "width": len(sub),
            "cds_start_nt": cum_nt,
            "cds_end_nt": cum_nt + len(sub),
            "seq": sub,
        })
        cds_parts.append(sub)
        cum_nt += len(sub)

    wt_cds = "".join(cds_parts)
    wt_prot, stop_nt, stop_codon = translate_cds(wt_cds)
    print(f"Assembled WT ATM CDS: {len(wt_cds)} nt ({len(wt_prot)} aa + {stop_codon} at nt {stop_nt})")
    assert wt_cds.startswith("ATG")
    assert len(wt_prot) == 3056 and stop_nt == 9168 and stop_codon == "TGA"
    return full_seq, g_start_1b, cds_segments


def max_self_comp_stem(seq: str) -> int:
    rc = revcomp(seq)
    n = len(seq)
    best = 0
    for shift in range(-n + 1, n):
        run = 0
        for i in range(n):
            j = i + shift
            if 0 <= j < n and seq[i] == rc[j]:
                run += 1
                if run > best:
                    best = run
            else:
                run = 0
    return best


def approx_tm_dna_rna(seq: str) -> float:
    s = seq.upper()
    gc = (s.count("G") + s.count("C")) / len(s)
    return round(81.5 + 16.6 * math.log10(0.05) + 41.0 * gc - 675.0 / len(s), 1)


def design_candidate_asos(
    target_premrna_seq: str,
    target_start_1b: int,
    variant_pos_1b: int,
    pe_start_1b: int | None,
    pe_end_1b: int | None,
    canonical_exons: list[dict],
    aso_len: int = 20,
) -> list[dict]:
    candidates = []
    n = len(target_premrna_seq)
    for i in range(0, n - aso_len + 1):
        g_start = target_start_1b + i
        g_end = g_start + aso_len - 1
        sense = target_premrna_seq[i:i + aso_len].upper()
        if any(b not in "ACGT" for b in sense):
            continue

        # Exclude any overlap within +-5 bp of canonical ATM exon splice boundaries
        hits_canon_ss = any(
            (g_start <= ex["start_1b"] + 5 and g_end >= ex["start_1b"] - 5)
            or (g_start <= ex["end_1b"] + 5 and g_end >= ex["end_1b"] - 5)
            for ex in canonical_exons
        )
        if hits_canon_ss:
            continue

        aso = revcomp(sense)
        gc_pct = round(100.0 * (aso.count("G") + aso.count("C")) / aso_len, 1)
        has_g4 = ("GGGG" in aso) or ("CCCC" in aso)
        cpg_count = aso.count("CG")
        stem = max_self_comp_stem(aso)
        tm = approx_tm_dna_rna(aso)
        ese_hits = sum(1 for k in range(aso_len - 5) if sense[k:k + 6] in ESE_MOTIFS)

        zones = []
        if pe_start_1b is not None and g_start <= pe_start_1b <= g_end:
            zones.append("PE_3SS_ACCEPTOR")
        if pe_end_1b is not None and g_start <= pe_end_1b <= g_end:
            zones.append("PE_5SS_DONOR")
        if pe_start_1b is not None and pe_end_1b is not None and (pe_start_1b < g_start and g_end < pe_end_1b):
            zones.append("PE_INTERNAL_ESE")
        if g_start <= variant_pos_1b <= g_end:
            zones.append("MUTATION_SITE")
        if not zones:
            continue

        score = 100.0
        if not (40.0 <= gc_pct <= 60.0):
            score -= abs(gc_pct - 50.0) * 1.5
        if has_g4:
            score -= 35.0
        score -= cpg_count * 8.0
        if stem >= 6:
            score -= (stem - 4) * 10.0
        elif stem == 5:
            score -= 4.0
        score += ese_hits * 5.0
        if "PE_5SS_DONOR" in zones or "PE_3SS_ACCEPTOR" in zones:
            score += 8.0
        if "MUTATION_SITE" in zones:
            score += 6.0

        candidates.append({
            "target_start_1b": g_start,
            "target_end_1b": g_end,
            "zones": "+".join(zones),
            "target_sense_5to3": sense,
            "aso_seq_5to3": aso,
            "length_nt": aso_len,
            "gc_pct": gc_pct,
            "tm_dna_est_c": tm,
            "has_g4_or_c4": has_g4,
            "cpg_count": cpg_count,
            "max_self_stem_bp": stem,
            "ese_motifs_masked": ese_hits,
            "quality_score": round(score, 1),
        })

    candidates.sort(key=lambda x: -x["quality_score"])
    selected = []
    for c in candidates:
        if all(abs(c["target_start_1b"] - s["target_start_1b"]) >= 12 for s in selected):
            selected.append(c)
        if len(selected) >= 3:
            break
    return selected


def scan_canonical_5ss_gain(ref_win: str, alt_win: str, local_start: int, v_idx: int) -> dict | None:
    """Scan overlapping 9-mers STRICTLY requiring canonical GT or GC donor dinucleotide on ALT."""
    best = None
    for off in range(-5, 4):
        s_i = v_idx + off - 3
        if 0 <= s_i and s_i + 9 <= len(ref_win):
            r9 = ref_win[s_i:s_i + 9]
            a9 = alt_win[s_i:s_i + 9]
            if a9[3:5] not in {"GT", "GC"}:
                continue
            sr, sa = score_5ss_ri(r9), score_5ss_ri(a9)
            d = round(sa - sr, 2)
            # Rank by positive gain (tie-break by stronger ALT Ri)
            cand = (d, sa, local_start + s_i + 2, r9, a9, sr)
            if best is None or (cand[0], cand[1]) > (best[0], best[1]):
                best = cand
    if best is None:
        return None
    d, sa, donor_exon_end_1b, r9, a9, sr = best
    return {
        "delta_ri_bits": d,
        "donor_exon_end_1b": donor_exon_end_1b,
        "donor_dinuc_alt": a9[3:5],
        "ref_9mer": f"{r9[:3]}|{r9[3:]}",
        "alt_9mer": f"{a9[:3]}|{a9[3:]}",
        "ref_ri": sr,
        "alt_ri": sa,
    }


def scan_canonical_3ss_gain(ref_win: str, alt_win: str, local_start: int, v_idx: int) -> dict | None:
    """Scan overlapping 23-mers STRICTLY requiring canonical AG acceptor dinucleotide on ALT."""
    best = None
    for off in range(-2, 21):
        s_i = v_idx - off
        if 0 <= s_i and s_i + 23 <= len(ref_win):
            r23 = ref_win[s_i:s_i + 23]
            a23 = alt_win[s_i:s_i + 23]
            if a23[18:20] != "AG":
                continue
            sr, sa = score_3ss_ri(r23), score_3ss_ri(a23)
            d = round(sa - sr, 2)
            cand = (d, sa, local_start + s_i + 20, r23, a23, sr)
            if best is None or (cand[0], cand[1]) > (best[0], best[1]):
                best = cand
    if best is None:
        return None
    d, sa, acc_exon_start_1b, r23, a23, sr = best
    return {
        "delta_ri_bits": d,
        "acceptor_exon_start_1b": acc_exon_start_1b,
        "acceptor_dinuc_alt": a23[18:20],
        "ref_23mer": r23,
        "alt_23mer": a23,
        "ref_ri": sr,
        "alt_ri": sa,
    }


def main():
    ref = json.load(open(REF_JSON))
    assert ref["coordinate_system"] == "GRCh38_1based_closed"
    full_seq, g_start_1b, cds_segments = assemble_wt_atm_cds(ref)
    exons = ref["exons"]
    last_ejc_wt_nt = cds_segments[-1]["cds_start_nt"]
    print(f"WT ATM last exon-exon junction at CDS nt {last_ejc_wt_nt} (total CDS with stop = {cds_segments[-1]['cds_end_nt']} nt)")

    v2_records = json.load(open(V2_JSON))
    results = []

    for rec in v2_records:
        cb = rec["tissues"]["cerebellum"]
        bl = rec["tissues"]["venous_blood"]
        if cb["mechanism"] not in {"PSEUDOEXON_ACTIVATION", "CRYPTIC_SPLICE_GAIN"} and rec["selection_group"] != "POS_CONTROL":
            continue

        chrom, pos_s, alleles = rec["variant"].split(":")
        pos = int(pos_s)
        ref_a, alt_a = alleles.split(">")

        grch_base = full_seq[pos - g_start_1b]
        assert grch_base == ref_a, f"REF MISMATCH for {rec['variant']}: GRCh38={grch_base}"

        pe = cb.get("top_pseudoexon") or bl.get("top_pseudoexon")
        if pe is not None:
            pe_s_chk, pe_e_chk = int(pe["pe_start_1b"]), int(pe["pe_end_1b"])
            if any(not (pe_e_chk < ex["start_1b"] or pe_s_chk > ex["end_1b"]) for ex in exons):
                pe = None

        # Pure MIT Layer 2 record (ZERO AlphaGenome Layer 1 scores or mechanism labels!)
        entry = {
            "clinvar_id": rec["clinvar_id"],
            "variant": rec["variant"],
            "ref_verified_grch38": True,
        }

        local_start = pos - 30
        local_end = pos + 30
        ref_win = full_seq[local_start - g_start_1b: local_end - g_start_1b + 1]
        v_idx = pos - local_start
        alt_win = ref_win[:v_idx] + alt_a + ref_win[v_idx + 1:]

        entry["layer2_5ss_gain"] = scan_canonical_5ss_gain(ref_win, alt_win, local_start, v_idx)
        entry["layer2_3ss_gain"] = scan_canonical_3ss_gain(ref_win, alt_win, local_start, v_idx)

        if pe is not None:
            pe_s = int(pe["pe_start_1b"])
            pe_e = int(pe["pe_end_1b"])
            pe_len = pe_e - pe_s + 1

            reg_s = min(pe_s - 40, pos - 30)
            reg_e = max(pe_e + 40, pos + 30)
            reg_ref = full_seq[reg_s - g_start_1b: reg_e - g_start_1b + 1]
            reg_alt = reg_ref[:pos - reg_s] + alt_a + reg_ref[pos - reg_s + 1:]

            pe_seq_alt = reg_alt[pe_s - reg_s: pe_e - reg_s + 1]
            acc_ref = reg_ref[pe_s - 20 - reg_s: pe_s + 3 - reg_s]
            acc_alt = reg_alt[pe_s - 20 - reg_s: pe_s + 3 - reg_s]
            don_ref = reg_ref[pe_e - 2 - reg_s: pe_e + 7 - reg_s]
            don_alt = reg_alt[pe_e - 2 - reg_s: pe_e + 7 - reg_s]

            mut_cds_parts = []
            inserted = False
            insert_after_cds_exon = None
            for seg in cds_segments:
                if (not inserted) and seg["start_1b"] > pe_e:
                    mut_cds_parts.append(pe_seq_alt)
                    inserted = True
                    insert_after_cds_exon = seg["cds_exon_idx"] - 1
                mut_cds_parts.append(seg["seq"])
            mut_cds = "".join(mut_cds_parts)
            mut_prot, ptc_nt, stop_codon = translate_cds(mut_cds)
            new_last_ejc_nt = last_ejc_wt_nt + (pe_len if inserted else 0)
            dist_start = (new_last_ejc_nt - ptc_nt) if ptc_nt is not None else None
            dist_end = (new_last_ejc_nt - (ptc_nt + 3)) if ptc_nt is not None else None
            triggers_nmd = bool(dist_end is not None and dist_end >= 55)

            entry["pseudoexon_proof"] = {
                "pe_start_1b": pe_s,
                "pe_end_1b": pe_e,
                "pe_length_bp": pe_len,
                "inserted_after_cds_exon": insert_after_cds_exon,
                "pe_3ss_dinuc_alt": acc_alt[18:20],
                "pe_5ss_dinuc_alt": don_alt[3:5],
                "pe_3ss_23mer_ref": acc_ref,
                "pe_3ss_23mer_alt": acc_alt,
                "pe_5ss_9mer_ref": f"{don_ref[:3]}|{don_ref[3:]}",
                "pe_5ss_9mer_alt": f"{don_alt[:3]}|{don_alt[3:]}",
                "pe_3ss_ri_ref": score_3ss_ri(acc_ref),
                "pe_3ss_ri_alt": score_3ss_ri(acc_alt),
                "pe_5ss_ri_ref": score_5ss_ri(don_ref),
                "pe_5ss_ri_alt": score_5ss_ri(don_alt),
                "frameshift": (pe_len % 3 != 0),
                "truncated_len_aa": len(mut_prot),
                "mut_protein_len_aa": len(mut_prot),
                "ptc_codon": (len(mut_prot) + 1) if ptc_nt is not None else None,
                "ptc_stop_codon_seq": stop_codon,
                "ptc_cds_nt": ptc_nt,
                "dist_ptc_to_last_ejc_nt": dist_start,
                "dist_ptc_end_to_last_ejc_nt": dist_end,
                "triggers_canonical_nmd": triggers_nmd,
                "pe_seq_alt": pe_seq_alt,
            }
            entry["candidate_asos"] = design_candidate_asos(
                target_premrna_seq=reg_alt,
                target_start_1b=reg_s,
                variant_pos_1b=pos,
                pe_start_1b=pe_s,
                pe_end_1b=pe_e,
                canonical_exons=exons,
            )
        else:
            reg_s = pos - 30
            reg_e = pos + 30
            reg_ref = full_seq[reg_s - g_start_1b: reg_e - g_start_1b + 1]
            reg_alt = reg_ref[:pos - reg_s] + alt_a + reg_ref[pos - reg_s + 1:]

            top_gained = [jc for jc in cb["top_junction_changes"] if (not jc["is_canonical"]) and jc["delta"] > 0.1]
            if top_gained:
                jc = top_gained[0]
                j_s, j_e = int(jc["start_0b"]), int(jc["end_0b"])
                delta_ex_nt = None
                cryptic_site_info = {}
                for i in range(len(exons) - 1):
                    cs, ce = int(exons[i]["end_1b"]), int(exons[i + 1]["start_1b"]) - 1
                    if abs(j_e - ce) <= 2 and abs(j_s - cs) > 2:
                        delta_ex_nt = j_s - cs
                        # Score exact cryptic 5'ss donor at exon end = j_s (1-based)
                        d_s = j_s - 2
                        d_e = j_s + 6
                        r9 = full_seq[d_s - g_start_1b: d_e - g_start_1b + 1]
                        a9_l = list(r9)
                        if d_s <= pos <= d_e:
                            a9_l[pos - d_s] = alt_a
                        a9 = "".join(a9_l)
                        cryptic_site_info = {
                            "cryptic_site_type": "5SS_DONOR",
                            "cryptic_exon_end_1b": j_s,
                            "dinuc_alt": a9[3:5],
                            "motif_ref": f"{r9[:3]}|{r9[3:]}",
                            "motif_alt": f"{a9[:3]}|{a9[3:]}",
                            "ri_ref": score_5ss_ri(r9),
                            "ri_alt": score_5ss_ri(a9),
                            "delta_ri_bits": round(score_5ss_ri(a9) - score_5ss_ri(r9), 2),
                        }
                        break
                    if abs(j_s - cs) <= 2 and abs(j_e - ce) > 2:
                        delta_ex_nt = ce - j_e
                        # Score exact cryptic 3'ss acceptor at exon start = j_e + 1 (1-based)
                        acc_1b = j_e + 1
                        a_s = acc_1b - 20
                        a_e = acc_1b + 2
                        r23 = full_seq[a_s - g_start_1b: a_e - g_start_1b + 1]
                        a23_l = list(r23)
                        if a_s <= pos <= a_e:
                            a23_l[pos - a_s] = alt_a
                        a23 = "".join(a23_l)
                        cryptic_site_info = {
                            "cryptic_site_type": "3SS_ACCEPTOR",
                            "cryptic_exon_start_1b": acc_1b,
                            "dinuc_alt": a23[18:20],
                            "motif_ref": r23,
                            "motif_alt": a23,
                            "ri_ref": score_3ss_ri(r23),
                            "ri_alt": score_3ss_ri(a23),
                            "delta_ri_bits": round(score_3ss_ri(a23) - score_3ss_ri(r23), 2),
                        }
                        break
                entry["cryptic_junction_proof"] = {
                    "gained_junction_0b": f"{j_s}-{j_e}",
                    "exon_size_change_nt": delta_ex_nt,
                    "frameshift": (delta_ex_nt % 3 != 0) if delta_ex_nt is not None else None,
                    **cryptic_site_info,
                }
            entry["candidate_asos"] = design_candidate_asos(
                target_premrna_seq=reg_alt,
                target_start_1b=reg_s,
                variant_pos_1b=pos,
                pe_start_1b=None,
                pe_end_1b=None,
                canonical_exons=exons,
            )

        results.append(entry)

    # Hard assertions on canonical GT/AG motif integrity (MODERADO-4) and zero Layer 1 leak (MODERADO-3)
    by_id = {r["clinvar_id"]: r for r in results}
    assert by_id["3068446"]["layer2_5ss_gain"]["alt_9mer"] == "CAG|GTATTT"
    assert by_id["2679756"]["layer2_5ss_gain"]["alt_9mer"] == "ACT|GTAAGT"
    assert by_id["2679756"]["cryptic_junction_proof"]["motif_alt"] == "ACT|GTAAGT"
    for r in results:
        for forbidden_k in ("avi_phred", "cb_mechanism", "bl_mechanism", "cb_max_junc_gain", "cb_canon_loss", "cb_rna_lfc"):
            assert forbidden_k not in r, f"Layer 1 field {forbidden_k} leaked into pure MIT Layer 2 JSON!"
        if r["layer2_5ss_gain"]:
            assert r["layer2_5ss_gain"]["donor_dinuc_alt"] in {"GT", "GC"}
        if r["layer2_3ss_gain"]:
            assert r["layer2_3ss_gain"]["acceptor_dinuc_alt"] == "AG"

    with open(OUT_DIR / "atm_layer2_biophysical_aso.json", "w") as f:
        json.dump(results, f, indent=2)
    print(f"Pure MIT Layer 2 verification completed for {len(results)} variants — ALL MOTIF & PURITY ASSERTIONS PASSED!")


if __name__ == "__main__":
    main()
