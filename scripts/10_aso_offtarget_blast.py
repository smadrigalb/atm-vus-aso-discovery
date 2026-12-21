# /// script
# requires-python = ">=3.11"
# dependencies = [
#   "requests>=2.31",
#   "pandas>=2.0",
# ]
# ///
"""
Step 10 (Audited, Standalone & Mathematically Exact):
Genome-Wide (GRCh38/hg38 Primary Chromosomes via GGGenome) & Transcriptome-Wide
(Human RefSeq RNA via NCBI BLAST `blastn-short`) Off-Target Specificity Audit.

Key integrity guarantees:
  1. Single source of truth: pulls canonical `aso_id`, `aso_seq_5to3`, and `target_grch38`
     directly from `results/finalist_aso_candidates.tsv` (zero ID inversion between tables)
     and writes all 13 flagship targets to `results/offtarget_blast/flagship_aso_targets.fasta`.
  2. Exact suffix-array search via GGGenome (`hg38/1`, database: "Human genome, GRCh38/hg38
     (Dec, 2013)", filtered strictly to primary chromosomes chr1-22,X,Y,M — sequence-identical
     to GRCh38.p14 Primary Assembly; zero T2T-CHM13v2.0 double counting; 100% mathematical
     recall for all edit <= 1 hits: 0-mm exact, 1-mm substitution, and 1-nt ins/del bulges).
  3. Transcript-aware Ensembl GRCh38 REST annotation (`feature=gene;feature=transcript;feature=exon`),
     linking each exon to its parent transcript biotype, canonical/MANE flag, and exact overlap bp
     (distinguishing canonical protein_coding exons from non-canonical exon-intron boundaries such
     as TESPA1 [4/19 bp] and `retained_intron` transcripts such as FASTKD2 ENST00000487777).
  4. Exact base-by-base edit-distance parsing of NCBI BLAST `blastn-short` (`word_size=7`,
     heuristic top 200 hits/query) on human `refseq_rna`: computes exact alignment edits
     character-by-character against `Hsp_qseq` vs `Hsp_hseq`, AND performs lossless
     semi-global Levenshtein rescue `(min_edits, min_gaps)` over NCBI `efetch` flanking
     transcript windows for EVERY soft-clipped `Plus/Plus` non-ATM HSP where
     `q_span >= 13` and `(internal_mm + gaps + clipped_sides) <= 2` (recovering terminal
     indels that `blastn-short` clips due to gap penalties, e.g., `CXXC5 XM_047417302.1`
     1-nt bulge on `ATM-3131075-ASO2`, plus `edit = 2` hits such as `FAR2`, `BMP2K`,
     `PEA15`, `CECR7`, `MRRF`, `CHRM3`). Zero cross-contamination / artificial injection
     of genomic hits into RefSeq RNA columns.
"""

import json
import re
import sys
import time
import xml.etree.ElementTree as ET
from pathlib import Path
import pandas as pd
import requests

WORKDIR = Path(__file__).resolve().parent.parent
ASO_TSV = WORKDIR / "results/finalist_aso_candidates.tsv"
OUT_DIR = WORKDIR / "results/offtarget_blast"
OUT_DIR.mkdir(parents=True, exist_ok=True)

COMP = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")
PRIMARY_CHROMS = {f"chr{i}" for i in range(1, 23)} | {"chrX", "chrY", "chrM"}

# Exact 13 flagship ASOs selected by (clinvar_id, aso_seq_5to3) — canonical `aso_id` is pulled from finalist_aso_candidates.tsv!
FLAGSHIP_SELECTORS = [
    ("3068446", "TACCTGAGTAAAACAGCACT"),
    ("3068446", "GCATACTGCAAATACCTGAG"),
    ("3068446", "CAACTTGCACTATTCAAGGA"),
    ("3624657", "AAGGACACCTACCAAAAGAC"),
    ("3131080", "GGAGGGAGTTGTCTTTAGCT"),
    ("3131080", "CTGGGAACTCTTTCAAAACA"),
    ("4854718", "CTTACATGACCAGCATTGAT"),  # ATM-INT4-SHARED (shared with 1730083)
    ("4854718", "ACTGCAAGGCAAAACTACTG"),
    ("920659",  "ACCTCTACTTCCTATATGAC"),  # ATM-920659-ASO1 (rank 1, PASS_EXCELLENT)
    ("920659",  "CCTGAAGAATACTTACCTCT"),  # ATM-920659-ASO2 (rank 2, TESPA1 non-canonical boundary)
    ("3131075", "CACCAAAAGTGAACCTTGGA"),
    ("3131075", "TGCTGTGTGTGTCCAGTGGA"),
    ("3131075", "GATGTTGACAGTAGGGCATG"),
]


def revcomp(s: str) -> str:
    return s.translate(COMP)[::-1]


def load_canonical_flagship_asos() -> list[dict]:
    df = pd.read_csv(ASO_TSV, sep="\t", dtype=str)
    out = []
    for cid, seq in FLAGSHIP_SELECTORS:
        sub = df[(df["clinvar_id"] == cid) & (df["aso_seq_5to3"] == seq)]
        assert len(sub) == 1, f"Expected unique ASO row for ({cid}, {seq}) in {ASO_TSV}, found {len(sub)}"
        r = sub.iloc[0]
        aso_id = r["aso_id"]
        hgvs = r["hgvs_nm000051_4"]
        cid_label = cid
        if aso_id == "ATM-INT4-SHARED":
            cid_label = "4854718+1730083"
            hgvs = "c.331+2857A>C / c.331+2800A>G"
        out.append({
            "aso_id": aso_id,
            "clinvar_id": cid_label,
            "hgvs_c": hgvs,
            "aso_seq_5to3": seq,
            "target_sense_5to3": revcomp(seq),
            "target_grch38": r["target_grch38"],
            "aso_rank": int(r["aso_rank"]),
        })
    assert len(out) == 13
    assert len({x["aso_id"] for x in out}) == 13
    return out


def write_flagship_fasta(asos: list[dict]) -> Path:
    fa_path = OUT_DIR / "flagship_aso_targets.fasta"
    lines = []
    for a in asos:
        lines.append(f">{a['aso_id']}\n{a['target_sense_5to3']}\n")
    fa_path.write_text("".join(lines))
    return fa_path


def run_ncbi_refseq_rna_blast(fasta_path: Path, out_xml: Path) -> None:
    """Submit 13-target FASTA to NCBI QBlast (`blastn-short`, human `refseq_rna`, top 200 hits/query)."""
    qblast_url = "https://blast.ncbi.nlm.nih.gov/Blast.cgi"
    fasta_txt = fasta_path.read_text()
    print("Submitting 13 flagship targets to NCBI QBlast (blastn-short, human refseq_rna)...", flush=True)
    r = requests.post(
        qblast_url,
        data={
            "CMD": "Put",
            "PROGRAM": "blastn",
            "TASK": "blastn-short",
            "DATABASE": "refseq_rna",
            "ENTREZ_QUERY": "txid9606[ORGN]",
            "QUERY": fasta_txt,
            "WORD_SIZE": "7",
            "EXPECT": "1000",
            "HITLIST_SIZE": "200",
            "FILTER": "F",
            "DUST": "no",
        },
        timeout=60,
    )
    r.raise_for_status()
    m_rid = re.search(r"RID = ([A-Z0-9]+)", r.text)
    if not m_rid:
        raise RuntimeError(f"Failed to obtain NCBI BLAST RID: {r.text[:500]}")
    rid = m_rid.group(1)
    print(f"NCBI BLAST RID={rid}; polling until READY...", flush=True)
    for _ in range(60):
        time.sleep(8)
        st = requests.get(qblast_url, params={"CMD": "Get", "FORMAT_OBJECT": "SearchInfo", "RID": rid}, timeout=30)
        if "Status=READY" in st.text:
            break
        if "Status=FAILED" in st.text or "Status=UNKNOWN" in st.text:
            raise RuntimeError(f"NCBI BLAST job {rid} failed: {st.text[:400]}")
    else:
        raise TimeoutError(f"NCBI BLAST job {rid} timed out!")

    res = requests.get(qblast_url, params={"CMD": "Get", "FORMAT_TYPE": "XML", "RID": rid}, timeout=90)
    res.raise_for_status()
    if "<BlastOutput>" not in res.text:
        raise RuntimeError(f"Unexpected BLAST XML response for RID={rid}")
    out_xml.write_text(res.text)
    print(f"Saved clean 13-query RefSeq RNA BLAST XML: {out_xml} ({len(res.text)//1024} KB)", flush=True)


def semiglobal_edit_and_gaps(query: str, subject: str) -> tuple[int, int]:
    """
    Exact semi-global Levenshtein DP aligning the full `query` to any substring of `subject`.
    Minimizes `(edit_distance, gap_count)` lexicographically so equal-edit ties prefer
    substitutions over indels deterministically.
    """
    m, n = len(query), len(subject)
    prev = [(0, 0)] * (n + 1)
    for i in range(1, m + 1):
        curr = [(i, i)] + [(0, 0)] * n
        qi = query[i - 1]
        for j in range(1, n + 1):
            sub_e, sub_g = prev[j - 1]
            c_sub = (sub_e + (0 if qi == subject[j - 1] else 1), sub_g)
            c_del = (prev[j][0] + 1, prev[j][1] + 1)
            c_ins = (curr[j - 1][0] + 1, curr[j - 1][1] + 1)
            curr[j] = min(c_sub, c_del, c_ins)
        prev = curr
    return min(prev)


def fetch_ncbi_nuccore_fasta_batch(accessions: list[str], batch_size: int = 80) -> dict[str, str]:
    """Batch-fetch RefSeq RNA FASTA sequences from NCBI E-utilities with retry and base-accession indexing."""
    seqs: dict[str, str] = {}
    uniq = sorted(set(accessions))
    for i in range(0, len(uniq), batch_size):
        batch = uniq[i:i + batch_size]
        for attempt in range(4):
            r = requests.get(
                "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi",
                params={"db": "nuccore", "id": ",".join(batch), "rettype": "fasta", "retmode": "text"},
                timeout=90,
            )
            if r.status_code == 200 and ">" in r.text:
                cur_acc = None
                buf: list[str] = []
                for line in r.text.splitlines():
                    if line.startswith(">"):
                        if cur_acc:
                            seq = "".join(buf).upper()
                            seqs[cur_acc] = seq
                            seqs[cur_acc.split(".")[0]] = seq
                        cur_acc = line[1:].split()[0]
                        buf = []
                    elif line.strip():
                        buf.append(line.strip())
                if cur_acc:
                    seq = "".join(buf).upper()
                    seqs[cur_acc] = seq
                    seqs[cur_acc.split(".")[0]] = seq
                time.sleep(0.35)
                break
            time.sleep(1.5 * (attempt + 1))
        else:
            raise RuntimeError(f"Failed NCBI efetch batch starting at {batch[0]}")
    missing = [a for a in uniq if a not in seqs and a.split(".")[0] not in seqs]
    if missing:
        raise RuntimeError(f"Missing RefSeq sequences after batch efetch: {missing[:10]}")
    return seqs


def parse_refseq_rna_xml_exact(
    xml_path: Path, expected_seqs: dict[str, str], rescue_softclip: bool = True
) -> dict[str, dict]:
    """
    Parse NCBI BLAST human `refseq_rna` XML with mathematically exact edit distance:
      - Verifies every HSP character-by-character (`sum(a != b) == internal_mm + gaps`).
      - For unclipped HSPs (`unaligned == 0`), classifies directly by `(internal_mm + gaps, gaps)`.
      - For soft-clipped `Plus/Plus` non-ATM HSPs (`unaligned >= 1`, `q_span >= 13`, and
        `internal_mm + gaps + clipped_sides <= 2`), fetches flanking RefSeq sequence via NCBI
        `efetch` and computes exact semi-global Levenshtein `(min_edits, min_gaps)` so terminal
        indels/substitutions clipped by `blastn-short` penalties are never missed.
    """
    root = ET.fromstring(xml_path.read_text())
    per_q = {}
    softclip_tasks = []

    for it in root.findall(".//Iteration"):
        qid = (it.findtext("Iteration_query-def") or "").strip()
        qlen = int(it.findtext("Iteration_query-len") or 20)
        assert qlen == 20, f"Unexpected query length {qlen} for {qid}"
        hits_by_cat = {"0mm": set(), "1mm_sub": set(), "1nt_bulge": set(), "2mm_sub": set(), "2edit_gap": set()}
        one_edit_tags = set()
        n_hits_total = len(it.findall(".//Hit"))

        for hit in it.findall(".//Hit"):
            hdef = hit.findtext("Hit_def") or ""
            if re.search(r"\(ATM\)|ATM serine/threonine kinase", hdef):
                continue
            acc = (hit.findtext("Hit_accession") or "").strip()
            hid = (hit.findtext("Hit_id") or "").strip()
            m_ver = re.search(r"ref\|([A-Z]{2}_[0-9]+\.[0-9]+)\|", hid)
            acc_ver = m_ver.group(1) if m_ver else acc
            m_g = re.search(r"\(([A-Za-z0-9\-]+)\)", hdef)
            gname = m_g.group(1) if m_g else acc

            for hsp in hit.findall(".//Hsp"):
                h_from = int(hsp.findtext("Hsp_hit-from") or 0)
                h_to = int(hsp.findtext("Hsp_hit-to") or 0)
                if h_from > h_to:
                    continue  # Must align to sense (+) strand of RefSeq mRNA for ASO binding!

                qseq = (hsp.findtext("Hsp_qseq") or "").upper()
                hseq = (hsp.findtext("Hsp_hseq") or "").upper()
                alen = int(hsp.findtext("Hsp_align-len") or len(qseq))
                ident = int(hsp.findtext("Hsp_identity") or 0)
                gaps = int(hsp.findtext("Hsp_gaps") or 0)
                q_from = int(hsp.findtext("Hsp_query-from") or 1)
                q_to = int(hsp.findtext("Hsp_query-to") or qlen)
                q_span = q_to - q_from + 1
                unaligned = qlen - q_span

                # Verify aligned query substring matches canonical sense_target
                if qid in expected_seqs:
                    q_nogap = qseq.replace("-", "")
                    assert expected_seqs[qid][q_from - 1:q_to] == q_nogap, f"XML query mismatch for {qid}!"

                internal_mm = alen - ident - gaps
                assert internal_mm >= 0
                base_diffs = sum(1 for a, b in zip(qseq, hseq) if a != b)
                assert base_diffs == internal_mm + gaps, f"HSP diff check failed: {qseq} vs {hseq}"

                if unaligned == 0:
                    total_edits = internal_mm + gaps
                    if total_edits == 0:
                        hits_by_cat["0mm"].add(gname)
                    elif total_edits == 1 and gaps == 0:
                        hits_by_cat["1mm_sub"].add(gname)
                        one_edit_tags.add(f"{gname}({acc_ver})")
                    elif total_edits == 1 and gaps == 1:
                        hits_by_cat["1nt_bulge"].add(gname)
                        one_edit_tags.add(f"{gname}({acc_ver})")
                    elif total_edits == 2 and gaps == 0:
                        hits_by_cat["2mm_sub"].add(gname)
                    elif total_edits == 2 and gaps >= 1:
                        hits_by_cat["2edit_gap"].add(gname)
                else:
                    clipped_sides = int(q_from > 1) + int(q_to < qlen)
                    if rescue_softclip and q_span >= 13 and (internal_mm + gaps + clipped_sides) <= 2:
                        ws = max(1, h_from - (q_from - 1) - 10)
                        we = h_to + (qlen - q_to) + 10
                        softclip_tasks.append((qid, gname, acc_ver, ws, we))
                    else:
                        total_edits = internal_mm + gaps + unaligned
                        if total_edits == 1 and gaps == 0:
                            hits_by_cat["1mm_sub"].add(gname)
                            one_edit_tags.add(f"{gname}({acc_ver})")
                        elif total_edits == 1 and gaps == 1:
                            hits_by_cat["1nt_bulge"].add(gname)
                            one_edit_tags.add(f"{gname}({acc_ver})")
                        elif total_edits == 2 and gaps == 0:
                            hits_by_cat["2mm_sub"].add(gname)
                        elif total_edits == 2 and gaps >= 1:
                            hits_by_cat["2edit_gap"].add(gname)

        per_q[qid] = {
            "hit_cap_returned": n_hits_total,
            "_sets": hits_by_cat,
            "_1edit_tags": one_edit_tags,
        }

    if rescue_softclip and softclip_tasks:
        uniq_accs = sorted({t[2] for t in softclip_tasks})
        print(f"Rescuing {len(softclip_tasks)} soft-clipped RefSeq RNA HSPs across {len(uniq_accs)} accessions via semi-global Levenshtein DP...", flush=True)
        seqs = fetch_ncbi_nuccore_fasta_batch(uniq_accs)
        for qid, gname, acc_ver, ws, we in softclip_tasks:
            if qid not in expected_seqs:
                continue
            full_s = seqs.get(acc_ver) or seqs[acc_ver.split(".")[0]]
            sub = full_s[ws - 1:we]
            ed, gp = semiglobal_edit_and_gaps(expected_seqs[qid], sub)
            smap = per_q[qid]["_sets"]
            if ed == 0:
                smap["0mm"].add(gname)
            elif ed == 1 and gp == 0:
                smap["1mm_sub"].add(gname)
                per_q[qid]["_1edit_tags"].add(f"{gname}({acc_ver})")
            elif ed == 1 and gp >= 1:
                smap["1nt_bulge"].add(gname)
                per_q[qid]["_1edit_tags"].add(f"{gname}({acc_ver})")
            elif ed == 2 and gp == 0:
                smap["2mm_sub"].add(gname)
            elif ed == 2 and gp >= 1:
                smap["2edit_gap"].add(gname)

    final_q = {}
    for qid, d in per_q.items():
        smap = d["_sets"]
        # Ensure each gene is recorded in its best (lowest-edit) bucket cleanly without double-counting 1-edit genes in 2-edit buckets
        lower_01 = smap["0mm"] | smap["1mm_sub"] | smap["1nt_bulge"]
        smap["2mm_sub"] -= lower_01
        smap["2edit_gap"] -= (lower_01 | smap["2mm_sub"])
        final_q[qid] = {
            "hit_cap_returned": d["hit_cap_returned"],
            "1edit_tags": sorted(d["_1edit_tags"]),
            **{k: sorted(v) for k, v in smap.items()},
        }
    return final_q


def query_gggenome_hg38_edit1(sense_target: str) -> tuple[str, list[dict]]:
    url = f"https://gggenome.dbcls.jp/hg38/1/{sense_target}.json"
    for attempt in range(4):
        r = requests.get(url, timeout=30)
        if r.status_code == 200:
            time.sleep(0.35)
            d = r.json()
            return d.get("database", "Human genome, GRCh38/hg38 (Dec, 2013)"), d.get("results", [])
        time.sleep(1.5 * (attempt + 1))
    raise RuntimeError(f"GGGenome failed for {sense_target}")


def classify_gggenome_edit(edit_str: str) -> str:
    n_x, n_i, n_d = edit_str.count("X"), edit_str.count("I"), edit_str.count("D")
    if n_x == 0 and n_i == 0 and n_d == 0:
        return "0mm_exact"
    if n_x == 1 and n_i == 0 and n_d == 0:
        return "1mm_sub"
    if (n_i + n_d) == 1 and n_x == 0:
        return "1nt_bulge"
    return f"other({edit_str})"


def annotate_ensembl_overlap_tx_aware(chrom: str, start: int, end: int, hit_strand: str) -> list[dict]:
    """
    Transcript-aware Ensembl GRCh38 overlap annotation (`feature=gene;feature=transcript;feature=exon`).
    Links every overlapping exon to its exact parent transcript (`biotype`, `is_canonical`, `mane`)
    and computes exact exonic overlap bp vs hit length.
    """
    c_nochr = "MT" if chrom == "chrM" else chrom.replace("chr", "")
    url = f"https://rest.ensembl.org/overlap/region/human/{c_nochr}:{start}-{end}?feature=gene;feature=transcript;feature=exon"
    headers = {"Accept": "application/json"}
    hit_len = end - start + 1

    for attempt in range(4):
        r = requests.get(url, headers=headers, timeout=30)
        if r.status_code == 200:
            time.sleep(0.15)
            items = r.json()
            genes = [x for x in items if x.get("feature_type") == "gene"]
            txs = {x["id"]: x for x in items if x.get("feature_type") == "transcript"}
            exons = [x for x in items if x.get("feature_type") == "exon"]

            if not genes:
                return [{
                    "gene": "INTERGENIC", "gene_id": "", "biotype": "intergenic",
                    "gene_strand": "", "region": "INTERGENIC", "region_detail": "intergenic",
                    "aso_binds_pre_mrna": False,
                }]

            out = []
            for g in genes:
                gid = g.get("id", "")
                gname = g.get("external_name") or gid
                biotype = g.get("biotype", "")
                gstrand = "+" if int(g.get("strand", 1)) == 1 else "-"

                # Match overlapping exons STRICTLY belonging to transcripts of this gene
                matched_exons = []
                for ex in exons:
                    tx = txs.get(ex.get("Parent", ""))
                    if not tx or tx.get("Parent") != gid:
                        continue
                    ov_bp = min(end, int(ex["end"])) - max(start, int(ex["start"])) + 1
                    if ov_bp <= 0:
                        continue
                    matched_exons.append({
                        "exon_id": ex.get("id"),
                        "tx_id": tx.get("id"),
                        "tx_biotype": tx.get("biotype", ""),
                        "is_canonical": bool(tx.get("is_canonical")),
                        "ov_bp": ov_bp,
                        "hit_len": hit_len,
                    })

                if not matched_exons:
                    region = "INTRON"
                    detail = "intron"
                else:
                    canon_pc = [m for m in matched_exons if m["tx_biotype"] == "protein_coding" and m["is_canonical"]]
                    noncanon_pc = [m for m in matched_exons if m["tx_biotype"] == "protein_coding" and not m["is_canonical"]]
                    if canon_pc:
                        best = max(canon_pc, key=lambda m: m["ov_bp"])
                        region = "CANONICAL_CODING_EXON"
                        detail = f"canonical_coding_exon({best['tx_id']},{best['ov_bp']}/{best['hit_len']}bp)"
                    elif noncanon_pc:
                        best = max(noncanon_pc, key=lambda m: m["ov_bp"])
                        region = "NONCANON_CODING_EXON_BOUNDARY" if best["ov_bp"] < best["hit_len"] else "NONCANON_CODING_EXON"
                        detail = f"noncanon_coding_exon({best['tx_id']},{best['ov_bp']}/{best['hit_len']}bp)"
                    else:
                        best = max(matched_exons, key=lambda m: m["ov_bp"])
                        if best["tx_biotype"] == "retained_intron":
                            region = "RETAINED_INTRON_TX_EXON"
                            detail = f"retained_intron_tx({best['tx_id']},intronic_in_canonical,{best['ov_bp']}/{best['hit_len']}bp)"
                        else:
                            region = f"TX_EXON({best['tx_biotype']})"
                            detail = f"{best['tx_biotype']}({best['tx_id']},{best['ov_bp']}/{best['hit_len']}bp)"

                out.append({
                    "gene": gname,
                    "gene_id": gid,
                    "biotype": biotype,
                    "gene_strand": gstrand,
                    "region": region,
                    "region_detail": detail,
                    "aso_binds_pre_mrna": (hit_strand == gstrand),
                })
            return out
        time.sleep(1.0 * (attempt + 1))
    raise RuntimeError(f"Ensembl REST overlap failed for {chrom}:{start}-{end}")


def main():
    refresh_blast = ("--refresh-blast" in sys.argv)
    asos = load_canonical_flagship_asos()
    fasta_path = write_flagship_fasta(asos)
    expected_seqs = {a["aso_id"]: a["target_sense_5to3"] for a in asos}

    # Remove legacy secondary BLAST XML if present and ensure ONE clean 13-query XML matching canonical aso_ids
    legacy_xml = OUT_DIR / "blast_refseq_rna_920659_aso2.xml"
    rna_xml = OUT_DIR / "blast_refseq_rna_human.xml"
    need_blast = refresh_blast or (not rna_xml.exists())
    if not need_blast:
        # Check if cached XML already has exact 13 canonical IDs AND exact sequence match
        try:
            test_map = parse_refseq_rna_xml_exact(rna_xml, expected_seqs, rescue_softclip=False)
            if set(test_map.keys()) != set(expected_seqs.keys()):
                need_blast = True
        except AssertionError:
            need_blast = True

    if need_blast:
        run_ncbi_refseq_rna_blast(fasta_path, rna_xml)
    if legacy_xml.exists():
        legacy_xml.unlink()

    rna_map = parse_refseq_rna_xml_exact(rna_xml, expected_seqs)
    assert set(rna_map.keys()) == set(expected_seqs.keys()), "BLAST XML queries must match 13 canonical ASO IDs!"

    summary_rows = []
    detailed_records = []
    gg_db_label = ""

    for a in asos:
        aso_id = a["aso_id"]
        aso_seq = a["aso_seq_5to3"]
        sense_target = a["target_sense_5to3"]
        assert aso_seq == revcomp(sense_target)

        gg_db_label, gg_hits = query_gggenome_hg38_edit1(sense_target)

        atm_wt_hits = []
        offtarget_hits = []
        for h in gg_hits:
            chrom = h.get("name", "")
            if chrom not in PRIMARY_CHROMS:
                continue
            pos_s = int(h.get("position"))
            pos_e = int(h.get("position_end"))
            strand = h.get("strand")
            edit_str = h.get("edit", "")
            etype = classify_gggenome_edit(edit_str)

            if chrom == "chr11" and strand == "+" and (108222000 <= pos_s <= 108370000):
                atm_wt_hits.append({"coord": f"{chrom}:{pos_s}-{pos_e}({strand})", "type": etype, "edit": edit_str})
                continue

            gene_annots = annotate_ensembl_overlap_tx_aware(chrom, pos_s, pos_e, strand)
            offtarget_hits.append({
                "coord": f"{chrom}:{pos_s}-{pos_e}({strand})",
                "chrom": chrom, "start": pos_s, "end": pos_e, "strand": strand,
                "edit_type": etype, "edit_cigar": edit_str,
                "ensembl_overlaps": gene_annots,
            })

        # Internal positive control assertion: pos-2 mismatch in ATM WT MUST be recovered!
        if aso_id == "ATM-3131080-ASO1":
            assert any(x["type"] == "1mm_sub" for x in atm_wt_hits), "Internal pos-2 WT ATM recovery control failed!"

        g_0mm = [h for h in offtarget_hits if h["edit_type"] == "0mm_exact"]
        g_1sub = [h for h in offtarget_hits if h["edit_type"] == "1mm_sub"]
        g_1bulge = [h for h in offtarget_hits if h["edit_type"] == "1nt_bulge"]

        sense_canon_coding_exon = []
        sense_noncanon_coding_exon = []
        sense_coding_intron = []
        sense_lncrna_intron = []
        sense_other_tx = []
        for h in offtarget_hits:
            for g in h["ensembl_overlaps"]:
                if not g["aso_binds_pre_mrna"]:
                    continue
                tag = f"{g['gene']}({g['biotype']},{g['region_detail']},{h['edit_type']},{h['coord']})"
                if g["biotype"] == "protein_coding" and g["region"] == "CANONICAL_CODING_EXON":
                    sense_canon_coding_exon.append(tag)
                elif g["biotype"] == "protein_coding" and g["region"].startswith("NONCANON_CODING_EXON"):
                    sense_noncanon_coding_exon.append(tag)
                elif g["biotype"] == "protein_coding":
                    # Includes pure INTRON and RETAINED_INTRON_TX_EXON (intronic in canonical coding isoform!)
                    sense_coding_intron.append(tag)
                elif "lncRNA" in g["biotype"]:
                    sense_lncrna_intron.append(tag)
                else:
                    sense_other_tx.append(tag)

        # Pure RefSeq RNA BLAST hits (ZERO cross-contamination with Ensembl genomic hits!)
        rm = rna_map[aso_id]
        rna_2edit_all = sorted(set(rm["2mm_sub"]) | set(rm["2edit_gap"]))

        if len(g_0mm) > 0 or len(rm["0mm"]) > 0:
            grade = "FAIL_0MM_OFFTARGET"
        elif len(g_1sub) == 0 and len(g_1bulge) == 0 and len(rm["1mm_sub"]) == 0 and len(rm["1nt_bulge"]) == 0:
            grade = "PASS_EXCELLENT (0 off-target 0-mm/1-mm/1-bulge in hg38 primary & RefSeq RNA)"
        elif len(sense_canon_coding_exon) > 0:
            grade = "CAUTION_1EDIT_CANONICAL_CODING_EXON"
        elif len(rm["1mm_sub"]) > 0 or len(rm["1nt_bulge"]) > 0:
            grade = (
                "CAUTION_1EDIT_REFSEQ_RNA_EXON_AND_CODING_INTRON"
                if len(sense_coding_intron) > 0
                else "CAUTION_1EDIT_REFSEQ_RNA_EXON"
            )
        elif len(sense_noncanon_coding_exon) > 0:
            grade = "CAUTION_1EDIT_NONCANON_EXON_BOUNDARY"
        elif len(sense_coding_intron) > 0:
            grade = "CAUTION_1EDIT_CODING_INTRON"
        elif len(sense_lncrna_intron) > 0 or len(sense_other_tx) > 0:
            grade = "PASS_GOOD_LNCRNA_INTRON_ONLY"
        else:
            grade = "PASS_VERY_GOOD (0 transcribed pre-mRNA hits; intergenic/antisense only)"

        all_loci_desc = "; ".join(
            f"{h['edit_type']}@{h['coord']}:" + ",".join(
                f"{g['gene']}[{g['biotype']}/{g['region_detail']}/binds={'Y' if g['aso_binds_pre_mrna'] else 'N'}]"
                for g in h["ensembl_overlaps"]
            )
            for h in offtarget_hits
        ) or "NONE"

        row = {
            "aso_id": aso_id,
            "clinvar_id": a["clinvar_id"],
            "hgvs_c": a["hgvs_c"],
            "aso_seq_5to3": aso_seq,
            "target_sense_5to3": sense_target,
            "target_grch38": a["target_grch38"],
            "atm_wt_edit_le1_hits": ";".join(f"{x['type']}@{x['coord']}" for x in atm_wt_hits),
            "rna_0mm_genes": len(rm["0mm"]),
            "rna_1mm_sub_genes": len(rm["1mm_sub"]),
            "rna_1nt_bulge_genes": len(rm["1nt_bulge"]),
            "rna_1edit_list": ";".join(rm["1edit_tags"]) or "NONE",
            "rna_2mm_sub_genes": len(rm["2mm_sub"]),
            "rna_2edit_gap_genes": len(rm["2edit_gap"]),
            "rna_2edit_gap_list": ";".join(rm["2edit_gap"]) or "NONE",
            "rna_2edit_total_genes": len(rna_2edit_all),
            "rna_2edit_list": ";".join(rna_2edit_all) or "NONE",
            "grch38_prim_0mm": len(g_0mm),
            "grch38_prim_1mm_sub": len(g_1sub),
            "grch38_prim_1nt_bulge": len(g_1bulge),
            "pre_mrna_sense_canon_coding_exon": "; ".join(sense_canon_coding_exon) or "NONE",
            "pre_mrna_sense_noncanon_coding_exon": "; ".join(sense_noncanon_coding_exon) or "NONE",
            "pre_mrna_sense_coding_intron": "; ".join(sense_coding_intron) or "NONE",
            "pre_mrna_sense_lncrna_intron": "; ".join(sense_lncrna_intron) or "NONE",
            "all_grch38_prim_offtargets": all_loci_desc,
            "specificity_grade": grade,
        }
        summary_rows.append(row)
        detailed_records.append({
            **row,
            "gggenome_database": gg_db_label,
            "blast_rna_method": "NCBI blastn-short (word_size=7, human refseq_rna, heuristic top 200 hits/query) + exact semi-global Levenshtein soft-clipping rescue via NCBI efetch",
            "offtarget_hits_detailed": offtarget_hits,
            "atm_wt_hits": atm_wt_hits,
        })
        print(
            f"  {aso_id:<17} hg38_Prim(0/1sub/1blg)={len(g_0mm)}/{len(g_1sub)}/{len(g_1bulge)} "
            f"| RefSeqRNA(0/1sub/1blg/2sub/2gap)={len(rm['0mm'])}/{len(rm['1mm_sub'])}/{len(rm['1nt_bulge'])}/{len(rm['2mm_sub'])}/{len(rm['2edit_gap'])} "
            f"| {grade}",
            flush=True,
        )

    # Hard unit-test assertions against soft-clipping and off-target regressions!
    by_id = {r["aso_id"]: r for r in summary_rows}
    for r in summary_rows:
        if r["aso_id"] == "ATM-3131075-ASO2":
            assert r["rna_0mm_genes"] == 0 and r["rna_1mm_sub_genes"] == 0 and r["rna_1nt_bulge_genes"] == 1
            assert "CXXC5(XM_047417302.1)" in r["rna_1edit_list"]
            assert r["specificity_grade"] == "CAUTION_1EDIT_REFSEQ_RNA_EXON_AND_CODING_INTRON"
        else:
            assert r["rna_0mm_genes"] == 0 and r["rna_1mm_sub_genes"] == 0 and r["rna_1nt_bulge_genes"] == 0, (
                f"Unexpected edit<=1 RefSeq RNA hit on {r['aso_id']}: {r}"
            )
    assert "PTPN3" in by_id["ATM-3131080-ASO2"]["rna_2edit_gap_list"]
    assert by_id["ATM-3131080-ASO2"]["specificity_grade"] == "CAUTION_1EDIT_CODING_INTRON"
    assert "NFASC" in by_id["ATM-3131075-ASO2"]["rna_2edit_gap_list"]
    assert "FAR2" in by_id["ATM-3068446-ASO1"]["rna_2edit_gap_list"]
    assert "PEA15" in by_id["ATM-3131080-ASO1"]["rna_2edit_gap_list"]
    assert "MRRF" in by_id["ATM-4854718-ASO1"]["rna_2edit_gap_list"]
    assert "CHRM3" in by_id["ATM-INT4-SHARED"]["rna_2edit_gap_list"]
    assert by_id["ATM-920659-ASO1"]["aso_seq_5to3"] == "ACCTCTACTTCCTATATGAC"
    assert by_id["ATM-920659-ASO1"]["specificity_grade"].startswith("PASS_EXCELLENT")
    assert by_id["ATM-920659-ASO2"]["aso_seq_5to3"] == "CCTGAAGAATACTTACCTCT"
    assert "TESPA1" in by_id["ATM-920659-ASO2"]["pre_mrna_sense_noncanon_coding_exon"]
    assert "FASTKD2" in by_id["ATM-3131075-ASO2"]["pre_mrna_sense_coding_intron"]
    assert "retained_intron" in by_id["ATM-3131075-ASO2"]["pre_mrna_sense_coding_intron"]

    df = pd.DataFrame(summary_rows)
    df.to_csv(OUT_DIR / "flagship_aso_blast_offtarget.tsv", sep="\t", index=False)
    with open(OUT_DIR / "flagship_aso_blast_offtarget.json", "w") as f:
        json.dump(detailed_records, f, indent=2)
    print("\nALL EXACT hg38 PRIMARY + TRANSCRIPT-AWARE ENSEMBL + BASE-VERIFIED REFSEQ RNA ASSERTIONS PASSED!")


if __name__ == "__main__":
    main()
