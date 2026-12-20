# /// script
# requires-python = ">=3.11"
# dependencies = [
#   "pandas>=2.0",
#   "requests>=2.31",
# ]
# ///
"""
Step 7 (Standalone Literature & ClinVar Submitter Novelty Audit):
100% self-contained (zero external plugin dependencies).
Audits ALL variants in `atm_v2_splicing_results.json` (including controls & exclusions):
  1. Loads mandatory ClinVar summary + VCV evidence JSON and gnomAD v4 JSON
     (raises FileNotFoundError if any required evidence file is missing — zero silent AC=0 fallbacks!).
  2. Queries NCBI PubMed E-utilities (`esearch` + `efetch` XML) and Europe PMC REST API directly.
  3. Verifies LITERAL variant-string presence in PubMed title/abstract XML (preventing false
     tokenization hits where PubMed splits '+'/'-'/'>' on HGVS strings like c.8584+607A>G).
  4. Cross-checks verified Lee et al. Cell 2025 (`DeepATM`) saturation prime-editing hits.
"""

import json
import re
import time
import xml.etree.ElementTree as ET
from pathlib import Path
import pandas as pd
import requests

WORKDIR = Path(__file__).resolve().parent.parent
V2_JSON = WORKDIR / "data/alphagenome/v2_splicing/atm_v2_splicing_results.json"
CV_SUM = WORKDIR / "data/clinvar/atm_v2_summary.json"
CV_EV_DIR = WORKDIR / "data/clinvar/evidence"
GN_DIR = WORKDIR / "data/gnomad/variants"
LIT_DIR = WORKDIR / "data/literature/novelty_audit"
LEE_FILE = WORKDIR / "data/literature/lee2025_deepatm_check.json"
OUT_DIR = WORKDIR / "results"
LIT_DIR.mkdir(parents=True, exist_ok=True)

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
EPMC_API = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"


def extract_hgvs_c(title: str) -> str:
    m = re.search(r"c\.[0-9A-Za-z_+\-*>]+", title or "")
    return m.group(0) if m else ""


def parse_gnomad_strict(gn_file: Path) -> dict:
    """Parse gnomAD v4 JSON strictly; raise error if file does not exist (no silent fallback!)."""
    if not gn_file.exists():
        raise FileNotFoundError(f"Missing gnomAD v4 query file: {gn_file} — run scripts/05_fetch_clinvar_gnomad_ucsc.py first!")
    d = json.load(open(gn_file))
    v = (d.get("data") or {}).get("variant") if isinstance(d, dict) else None
    if not v:
        return {"in_gnomad": False, "af": 0.0, "ac": 0, "an": 0, "hom": 0, "faf95": 0.0, "rsids": []}

    ex = v.get("exome") or {}
    ge = v.get("genome") or {}
    tot = v.get("total") or v.get("joint") or {}
    if tot and (tot.get("an") or 0) > 0:
        ac = int(tot.get("ac") or 0)
        an = int(tot.get("an") or 0)
        af = float(tot.get("af") if tot.get("af") is not None else (ac / an if an else 0.0))
        hom = int(tot.get("homozygote_count") or 0)
    else:
        ac = int(ex.get("ac") or 0) + int(ge.get("ac") or 0)
        an = int(ex.get("an") or 0) + int(ge.get("an") or 0)
        af = (ac / an) if an > 0 else 0.0
        hom = int(ex.get("homozygote_count") or 0) + int(ge.get("homozygote_count") or 0)

    fafs = []
    for src in (tot, ge, ex):
        f95 = src.get("faf95")
        if isinstance(f95, dict) and f95.get("popmax") is not None:
            fafs.append(float(f95["popmax"]))
        elif isinstance(f95, (int, float)):
            fafs.append(float(f95))
    return {
        "in_gnomad": True,
        "af": round(af, 8),
        "ac": ac,
        "an": an,
        "hom": hom,
        "faf95": round(max(fafs) if fafs else 0.0, 8),
        "rsids": v.get("rsids") or [],
    }


def fetch_pubmed_exact(cid: str, hgvs_c: str, rsid: str, pos: int) -> tuple[list[str], list[str]]:
    """Query PubMed and verify exact literal mention of the variant in title/abstract."""
    cache_p = LIT_DIR / f"pm_verified_{cid}.json"
    if cache_p.exists():
        c = json.load(open(cache_p))
        return c["raw_pmids"], c["exact_pmids"]

    terms = []
    match_tokens = []
    if hgvs_c:
        terms.append(f'"{hgvs_c}"')
        match_tokens.append(hgvs_c.lower())
        match_tokens.append(hgvs_c.replace("c.", "").lower())
    if rsid:
        terms.append(f'"{rsid}"')
        match_tokens.append(rsid.lower())
    terms.append(f'"{pos}"')
    match_tokens.append(str(pos))

    q_pm = f"ATM[tiab] AND ({' OR '.join(terms)})"
    raw_pmids = []
    for attempt in range(3):
        r = requests.get(
            f"{EUTILS}/esearch.fcgi",
            params={"db": "pubmed", "term": q_pm, "retmax": "20", "retmode": "json"},
            timeout=30,
        )
        if r.status_code == 200:
            raw_pmids = r.json().get("esearchresult", {}).get("idlist", [])
            break
        time.sleep(1.0 * (attempt + 1))
    time.sleep(0.35)

    exact_pmids = []
    if raw_pmids:
        for attempt in range(3):
            r = requests.get(
                f"{EUTILS}/efetch.fcgi",
                params={"db": "pubmed", "id": ",".join(raw_pmids), "retmode": "xml"},
                timeout=30,
            )
            if r.status_code == 200 and "<PubmedArticleSet" in r.text:
                root = ET.fromstring(r.text)
                for art in root.findall(".//PubmedArticle"):
                    pmid = (art.findtext(".//MedlineCitation/PMID") or "").strip()
                    txt = " ".join(art.itertext()).lower()
                    if any(tok in txt for tok in match_tokens if len(tok) >= 6):
                        exact_pmids.append(pmid)
                break
            time.sleep(1.0 * (attempt + 1))
        time.sleep(0.35)

    cache_p.write_text(json.dumps({"raw_pmids": raw_pmids, "exact_pmids": exact_pmids}, indent=2) + "\n")
    return raw_pmids, exact_pmids


def fetch_europepmc(cid: str, hgvs_c: str, rsid: str, pos: int) -> list[dict]:
    cache_p = LIT_DIR / f"epmc_verified_{cid}.json"
    if cache_p.exists():
        return json.load(open(cache_p))

    terms = []
    if hgvs_c:
        terms.append(f'"{hgvs_c}"')
    if rsid:
        terms.append(f'"{rsid}"')
    terms.append(f'"{pos}"')
    q = f'ATM AND ({" OR ".join(terms)})'
    hits = []
    for attempt in range(3):
        r = requests.get(EPMC_API, params={"query": q, "format": "json", "pageSize": "15"}, timeout=30)
        if r.status_code == 200:
            for it in (r.json().get("resultList") or {}).get("result") or []:
                hits.append({
                    "pmid": it.get("pmid", ""),
                    "pmcid": it.get("pmcid", ""),
                    "year": it.get("pubYear", ""),
                    "title": it.get("title", ""),
                    "journal": it.get("journalTitle", ""),
                })
            break
        time.sleep(1.0 * (attempt + 1))
    time.sleep(0.25)
    cache_p.write_text(json.dumps(hits, indent=2) + "\n")
    return hits


# Published literature values from Lee et al., Cell 2025 (PMID 40580951, DeepATM saturation prime editing)
# Used as bibliographic fallback when optional local cache `data/literature/lee2025_deepatm_check.json` is absent.
LEE2025_PUBLISHED_HITS = {
    "c.2169G>A": {"HGVSc_intend": "2169G>A", "FC_m_ola": -2.052817, "tanh_score": -0.515659, "splice_score": 0.98},
    "c.990A>T":  {"HGVSc_intend": "990A>T",  "FC_m_ola": -4.611057, "tanh_score": -0.951702, "splice_score": 0.99},
}


def load_lee2025_hits() -> dict:
    hits = dict(LEE2025_PUBLISHED_HITS)
    if LEE_FILE.exists():
        for item in json.load(open(LEE_FILE)):
            if float(item.get("FC_m_ola", 0.0)) <= -1.5:
                hits[f"c.{item['HGVSc_intend']}"] = item
    return hits


def main():
    v2_records = json.load(open(V2_JSON))
    cv_summaries = {str(s["variant_id"]): s for s in json.load(open(CV_SUM))}
    lee_hits = load_lee2025_hits()

    audit_rows = []
    for rec in v2_records:
        cb = rec["tissues"]["cerebellum"]
        bl = rec["tissues"]["venous_blood"]
        cid = str(rec["clinvar_id"])
        chrom, pos_s, alleles = rec["variant"].split(":")
        pos = int(pos_s)
        ref_a, alt_a = alleles.split(">")

        if cid not in cv_summaries:
            raise KeyError(f"ClinVar summary missing for {cid} — run scripts/05_fetch_clinvar_gnomad_ucsc.py!")
        csum = cv_summaries[cid]
        title = csum.get("title", "")
        hgvs_c = extract_hgvs_c(title)

        ev_file = CV_EV_DIR / f"clinvar_{cid}.json"
        if not ev_file.exists():
            raise FileNotFoundError(f"Missing ClinVar evidence JSON: {ev_file}")
        ev = json.load(open(ev_file))

        gn_vid = f"{chrom.replace('chr','')}-{pos}-{ref_a}-{alt_a}"
        gn = parse_gnomad_strict(GN_DIR / f"gnomad_{gn_vid}.json")

        rsid = (ev.get("allele_info") or {}).get("dbsnp_rsid") or (gn["rsids"][0] if gn["rsids"] else "")
        if rsid and not str(rsid).startswith("rs"):
            rsid = f"rs{rsid}"
        cv_citations = ev.get("citation_references") or []
        subs = ev.get("submissions") or []
        sub_classes = [s.get("classification", "") for s in subs]
        notes_concat = " || ".join(
            f"[{s.get('submitter_name','?')}:{s.get('classification','?')}] {s.get('curator_notes') or ''}"
            for s in subs
        )
        cleaned_notes = re.sub(
            r"(not\s+been\s+(confirmed|evaluated|reported|assessed)[^.]*\.|algorithms\s+developed[^.]*\.|studies\s+have\s+not[^.]*\.)",
            "",
            notes_concat,
            flags=re.I,
        )
        has_func_note = bool(re.search(
            r"minigene|rt-pcr|rna\s+stud\w*\s+(?:have\s+|also\s+)?(demonstrat|show|confirm|reveal)|patient\s+rna|pseudoexon\s+(inclusion|insertion|activation)|functional\s+stud\w*\s+(?:have\s+)?(demonstrat|show|confirm)",
            cleaned_notes,
            re.I,
        ))

        if rec["selection_group"] in {"POS_CONTROL", "NEG_CONTROL"}:
            pm_raw, pm_exact, epmc_hits = [], [], []
        else:
            pm_raw, pm_exact = fetch_pubmed_exact(cid, hgvs_c, rsid, pos)
            epmc_hits = fetch_europepmc(cid, hgvs_c, rsid, pos)

        if rec["selection_group"] == "POS_CONTROL":
            nov_status = "POSITIVE_CONTROL"
        elif rec["selection_group"] == "NEG_CONTROL":
            nov_status = "NEGATIVE_CONTROL"
        elif hgvs_c in lee_hits:
            nov_status = "CLINVAR_FUNCTIONAL_LAG_LEE2025"
        elif has_func_note:
            nov_status = "CLINVAR_FUNCTIONAL_LAG"
        elif len(pm_exact) == 0 and len(epmc_hits) == 0 and len(cv_citations) == 0:
            nov_status = "NOVEL_ZERO_LITERATURE"
        else:
            nov_status = "LITERATURE_HITS_AUDIT"

        pe = cb.get("top_pseudoexon") or bl.get("top_pseudoexon")
        audit_rows.append({
            "clinvar_id": cid,
            "variant": rec["variant"],
            "hgvs_c": hgvs_c,
            "title": title,
            "rsid": rsid,
            "selection_group": rec["selection_group"],
            "clnsig": rec["clnsig"],
            "n_submissions": len(subs),
            "sub_classes": ";".join(sub_classes),
            "cv_citations_n": len(cv_citations),
            "cv_citations": ",".join(map(str, cv_citations)),
            "has_func_note_in_clinvar": has_func_note,
            "gnomad_in_db": gn["in_gnomad"],
            "gnomad_af": gn["af"],
            "gnomad_ac": gn["ac"],
            "gnomad_hom": gn["hom"],
            "avi_phred": rec["avi_phred"],
            "cb_mechanism": cb["mechanism"],
            "cb_max_junc_gain": cb["max_noncanon_junc_gain"],
            "cb_canon_loss": cb["max_canon_junc_loss"],
            "cb_rna_lfc": cb["rna_seq_atm_exon_lfc"],
            "bl_mechanism": bl["mechanism"],
            "pe_coords": f"{pe['pe_start_1b']}-{pe['pe_end_1b']}" if pe else "",
            "pe_len_bp": pe["pe_length_bp"] if pe else 0,
            "pe_frameshift": pe["frameshift"] if pe else False,
            "pubmed_raw_n": len(pm_raw),
            "pubmed_exact_match_n": len(pm_exact),
            "pubmed_exact_pmids": ",".join(map(str, pm_exact)),
            "epmc_n": len(epmc_hits),
            "epmc_titles": " | ".join(f"{h['pmid'] or h['pmcid']}({h['year']}): {h['title'][:60]}" for h in epmc_hits[:4]),
            "novelty_status": nov_status,
            "curator_notes_preview": notes_concat[:300],
        })
        print(
            f"  {cid:>8} {hgvs_c:<18} [{cb['mechanism'][:12]:<12}] gnomAD_AC={gn['ac']:<6} "
            f"cvCit={len(cv_citations)} PM_exact={len(pm_exact)}/{len(pm_raw)} EPMC={len(epmc_hits)} -> {nov_status}",
            flush=True,
        )

    # Hard assertions: all 6 novel intronic VUS MUST show NOVEL_ZERO_LITERATURE, Ambry RNA variants MUST show CLINVAR_FUNCTIONAL_LAG, and 1253165 MUST have rs11212579 & AC > 70000!
    by_id = {r["clinvar_id"]: r for r in audit_rows}
    for novel_id in ["3068446", "3131080", "4854718", "3131075", "3131071", "2679756"]:
        assert by_id[novel_id]["novelty_status"] == "NOVEL_ZERO_LITERATURE", f"Expected NOVEL_ZERO_LITERATURE for {novel_id}, got {by_id[novel_id]}"
        assert by_id[novel_id]["has_func_note_in_clinvar"] is False
        assert by_id[novel_id]["gnomad_ac"] == 0
    for ambry_lag_id in ["1730083", "3451117", "3221553", "2587789"]:
        assert by_id[ambry_lag_id]["has_func_note_in_clinvar"] is True, f"Expected has_func_note_in_clinvar=True for {ambry_lag_id}"
        assert by_id[ambry_lag_id]["novelty_status"] == "CLINVAR_FUNCTIONAL_LAG", f"Expected CLINVAR_FUNCTIONAL_LAG for {ambry_lag_id}"
    assert by_id["1253165"]["rsid"] == "rs11212579" and by_id["1253165"]["gnomad_ac"] > 70000

    adf = pd.DataFrame(audit_rows)
    adf.to_csv(OUT_DIR / "atm_novelty_and_clinical_audit.tsv", sep="\t", index=False)
    with open(OUT_DIR / "atm_novelty_and_clinical_audit.json", "w") as f:
        json.dump(audit_rows, f, indent=2)
    print("\n=== NOVELTY AUDIT SUMMARY (ALL 41 V2 VARIANTS) ===")
    print(adf["novelty_status"].value_counts().to_string())


if __name__ == "__main__":
    main()
