# /// script
# requires-python = ">=3.11"
# dependencies = [
#   "requests>=2.31",
# ]
# ///
"""
Step 5A (Layer 2 Standalone Orthogonal Clinical & Population Verification):
100% self-contained (zero external plugin dependencies). For EVERY variant in
`data/alphagenome/v2_splicing/atm_v2_splicing_results.json` (including all
controls and newly discovered 1-based Tier 1/2/3 candidates):
  1. Queries NCBI ClinVar E-utilities `esummary` (batch) -> `data/clinvar/atm_v2_summary.json`
  2. Queries NCBI ClinVar E-utilities `efetch` VCV XML (per variant) -> `data/clinvar/evidence/clinvar_<id>.json`
  3. Queries gnomAD v4 GraphQL API (`gnomad_r4`) -> `data/gnomad/variants/gnomad_<chrom>-<pos>-<ref>-<alt>.json`
Raises hard errors on network/API failure (never silently fabricates AC=0!).
"""

import json
import time
import xml.etree.ElementTree as ET
from pathlib import Path
import requests

WORKDIR = Path(__file__).resolve().parent.parent
V2_JSON = WORKDIR / "data/alphagenome/v2_splicing/atm_v2_splicing_results.json"
CV_DIR = WORKDIR / "data/clinvar"
EV_DIR = CV_DIR / "evidence"
GN_DIR = WORKDIR / "data/gnomad/variants"
EV_DIR.mkdir(parents=True, exist_ok=True)
GN_DIR.mkdir(parents=True, exist_ok=True)

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
GNOMAD_API = "https://gnomad.broadinstitute.org/api"

GNOMAD_QUERY = """
query VariantFreq($vid: String!) {
  variant(variantId: $vid, dataset: gnomad_r4) {
    variant_id
    rsids
    exome { ac an af homozygote_count faf95 { popmax } }
    genome { ac an af homozygote_count faf95 { popmax } }
  }
}
"""


def fetch_clinvar_summaries(ids: list[str]) -> list[dict]:
    out = []
    for i in range(0, len(ids), 25):
        chunk = ids[i:i + 25]
        url = f"{EUTILS}/esummary.fcgi"
        params = {"db": "clinvar", "id": ",".join(chunk), "retmode": "json"}
        for attempt in range(4):
            r = requests.get(url, params=params, timeout=30)
            if r.status_code == 200:
                res = r.json().get("result", {})
                for cid in chunk:
                    it = res.get(str(cid))
                    if not it:
                        raise RuntimeError(f"ClinVar esummary missing ID {cid}")
                    germline = it.get("germline_classification") or {}
                    clnsig = germline.get("description") or (it.get("clinical_significance") or {}).get("description", "")
                    revstat = germline.get("review_status") or (it.get("clinical_significance") or {}).get("review_status", "")
                    out.append({
                        "variant_id": str(cid),
                        "title": it.get("title", ""),
                        "clinical_significance": clnsig,
                        "review_status": revstat,
                        "variation_type": it.get("obj_type", ""),
                    })
                break
            time.sleep(1.5 * (attempt + 1))
        else:
            raise RuntimeError(f"ClinVar esummary failed for chunk {chunk}")
        time.sleep(0.4)
    return out


def fetch_clinvar_evidence(cid: str) -> dict:
    url = f"{EUTILS}/efetch.fcgi"
    params = {"db": "clinvar", "rettype": "vcv", "is_variationid": "true", "id": str(cid)}
    for attempt in range(4):
        r = requests.get(url, params=params, timeout=40)
        if r.status_code == 200 and "<VariationArchive" in r.text:
            root = ET.fromstring(r.text)
            rsid = None
            for xref in root.findall(".//SimpleAllele/XRefList/XRef"):
                if xref.attrib.get("DB") == "dbSNP" and xref.attrib.get("ID"):
                    rsid = f"rs{xref.attrib['ID']}"
                    break
            pmids = sorted({
                el.text.strip()
                for el in root.findall(".//Citation/ID")
                if el.attrib.get("Source") == "PubMed" and el.text and el.text.strip().isdigit()
            })
            subs = []
            for scv in root.findall(".//ClinicalAssertionList/ClinicalAssertion"):
                submitter = scv.attrib.get("SubmitterName") or ""
                if not submitter:
                    sub_el = scv.find(".//ClinVarSubmissionID")
                    if sub_el is not None:
                        submitter = sub_el.attrib.get("submitter", "")
                cls_el = scv.find(".//Classification/GermlineClassification")
                if cls_el is None:
                    cls_el = scv.find(".//Interpretation/Description")
                cls = (cls_el.text or "").strip() if cls_el is not None else ""
                notes = [
                    (c.text or "").strip()
                    for c in scv.findall(".//Classification/Comment") + scv.findall(".//Interpretation/Comment")
                    if c.text and c.text.strip()
                ]
                subs.append({
                    "submitter_name": submitter,
                    "classification": cls,
                    "curator_notes": " ".join(notes) if notes else None,
                })
            return {
                "variant_id": str(cid),
                "allele_info": {"dbsnp_rsid": rsid},
                "citation_references": pmids,
                "submissions": subs,
            }
        time.sleep(1.5 * (attempt + 1))
    raise RuntimeError(f"ClinVar efetch VCV XML failed for {cid}")


def fetch_gnomad_v4(gn_vid: str) -> dict:
    for attempt in range(4):
        r = requests.post(
            GNOMAD_API,
            json={"query": GNOMAD_QUERY, "variables": {"vid": gn_vid}},
            headers={"Content-Type": "application/json"},
            timeout=30,
        )
        if r.status_code == 200:
            payload = r.json()
            if "data" in payload:
                payload["queried"] = True
                return payload
        time.sleep(1.5 * (attempt + 1))
    raise RuntimeError(f"gnomAD v4 GraphQL query failed for {gn_vid}")


def main():
    v2_records = json.load(open(V2_JSON))
    ids = [str(r["clinvar_id"]) for r in v2_records]
    print(f"Fetching standalone ClinVar + gnomAD v4 evidence for {len(v2_records)} v2 variants...", flush=True)

    summaries = fetch_clinvar_summaries(ids)
    (CV_DIR / "atm_v2_summary.json").write_text(json.dumps(summaries, indent=2) + "\n")
    print(f"Wrote {CV_DIR / 'atm_v2_summary.json'} ({len(summaries)} variants)", flush=True)

    for idx, rec in enumerate(v2_records, 1):
        cid = str(rec["clinvar_id"])
        chrom, pos_s, alleles = rec["variant"].split(":")
        ref_a, alt_a = alleles.split(">")
        gn_vid = f"{chrom.replace('chr', '')}-{pos_s}-{ref_a}-{alt_a}"

        ev_file = EV_DIR / f"clinvar_{cid}.json"
        if not ev_file.exists():
            ev = fetch_clinvar_evidence(cid)
            ev_file.write_text(json.dumps(ev, indent=2) + "\n")
            ev_st = "FETCHED"
            time.sleep(0.4)
        else:
            ev_st = "CACHED"

        gn_file = GN_DIR / f"gnomad_{gn_vid}.json"
        if not gn_file.exists():
            gn = fetch_gnomad_v4(gn_vid)
            gn_file.write_text(json.dumps(gn, indent=2) + "\n")
            gn_st = "FETCHED"
            time.sleep(0.35)
        else:
            gn_st = "CACHED"

        print(f"  [{idx}/{len(v2_records)}] ClinVar {cid} ({ev_st}) | gnomAD {gn_vid} ({gn_st})", flush=True)

    print("ALL CLINVAR & GNOMAD V4 EVIDENCE VERIFIED!", flush=True)


if __name__ == "__main__":
    main()
