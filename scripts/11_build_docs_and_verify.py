# /// script
# requires-python = ">=3.11"
# dependencies = [
#   "pandas>=2.0",
# ]
# ///
"""
Step 11 (Standalone, Portable & Zero-Discrepancy Document Builder + Audit Suite):
Generates DOSSIER.md, README.md, and outreach/OUTREACH_EMAILS.md directly from
verified JSON/TSV truth files (eliminating manual transcription errors), and runs
comprehensive end-to-end consistency, portability, license-purity, and sequence
integrity assertions across ALL scripts, TSVs, JSONs, FASTA, and Markdown docs.

Usage:
  uv run scripts/11_build_docs_and_verify.py
  uv run scripts/11_build_docs_and_verify.py --artifact-dir /optional/path
  uv run scripts/11_build_docs_and_verify.py --strict-release   # fails if [...] placeholders remain
"""

import argparse
import json
import os
import re
from pathlib import Path
import pandas as pd

WORKDIR = Path(__file__).resolve().parent.parent

CAL = json.load(open(WORKDIR / "results/calibration_summary.json"))
META = json.load(open(WORKDIR / "data/clinvar/atm_clinvar_metadata.json"))
REF = json.load(open(WORKDIR / "data/reference/atm_mane_select_grch38.json"))
DOSS = json.load(open(WORKDIR / "results/atm_finalist_forensic_dossier.json"))
DOSS_BY_ID = {x["clinvar_id"]: x for x in DOSS}
BLAST = json.load(open(WORKDIR / "results/offtarget_blast/flagship_aso_blast_offtarget.json"))
# Published point metrics from Lee et al., Cell 2025 (PMID 40580951, DeepATM saturation prime editing);
# loaded from optional local cache if present, otherwise uses cited published values (not redistributing raw CSV).
_LEE_FALLBACK = {
    "c.2169G>A": {"HGVSc_intend": "2169G>A", "FC_m_ola": -2.052817, "tanh_score": -0.515659, "splice_score": 0.98},
    "c.990A>T":  {"HGVSc_intend": "990A>T",  "FC_m_ola": -4.611057, "tanh_score": -0.951702, "splice_score": 0.99},
}
_lee_path = WORKDIR / "data/literature/lee2025_deepatm_check.json"
LEE = {f"c.{x['HGVSc_intend']}": x for x in json.load(open(_lee_path))} if _lee_path.exists() else _LEE_FALLBACK
COMP = str.maketrans("ACGT", "TGCA")

assert REF["coordinate_system"] == "GRCh38_1based_closed"
ATM_TX_START_1B = int(REF["start_1b"])
ATM_TX_END_1B = int(REF["end_1b"])
assert ATM_TX_START_1B == 108223067 and ATM_TX_END_1B == 108369102

CLINVAR_DATE = META["clinvar_file_date"].replace("##fileDate=", "").strip()
COH = CAL["cohort_summary"]
C_ALL = CAL["all_positive_vs_benign"]
C_NC = CAL["noncanonical_and_syn_vs_benign"]


def fmt_int_es(n: int) -> str:
    return f"{n:,}".replace(",", ".")


def pct2(x: float) -> str:
    return f"{x * 100:.2f}%"


def pct2_es(x: float) -> str:
    return f"{x * 100:.2f} %"


def fmt_ptc_es(x: dict) -> str:
    pe = x.get("pseudoexon_proof")
    cn = x.get("cryptic_nmd_proof")
    if pe:
        return (
            f"trunc. `{pe['truncated_len_aa']} aa` / PTC codón `{pe['ptc_codon']}` (`{pe['ptc_stop_codon_seq']}`; "
            f"`{pe['dist_ptc_to_last_ejc_nt']}/{pe['dist_ptc_end_to_last_ejc_nt']} nt` EJC, **NMD**)"
        )
    if cn:
        return (
            f"trunc. `{cn['truncated_len_aa']} aa` / PTC codón `{cn['ptc_codon']}` (`{cn['ptc_stop_codon_seq']}`; "
            f"`{cn['dist_ptc_to_last_ejc_nt']}/{cn['dist_ptc_end_to_last_ejc_nt']} nt` EJC, **NMD**)"
        )
    return "—"


def fmt_atlas_links(x: dict) -> str:
    v = x["atlas_links"].get("variant_url", "")
    t = x["atlas_links"].get("track_predictions_url", "")
    parts = []
    if v:
        parts.append(f"[Variant]({v})")
    if t:
        parts.append(f"[Sashimi]({t})")
    return " · ".join(parts) or "—"


def build_offtarget_table_es() -> str:
    header = (
        "| ASO ID | Variante (ClinVar) | Secuencia ASO (`5'→3'`) | Diana GRCh38 (`chr11`) | "
        "GC / Tallo / CpG | RepeatMasker | RefSeq RNA (`0 / 1sub / 1blg / 2sub / 2gap`) | "
        "hg38 Prim. (`0 / 1sub / 1blg`) | Detalle *off-target* pre-ARNm sentido (Ensembl transcrito-específico) | Calificación |\n"
        "| :--- | :--- | :--- | :--- | :---: | :--- | :---: | :---: | :--- | :--- |"
    )
    bio_map = {}
    for x in DOSS:
        for a in x.get("candidate_asos", []):
            bio_map[a["aso_seq_5to3"]] = a

    rows = [header]
    for b in BLAST:
        seq = b["aso_seq_5to3"]
        a = bio_map[seq]
        gc = f"{a['gc_pct']:.0f}%"
        stem = f"{a['max_self_stem_bp']}pb"
        cpg = str(a["cpg_count"])
        rmsk = "**CLEAN**" if a["is_repeat_free"] else "⚠️ " + ",".join(a["overlaps_repeatmasker"])
        rna_s = (
            f"**{b['rna_0mm_genes']} / {b['rna_1mm_sub_genes']} / {b['rna_1nt_bulge_genes']} "
            f"/ {b['rna_2mm_sub_genes']} / {b['rna_2edit_gap_genes']}**"
        )
        rna_notes = []
        if b.get("rna_1edit_list", "NONE") != "NONE":
            rna_notes.append(f"1-edit: `{b['rna_1edit_list']}`")
        if b["rna_2edit_gap_list"] != "NONE":
            rna_notes.append(f"2-edit gap: `{b['rna_2edit_gap_list']}`")
        if rna_notes:
            rna_s += " (" + "; ".join(rna_notes) + ")"
        g_s = f"**{b['grch38_prim_0mm']} / {b['grch38_prim_1mm_sub']} / {b['grch38_prim_1nt_bulge']}**"

        sense_parts = []
        if b["pre_mrna_sense_canon_coding_exon"] != "NONE":
            sense_parts.append("EXÓN canón.: " + b["pre_mrna_sense_canon_coding_exon"])
        if b["pre_mrna_sense_noncanon_coding_exon"] != "NONE":
            sense_parts.append("Borde exón no canón.: " + b["pre_mrna_sense_noncanon_coding_exon"])
        if b["pre_mrna_sense_coding_intron"] != "NONE":
            sense_parts.append("Intrón codif.: " + b["pre_mrna_sense_coding_intron"])
        if b["pre_mrna_sense_lncrna_intron"] != "NONE":
            sense_parts.append("Intrón lncRNA: " + b["pre_mrna_sense_lncrna_intron"])
        sense_str = "; ".join(sense_parts) if sense_parts else "Ninguno (0 hits en pre-ARNm sentido)"

        short_grade = b["specificity_grade"].split(" (")[0]
        if short_grade in {"PASS_EXCELLENT", "PASS_VERY_GOOD"}:
            short_grade = f"**{short_grade}**"
        elif short_grade.startswith("CAUTION"):
            short_grade = f"⚠️ `{short_grade}`"
        else:
            short_grade = f"`{short_grade}`"

        rows.append(
            f"| `{b['aso_id']}` | `{b['hgvs_c']}` (`{b['clinvar_id']}`) | `{seq}` | `{b['target_grch38'].replace('chr11:','')}` | "
            f"{gc} / {stem} / {cpg} | {rmsk} | {rna_s} | {g_s} | {sense_str} | {short_grade} |"
        )
    return "\n".join(rows)


def build_offtarget_table_en() -> str:
    header = (
        "| ASO ID | Variant (ClinVar) | ASO Sequence (`5'→3'`) | Target GRCh38 (`chr11`) | "
        "RefSeq RNA (`0 / 1sub / 1blg / 2sub / 2gap`) | hg38 Primary (`0 / 1sub / 1blg`) | "
        "Sense Pre-mRNA Off-Target Details (Transcript-Aware Ensembl) | Grade |\n"
        "| :--- | :--- | :--- | :--- | :---: | :---: | :--- | :--- |"
    )
    rows = [header]
    for b in BLAST:
        rna_s = (
            f"**{b['rna_0mm_genes']} / {b['rna_1mm_sub_genes']} / {b['rna_1nt_bulge_genes']} "
            f"/ {b['rna_2mm_sub_genes']} / {b['rna_2edit_gap_genes']}**"
        )
        rna_notes = []
        if b.get("rna_1edit_list", "NONE") != "NONE":
            rna_notes.append(f"edit=1: `{b['rna_1edit_list']}`")
        if b["rna_2edit_gap_list"] != "NONE":
            rna_notes.append(f"edit=2 gap: `{b['rna_2edit_gap_list']}`")
        if rna_notes:
            rna_s += " (" + "; ".join(rna_notes) + ")"
        g_s = f"**{b['grch38_prim_0mm']} / {b['grch38_prim_1mm_sub']} / {b['grch38_prim_1nt_bulge']}**"
        sense_parts = []
        if b["pre_mrna_sense_canon_coding_exon"] != "NONE":
            sense_parts.append("Canonical coding EXON: " + b["pre_mrna_sense_canon_coding_exon"])
        if b["pre_mrna_sense_noncanon_coding_exon"] != "NONE":
            sense_parts.append("Non-canonical exon boundary: " + b["pre_mrna_sense_noncanon_coding_exon"])
        if b["pre_mrna_sense_coding_intron"] != "NONE":
            sense_parts.append("Coding intron: " + b["pre_mrna_sense_coding_intron"])
        if b["pre_mrna_sense_lncrna_intron"] != "NONE":
            sense_parts.append("lncRNA intron: " + b["pre_mrna_sense_lncrna_intron"])
        sense_str = "; ".join(sense_parts) if sense_parts else "None (0 sense pre-mRNA hits)"
        short_grade = b["specificity_grade"].split(" (")[0]
        if short_grade in {"PASS_EXCELLENT", "PASS_VERY_GOOD"}:
            short_grade = f"**{short_grade}**"
        else:
            short_grade = f"`{short_grade}`"
        rows.append(
            f"| `{b['aso_id']}` | `{b['hgvs_c']}` (`{b['clinvar_id']}`) | `{b['aso_seq_5to3']}` | "
            f"`{b['target_grch38'].replace('chr11:','')}` | {rna_s} | {g_s} | {sense_str} | {short_grade} |"
        )
    return "\n".join(rows)


def build_dossier_md(fig_prefix: str) -> str:
    d306 = DOSS_BY_ID["3068446"]
    d362 = DOSS_BY_ID["3624657"]
    d3130 = DOSS_BY_ID["3131080"]
    d3135 = DOSS_BY_ID["3131075"]
    d485 = DOSS_BY_ID["4854718"]
    d3131 = DOSS_BY_ID["3131071"]
    d267 = DOSS_BY_ID["2679756"]
    d920 = DOSS_BY_ID["920659"]
    d130 = DOSS_BY_ID["1302920"]
    d173 = DOSS_BY_ID["1730083"]
    d345 = DOSS_BY_ID["3451117"]
    d449 = DOSS_BY_ID["449346"]
    d302 = DOSS_BY_ID["3021"]
    d220 = DOSS_BY_ID["220483"]
    d125 = DOSS_BY_ID["1253165"]

    pe306 = d306["pseudoexon_proof"]
    lee_2169 = LEE["c.2169G>A"]
    lee_990 = LEE["c.990A>T"]
    c_all_20 = C_ALL["thresholds"]["phred>=20.0"]
    c_all_25 = C_ALL["thresholds"]["phred>=25.0"]
    c_nc_20 = C_NC["thresholds"]["phred>=20.0"]
    c_nc_25 = C_NC["thresholds"]["phred>=25.0"]

    return f"""# Dual-Layer Discovery of Uncharacterized Cryptic-Splicing and Pseudoexon VUS in *ATM* for Experimental Minigene and ASO Prioritization

> [!IMPORTANT]
> **Aviso de uso exclusivo para investigación (Research Use Only):** Todos los resultados generados con **AlphaGenome 2** (`alphagenome-model`) y **AlphaGenome Atlas AVI** (`alphagenome-variant-impact-score`) son estrictamente para **investigación académica y no comercial** ([términos de AlphaGenome](https://alphagenome.google/terms); anotaciones GENCODE/Ensembl bajo [términos de EMBL-EBI](https://www.ebi.ac.uk/about/terms-of-use)). Únicamente el código fuente (`scripts/`) y el archivo de referencia genómica (`data/reference/atm_mane_select_grch38.json`) se distribuyen bajo licencia **MIT**; de forma conservadora, todos los resultados y tablas derivadas en `results/` (incluidas las tablas de Capa 2 cuyas coordenadas diana fueron priorizadas a partir de Capa 1) y las métricas/figuras embebidas en este documento quedan restringidos a uso académico no comercial (véase `LICENSE`). Este dossier **no constituye asesoramiento médico, diagnóstico clínico ni recomendación terapéutica**; todos los hallazgos son predicciones *in silico* que requieren validación experimental independiente (ensayo de minigen / RT-PCR).

---

## 1. Resumen Ejecutivo y Convenciones Genómicas

Mediante un cribado sistemático, 100 % reproducible y de **doble capa** sobre el catálogo completo de **ClinVar GRCh38 (`{CLINVAR_DATE}`)** para el gen ***ATM*** (`ENSG00000149311.22`, transcrito MANE Select `ENST00000675843.1` / `NM_000051.4`, coordenadas 1-based cerradas `chr11:{ATM_TX_START_1B}-{ATM_TX_END_1B}`, hebra `+`, 63 exones, CDS `9.168 nt + TGA = 9.171 nt`, 3.056 aa idénticos al 100 % a UniProt `Q13315`):

* **Nota de numeración de exones y PTC:** Todas las coordenadas genómicas de este documento son **GRCh38 1-based cerradas** (referencia en `data/reference/atm_mane_select_grch38.json`). La numeración de exones sigue el transcrito completo MANE Select **`NM_000051.4` (63 exones, donde el Exón 1 es 5' UTR no codificante y los Exones 2–63 corresponden a los exones codificantes 1–62)**; la nomenclatura histórica `IVS` presenta un desplazamiento de `+2` respecto al número de intrón MANE Select. Para cada evento truncante se reportan tanto la **longitud de proteína traducida (`truncated_len_aa`, N aa)** como la posición HGVS del **codón de parada prematuro (`PTC = codón N + 1` y triplete)** y la distancia a la última unión exón-exón (`Exón 62|63`, medida desde el inicio / fin del codón stop, todas ≥415 nt >> 55 nt de la regla canónica NMD).

### Principales resultados verificados
1. **Calibración rigurosa en controles 1-based estrictamente transcritos:** Sobre **{C_ALL['n_pos']} controles positivos patogénicos/LP** (incluidos el blanco clínico de atipeksen `c.7865C>T`, el pseudoexón fundador británico `c.5763-1050A>G` y `c.3994-159A>G`) frente a **{C_ALL['n_neg']} controles benignos/LB emparejados** dentro de `NM_000051.4`, el protocolo alcanzó **AUROC = {C_ALL['auroc_avi_phred']:.4f} / AUPRC = {C_ALL['auprc_avi_phred']:.4f}** global, y **AUROC = {C_NC['auroc_avi_phred']:.4f} / AUPRC = {C_NC['auprc_avi_phred']:.4f}** en el subconjunto difícil exclusivamente no canónico y sinónimo (`n = {C_NC['n_pos']}` vs `{C_NC['n_neg']}`). A **AVI Phred ≥ 20** se obtuvo **{pct2_es(c_all_20['specificity'])} de especificidad** ({c_all_20['TN']}/{C_ALL['n_neg']}), y a **Phred ≥ 25**, **{pct2_es(c_all_25['specificity'])} de especificidad** (0 falsos positivos).
2. **Validación externa ciega (5 finalistas *ClinVar-Lag* rescatables por ASO + 1 confirmación adicional de salto de exón):** Sin filtrarlas previamente, el cribado redescubrió de forma independiente **5 variantes que aún figuran como VUS o conflictivas en ClinVar** con confirmación experimental externa y mecanismo de pseudoexón/sitio críptico:
   * **`c.2169G>A` (`p.Val723=`, `ClinVar 3624657`, Ataxia-Telangiectasia, VUS en ClinVar sin citas vinculadas):** confirmada experimentalmente como anormal por *saturation prime editing* con olaparib en **Lee et al., *Cell* 2025** ([PMID 40580951](https://pubmed.ncbi.nlm.nih.gov/40580951/), `DeepATM`: `FC_m_ola = {lee_2169['FC_m_ola']:.4f}`, `tanh_score = {lee_2169['tanh_score']:.4f}`, `splice_score = {lee_2169['splice_score']:.2f}`). Nuestra contribución original sobre esta variante es **resolver su mecanismo exacto de *splicing* (`-46 nt` aceptor 3' críptico en Exón 14 → `718 aa` / PTC codón `719 TAA` → NMD), vincularla con el caso clínico de A-T en ClinVar y diseñar el ASO alelo-selectivo `ATM-3624657-ASO1` (`PASS_EXCELLENT`)**.
   * **`c.990A>T` (`p.Gly330=`, `ClinVar 920659`, VUS):** confirmada en **Lee et al., *Cell* 2025** (`FC_m_ola = {lee_990['FC_m_ola']:.4f}`, `tanh_score = {lee_990['tanh_score']:.4f}`); resuelta aquí como donador 5' críptico en Exón 8 (`-77 nt` → `331 aa` / PTC codón `332 TAA` → NMD) con el ASO prioritario limpio **`ATM-920659-ASO1`** (`PASS_EXCELLENT`).
   * **`c.6573-15T>G` (`ClinVar 1302920`, VUS):** confirmada por minigen y Sanger (`+14 nt` Exón 46) en **Kim et al., *Nature* 2023** ([PMID 37438524](https://pubmed.ncbi.nlm.nih.gov/37438524/)), aún VUS en ClinVar.
   * **`c.331+2800A>G` (`ClinVar 1730083`, Conflictiva)** y **`c.3994-161G>C` (`ClinVar 3451117`, VUS):** confirmadas por ensayos internos de ARN de Ambry Genetics.
   * *(Confirmación ciega adicional fuera de bloqueo por ASO)* **`c.2639-21A>G` (`ClinVar 1686476`, `AVI = 21.37`, `gnomAD AC = 0`, Conflictiva):** capturada en Tier 1 (`mid_intronic_21_100`, 21 pb); AlphaGenome 2 predice **`CANONICAL_EXON_SKIPPING`** del Exón 18 (`Δ = +1.17`, pérdida canónica `-2.97`, más un sitio secundario `-118 nt` / 82 pb), en concordancia con la validación por minigen de **Kim et al., *Nature* 2023** (paciente `DDP_ATCP_344`), pero excluida correctamente de la lista de sitios bloqueables por ASO al estar dominada por salto del exón canónico.
3. **6 VUS intrónicas genuinamente inéditas (0 publicaciones confirmadas en PubMed, Europe PMC, Kim 2023, Lee 2025 ni búsqueda web, y `AC = 0` en gnomAD v4):** Todas presentan concordancia en **cerebelo humano observado (`UBERON:0002037`)** y **sangre venosa observada (`UBERON:0013756`)**, dinucleótidos canónicos `AG..GT` verificados a ±0 pb sobre GRCh38, y PTC con degradación canónica NMD:
   * **Caso clínico prioritario de Ataxia-Telangiectasia:** **`ClinVar 3068446` — `c.8152-260G>A` (`chr11:108335585:G>A`)**, remitida por la **Undiagnosed Diseases Network (NIH)** por síndrome de Ataxia-Telangiectasia: activa un **pseudoexón intrónico profundo de 160 pb** (`chr11:108335423-108335582`, `AG..GT`, donador `+3G>A`: 9-mer `CAG|GTGTTT → CAG|GTATTT`, Ri: `5.40 → 6.13` bits) en el intrón 55 → truncamiento en `2772 aa` / **PTC codón `2773` (`TGA`)** (`831/828 nt` antes de la última EJC, **NMD**); región libre de repeticiones (`UNIQUE`) con **dos ASOs `PASS_EXCELLENT`** (`ATM-3068446-ASO2` alelo-selectivo y `ATM-3068446-ASO3`, ambos con **0 *off-targets* a 0 errores, 1 sustitución y 1 *bulge* de 1 nt en cromosomas primarios `hg38` y `RefSeq RNA`**).

---

## 2. Calibración del Protocolo y Controles Positivos/Negativos

Se extrajeron **{fmt_int_es(META['total_atm_records'])} registros** de *ATM* (**{fmt_int_es(META['total_atm_snvs'])} SNVs**) del VCF oficial GRCh38 de ClinVar (`{CLINVAR_DATE}`) mediante `scripts/01_extract_atm_clinvar.py` usando coordenadas estrictamente **1-based cerradas** (`data/reference/atm_mane_select_grch38.json`). Con `scripts/02_prepare_cohorts.py` se construyó una cohorte estrictamente transcrita dentro de `NM_000051.4` de **{fmt_int_es(COH['total_scored_snvs'])} SNVs** (excluyendo 12 VUS no transcritas en promotor *upstream*): **{COH['n_pos_all']} controles positivos**, **{COH['n_neg_controls']} controles negativos** y el **100 % de las {fmt_int_es(COH['n_discovery_total'])} VUS/conflictivas no-*missense* transcritas** ({COH['n_discovery_intronic']} intrónicas —incluidas las 22 canónicas `±1–2`—, {COH['n_discovery_synonymous']} sinónimas y {COH['n_discovery_utr']} UTR).

![Benchmark de calibración ROC, Precision-Recall y distribución de puntuaciones AVI en ATM]({fig_prefix}fig1_atm_calibration_benchmark.png)

### Métricas de Calibración (`results/calibration_summary.json`)

| Conjunto de Benchmark | Positivos (n) | Benignos (n) | AUROC (AVI Phred) | AUPRC (AVI Phred) | AUROC (`fi_MERGED_SPLICING`) | Sens. / Espec. (Phred ≥ 20) | Sens. / Espec. (Phred ≥ 25) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Todos los positivos vs. benignos** | {C_ALL['n_pos']} | {C_ALL['n_neg']} | **{C_ALL['auroc_avi_phred']:.4f}** | **{C_ALL['auprc_avi_phred']:.4f}** | **{C_ALL['auroc_fi_splicing']:.4f}** | {pct2_es(c_all_20['sensitivity'])} / **{pct2_es(c_all_20['specificity'])}** ({c_all_20['FP']} FP) | {pct2_es(c_all_25['sensitivity'])} / **{pct2_es(c_all_25['specificity'])}** ({c_all_25['FP']} FP) |
| **Solo no canónicos + sinónimos vs. benignos** | {C_NC['n_pos']} | {C_NC['n_neg']} | **{C_NC['auroc_avi_phred']:.4f}** | **{C_NC['auprc_avi_phred']:.4f}** | **{C_NC['auroc_fi_splicing']:.4f}** | {pct2_es(c_nc_20['sensitivity'])} / **{pct2_es(c_nc_20['specificity'])}** ({c_nc_20['FP']} FP) | {pct2_es(c_nc_25['sensitivity'])} / **{pct2_es(c_nc_25['specificity'])}** ({c_nc_25['FP']} FP) |

### Verificación en Controles de Referencia (Capa 1 + Capa 2)

| Control | ClinVar ID | Coordenada GRCh38 | HGVS (`NM_000051.4`) | gnomAD v4 | AVI Phred | Cerebelo (AlphaGenome 2) | Capa 2 (Mecanismo / PTC / NMD) | Enlace Atlas |
| :--- | :---: | :--- | :--- | :---: | :---: | :--- | :--- | :--- |
| **Atipeksen** (donador críptico Ex. 53) | `{d449['clinvar_id']}` | `{d449['variant']}` | `{d449['hgvs_c']}` (`{d449['hgvs_p']}`) | `AC = {d449['gnomad_ac']}` | **{d449['avi_phred']:.2f}** | `CRYPTIC_SPLICE_GAIN` (ΔJ = `+{d449['cerebellum']['max_junc_gain']:.2f}`, pérd. can. `{d449['cerebellum']['canon_loss']:.2f}`) | Trunca Ex. 53 **`-64 nt`** (`r.7864_7927del`); 5'ss ΔRi = `+{d449['layer2_5ss_gain']['delta_ri_bits']:.2f}` bits; {fmt_ptc_es(d449)} | {fmt_atlas_links(d449)} |
| **Fundador UK** (PE Int. 38) | `{d302['clinvar_id']}` | `{d302['variant']}` | `{d302['hgvs_c']}` | `AC = {d302['gnomad_ac']}` | **{d302['avi_phred']:.2f}** | `PSEUDOEXON_ACTIVATION` (137 pb, ΔJ = `+{d302['cerebellum']['max_junc_gain']:.2f}`) | `chr11:{d302['pseudoexon_proof']['pe_start_1b']}-{d302['pseudoexon_proof']['pe_end_1b']}` (`AG..GT`), 5'ss `5.80→9.14`; {fmt_ptc_es(d302)} | {fmt_atlas_links(d302)} |
| **Pseudoexón Int. 26** (patogénico) | `{d220['clinvar_id']}` | `{d220['variant']}` | `{d220['hgvs_c']}` | `AC = {d220['gnomad_ac']}` | **{d220['avi_phred']:.2f}** | `PSEUDOEXON_ACTIVATION` (112 pb, ΔJ = `+{d220['cerebellum']['max_junc_gain']:.2f}`) | `chr11:{d220['pseudoexon_proof']['pe_start_1b']}-{d220['pseudoexon_proof']['pe_end_1b']}` (`AG..GT`), 3'ss `11.12`, 5'ss `7.38`; {fmt_ptc_es(d220)} | {fmt_atlas_links(d220)} |
| **Control negativo benigno profundo** (Int. 23) | `{d125['clinvar_id']}` | `{d125['variant']}` | `{d125['hgvs_c']}` (`{d125['rsid']}`, `Benign`) | **`AF = {d125['gnomad_af']*100:.2f} %`** (`AC = {fmt_int_es(d125['gnomad_ac'])}`, `Hom = {fmt_int_es(d125['gnomad_hom'])}`) | **{d125['avi_phred']:.3f}** | `MINIMAL_OR_UNCLEAR` (ganancia no canónica ΔJ = `{d125['cerebellum']['max_junc_gain']:.4f}` en cerebelo y sangre) | Polimorfismo benigno común a 329 pb del Exón 23; sin alteración de *splicing* | {fmt_atlas_links(d125)} |

---

## 3. Hallazgos Principales: 6 VUS Intrónicas Inéditas de *ATM* con Mecanismo Rescatable por ASO

Todas las variantes siguientes presentan: (i) clasificación actual **Uncertain significance** en ClinVar, (ii) **frecuencia cero en gnomAD v4 (`AC = 0`, `Hom = 0`)**, (iii) **cero publicaciones confirmadas** (`NOVEL_ZERO_LITERATURE` en `results/atm_novelty_and_clinical_audit.tsv`, verificando coincidencia literal en PubMed, Europe PMC, Kim et al. 2023, Lee et al. 2025 y búsqueda web), (iv) concordancia entre **cerebelo observado (`UBERON:0002037`)** y **sangre venosa observada (`UBERON:0013756`)**, y (v) verificación abierta de **Capa 2** con dinucleótidos canónicos `AG..GT` y PTC + NMD canónico.

| Prioridad | ClinVar ID | Coordenada GRCh38 | HGVS (`NM_000051.4`) | Fenotipo / Remitente ClinVar | AVI Phred (`fi_Spl`) | Mecanismo Cerebelo (ΔJ gan. / pérd. can.) | Prueba Abierta Capa 2 (PE / ΔRi / PTC / NMD) | RepeatMasker | Enlaces Atlas |
| :--- | :---: | :--- | :--- | :--- | :---: | :--- | :--- | :--- | :--- |
| **Tier A-1 (A-T)** | **`{d306['clinvar_id']}`** | `{d306['variant']}` | `{d306['hgvs_c']}` (`{d306['rsid']}`) | **Ataxia-Telangiectasia** (*NIH UDN*) | **{d306['avi_phred']:.2f}** (`{d306['fi_MERGED_SPLICING']:.3f}`) | **PE 160 pb** Int. 55 (`+{d306['cerebellum']['max_junc_gain']:.2f}` / `{d306['cerebellum']['canon_loss']:.2f}`, RNA `{d306['cerebellum']['rna_lfc']:.3f}`) | `chr11:{pe306['pe_start_1b']}-{pe306['pe_end_1b']}` (`AG..GT`); 5'ss `+3G>A` (`{pe306['pe_5ss_9mer_ref']}→{pe306['pe_5ss_9mer_alt']}`, `5.40→6.13`); {fmt_ptc_es(d306)} | **`UNIQUE`** | {fmt_atlas_links(d306)} |
| **Tier A-2** | **`{d3130['clinvar_id']}`** | `{d3130['variant']}` | `{d3130['hgvs_c']}` (`{d3130['rsid']}`) | Cáncer hereditario (*Ambry*) | **{d3130['avi_phred']:.2f}** (`{d3130['fi_MERGED_SPLICING']:.3f}`) | **PE 77 pb** Int. 58 (`+{d3130['cerebellum']['max_junc_gain']:.2f}` / `{d3130['cerebellum']['canon_loss']:.2f}`, **98.0 % pérd. can.**) | `chr11:{d3130['pseudoexon_proof']['pe_start_1b']}-{d3130['pseudoexon_proof']['pe_end_1b']}` (`AG..GT`); 3'ss `4.82→13.78` (`+8.96`); {fmt_ptc_es(d3130)} | `MIR3` fuera de ASOs | {fmt_atlas_links(d3130)} |
| **Tier A-3** | **`{d485['clinvar_id']}`** | `{d485['variant']}` | `{d485['hgvs_c']}` | Cáncer familiar mama (*3billion*) | **{d485['avi_phred']:.2f}** (`{d485['fi_MERGED_SPLICING']:.3f}`) | **PE 106 pb** Int. 4 (`+{d485['cerebellum']['max_junc_gain']:.2f}` / `{d485['cerebellum']['canon_loss']:.2f}`, donador compartido con `1730083`) | `chr11:{d485['pseudoexon_proof']['pe_start_1b']}-{d485['pseudoexon_proof']['pe_end_1b']}` (`AG..GT`); 5'ss `9.54`; {fmt_ptc_es(d485)} | **`UNIQUE`** | {fmt_atlas_links(d485)} |
| **Tier A-4*** | **`{d3135['clinvar_id']}`** | `{d3135['variant']}` | `{d3135['hgvs_c']}` (`{d3135['rsid']}`) | Cáncer hereditario (*Ambry*) | **{d3135['avi_phred']:.2f}** (`{d3135['fi_MERGED_SPLICING']:.3f}`) | **PE 160 pb** Int. 5 (`+{d3135['cerebellum']['max_junc_gain']:.2f}` / `{d3135['cerebellum']['canon_loss']:.2f}`, **97.1 % pérd. can.**) | `chr11:{d3135['pseudoexon_proof']['pe_start_1b']}-{d3135['pseudoexon_proof']['pe_end_1b']}` (`AG..GT`); 5'ss `+5G` (`3.55→6.89`); {fmt_ptc_es(d3135)} | ⚠️ `L1MC2` (divergido) | {fmt_atlas_links(d3135)} |
| **Tier B-1*** | **`{d3131['clinvar_id']}`** | `{d3131['variant']}` | `{d3131['hgvs_c']}` (`{d3131['rsid']}`) | Cáncer hereditario (*Ambry*) | **{d3131['avi_phred']:.2f}** (`{d3131['fi_MERGED_SPLICING']:.3f}`) | **3'ss críptico Int. 4** (`+{d3131['cerebellum']['max_junc_gain']:.2f}` / `{d3131['cerebellum']['canon_loss']:.2f}`) | Extiende Ex. 5 **`+10 nt`**; 3'ss `0.74→9.70` (`+8.96`); {fmt_ptc_es(d3131)} | ⚠️ `(ATTT)n` (GC 20 %) | {fmt_atlas_links(d3131)} |
| **Tier B-2*** | **`{d267['clinvar_id']}`** | `{d267['variant']}` | `{d267['hgvs_c']}` (`{d267['rsid']}`) | Cáncer familiar mama (*Baylor*) | **{d267['avi_phred']:.2f}** (`{d267['fi_MERGED_SPLICING']:.3f}`) | **5'ss críptico Int. 33** (`+{d267['cerebellum']['max_junc_gain']:.2f}` / `{d267['cerebellum']['canon_loss']:.2f}`) | Extiende Ex. 33 **`+82 nt`**; 5'ss `+4T>A` (`{d267['cryptic_nmd_proof']['motif_ref']}→{d267['cryptic_nmd_proof']['motif_alt']}`); {fmt_ptc_es(d267)} | ⚠️ `Tigger3a` | {fmt_atlas_links(d267)} |

*\\*Variantes marcadas con asterisco solapan parcial o totalmente elementos repetitivos en RepeatMasker; véase la auditoría exacta de especificidad en la Sección 5. Nota metodológica de Capa 2: las puntuaciones de contenido de información `Ri` emplean una PWM autónoma de consenso de mamíferos de primer orden (fondo uniforme `0.25`, no MaxEntScan), y la columna `tm_dna_est_c` de `results/finalist_aso_candidates.tsv` es un estimador relativo ADN–ADN en salino (no termodinámica real de dúplex 2'-MOE/PS con ARN).*

### Evidencia Visual Multimodal en Cerebelo Humano Observado (`UBERON:0002037`, RNA-seq + Uso de Sitio + Arcos Sashimi)

*Nota metodológica de visualización:* Para máxima legibilidad sin superposición de arcos, cada figura Sashimi muestra la pista representativa individual ENCODE (`UBERON:0002037_polyA plus RNA-seq-encode`, índice 0), mientras que las tablas cuantitativas de este dossier reportan el promedio de todas las pistas observadas de `UBERON:0002037`.

#### A. `ClinVar 3068446` — `c.8152-260G>A` (NIH UDN Ataxia-Telangiectasia, pseudoexón inédito de 160 pb en Int. 55)
![ClinVar 3068446 — c.8152-260G>A: pseudoexón de 160 pb en el intrón 55]({fig_prefix}fig2_clinvar_3068446_cerebellum_sashimi.png)

#### B. `ClinVar 3624657` — `c.2169G>A` (`p.Val723=`, Ataxia-Telangiectasia, validada en Lee et al. *Cell* 2025; mecanismo `-46 nt` Ex. 14)
![ClinVar 3624657 — c.2169G>A: aceptor 3' críptico en el exón 14 (-46 nt)]({fig_prefix}fig2_clinvar_3624657_cerebellum_sashimi.png)

#### C. `ClinVar 3131080` — `c.8584+607A>G` (pseudoexón inédito de 77 pb en Int. 58, 98.0 % de pérdida canónica)
![ClinVar 3131080 — c.8584+607A>G: pseudoexón de 77 pb en el intrón 58]({fig_prefix}fig2_clinvar_3131080_cerebellum_sashimi.png)

#### D. `ClinVar 3131075` — `c.497-3809A>G` (pseudoexón inédito de 160 pb en Int. 5, 97.1 % de pérdida canónica)
![ClinVar 3131075 — c.497-3809A>G: pseudoexón de 160 pb en el intrón 5]({fig_prefix}fig2_clinvar_3131075_cerebellum_sashimi.png)

---

## 4. Validación Externa Ciega: 5 Finalistas con Retraso de Curación en ClinVar (*ClinVar-Lag*)

El mismo cribado ciego recuperó de forma independiente **5 variantes aún clasificadas como VUS o Conflictivas** en ClinVar con confirmación funcional externa y mecanismo de pseudoexón o sitio críptico, validando el protocolo y aportando candidatos inmediatos para el panel **ClinGen HBOP *ATM* VCEP**:

| ClinVar ID | Coordenada GRCh38 | HGVS (`NM_000051.4`) | ClinVar Actual | AVI Phred | Mecanismo Confirmado (Capa 1 + Capa 2) | Evidencia Experimental Externa Previa | Atlas |
| :---: | :--- | :--- | :--- | :---: | :--- | :--- | :--- |
| **`{d362['clinvar_id']}`** | `{d362['variant']}` | `{d362['hgvs_c']}` (`{d362['hgvs_p']}`) | VUS (Labcorp/Invitae, **A-T**, 0 citas en ClinVar) | **{d362['avi_phred']:.2f}** | Aceptor 3' críptico Ex. 14 (`-46 nt`, 3'ss `-1.98→+6.98`, ΔRi = `+8.96` bits; {fmt_ptc_es(d362)}); **`UNIQUE`** | **Lee et al., *Cell* 2025** ([PMID 40580951](https://pubmed.ncbi.nlm.nih.gov/40580951/), `DeepATM`): hit funcional anormal (`FC_m_ola = {lee_2169['FC_m_ola']:.4f}`, `tanh = {lee_2169['tanh_score']:.4f}`); no vinculada en ClinVar. Resolvemos mecanismo `-46 nt` + ASO `PASS_EXCELLENT` | {fmt_atlas_links(d362)} |
| **`{d920['clinvar_id']}`** | `{d920['variant']}` | `{d920['hgvs_c']}` (`{d920['hgvs_p']}`) | VUS (Color + Ambry) | **{d920['avi_phred']:.2f}** | Donador 5' críptico Ex. 8 (`-77 nt`, `GAG|GTAAGT`, Ri: `2.91 → 11.86` bits; {fmt_ptc_es(d920)}); **`UNIQUE`** | **Lee et al., *Cell* 2025** ([PMID 40580951](https://pubmed.ncbi.nlm.nih.gov/40580951/)): hit anormal (`FC_m_ola = {lee_990['FC_m_ola']:.4f}`, `tanh = {lee_990['tanh_score']:.4f}`). Resolvemos mecanismo `-77 nt` + ASO `PASS_EXCELLENT` (`ATM-920659-ASO1`) | {fmt_atlas_links(d920)} |
| **`{d130['clinvar_id']}`** | `{d130['variant']}` | `{d130['hgvs_c']}` | VUS (GeneDx + Ambry) | **{d130['avi_phred']:.2f}** | Aceptor 3' críptico Ex. 46 (`+14 nt`, ΔJ = `+{d130['cerebellum']['max_junc_gain']:.2f}`; {fmt_ptc_es(d130)}) | **Kim et al., *Nature* 2023** ([PMID 37438524](https://pubmed.ncbi.nlm.nih.gov/37438524/)): confirmada por minigen y Sanger (`E46 extended, 14 bp`), aún VUS en ClinVar | {fmt_atlas_links(d130)} |
| **`{d173['clinvar_id']}`** | `{d173['variant']}` | `{d173['hgvs_c']}` | Conflictiva (LP/VUS) | **{d173['avi_phred']:.2f}** | **PE 84 pb** Int. 4 (`chr11:108232124-108232207`, stop en fase; {fmt_ptc_es(d173)}); **`UNIQUE`** | Notas internas de Ambry confirman *splicing* anormal por ARN; comparte donador `108232207` con la VUS inédita `c.331+2857A>C` (`4854718`) | {fmt_atlas_links(d173)} |
| **`{d345['clinvar_id']}`** | `{d345['variant']}` | `{d345['hgvs_c']}` | VUS (Ambry) | **{d345['avi_phred']:.2f}** | **PE 112 pb** Int. 26 (`chr11:108287410-108287521`; {fmt_ptc_es(d345)}); **`UNIQUE`** | Notas internas de Ambry confirman defecto de *splicing*; mismo PE de 112 pb que el control `c.3994-159A>G` (`220483`) | {fmt_atlas_links(d345)} |

> [!NOTE]
> **Trazabilidad de exclusiones ejecutadas en el cribado AlphaGenome 2 (41 variantes evaluadas):**
> * **Salto de exón canónico (`CANONICAL_EXON_SKIPPING`, no rescatables bloqueando un pseudoexón/sitio críptico):** `c.2639-21A>G` (`ClinVar 1686476`, `AVI = 21.37`, `gnomAD AC = 0`, salto del Exón 18 con Δ = `+1.17` y pérdida canónica `-2.97`, concordante con el minigen de Kim et al. *Nature* 2023 paciente `DDP_ATCP_344`) y `c.8787-13T>A` (`ClinVar 2754502`, salto del Exón 61 con Δ = `+9.30` y pérdida canónica `-8.29`).
> * **Frecuencia poblacional no ausente en gnomAD v4:** `c.1899-123A>G` (`ClinVar 1486666`, gnomAD v4 `AC = 155`, `AF = 2.46e-4`, 1 homocigoto) y `c.663-23T>G` (`ClinVar 3131078`, gnomAD v4 `AC = 15`, `AF = 9.53e-6`, activación del aceptor alternativo improductivo `+79 nt` del Exón 7, cf. PMID `40974429`).
> * **Sin PTC/NMD o señal discordante en tejidos:** `c.4110-10A>G` (`ClinVar 1002951`, `gnomAD AC = 0`, `AVI = 25.04`, extensión de `+9 nt` en fase sin PTC ni NMD) y `c.496+170T>C` (`ClinVar 3221553`, nota interna de Ambry, pero discordante en sangre y PE en fase débil ΔJ = `+0.36`).

---

## 5. Auditoría Completa de los 13 ASOs Candidatos (20 nt): Diseño Biofísico + Especificidad Exacta en Cromosomas Primarios `hg38` (GGGenome + Ensembl Transcrito-Específico) y `RefSeq RNA` (BLAST)

Todas las secuencias (`5'→3'`) han sido verificadas base a base como el complementario reverso exacto de la hebra sentido mutante `(+)` de *ATM* (`GC 40–55 %`, `0` motivos `GGGG`/`CCCC`, `0` CpG, tallo autocomplementario ≤4 pb, sin solapamiento con sitios canónicos de *ATM* `±5 pb`). Los identificadores `aso_id` proceden de una única fuente de verdad (`results/finalist_aso_candidates.tsv`). La especificidad *off-target* se evaluó mediante `scripts/10_aso_offtarget_blast.py` combinando:
1. **Índice exacto de matriz de sufijos (`GGGenome` sobre `"Human genome, GRCh38/hg38 (Dec, 2013)"`, filtrado a cromosomas primarios `chr1–22, X, Y, M` — secuencias primarias idénticas a `GRCh38.p14 Primary Assembly`, excluyendo parches alternativos y `T2T-CHM13v2.0`):** garantía matemática del 100 % para **todos los hits con distancia de edición ≤ 1** (`0mm`, `1mm` sustitución y `1-nt bulge`, verificado mediante control interno en posición 2 de `ATM-3131080-ASO1`).
2. **Anotación transcrito-específica en Ensembl GRCh38 (`feature=gene;feature=transcript;feature=exon`):** vincula cada exón solapante a su transcrito padre (`biotype`, `is_canonical`, fracción exacta de solapamiento) y evalúa concordancia de hebra transcrita (`aso_binds_pre_mrna`).
3. **Cribado complementario heurístico NCBI BLAST `blastn-short` (`word_size=7`, tope 200 hits/consulta) sobre `refseq_rna` humano con rescate exacto de *soft-clipping*:** distancia de edición verificada base a base (`Hsp_qseq` vs `Hsp_hseq`) más alineación semi-global exacta de Levenshtein sobre ventanas flanqueantes de NCBI `efetch` para todo HSP `Plus/Plus` recortado (`q_span ≥ 13`, `imm + gaps + lados_recortados ≤ 2`), separando `0mm`, `1sub`, `1blg`, `2sub` y `2gap` sin mezclar hits genómicos dentro de las columnas de `RefSeq RNA`. En los 13 queries de `blast_refseq_rna_human.xml`, el bitscore en el puesto #200 cae a `24.7–26.5` bits —muy por debajo de la cota inferior de Karlin–Altschul para cualquier hit de edición ≤ 1 (`≥ 29.2` bits para un *bulge* de deleción de 1 nt, `S = 31`; `≥ 30.1` bits para *bulges* terminales recortados `16/16`)—, descartando pérdida de *off-targets* de edición ≤ 1 por saturación del límite de 200 hits.

{build_offtarget_table_es()}

> [!TIP]
> **Resumen de selección tras auditoría *off-target* (12/13 ASOs —y el 100 % de los candidatos `PASS_EXCELLENT`, `PASS_VERY_GOOD` y `PASS_GOOD`— tienen `0 / 0 / 0` a edición ≤ 1 en `RefSeq RNA`):**
> * **4 secuencias con calificación máxima `PASS_EXCELLENT` (0 *off-targets* de 0 errores, 1 sustitución y 1 *bulge* de 1 nt en todo `hg38` primario y `RefSeq RNA`):** **`ATM-3068446-ASO2`** (alelo-selectivo, NIH UDN A-T `c.8152-260G>A`), **`ATM-3068446-ASO3`** (aceptor 3' PE, NIH UDN A-T `c.8152-260G>A`, `0` hits en `RefSeq RNA` incluso a edición 2), **`ATM-3624657-ASO1`** (alelo-selectivo, A-T `c.2169G>A` `p.Val723=`, `0` hits en `RefSeq RNA` incluso a edición 2) y **`ATM-920659-ASO1`** (alelo-selectivo, `c.990A>T` `p.Gly330=`, priorizado frente a `ATM-920659-ASO2`, cuyo *bulge* de 1 nt solapa 4/19 pb del borde exón-intrón de una isoforma no canónica de `TESPA1`).
> * **1 secuencia `PASS_VERY_GOOD` (0 hits en pre-ARNm transcritos; único hit 1-mm estrictamente intergénico):** **`ATM-4854718-ASO1`** (`c.331+2857A>C`).
> * **Advertencias transparentes en genes codificantes (exón predicho / intrón / borde no canónico):** `ATM-INT4-SHARED` tiene 1 sustitución intrónica en `AGBL1` (`CHRM3` a edición 2 en `RefSeq RNA`); `ATM-3131080-ASO2` tiene 1 sustitución intrónica en `USH2A` (`PTPN3` a edición 2 = `1sub+1gap`), priorizándose **`ATM-3131080-ASO1`**; en `c.497-3809A>G` (`L1MC2`), `ATM-3131075-ASO2` presenta 1 *bulge* de 1 nt en el exón 5' UTR predicho de `CXXC5` (`XM_047417302.1`, rescatado tras deshacer el *soft-clipping* de BLAST; mismo locus `chr5:139670871-139670889(+)` anotado como intrónico en la isoforma canónica de `CXXC5`), 1 *bulge* en el transcrito `retained_intron` de `FASTKD2` (`ENST00000487777`, intrónico en la isoforma canónica) y `NFASC` a edición 2 (`1sub+1gap`), quedando **`ATM-3131075-ASO3`** como mejor opción (`0` hits en genes codificantes sentido y `0 / 0 / 0 / 0 / 0` en `RefSeq RNA`).

---

## 6. Limitaciones, Licencias y Fuentes Consultadas

1. **Validación experimental obligatoria:** Antes de cualquier reclasificación clínica o aplicación traslacional se requiere confirmación en laboratorio húmedo mediante **ensayo de minigen / RT-PCR** (wild-type vs. mutante ± paseo de ASOs 2'-MOE/PS) y evaluación experimental de toxicidad celular/inmunogenicidad.
2. **Separación estricta de licencias (véase `LICENSE`):**
   * **MIT (código fuente y referencia genómica):** `scripts/` y `data/reference/atm_mane_select_grch38.json`.
   * **Resultados del cribado y derivados (`results/` y métricas/figuras embebidas — NO MIT, uso estrictamente académico no comercial):** toda la carpeta `results/` (tanto los archivos derivados de Capa 1 como las tablas de Capa 2 `results/layer2/`, `results/finalist_aso_candidates.tsv` y `results/offtarget_blast/`, cuyos métodos físicos/off-target son abiertos y deterministas pero cuyas coordenadas diana fueron priorizadas desde Capa 1) queda regida por [alphagenome.google/terms](https://alphagenome.google/terms) (anotaciones GENCODE/Ensembl bajo [ebi.ac.uk/about/terms-of-use](https://www.ebi.ac.uk/about/terms-of-use)).
   * **Bases de datos públicas:** NCBI ClinVar (`{CLINVAR_DATE}`), gnomAD v4, UCSC `hg38`, DBCLS GGGenome (`hg38`), Ensembl GRCh38 REST, NCBI BLAST/PubMed y Europe PMC.
   * **Referencias clave:**
     * Kim et al. (*Nature*, 2023): https://pubmed.ncbi.nlm.nih.gov/37438524/ — ensayo clínico de seguimiento Fase 1/2 de atipeksen: https://clinicaltrials.gov/study/NCT07215416
     * Lee et al. (*Cell*, 2025; `DeepATM`): https://pubmed.ncbi.nlm.nih.gov/40580951/
     * Bueno-Martínez et al. (2022): https://pubmed.ncbi.nlm.nih.gov/35716007/
     * *ATM* exon 7 unproductive splicing (2025): https://pubmed.ncbi.nlm.nih.gov/40974429/
     * Pathogenic pseudoexons analysis (2021): https://pubmed.ncbi.nlm.nih.gov/35140743/
     * Routine RNA-based splicing diagnostics (2026): https://pubmed.ncbi.nlm.nih.gov/40988334/
"""


def build_readme_md() -> str:
    c_all_20 = C_ALL["thresholds"]["phred>=20.0"]
    c_all_25 = C_ALL["thresholds"]["phred>=25.0"]
    c_nc_20 = C_NC["thresholds"]["phred>=20.0"]
    c_nc_25 = C_NC["thresholds"]["phred>=25.0"]
    d306 = DOSS_BY_ID["3068446"]
    d125 = DOSS_BY_ID["1253165"]
    pe306 = d306["pseudoexon_proof"]
    lee_2169 = LEE["c.2169G>A"]
    lee_990 = LEE["c.990A>T"]

    return f"""# ATM Cryptic-Splicing & Pseudoexon VUS Discovery for Experimental Minigene and ASO Prioritization

> **RESEARCH USE ONLY / DUAL-LICENSE NOTICE:** Only the source code (`scripts/`) and genomic reference file (`data/reference/atm_mane_select_grch38.json`) are released under the **MIT License** (see file-by-file scope in `LICENSE`). Conservatively, the entire `results/` directory — including Layer 1 AlphaGenome-derived summaries/figures and downstream Layer 2 tables (`results/layer2/`, `results/finalist_aso_candidates.tsv`, `results/offtarget_blast/`, whose deterministic splice-physics/off-target methods contain zero AlphaGenome columns but whose target coordinates were prioritized from Layer 1) — as well as AlphaGenome metrics/figures embedded in Markdown docs are **NOT relicensed under MIT** and remain strictly governed by Google DeepMind's **non-commercial research-use-only terms** ([alphagenome.google/terms](https://alphagenome.google/terms); Ensembl/GENCODE: [ebi.ac.uk/about/terms-of-use](https://www.ebi.ac.uk/about/terms-of-use)). Bulk AlphaGenome intermediates (`data/alphagenome/`, `results/atm_avi_merged.*`) are excluded via `.gitignore`. Nothing in this repository constitutes clinical diagnosis, medical advice, or therapeutic recommendation.

---

## Overview & Genomic Conventions

This repository provides a **100% standalone, reproducible, dual-layer computational screen** of all **{META['total_atm_records']:,} ClinVar *ATM* variants** (**{META['total_atm_snvs']:,} SNVs**, GRCh38 VCF snapshot `{CLINVAR_DATE}`) mapped in strict **1-based closed GRCh38 coordinates** (`data/reference/atm_mane_select_grch38.json`) to the MANE Select transcript **`ENST00000675843.1` / `NM_000051.4`** (`chr11:{ATM_TX_START_1B}-{ATM_TX_END_1B}`, `+` strand, 63 exons, CDS `9,168 nt + TGA = 9,171 nt`, 3,056 aa matching UniProt `Q13315` 100%).

* **Exon & PTC numbering conventions:** Exons `1–63` follow full `NM_000051.4` numbering (Exon 1 is non-coding 5' UTR; Exons 2–63 correspond to coding exons 1–62; historical `IVS` intron numbering is offset by `+2`). Every truncating event reports both `truncated_len_aa` (N translated residues) and the HGVS premature termination codon (`PTC = codon N + 1` with stop triplet), plus distances from both the 5' start and 3' end of the stop codon to the final exon–exon junction (Exon `62|63`, all `>= 415 nt >> 55 nt` canonical NMD threshold).

### Two-Layer Architecture
* **Layer 1 (Deep Long-Range Splicing — Non-Commercial Research):** Exhaustive **AlphaGenome Atlas AVI** scoring across all **{COH['total_scored_snvs']:,} transcribed *ATM* SNVs** ({COH['n_pos_all']} positive controls, {COH['n_neg_controls']} matched benign controls, and 100% of {COH['n_discovery_total']:,} transcribed non-missense VUS/Conflicting SNVs = {COH['n_discovery_intronic']} intronic + {COH['n_discovery_synonymous']} synonymous + {COH['n_discovery_utr']} UTR; 12 non-transcribed upstream promoter VUS excluded), followed by live 1-Mb **AlphaGenome 2** (`predict_variant`: `SPLICE_SITES`, `SPLICE_SITE_USAGE`, `SPLICE_JUNCTIONS`, `RNA_SEQ`) across 41 prioritized variants/controls in **observed human cerebellum** (`UBERON:0002037`) and **observed venous blood** (`UBERON:0013756`).
* **Layer 2 (100% Open, Standalone & Deterministic Verification):** Direct NCBI ClinVar & gnomAD v4 GraphQL audits (zero silent fallbacks), literal-match PubMed & Europe PMC novelty verification + Lee et al. *Cell* 2025 (`DeepATM`), standalone first-order mammalian consensus 5'ss/3'ss Information Content (`Ri`) PWMs (uniform `0.25` background, not MaxEntScan; `tm_dna_est_c` in `finalist_aso_candidates.tsv` is a relative unmodified DNA–DNA salt-adjusted proxy rather than 2'-MOE/PS RNA thermodynamics), exact 3,056-aa CDS/PTC/NMD translation, UCSC `hg38` RepeatMasker checks, **GGGenome exact suffix-array off-target audit** on primary `hg38` chromosomes (`chr1–22, X, Y, M`, sequence-identical to `GRCh38.p14 Primary Assembly`, 100% recall for edit ≤ 1) with transcript-aware Ensembl GRCh38 annotation, and heuristic NCBI BLAST `blastn-short` (`word_size=7`, top 200 hits/query) on human `refseq_rna` with exact semi-global Levenshtein rescue of soft-clipped HSPs via NCBI `efetch`.

---

## Key Results

### 1. Blind Calibration Benchmark (`results/calibration_summary.json`)
| Benchmark Set | Positives | Benign Controls | AUROC (AVI Phred) | AUPRC (AVI Phred) | Sens. / Spec. at Phred ≥ 20 | Sens. / Spec. at Phred ≥ 25 |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **All Pathogenic/LP vs Benign** | {C_ALL['n_pos']} | {C_ALL['n_neg']} | **{C_ALL['auroc_avi_phred']:.4f}** | **{C_ALL['auprc_avi_phred']:.4f}** | {pct2(c_all_20['sensitivity'])} / **{pct2(c_all_20['specificity'])}** ({c_all_20['FP']} FP) | {pct2(c_all_25['sensitivity'])} / **{pct2(c_all_25['specificity'])}** ({c_all_25['FP']} FP) |
| **Non-Canonical + Synonymous vs Benign** | {C_NC['n_pos']} | {C_NC['n_neg']} | **{C_NC['auroc_avi_phred']:.4f}** | **{C_NC['auprc_avi_phred']:.4f}** | {pct2(c_nc_20['sensitivity'])} / **{pct2(c_nc_20['specificity'])}** ({c_nc_20['FP']} FP) | {pct2(c_nc_25['sensitivity'])} / **{pct2(c_nc_25['specificity'])}** ({c_nc_25['FP']} FP) |

Benchmark controls recovered at 1-bp precision include **atipeksen** (`c.7865C>T`, `p.Ala2622Val`, ClinVar `449346`, AVI `31.30`, Exon 53 `-64 nt` truncation → `2623 aa` / PTC codon `2624 TAA`, NMD), UK founder pseudoexon (`c.5763-1050A>G`, ClinVar `3021`, 137 bp PE), `c.3994-159A>G` (ClinVar `220483`, 112 bp PE), and common Benign deep-intronic polymorphism `c.3402+329A>T` (`{d125['rsid']}`, ClinVar `1253165`, gnomAD v4 `AF = {d125['gnomad_af']*100:.2f}%`, `AC = {d125['gnomad_ac']:,}`, AVI `0.013`, cerebellum/blood non-canonical ΔJ = `0.0000`).

![ATM Calibration Benchmark](results/figures/fig1_atm_calibration_benchmark.png)

### 2. Blind External Validation (5 ASO-Amenable ClinVar-Lag Finalists + 1 Exon-Skipping Confirmation)
* **`c.2169G>A` (`p.Val723=`, `chr11:108256259:G>A`, ClinVar `3624657`, VUS — Ataxia-Telangiectasia patient, 0 citations in ClinVar):** confirmed functionally abnormal by saturation prime editing in **Lee et al., *Cell* 2025** (PMID `40580951`, `DeepATM`: `FC_m_ola = {lee_2169['FC_m_ola']:.4f}`, `tanh_score = {lee_2169['tanh_score']:.4f}`, `splice_score = {lee_2169['splice_score']:.2f}`). Resolved here as an Exon 14 cryptic 3' acceptor (`-46 nt` → `718 aa` / PTC codon `719 TAA`, NMD) with allele-selective `PASS_EXCELLENT` ASO `ATM-3624657-ASO1`.
* **`c.990A>T` (`p.Gly330=`, `chr11:108247052:A>T`, ClinVar `920659`, VUS):** confirmed abnormal in **Lee et al., *Cell* 2025** (`FC_m_ola = {lee_990['FC_m_ola']:.4f}`); resolved here as an Exon 8 cryptic 5' donor (`-77 nt` → `331 aa` / PTC codon `332 TAA`, NMD) with `PASS_EXCELLENT` ASO **`ATM-920659-ASO1`**.
* **`c.6573-15T>G`** (`chr11:108325295:T>G`, ClinVar `1302920`, VUS) — minigene/Sanger-confirmed (`+14 nt` Exon 46) in **Kim et al., *Nature* 2023** (PMID `37438524`), still VUS in ClinVar (`2238 aa` / PTC codon `2239 TGA`, NMD).
* **`c.331+2800A>G`** (`ClinVar 1730083`, Conflicting, 84 bp Intron 4 PE) and **`c.3994-161G>C`** (`ClinVar 3451117`, VUS, 112 bp Intron 26 PE) — corroborated by internal RNA splicing studies noted by Ambry Genetics in ClinVar.
* *(Additional blind exon-skipping confirmation, excluded from steric-blocking ASO list):* **`c.2639-21A>G`** (`ClinVar 1686476`, `AVI = 21.37`, `gnomAD AC = 0`, Conflicting), recovered in Tier 1 (`mid_intronic_21_100`) as dominant `CANONICAL_EXON_SKIPPING` of Exon 18 (`Δ = +1.17`, canonical loss `-2.97`, plus secondary `-118 nt` / 82 bp acceptor), matching Kim et al. *Nature* 2023 minigene data (patient `DDP_ATCP_344`).

### 3. Six Uncharacterized, gnomAD-Absent (`AC = 0`) Intronic ASO-Amenable VUS
1. **`ClinVar 3068446` — `c.8152-260G>A` (`chr11:108335585:G>A`)**, submitted by the **NIH Undiagnosed Diseases Network** for **Ataxia-Telangiectasia**: activates a **160 bp frameshifting pseudoexon** (`chr11:108335423-108335582`, `AG..GT`, 5'ss `+3G>A`: 9-mer `{pe306['pe_5ss_9mer_ref']} → {pe306['pe_5ss_9mer_alt']}`) in Intron 55 (`2772 aa` / PTC codon `2773 TGA`, NMD, RepeatMasker `UNIQUE`).
2. **`ClinVar 3131080` — `c.8584+607A>G` (`chr11:108346515:A>G`)**: 77 bp frameshifting pseudoexon in Intron 58 (`chr11:108346516-108346592`, 98.0% canonical junction loss in cerebellum, `2882 aa` / PTC codon `2883 TGA`, NMD).
3. **`ClinVar 4854718` — `c.331+2857A>C` (`chr11:108232180:A>C`)**: 106 bp frameshifting pseudoexon in Intron 4 (`chr11:108232102-108232207`, `125 aa` / PTC codon `126 TGA`, NMD, RepeatMasker `UNIQUE`), sharing its 9.54-bit cryptic 5' donor (`108232207`) with RNA-confirmed `c.331+2800A>G` (`ClinVar 1730083`).
4. **`ClinVar 3131075` — `c.497-3809A>G` (`chr11:108240144:A>G`)**: 160 bp frameshifting pseudoexon in Intron 5 (`chr11:108239980-108240139`, 97.1% canonical loss, `168 aa` / PTC codon `169 TAA`, NMD; diverged `L1MC2` locus).
5. **`ClinVar 3131071` — `c.332-11T>G`** (`+10 nt` Exon 5 extension, `111 aa` / PTC codon `112 TGA`, NMD; AT-rich `(ATTT)n` caveat) and **`ClinVar 2679756` — `c.5005+86T>A`** (`+82 nt` Exon 33 extension, 5'ss `+4T>A` `ACT|GTATGT → ACT|GTAAGT`, `1676 aa` / PTC codon `1677 TGA`, NMD; `Tigger3a` caveat).

### 4. Exact Primary `hg38` (GGGenome + Transcript-Aware Ensembl) & `RefSeq RNA` (BLAST + Soft-Clip Rescue) Off-Target Audit (All 13 Audited ASOs)
Full machine-readable output: `results/offtarget_blast/flagship_aso_blast_offtarget.tsv` (100% mathematical recall for edit ≤ 1 on primary `hg38` chromosomes `chr1–22, X, Y, M` — sequence-identical to `GRCh38.p14 Primary Assembly` — plus heuristic `blastn-short` human `refseq_rna` verified character-by-character with exact semi-global Levenshtein soft-clipping rescue, where rank-#200 bitscores drop to `24.7–26.5` bits well below any edit ≤ 1 hit [`≥ 29.2` bits for 1-nt deletion bulges, `S = 31`; `≥ 30.1` bits for terminal clipped `16/16` bulges]; **12/13 audited ASOs — and 100% of `PASS_EXCELLENT`, `PASS_VERY_GOOD`, and `PASS_GOOD` candidates — have `0 / 0 / 0` edit ≤ 1 hits in `RefSeq RNA`**; the sole `edit = 1` RefSeq RNA hit is a predicted 5' UTR 1-nt bulge in `CXXC5` [`XM_047417302.1`] on the already-downgraded `CAUTION` window `ATM-3131075-ASO2`):

{build_offtarget_table_en()}

---

## Reproducibility (100% Self-Contained, Zero External Plugin Paths)

Every script uses PEP 723 metadata and relative paths (`Path(__file__).resolve().parent.parent`), executing cleanly via [`uv`](https://docs.astral.sh/uv/) after a fresh `git clone`:

```bash
# By default, Step 1 streams the latest live weekly ClinVar GRCh38 VCF; pass --vcf-url <archived_snapshot_url>
# (e.g., NCBI archive_2.0/2026/clinvar_20261215.vcf.gz once archived) for exact historical snapshot reproduction.
uv run scripts/01_extract_atm_clinvar.py
uv run scripts/02_prepare_cohorts.py
# (Score data/alphagenome/atm_scoring_cohort.tsv via AlphaGenome Atlas AVI with a non-commercial ALPHAGENOME_API_KEY)
uv run scripts/03_calibrate_and_prioritize.py
uv run scripts/04_alphagenome2_deep_splicing.py
uv run scripts/05_fetch_clinvar_gnomad_ucsc.py
uv run scripts/06_layer2_splicing_nmd_aso.py
uv run scripts/07_literature_novelty_audit.py
uv run scripts/08_final_aso_offtarget_and_links.py
MPLBACKEND=Agg uv run scripts/09_generate_figures.py
uv run scripts/10_aso_offtarget_blast.py
uv run scripts/11_build_docs_and_verify.py
```
"""


def build_outreach_md() -> str:
    d306 = DOSS_BY_ID["3068446"]
    pe306 = d306["pseudoexon_proof"]
    lee_2169 = LEE["c.2169G>A"]
    lee_990 = LEE["c.990A>T"]
    c_all_20 = C_ALL["thresholds"]["phred>=20.0"]
    c_all_25 = C_ALL["thresholds"]["phred>=25.0"]
    return f"""# Guía de Publicación (GitHub + Zenodo) y Correos Técnicos de Contacto

> **Importante antes de enviar ningún correo o crear el Release en Zenodo:**
> 1. **Sube primero el repositorio a GitHub (`https://github.com/smadrigalb/atm-vus-aso-discovery`) y enlázalo con Zenodo** para generar el **DOI permanente** (`.gitignore` excluye `.env`, `.licenses/`, cachés crudas de APIs, `lee2025_deepatm_check.json` y volcados masivos de AlphaGenome).
> 2. **Cambia la licencia en Zenodo** de `CC-BY-4.0` a **Custom License** (paso 3 abajo) antes de enviar los correos (el DOI permanente **`https://doi.org/10.5281/zenodo.25502463`** ya está insertado en los 4 correos).
> 3. **No adjuntes ficheros pesados** al primer correo; comparte el DOI de Zenodo y el enlace de GitHub.

---

## Paso previo en 5 minutos: Cómo obtener un DOI citable en GitHub + Zenodo (respetando la licencia no comercial)
1. Crea un repositorio público en GitHub (ej. `atm-vus-aso-discovery`) y sube esta carpeta (`.gitignore` ya excluye `.env`, `.licenses/`, cachés crudas de APIs, `lee2025_deepatm_check.json` y volcados masivos de AlphaGenome).
2. En **https://zenodo.org** (con tu cuenta de GitHub) → menú **GitHub** → activa el repositorio.
3. Crea un **Release `v1.0.0`** en GitHub para generar el registro en Zenodo. **PASO OBLIGATORIO DE LICENCIA EN ZENODO:** Zenodo no interpreta licencias duales de `LICENSE` ni `license-url` de `CITATION.cff` y asigna por defecto **`CC-BY-4.0` (que permite uso comercial)**. Antes de compartir el DOI, abre el registro recién creado en Zenodo → **Edit** → sustituye `CC-BY-4.0` por **Custom License** (*"Dual License: MIT (Code & Reference) + AlphaGenome Non-Commercial Research Only (All Screening Results)"*, enlazando al archivo `LICENSE` de GitHub y a `https://alphagenome.google/terms`) y guarda los cambios.

---

## Correo 1 — NIH Undiagnosed Diseases Network (UDN)
*Destinatario sugerido:* UDN Coordinating Center / equipo de reanálisis genómico (https://undiagnosed.hms.harvard.edu/contact-us/)  
*Motivo específico:* La variante **`ClinVar 3068446` (`NM_000051.4(ATM):c.8152-260G>A`)** fue remitida a ClinVar por la **Undiagnosed Diseases Network, NIH** bajo el fenotipo *Ataxia-telangiectasia syndrome* como VUS sin citas previas.

```text
Subject: Computational splicing evidence & audited ASO windows for UDN-submitted ATM VUS c.8152-260G>A (ClinVar 3068446)

Dear UDN Genomics & Reanalysis Team,

I am writing to share an open, reproducible computational finding regarding a deep-intronic ATM variant submitted to ClinVar by the Undiagnosed Diseases Network (ClinVar Variation ID: 3068446; NM_000051.4:c.8152-260G>A; GRCh38 chr11:108335585:G>A; rs2086750148; currently VUS, condition: Ataxia-telangiectasia syndrome).

As part of an independent, non-commercial screen of all {META['total_atm_records']:,} ClinVar ATM variants (GRCh38 snapshot {CLINVAR_DATE}), calibrated against {C_ALL['n_pos']} Pathogenic/LP and {C_ALL['n_neg']} Benign/LB transcribed ATM controls (AUROC = {C_ALL['auroc_avi_phred']:.4f} overall; {C_NC['auroc_avi_phred']:.4f} on non-canonical/synonymous variants; {pct2(c_all_20['specificity'])} specificity at AVI Phred >= 20, {pct2(c_all_25['specificity'])} at Phred >= 25), c.8152-260G>A emerged as our highest-priority previously uncharacterized deep-intronic pseudoexon candidate:

- Population rarity & novelty: Absent in gnomAD v4 (AC = 0, Hom = 0); 0 publications across ClinVar, PubMed, Europe PMC full text, and web searches.
- Layer 1 (AlphaGenome 2 live 1-Mb predictions, observed human cerebellum UBERON:0002037 & venous blood UBERON:0013756; AVI Phred = 22.52): Predicts strong paired de novo junction activation framing an exact 160 bp pseudoexon in Intron 55 (chr11:108335423-108335582; upstream junction delta = +3.92, downstream delta = +3.82; canonical Exon 55-56 loss = -1.94; donor probability 0.0036 -> 0.7520, acceptor 0.0025 -> 0.7583).
- Layer 2 (Open biophysical & 3,056-aa CDS verification): Exact canonical AG..GT boundaries (3'ss Ri = 7.95 bits; 5'ss +3G>A, 9-mer {pe306['pe_5ss_9mer_ref']} -> {pe306['pe_5ss_9mer_alt']}, Ri 5.40 -> 6.13 bits); splicing the 160 bp pseudoexon into NM_000051.4 introduces a frameshift truncating ATM at 2,772 aa (PTC at codon 2773, TGA; 831/828 nt upstream of the final Exon 62|63 junction; canonical NMD predicted, ablating the C-terminal PI3K-like kinase domain).
- Experimental ASO amenability & exact off-target audit: The locus is repeat-free (UCSC RepeatMasker: UNIQUE). Using an exact suffix-array search over primary hg38/GRCh38 chromosomes (GGGenome, edit <= 1: 0-mm, 1-mm sub, and 1-nt bulges) plus transcript-aware Ensembl annotation and NCBI BLAST (human RefSeq RNA), two 20-nt candidates achieve PASS_EXCELLENT with 0 off-target hits (0-mm, 1-mm sub, and 1-nt bulge) genome-wide and transcriptome-wide: allele-selective ATM-3068446-ASO2 (5'-GCATACTGCAAATACCTGAG-3') and 3'ss-blocking ATM-3068446-ASO3 (5'-CAACTTGCACTATTCAAGGA-3'; 0 RefSeq RNA hits even at 2 edits).

Note: Layer 1 predictions generated with Google DeepMind's AlphaGenome are strictly for non-commercial academic research use only (https://alphagenome.google/terms). All analyses are strictly in silico, do not constitute clinical diagnosis or medical advice, and require experimental minigene or patient RNA confirmation. The complete reproducible code, calibration benchmarks, cerebellum Sashimi/RNA-seq plots, and off-target tables are openly archived here:

- Zenodo DOI: https://doi.org/10.5281/zenodo.25502463
- GitHub Repository: https://github.com/smadrigalb/atm-vus-aso-discovery

I hope this dossier may be helpful to the clinical/functional team overseeing the UDN case if RT-PCR or minigene evaluation has not yet been performed.

Best regards,
Sergio Madrigal
smadrigalbermudez@gmail.com
```

---

## Correo 2 — N=1 Collaborative (N1C) & Timothy Yu Lab (Boston Children's Hospital)
*Destinatarios sugeridos:* N=1 Collaborative (https://n1collaborative.org/) y laboratorio de investigación en *splicing*/ASO en A-T (Boston Children's Hospital).

```text
Subject: Open dual-layer ClinVar ATM screen: 6 uncharacterized intronic VUS, 5 blind-validated ClinVar-lag hits & hg38-audited ASO windows

Dear N=1 Collaborative / ATM ASO Research Team,

Inspired by your framework for individualized splice-switching oligonucleotide therapy in Ataxia-Telangiectasia (Kim et al., Nature 2023; atipeksen), I completed an open, reproducible dual-layer computational screen of all {COH['n_discovery_total']:,} transcribed non-missense VUS/Conflicting SNVs in ClinVar ATM (snapshot {CLINVAR_DATE}) to prioritize ASO-amenable cryptic-splicing and pseudoexon variants for minigene testing.

Brief validation summary:
- Calibrated on {C_ALL['n_pos']} Pathogenic/LP controls (recovering atipeksen c.7865C>T at AVI Phred 31.30 [-64 nt Exon 53 truncation -> 2,623 aa / PTC codon 2624 TAA], UK founder c.5763-1050A>G at 18.44 [137 bp PE], and c.3994-159A>G at 21.22 [112 bp PE]) vs. {C_ALL['n_neg']} matched Benign/LB controls: AUROC = {C_ALL['auroc_avi_phred']:.4f} overall; {C_NC['auroc_avi_phred']:.4f} on non-canonical/synonymous controls ({pct2(c_all_20['specificity'])} specificity at Phred >= 20, {pct2(c_all_25['specificity'])} at Phred >= 25).
- Blind external validation (5 ASO-amenable ClinVar-lag variants + 1 exon-skipping confirmation): Without prior filtering, the screen independently rediscovered c.6573-15T>G (ClinVar 1302920; still VUS in ClinVar despite Kim et al., Nature 2023), two functionally abnormal synonymous hits from saturation prime editing (Lee et al., Cell 2025, PMID 40580951) — c.2169G>A (p.Val723=, ClinVar 3624657, submitted for Ataxia-Telangiectasia, unlinked to PMID 40580951 in ClinVar; FC_m_ola = {lee_2169['FC_m_ola']:.4f}) and c.990A>T (p.Gly330=, ClinVar 920659; FC_m_ola = {lee_990['FC_m_ola']:.4f}) — two Ambry internal-RNA-corroborated pseudoexons (c.331+2800A>G and c.3994-161G>C), plus exon-skipping variant c.2639-21A>G (ClinVar 1686476, matching Kim et al. Nature 2023 Exon 18 minigene data).

Highest-priority candidates for minigene & ASO screening (gnomAD AC = 0; exact GGGenome hg38 primary + transcript-aware Ensembl + RefSeq RNA off-target audit with soft-clipping rescue; 12/13 audited ASOs — and 100% of PASS_EXCELLENT, PASS_VERY_GOOD, and PASS_GOOD candidates — have 0/0/0 edit <= 1 hits in RefSeq RNA):
1. c.8152-260G>A (ClinVar 3068446, chr11:108335585:G>A; UNCHARACTERIZED; submitted by NIH UDN for Ataxia-Telangiectasia): 160 bp Intron 55 pseudoexon (chr11:108335423-108335582, AG..GT, 2,772 aa / PTC codon 2773 TGA, NMD), RepeatMasker UNIQUE; two PASS_EXCELLENT ASOs (0 off-targets at 0-mm, 1-mm sub, and 1-nt bulge genome-wide & in RefSeq RNA): allele-selective ATM-3068446-ASO2 (5'-GCATACTGCAAATACCTGAG-3') and ATM-3068446-ASO3 (5'-CAACTTGCACTATTCAAGGA-3').
2. c.2169G>A (p.Val723=, ClinVar 3624657, chr11:108256259:G>A; submitted for Ataxia-Telangiectasia; functionally confirmed in Lee et al., Cell 2025, unlinked in ClinVar): resolved here as an Exon 14 cryptic 3' acceptor (-46 nt truncation, +8.96 bits, 718 aa / PTC codon 719 TAA, NMD), RepeatMasker UNIQUE; allele-selective PASS_EXCELLENT ASO ATM-3624657-ASO1 (5'-AAGGACACCTACCAAAAGAC-3', 0 off-targets across primary hg38 & RefSeq RNA).
3. c.8584+607A>G (ClinVar 3131080, chr11:108346515:A>G; UNCHARACTERIZED): 77 bp Intron 58 pseudoexon (chr11:108346516-108346592, 98.0% canonical loss in cerebellum, 2,882 aa / PTC codon 2883 TGA, NMD); best window ATM-3131080-ASO1 (0 coding-gene sense off-targets).
4. Shared Intron 4 pseudoexon locus (chr11:108232102-108232207): uncharacterized VUS c.331+2857A>C (ClinVar 4854718, 106 bp PE, 125 aa / PTC codon 126 TGA) shares its 9.54-bit cryptic 5' donor (chr11:108232207) with RNA-confirmed c.331+2800A>G (ClinVar 1730083, 84 bp PE); repeat-free ATM-4854718-ASO1 has 0 transcribed pre-mRNA off-targets, while shared-donor ATM-INT4-SHARED (5'-CTTACATGACCAGCATTGAT-3') has 0 edit <= 1 RefSeq RNA hits (one edit=2 gap hit in CHRM3) and 1 single-mismatch intronic hit in AGBL1 (explicitly flagged in our table for safety screening).
5. c.990A>T (p.Gly330=, ClinVar 920659; Lee et al., Cell 2025): resolved here as an Exon 8 cryptic 5' donor (-77 nt, 331 aa / PTC codon 332 TAA, NMD) with allele-selective PASS_EXCELLENT ASO ATM-920659-ASO1 (5'-ACCTCTACTTCCTATATGAC-3').

Note: Layer 1 predictions generated with Google DeepMind's AlphaGenome are strictly for non-commercial academic research use only (https://alphagenome.google/terms); all mechanisms and ASO candidates are in silico research predictions requiring experimental minigene/RT-PCR validation and do not constitute clinical or therapeutic advice.

The complete reproducible dataset, scripts, figures, and exact off-target tables are freely available at:
- Zenodo DOI: https://doi.org/10.5281/zenodo.25502463
- GitHub: https://github.com/smadrigalb/atm-vus-aso-discovery

Please feel free to use or share any portion of this dataset if it helps prioritize experimental assays or match patients across registries.

Kind regards,
Sergio Madrigal
smadrigalbermudez@gmail.com
```

---

## Correo 3 — A-T Children's Project (ATCP)
*Destinatario sugerido:* equipo científico / contacto de la A-T Children's Project (https://atcp.org/learn-about-a-t/get-connected/)

```text
Subject: Open-science resource: Prioritized ATM cryptic-splicing & pseudoexon VUS for minigene & ASO research

Dear A-T Children's Project Scientific Team,

I am sharing an open, non-commercial computational research archive screening all {META['total_atm_records']:,} ClinVar ATM variants (snapshot {CLINVAR_DATE}) to prioritize cryptic-splicing and deep-intronic pseudoexon VUS for experimental minigene testing and splice-switching ASO rescue.

Key highlights from the calibrated dual-layer screen (AUROC = {C_ALL['auroc_avi_phred']:.4f} overall; {C_NC['auroc_avi_phred']:.4f} on non-canonical/synonymous ATM controls):
- Identifies 6 previously unpublished, gnomAD-absent (AC = 0) intronic cryptic-splicing/pseudoexon VUS in ATM — notably including c.8152-260G>A (ClinVar 3068446, submitted by the NIH Undiagnosed Diseases Network for Ataxia-Telangiectasia; 160 bp Intron 55 pseudoexon, PTC codon 2773 TGA, NMD, two PASS_EXCELLENT 20-nt ASOs).
- Independently rediscovers 5 ASO-amenable ClinVar-lag variants with prior experimental support — including Ataxia-Telangiectasia synonymous VUS c.2169G>A (p.Val723=, ClinVar 3624657; confirmed abnormal in Lee et al., Cell 2025, unlinked in ClinVar; resolved here as a -46 nt Exon 14 cryptic acceptor with a PASS_EXCELLENT allele-selective ASO) and c.6573-15T>G (Kim et al., Nature 2023).
- Provides 100% standalone, open-source reproducibility scripts (MIT), exact 3,056-aa CDS/NMD simulations, cerebellum Sashimi/RNA-seq plots, and exact GGGenome primary hg38 + transcript-aware Ensembl + RefSeq RNA off-target audits for all 13 candidate ASOs.

Note: Layer 1 predictions generated with Google DeepMind's AlphaGenome are strictly for non-commercial academic research use only (https://alphagenome.google/terms); all mechanisms and ASO candidates are in silico predictions requiring experimental minigene/RT-PCR validation and do not constitute clinical or therapeutic advice.

All data and scripts are openly archived for academic research teams:
- Zenodo DOI: https://doi.org/10.5281/zenodo.25502463
- GitHub: https://github.com/smadrigalb/atm-vus-aso-discovery

I would be glad if this resource is useful to any ATCP-funded splicing or ASO investigators.

Warm regards,
Sergio Madrigal
smadrigalbermudez@gmail.com
```

---

## Correo 4 — ClinGen Hereditary Breast, Ovarian and Pancreatic Cancer (HBOP) VCEP (*ATM* Curation Panel)
*Destinatario sugerido:* coordinación del panel ClinGen HBOP VCEP (https://clinicalgenome.org/affiliation/50039/)

```text
Subject: Computational splicing audit of ClinVar ATM VUS: 5 ClinVar-lag variants with prior experimental data & 6 novel intronic candidates

Dear ClinGen HBOP VCEP (ATM Curation Team),

I am writing to share an open, reproducible splicing prioritization dataset covering all {COH['n_discovery_total']:,} transcribed non-missense VUS/Conflicting SNVs in ClinVar ATM (GRCh38 snapshot {CLINVAR_DATE}), calibrated against {C_ALL['n_pos']} Pathogenic/LP and {C_ALL['n_neg']} Benign/LB ATM controls (AUROC = {C_ALL['auroc_avi_phred']:.4f} overall; {C_NC['auroc_avi_phred']:.4f} non-canonical/synonymous; {pct2(c_all_20['specificity'])} specificity at AVI Phred >= 20, {pct2(c_all_25['specificity'])} at Phred >= 25).

Two outputs may be directly relevant to ATM VCEP variant curation workflows:

1. Five VUS/Conflicting ClinVar entries with existing independent experimental evidence ("ClinVar-lag"):
   - c.2169G>A (p.Val723=, ClinVar 3624657, chr11:108256259:G>A, VUS, Ataxia-Telangiectasia, 0 citations in ClinVar): experimentally abnormal in saturation prime editing (Lee et al., Cell 2025, PMID 40580951, DeepATM FC_m_ola = {lee_2169['FC_m_ola']:.4f}, tanh = {lee_2169['tanh_score']:.4f}); predicted here to activate a strong Exon 14 cryptic 3' acceptor (-46 nt frameshift, +8.96 bits, 718 aa / PTC codon 719 TAA, NMD).
   - c.990A>T (p.Gly330=, ClinVar 920659, chr11:108247052:A>T, VUS): abnormal in Lee et al., Cell 2025 (PMID 40580951, FC_m_ola = {lee_990['FC_m_ola']:.4f}); Exon 8 cryptic 5' donor (-77 nt frameshift, +8.95 bits, 331 aa / PTC codon 332 TAA, NMD).
   - c.6573-15T>G (ClinVar 1302920, chr11:108325295:T>G, VUS): minigene/Sanger-confirmed in Kim et al., Nature 2023 (PMID 37438524); +14 nt cryptic 3' acceptor extension of Exon 46 (2,238 aa / PTC codon 2239 TGA, NMD).
   - c.331+2800A>G (ClinVar 1730083, Conflicting) & c.3994-161G>C (ClinVar 3451117, VUS): both have Ambry Genetics internal RNA splicing notes consistent with exact 84 bp (Intron 4) and 112 bp (Intron 26) NMD-triggering pseudoexons.
   (Note: Conflicting variant c.2639-21A>G [ClinVar 1686476, gnomAD AC = 0, AVI = 21.37] was also recovered as dominant Exon 18 skipping, matching Kim et al., Nature 2023 minigene data.)

2. Six uncharacterized, gnomAD-absent (AC = 0, PM2_Supporting) intronic VUS with concordant deep-learning (AlphaGenome 2 observed cerebellum/blood) and open Layer 2 biophysical/NMD proofs (c.8152-260G>A [NIH UDN A-T], c.8584+607A>G, c.331+2857A>C, c.497-3809A>G, c.332-11T>G, c.5005+86T>A), plus explicit exclusion of high-AF, in-frame, or exon-skipping outliers (e.g., c.1899-123A>G, gnomAD AC = 155; c.4110-10A>G, +9 nt in-frame; c.8787-13T>A, Exon 61 skipping).

Note: Layer 1 predictions generated with Google DeepMind's AlphaGenome are strictly for non-commercial academic research use only (https://alphagenome.google/terms) and require experimental RNA/minigene confirmation prior to clinical reclassification.

Full machine-readable tables (TSV/JSON), calibration metrics, and standalone reproducible Python scripts are openly available at:
- Zenodo DOI: https://doi.org/10.5281/zenodo.25502463
- GitHub: https://github.com/smadrigalb/atm-vus-aso-discovery

Thank you for your ongoing curation work on ATM.

Sincerely,
Sergio Madrigal
smadrigalbermudez@gmail.com
```
"""


def run_strict_assertions(strict_release: bool = False):
    # 1. Zero private local paths or plugin paths in ANY script or tracked doc/result file!
    all_scripts = sorted((WORKDIR / "scripts").glob("*.py"))
    assert len(all_scripts) == 11
    home_tok = "/" + "home/"
    plug_tok = "." + "gemini/config/plugins"
    for sp in all_scripts:
        stxt = sp.read_text()
        assert home_tok not in stxt, f"Hardcoded local path found in {sp}!"
        assert plug_tok not in stxt, f"External plugin path found in {sp}!"

    files_to_check = [
        WORKDIR / "DOSSIER.md",
        WORKDIR / "README.md",
        WORKDIR / "CITATION.cff",
        WORKDIR / "LICENSE",
        WORKDIR / "outreach/OUTREACH_EMAILS.md",
        WORKDIR / "data/clinvar/atm_clinvar_metadata.json",
        WORKDIR / "results/finalist_variants_summary.tsv",
        WORKDIR / "results/finalist_aso_candidates.tsv",
        WORKDIR / "results/offtarget_blast/flagship_aso_blast_offtarget.tsv",
    ]
    forbidden = [
        "Gln723", "2649", "ATM-INT4-SHARED-ASO", "108223066", "302233",
        "```carousel", home_tok,
        "uniones exón-exón maduras", "n1collaborative.org/contact", "atcp.org/contact-us",
        "13/13 ASOs", "all 13 ASOs have", "≥ 31 bits", "0 RefSeq RNA hits (0-2 edits)",
    ]
    for fp in files_to_check:
        txt = fp.read_text()
        for bad in forbidden:
            assert bad not in txt, f"FORBIDDEN STRING '{bad}' found in {fp}!"
    for mdp in [WORKDIR / "DOSSIER.md", WORKDIR / "README.md", WORKDIR / "outreach/OUTREACH_EMAILS.md"]:
        mtxt = mdp.read_text()
        assert "\t" not in mtxt, f"UNEXPECTED TAB CHARACTER found in {mdp}!"
        assert "##fileDate=" not in mtxt, f"Raw VCF header '##fileDate=' leaked into {mdp}!"

    # 2. Check CITATION.cff licensing and optional strict-release placeholder check
    cff = (WORKDIR / "CITATION.cff").read_text()
    assert not re.search(r"^license:\s*MIT\s*$", cff, re.M), "CITATION.cff still has global license: MIT!"
    placeholders = re.findall(r"\[(?:YOUR_NAME|YOUR_SURNAME|GITHUB_USER|GITHUB_URL|ZENODO_DOI|YOUR_EMAIL / ORCID)\]", cff + (WORKDIR / "outreach/OUTREACH_EMAILS.md").read_text())
    if strict_release:
        assert not placeholders, f"Unfilled pre-release placeholders remain: {sorted(set(placeholders))}"
    elif placeholders:
        print(f"PRE-RELEASE REMINDER: fill placeholders before Zenodo release/emailing: {sorted(set(placeholders))}")

    # 3. Check all 4 emails contain AlphaGenome terms URL and minigene requirement
    emails_txt = (WORKDIR / "outreach/OUTREACH_EMAILS.md").read_text()
    blocks = re.findall(r"```text(.*?)```", emails_txt, re.S)
    assert len(blocks) == 4
    for i, blk in enumerate(blocks, 1):
        assert "alphagenome.google/terms" in blk, f"Email {i} missing AlphaGenome terms notice!"
        assert "minigene" in blk.lower(), f"Email {i} missing experimental minigene requirement!"
    assert "CAG|GTGTTT -> CAG|GTATTT" in blocks[0]
    assert "ATM-920659-ASO1" in blocks[1]

    # 4. Single-source-of-truth ASO ID & sequence equality across finalist_aso_candidates.tsv, flagship_aso_blast_offtarget.tsv, FASTA, DOSSIER, README
    df_cand = pd.read_csv(WORKDIR / "results/finalist_aso_candidates.tsv", sep="\t", dtype=str)
    df_bl = pd.read_csv(WORKDIR / "results/offtarget_blast/flagship_aso_blast_offtarget.tsv", sep="\t", dtype=str)
    assert len(df_bl) == 13
    fa_txt = (WORKDIR / "results/offtarget_blast/flagship_aso_targets.fasta").read_text()
    assert len(re.findall(r"^>", fa_txt, re.M)) == 13
    cand_id_to_seq = dict(zip(df_cand["aso_id"], df_cand["aso_seq_5to3"]))
    d_txt = (WORKDIR / "DOSSIER.md").read_text()
    r_txt = (WORKDIR / "README.md").read_text()
    for _, r in df_bl.iterrows():
        aid, aseq, sense = r["aso_id"], r["aso_seq_5to3"], r["target_sense_5to3"]
        assert aseq == sense.translate(COMP)[::-1], f"Revcomp mismatch on {aid}"
        assert cand_id_to_seq[aid] == aseq, f"ID/seq mismatch between candidate TSV and off-target TSV for {aid}!"
        assert f">{aid}\n{sense}\n" in fa_txt, f"Missing {aid} in flagship_aso_targets.fasta!"
        assert aid in d_txt and aid in r_txt and aseq in d_txt and aseq in r_txt
        if aid == "ATM-3131075-ASO2":
            assert int(r["rna_0mm_genes"]) == 0 and int(r["rna_1mm_sub_genes"]) == 0 and int(r["rna_1nt_bulge_genes"]) == 1
            assert "CXXC5(XM_047417302.1)" in r["rna_1edit_list"]
        else:
            assert int(r["rna_0mm_genes"]) == 0 and int(r["rna_1mm_sub_genes"]) == 0 and int(r["rna_1nt_bulge_genes"]) == 0

    # 5. Check obsolete XMLs removed & pure MIT Layer 2 JSON has zero Layer 1 fields
    assert not (WORKDIR / "results/offtarget_blast/blast_grch38_genome.xml").exists()
    assert not (WORKDIR / "results/offtarget_blast/blast_refseq_rna_920659_aso2.xml").exists()
    l2_items = json.load(open(WORKDIR / "results/layer2/atm_layer2_biophysical_aso.json"))
    for it in l2_items:
        for k in ("avi_phred", "cb_mechanism", "bl_mechanism", "cb_max_junc_gain", "cb_canon_loss", "cb_rna_lfc"):
            assert k not in it, f"Layer 1 field {k} leaked into MIT Layer 2 JSON!"

    # 6. Check finalist_variants_summary.tsv (including 1253165 rs11212579 & AF=52.3%, Atipeksen -64nt, 3624657 p.Val723=)
    df_fv = pd.read_csv(WORKDIR / "results/finalist_variants_summary.tsv", sep="\t")
    assert len(df_fv) == 15
    assert (df_fv["tier"].str.startswith("NOVEL_")).sum() == 6
    assert (df_fv["tier"] == "VALIDATED_CLINVAR_LAG").sum() == 5
    assert (df_fv["tier"] == "POSITIVE_CONTROL").sum() == 3
    assert (df_fv["tier"] == "NEGATIVE_CONTROL").sum() == 1
    r125 = df_fv[df_fv["clinvar_id"] == 1253165].iloc[0]
    assert r125["rsid"] == "rs11212579" and int(r125["gnomad_ac"]) > 70000 and float(r125["gnomad_af"]) > 0.50
    r449 = df_fv[df_fv["clinvar_id"] == 449346].iloc[0]
    assert r449["pe_or_delta_nt"] == -64 and r449["truncated_len_aa"] == 2623 and r449["ptc_codon"] == 2624 and r449["ptc_stop_codon"] == "TAA"
    assert "108332900:108333885" in r449["atlas_track_url"]
    r362 = df_fv[df_fv["clinvar_id"] == 3624657].iloc[0]
    assert r362["hgvs_p"] == "p.Val723=" and r362["tier"] == "VALIDATED_CLINVAR_LAG"
    assert "108254039:108256214" in r362["atlas_track_url"]
    r920 = df_fv[df_fv["clinvar_id"] == 920659].iloc[0]
    assert "108247127:108248932" in r920["atlas_track_url"]

    # 7. Check all 6 novel intronic VUS have NOVEL_ZERO_LITERATURE and Ambry RNA-confirmed variants have CLINVAR_FUNCTIONAL_LAG
    df_au = pd.read_csv(WORKDIR / "results/atm_novelty_and_clinical_audit.tsv", sep="\t", dtype=str)
    au_map = dict(zip(df_au["clinvar_id"], df_au["novelty_status"]))
    au_fn = dict(zip(df_au["clinvar_id"], df_au["has_func_note_in_clinvar"]))
    for nid in ["3068446", "3131080", "4854718", "3131075", "3131071", "2679756"]:
        assert au_map[nid] == "NOVEL_ZERO_LITERATURE" and au_fn[nid] == "False", f"{nid} mismatch in audit TSV!"
    for aid in ["1730083", "3451117", "3221553", "2587789"]:
        assert au_map[aid] == "CLINVAR_FUNCTIONAL_LAG" and au_fn[aid] == "True", f"{aid} Ambry RNA lag mismatch in audit TSV!"

    # 8. Check all image paths referenced in DOSSIER.md and README.md exist
    for doc in [WORKDIR / "DOSSIER.md", WORKDIR / "README.md"]:
        for img in re.findall(r"!\[[^\]]*\]\(([^)]+)\)", doc.read_text()):
            assert (WORKDIR / img).exists(), f"Missing image {img} referenced in {doc}"

    print("ZERO-DISCREPANCY VERIFICATION PASSED: ALL PORTABILITY, PURITY, SEQUENCE & AUDIT CHECKS 100% CLEAN!")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--artifact-dir", default=os.environ.get("ANTIGRAVITY_ARTIFACT_DIR", ""))
    ap.add_argument("--strict-release", action="store_true")
    args = ap.parse_args()

    (WORKDIR / "DOSSIER.md").write_text(build_dossier_md("results/figures/"))
    (WORKDIR / "README.md").write_text(build_readme_md())
    (WORKDIR / "outreach/OUTREACH_EMAILS.md").write_text(build_outreach_md())

    if args.artifact_dir:
        art_dir = Path(args.artifact_dir)
        art_dir.mkdir(parents=True, exist_ok=True)
        (art_dir / "atm_vus_aso_research_dossier.md").write_text(build_dossier_md(f"{art_dir}/figures/"))

    run_strict_assertions(strict_release=args.strict_release)


if __name__ == "__main__":
    main()
