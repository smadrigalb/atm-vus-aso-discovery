# Guía de Publicación (GitHub + Zenodo) y Correos Técnicos de Contacto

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

As part of an independent, non-commercial screen of all 19,609 ClinVar ATM variants (GRCh38 snapshot 2026-12-15), calibrated against 94 Pathogenic/LP and 270 Benign/LB transcribed ATM controls (AUROC = 0.9860 overall; 0.9757 on non-canonical/synonymous variants; 99.26% specificity at AVI Phred >= 20, 100.00% at Phred >= 25), c.8152-260G>A emerged as our highest-priority previously uncharacterized deep-intronic pseudoexon candidate:

- Population rarity & novelty: Absent in gnomAD v4 (AC = 0, Hom = 0); 0 publications across ClinVar, PubMed, Europe PMC full text, and web searches.
- Layer 1 (AlphaGenome 2 live 1-Mb predictions, observed human cerebellum UBERON:0002037 & venous blood UBERON:0013756; AVI Phred = 22.52): Predicts strong paired de novo junction activation framing an exact 160 bp pseudoexon in Intron 55 (chr11:108335423-108335582; upstream junction delta = +3.92, downstream delta = +3.82; canonical Exon 55-56 loss = -1.94; donor probability 0.0036 -> 0.7520, acceptor 0.0025 -> 0.7583).
- Layer 2 (Open biophysical & 3,056-aa CDS verification): Exact canonical AG..GT boundaries (3'ss Ri = 7.95 bits; 5'ss +3G>A, 9-mer CAG|GTGTTT -> CAG|GTATTT, Ri 5.40 -> 6.13 bits); splicing the 160 bp pseudoexon into NM_000051.4 introduces a frameshift truncating ATM at 2,772 aa (PTC at codon 2773, TGA; 831/828 nt upstream of the final Exon 62|63 junction; canonical NMD predicted, ablating the C-terminal PI3K-like kinase domain).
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

Inspired by your framework for individualized splice-switching oligonucleotide therapy in Ataxia-Telangiectasia (Kim et al., Nature 2023; atipeksen), I completed an open, reproducible dual-layer computational screen of all 1,074 transcribed non-missense VUS/Conflicting SNVs in ClinVar ATM (snapshot 2026-12-15) to prioritize ASO-amenable cryptic-splicing and pseudoexon variants for minigene testing.

Brief validation summary:
- Calibrated on 94 Pathogenic/LP controls (recovering atipeksen c.7865C>T at AVI Phred 31.30 [-64 nt Exon 53 truncation -> 2,623 aa / PTC codon 2624 TAA], UK founder c.5763-1050A>G at 18.44 [137 bp PE], and c.3994-159A>G at 21.22 [112 bp PE]) vs. 270 matched Benign/LB controls: AUROC = 0.9860 overall; 0.9757 on non-canonical/synonymous controls (99.26% specificity at Phred >= 20, 100.00% at Phred >= 25).
- Blind external validation (5 ASO-amenable ClinVar-lag variants + 1 exon-skipping confirmation): Without prior filtering, the screen independently rediscovered c.6573-15T>G (ClinVar 1302920; still VUS in ClinVar despite Kim et al., Nature 2023), two functionally abnormal synonymous hits from saturation prime editing (Lee et al., Cell 2025, PMID 40580951) — c.2169G>A (p.Val723=, ClinVar 3624657, submitted for Ataxia-Telangiectasia, unlinked to PMID 40580951 in ClinVar; FC_m_ola = -2.0528) and c.990A>T (p.Gly330=, ClinVar 920659; FC_m_ola = -4.6111) — two Ambry internal-RNA-corroborated pseudoexons (c.331+2800A>G and c.3994-161G>C), plus exon-skipping variant c.2639-21A>G (ClinVar 1686476, matching Kim et al. Nature 2023 Exon 18 minigene data).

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

I am sharing an open, non-commercial computational research archive screening all 19,609 ClinVar ATM variants (snapshot 2026-12-15) to prioritize cryptic-splicing and deep-intronic pseudoexon VUS for experimental minigene testing and splice-switching ASO rescue.

Key highlights from the calibrated dual-layer screen (AUROC = 0.9860 overall; 0.9757 on non-canonical/synonymous ATM controls):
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

I am writing to share an open, reproducible splicing prioritization dataset covering all 1,074 transcribed non-missense VUS/Conflicting SNVs in ClinVar ATM (GRCh38 snapshot 2026-12-15), calibrated against 94 Pathogenic/LP and 270 Benign/LB ATM controls (AUROC = 0.9860 overall; 0.9757 non-canonical/synonymous; 99.26% specificity at AVI Phred >= 20, 100.00% at Phred >= 25).

Two outputs may be directly relevant to ATM VCEP variant curation workflows:

1. Five VUS/Conflicting ClinVar entries with existing independent experimental evidence ("ClinVar-lag"):
   - c.2169G>A (p.Val723=, ClinVar 3624657, chr11:108256259:G>A, VUS, Ataxia-Telangiectasia, 0 citations in ClinVar): experimentally abnormal in saturation prime editing (Lee et al., Cell 2025, PMID 40580951, DeepATM FC_m_ola = -2.0528, tanh = -0.5157); predicted here to activate a strong Exon 14 cryptic 3' acceptor (-46 nt frameshift, +8.96 bits, 718 aa / PTC codon 719 TAA, NMD).
   - c.990A>T (p.Gly330=, ClinVar 920659, chr11:108247052:A>T, VUS): abnormal in Lee et al., Cell 2025 (PMID 40580951, FC_m_ola = -4.6111); Exon 8 cryptic 5' donor (-77 nt frameshift, +8.95 bits, 331 aa / PTC codon 332 TAA, NMD).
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
