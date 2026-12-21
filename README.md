# ATM Cryptic-Splicing & Pseudoexon VUS Discovery for Experimental Minigene and ASO Prioritization

> **RESEARCH USE ONLY / DUAL-LICENSE NOTICE:** Only the source code (`scripts/`) and genomic reference file (`data/reference/atm_mane_select_grch38.json`) are released under the **MIT License** (see file-by-file scope in `LICENSE`). Conservatively, the entire `results/` directory — including Layer 1 AlphaGenome-derived summaries/figures and downstream Layer 2 tables (`results/layer2/`, `results/finalist_aso_candidates.tsv`, `results/offtarget_blast/`, whose deterministic splice-physics/off-target methods contain zero AlphaGenome columns but whose target coordinates were prioritized from Layer 1) — as well as AlphaGenome metrics/figures embedded in Markdown docs are **NOT relicensed under MIT** and remain strictly governed by Google DeepMind's **non-commercial research-use-only terms** ([alphagenome.google/terms](https://alphagenome.google/terms); Ensembl/GENCODE: [ebi.ac.uk/about/terms-of-use](https://www.ebi.ac.uk/about/terms-of-use)). Bulk AlphaGenome intermediates (`data/alphagenome/`, `results/atm_avi_merged.*`) are excluded via `.gitignore`. Nothing in this repository constitutes clinical diagnosis, medical advice, or therapeutic recommendation.

---

## Overview & Genomic Conventions

This repository provides a **100% standalone, reproducible, dual-layer computational screen** of all **19,609 ClinVar *ATM* variants** (**16,124 SNVs**, GRCh38 VCF snapshot `2026-12-15`) mapped in strict **1-based closed GRCh38 coordinates** (`data/reference/atm_mane_select_grch38.json`) to the MANE Select transcript **`ENST00000675843.1` / `NM_000051.4`** (`chr11:108223067-108369102`, `+` strand, 63 exons, CDS `9,168 nt + TGA = 9,171 nt`, 3,056 aa matching UniProt `Q13315` 100%).

* **Exon & PTC numbering conventions:** Exons `1–63` follow full `NM_000051.4` numbering (Exon 1 is non-coding 5' UTR; Exons 2–63 correspond to coding exons 1–62; historical `IVS` intron numbering is offset by `+2`). Every truncating event reports both `truncated_len_aa` (N translated residues) and the HGVS premature termination codon (`PTC = codon N + 1` with stop triplet), plus distances from both the 5' start and 3' end of the stop codon to the final exon–exon junction (Exon `62|63`, all `>= 415 nt >> 55 nt` canonical NMD threshold).

### Two-Layer Architecture
* **Layer 1 (Deep Long-Range Splicing — Non-Commercial Research):** Exhaustive **AlphaGenome Atlas AVI** scoring across all **1,438 transcribed *ATM* SNVs** (94 positive controls, 270 matched benign controls, and 100% of 1,074 transcribed non-missense VUS/Conflicting SNVs = 778 intronic + 227 synonymous + 69 UTR; 12 non-transcribed upstream promoter VUS excluded), followed by live 1-Mb **AlphaGenome 2** (`predict_variant`: `SPLICE_SITES`, `SPLICE_SITE_USAGE`, `SPLICE_JUNCTIONS`, `RNA_SEQ`) across 41 prioritized variants/controls in **observed human cerebellum** (`UBERON:0002037`) and **observed venous blood** (`UBERON:0013756`).
* **Layer 2 (100% Open, Standalone & Deterministic Verification):** Direct NCBI ClinVar & gnomAD v4 GraphQL audits (zero silent fallbacks), literal-match PubMed & Europe PMC novelty verification + Lee et al. *Cell* 2025 (`DeepATM`), standalone first-order mammalian consensus 5'ss/3'ss Information Content (`Ri`) PWMs (uniform `0.25` background, not MaxEntScan; `tm_dna_est_c` in `finalist_aso_candidates.tsv` is a relative unmodified DNA–DNA salt-adjusted proxy rather than 2'-MOE/PS RNA thermodynamics), exact 3,056-aa CDS/PTC/NMD translation, UCSC `hg38` RepeatMasker checks, **GGGenome exact suffix-array off-target audit** on primary `hg38` chromosomes (`chr1–22, X, Y, M`, sequence-identical to `GRCh38.p14 Primary Assembly`, 100% recall for edit ≤ 1) with transcript-aware Ensembl GRCh38 annotation, and heuristic NCBI BLAST `blastn-short` (`word_size=7`, top 200 hits/query) on human `refseq_rna` with exact semi-global Levenshtein rescue of soft-clipped HSPs via NCBI `efetch`.

---

## Key Results

### 1. Blind Calibration Benchmark (`results/calibration_summary.json`)
| Benchmark Set | Positives | Benign Controls | AUROC (AVI Phred) | AUPRC (AVI Phred) | Sens. / Spec. at Phred ≥ 20 | Sens. / Spec. at Phred ≥ 25 |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **All Pathogenic/LP vs Benign** | 94 | 270 | **0.9860** | **0.9810** | 93.62% / **99.26%** (2 FP) | 72.34% / **100.00%** (0 FP) |
| **Non-Canonical + Synonymous vs Benign** | 54 | 270 | **0.9757** | **0.9560** | 88.89% / **99.26%** (2 FP) | 51.85% / **100.00%** (0 FP) |

Benchmark controls recovered at 1-bp precision include **atipeksen** (`c.7865C>T`, `p.Ala2622Val`, ClinVar `449346`, AVI `31.30`, Exon 53 `-64 nt` truncation → `2623 aa` / PTC codon `2624 TAA`, NMD), UK founder pseudoexon (`c.5763-1050A>G`, ClinVar `3021`, 137 bp PE), `c.3994-159A>G` (ClinVar `220483`, 112 bp PE), and common Benign deep-intronic polymorphism `c.3402+329A>T` (`rs11212579`, ClinVar `1253165`, gnomAD v4 `AF = 52.31%`, `AC = 79,545`, AVI `0.013`, cerebellum/blood non-canonical ΔJ = `0.0000`).

![ATM Calibration Benchmark](results/figures/fig1_atm_calibration_benchmark.png)

### 2. Blind External Validation (5 ASO-Amenable ClinVar-Lag Finalists + 1 Exon-Skipping Confirmation)
* **`c.2169G>A` (`p.Val723=`, `chr11:108256259:G>A`, ClinVar `3624657`, VUS — Ataxia-Telangiectasia patient, 0 citations in ClinVar):** confirmed functionally abnormal by saturation prime editing in **Lee et al., *Cell* 2025** (PMID `40580951`, `DeepATM`: `FC_m_ola = -2.0528`, `tanh_score = -0.5157`, `splice_score = 0.98`). Resolved here as an Exon 14 cryptic 3' acceptor (`-46 nt` → `718 aa` / PTC codon `719 TAA`, NMD) with allele-selective `PASS_EXCELLENT` ASO `ATM-3624657-ASO1`.
* **`c.990A>T` (`p.Gly330=`, `chr11:108247052:A>T`, ClinVar `920659`, VUS):** confirmed abnormal in **Lee et al., *Cell* 2025** (`FC_m_ola = -4.6111`); resolved here as an Exon 8 cryptic 5' donor (`-77 nt` → `331 aa` / PTC codon `332 TAA`, NMD) with `PASS_EXCELLENT` ASO **`ATM-920659-ASO1`**.
* **`c.6573-15T>G`** (`chr11:108325295:T>G`, ClinVar `1302920`, VUS) — minigene/Sanger-confirmed (`+14 nt` Exon 46) in **Kim et al., *Nature* 2023** (PMID `37438524`), still VUS in ClinVar (`2238 aa` / PTC codon `2239 TGA`, NMD).
* **`c.331+2800A>G`** (`ClinVar 1730083`, Conflicting, 84 bp Intron 4 PE) and **`c.3994-161G>C`** (`ClinVar 3451117`, VUS, 112 bp Intron 26 PE) — corroborated by internal RNA splicing studies noted by Ambry Genetics in ClinVar.
* *(Additional blind exon-skipping confirmation, excluded from steric-blocking ASO list):* **`c.2639-21A>G`** (`ClinVar 1686476`, `AVI = 21.37`, `gnomAD AC = 0`, Conflicting), recovered in Tier 1 (`mid_intronic_21_100`) as dominant `CANONICAL_EXON_SKIPPING` of Exon 18 (`Δ = +1.17`, canonical loss `-2.97`, plus secondary `-118 nt` / 82 bp acceptor), matching Kim et al. *Nature* 2023 minigene data (patient `DDP_ATCP_344`).

### 3. Six Uncharacterized, gnomAD-Absent (`AC = 0`) Intronic ASO-Amenable VUS
1. **`ClinVar 3068446` — `c.8152-260G>A` (`chr11:108335585:G>A`)**, submitted by the **NIH Undiagnosed Diseases Network** for **Ataxia-Telangiectasia**: activates a **160 bp frameshifting pseudoexon** (`chr11:108335423-108335582`, `AG..GT`, 5'ss `+3G>A`: 9-mer `CAG|GTGTTT → CAG|GTATTT`) in Intron 55 (`2772 aa` / PTC codon `2773 TGA`, NMD, RepeatMasker `UNIQUE`).
2. **`ClinVar 3131080` — `c.8584+607A>G` (`chr11:108346515:A>G`)**: 77 bp frameshifting pseudoexon in Intron 58 (`chr11:108346516-108346592`, 98.0% canonical junction loss in cerebellum, `2882 aa` / PTC codon `2883 TGA`, NMD).
3. **`ClinVar 4854718` — `c.331+2857A>C` (`chr11:108232180:A>C`)**: 106 bp frameshifting pseudoexon in Intron 4 (`chr11:108232102-108232207`, `125 aa` / PTC codon `126 TGA`, NMD, RepeatMasker `UNIQUE`), sharing its 9.54-bit cryptic 5' donor (`108232207`) with RNA-confirmed `c.331+2800A>G` (`ClinVar 1730083`).
4. **`ClinVar 3131075` — `c.497-3809A>G` (`chr11:108240144:A>G`)**: 160 bp frameshifting pseudoexon in Intron 5 (`chr11:108239980-108240139`, 97.1% canonical loss, `168 aa` / PTC codon `169 TAA`, NMD; diverged `L1MC2` locus).
5. **`ClinVar 3131071` — `c.332-11T>G`** (`+10 nt` Exon 5 extension, `111 aa` / PTC codon `112 TGA`, NMD; AT-rich `(ATTT)n` caveat) and **`ClinVar 2679756` — `c.5005+86T>A`** (`+82 nt` Exon 33 extension, 5'ss `+4T>A` `ACT|GTATGT → ACT|GTAAGT`, `1676 aa` / PTC codon `1677 TGA`, NMD; `Tigger3a` caveat).

### 4. Exact Primary `hg38` (GGGenome + Transcript-Aware Ensembl) & `RefSeq RNA` (BLAST + Soft-Clip Rescue) Off-Target Audit (All 13 Audited ASOs)
Full machine-readable output: `results/offtarget_blast/flagship_aso_blast_offtarget.tsv` (100% mathematical recall for edit ≤ 1 on primary `hg38` chromosomes `chr1–22, X, Y, M` — sequence-identical to `GRCh38.p14 Primary Assembly` — plus heuristic `blastn-short` human `refseq_rna` verified character-by-character with exact semi-global Levenshtein soft-clipping rescue, where rank-#200 bitscores drop to `24.7–26.5` bits well below any edit ≤ 1 hit [`≥ 29.2` bits for 1-nt deletion bulges, `S = 31`; `≥ 30.1` bits for terminal clipped `16/16` bulges]; **12/13 audited ASOs — and 100% of `PASS_EXCELLENT`, `PASS_VERY_GOOD`, and `PASS_GOOD` candidates — have `0 / 0 / 0` edit ≤ 1 hits in `RefSeq RNA`**; the sole `edit = 1` RefSeq RNA hit is a predicted 5' UTR 1-nt bulge in `CXXC5` [`XM_047417302.1`] on the already-downgraded `CAUTION` window `ATM-3131075-ASO2`):

| ASO ID | Variant (ClinVar) | ASO Sequence (`5'→3'`) | Target GRCh38 (`chr11`) | RefSeq RNA (`0 / 1sub / 1blg / 2sub / 2gap`) | hg38 Primary (`0 / 1sub / 1blg`) | Sense Pre-mRNA Off-Target Details (Transcript-Aware Ensembl) | Grade |
| :--- | :--- | :--- | :--- | :---: | :---: | :--- | :--- |
| `ATM-3068446-ASO1` | `c.8152-260G>A` (`3068446`) | `TACCTGAGTAAAACAGCACT` | `108335566-108335585` | **0 / 0 / 0 / 0 / 2** (edit=2 gap: `BMP2K;FAR2`) | **0 / 0 / 1** | lncRNA intron: ENSG00000253880(lncRNA,intron,1nt_bulge,chr8:6217667-6217685(-)) | `PASS_GOOD_LNCRNA_INTRON_ONLY` |
| `ATM-3068446-ASO2` | `c.8152-260G>A` (`3068446`) | `GCATACTGCAAATACCTGAG` | `108335578-108335597` | **0 / 0 / 0 / 2 / 0** | **0 / 0 / 0** | None (0 sense pre-mRNA hits) | **PASS_EXCELLENT** |
| `ATM-3068446-ASO3` | `c.8152-260G>A` (`3068446`) | `CAACTTGCACTATTCAAGGA` | `108335412-108335431` | **0 / 0 / 0 / 0 / 0** | **0 / 0 / 0** | None (0 sense pre-mRNA hits) | **PASS_EXCELLENT** |
| `ATM-3624657-ASO1` | `c.2169G>A` (`3624657`) | `AAGGACACCTACCAAAAGAC` | `108256249-108256268` | **0 / 0 / 0 / 0 / 0** | **0 / 0 / 0** | None (0 sense pre-mRNA hits) | **PASS_EXCELLENT** |
| `ATM-3131080-ASO1` | `c.8584+607A>G` (`3131080`) | `GGAGGGAGTTGTCTTTAGCT` | `108346514-108346533` | **0 / 0 / 0 / 3 / 2** (edit=2 gap: `CECR7;PEA15`) | **0 / 1 / 1** | lncRNA intron: LINC00378(lncRNA,intron,1mm_sub,chr13:60911754-60911773(+)) | `PASS_GOOD_LNCRNA_INTRON_ONLY` |
| `ATM-3131080-ASO2` | `c.8584+607A>G` (`3131080`) | `CTGGGAACTCTTTCAAAACA` | `108346573-108346592` | **0 / 0 / 0 / 0 / 1** (edit=2 gap: `PTPN3`) | **0 / 1 / 0** | Coding intron: USH2A(protein_coding,intron,1mm_sub,chr1:215982049-215982068(-)) | `CAUTION_1EDIT_CODING_INTRON` |
| `ATM-INT4-SHARED` | `c.331+2857A>C / c.331+2800A>G` (`4854718+1730083`) | `CTTACATGACCAGCATTGAT` | `108232193-108232212` | **0 / 0 / 0 / 0 / 1** (edit=2 gap: `CHRM3`) | **0 / 1 / 0** | Coding intron: AGBL1(protein_coding,intron,1mm_sub,chr15:86451251-86451270(+)) | `CAUTION_1EDIT_CODING_INTRON` |
| `ATM-4854718-ASO1` | `c.331+2857A>C` (`4854718`) | `ACTGCAAGGCAAAACTACTG` | `108232083-108232102` | **0 / 0 / 0 / 1 / 1** (edit=2 gap: `MRRF`) | **0 / 1 / 0** | None (0 sense pre-mRNA hits) | **PASS_VERY_GOOD** |
| `ATM-920659-ASO1` | `c.990A>T` (`920659`) | `ACCTCTACTTCCTATATGAC` | `108247033-108247052` | **0 / 0 / 0 / 1 / 0** | **0 / 0 / 0** | None (0 sense pre-mRNA hits) | **PASS_EXCELLENT** |
| `ATM-920659-ASO2` | `c.990A>T` (`920659`) | `CCTGAAGAATACTTACCTCT` | `108247047-108247066` | **0 / 0 / 0 / 0 / 0** | **0 / 0 / 1** | Non-canonical exon boundary: TESPA1(protein_coding,noncanon_coding_exon(ENST00000868658,4/19bp),1nt_bulge,chr12:54976882-54976900(-)) | `CAUTION_1EDIT_NONCANON_EXON_BOUNDARY` |
| `ATM-3131075-ASO1` | `c.497-3809A>G` (`3131075`) | `CACCAAAAGTGAACCTTGGA` | `108240120-108240139` | **0 / 0 / 0 / 1 / 0** | **0 / 2 / 1** | lncRNA intron: ENSG00000254394(lncRNA,intron,1nt_bulge,chr8:82425534-82425552(+)); ENSG00000262801(lncRNA,intron,1mm_sub,chr16:13389096-13389115(+)) | `PASS_GOOD_LNCRNA_INTRON_ONLY` |
| `ATM-3131075-ASO2` | `c.497-3809A>G` (`3131075`) | `TGCTGTGTGTGTCCAGTGGA` | `108240016-108240035` | **0 / 0 / 1 / 0 / 1** (edit=1: `CXXC5(XM_047417302.1)`; edit=2 gap: `NFASC`) | **0 / 2 / 4** | Coding intron: FASTKD2(protein_coding,retained_intron_tx(ENST00000487777,intronic_in_canonical,19/19bp),1nt_bulge,chr2:206789583-206789601(+)); CXXC5(protein_coding,intron,1nt_bulge,chr5:139670871-139670889(+)); lncRNA intron: CALML3-AS1(lncRNA,intron,1mm_sub,chr10:5545383-5545402(-)) | `CAUTION_1EDIT_REFSEQ_RNA_EXON_AND_CODING_INTRON` |
| `ATM-3131075-ASO3` | `c.497-3809A>G` (`3131075`) | `GATGTTGACAGTAGGGCATG` | `108240034-108240053` | **0 / 0 / 0 / 0 / 0** | **0 / 1 / 2** | lncRNA intron: ENSG00000306193(lncRNA,intron,1nt_bulge,chr7:42868836-42868854(+)) | `PASS_GOOD_LNCRNA_INTRON_ONLY` |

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
