# /// script
# requires-python = ">=3.11"
# dependencies = [
#   "alphagenome>=2.1.0",
#   "grpcio",
#   "matplotlib>=3.8",
#   "pandas>=2.0",
#   "pyarrow>=14.0",
#   "numpy>=1.26",
#   "python-dotenv",
#   "polite-http>=0.1.4",
# ]
# ///
"""
Step 9 (Standalone, Portable & Visually Audited):
Generate Publication-Quality Figures (zero external plugin dependencies):
  1. Fig 1: Calibration Benchmark ROC & Precision-Recall Curves + Score Distribution
     (dynamically reads exact 1-based control counts and specificity thresholds from
     `results/atm_avi_merged.parquet` and `results/calibration_summary.json`).
  2. Fig 2a-2d: Live AlphaGenome 2 Multi-Track Splicing + Continuous RNA-seq Co-Plots
     (Cerebellum UBERON:0002037; REF vs ALT Sashimi arcs + Splice Usage + Continuous RNA-seq)
     using our standalone 1-based `data/reference/atm_mane_select_grch38.json` transcript
     annotation (no external GENCODE feather plugin needed):
       - ClinVar 3068446 (c.8152-260G>A, Novel NIH UDN A-T, 160bp PE in Intron 55)
       - ClinVar 3624657 (c.2169G>A, p.Val723=, Validated ClinVar-lag A-T [Lee et al. Cell 2025], Exon 14 cryptic 3'ss -46nt)
       - ClinVar 3131080 (c.8584+607A>G, Novel Deep-Intronic 77bp PE in Intron 58, 98.0% canonical loss)
       - ClinVar 3131075 (c.497-3809A>G, Novel Deep-Intronic 160bp PE in Intron 5, 97.1% canonical loss)
"""

import json
import os
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import dotenv
from alphagenome.data import genome, transcript
from alphagenome.models.v2 import dna_client
from alphagenome.visualization import plot_components

WORKDIR = Path(__file__).resolve().parent.parent
REF_JSON = WORKDIR / "data/reference/atm_mane_select_grch38.json"
MERGED_PARQUET = WORKDIR / "results/atm_avi_merged.parquet"
CAL_JSON = WORKDIR / "results/calibration_summary.json"
FIG_DIR = WORKDIR / "results/figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)


def roc_curve_np(y_true, y_score):
    order = np.argsort(-y_score)
    y = y_true[order]
    tps = np.cumsum(y)
    fps = np.cumsum(1 - y)
    tpr = np.concatenate(([0.0], tps / y.sum()))
    fpr = np.concatenate(([0.0], fps / (len(y) - y.sum())))
    auroc = float(np.trapezoid(tpr, fpr))
    return fpr, tpr, auroc


def pr_curve_np(y_true, y_score):
    order = np.argsort(-y_score)
    y = y_true[order]
    tps = np.cumsum(y)
    prec = tps / np.arange(1, len(y) + 1)
    rec = tps / y.sum()
    rec_prev = np.concatenate(([0.0], rec[:-1]))
    auprc = float(np.sum((rec - rec_prev) * prec))
    return rec, prec, auprc


def make_calibration_figure():
    df = pd.read_parquet(MERGED_PARQUET)
    cal = json.load(open(CAL_JSON))
    scored = df[df["avi_phred"].notna()].copy()

    is_pos_all = scored["cohort"].str.startswith("POS_CTRL")
    is_pos_nc = scored["cohort"].isin(["POS_CTRL_NONCANON_INTRON", "POS_CTRL_SYNONYMOUS", "POS_CTRL_ATIPEKSEN"])
    is_neg = scored["cohort"].str.startswith("NEG_CTRL")

    n_all = int(is_pos_all.sum())
    n_nc = int(is_pos_nc.sum())
    n_neg = int(is_neg.sum())
    spec20 = cal["all_positive_vs_benign"]["thresholds"]["phred>=20.0"]["specificity"] * 100.0
    spec25 = cal["all_positive_vs_benign"]["thresholds"]["phred>=25.0"]["specificity"] * 100.0

    fig, axes = plt.subplots(1, 3, figsize=(17.2, 5.2), facecolor="white")

    # Panel A: ROC
    ax = axes[0]
    for label, mask, col, ls in [
        (f"All Pathogenic/LP vs Benign (n={n_all} vs {n_neg})", is_pos_all, "#1f4e79", "-"),
        (f"Non-Canonical + Synonymous vs Benign (n={n_nc} vs {n_neg})", is_pos_nc, "#d95f02", "--"),
    ]:
        sub = scored[mask | is_neg]
        y = mask.loc[sub.index].astype(int).to_numpy()
        s = sub["avi_phred"].to_numpy(dtype=float)
        fpr, tpr, auroc = roc_curve_np(y, s)
        ax.plot(fpr, tpr, color=col, linestyle=ls, linewidth=2.4, label=f"{label}\nAUROC = {auroc:.4f}")
    ax.plot([0, 1], [0, 1], "k:", alpha=0.4)
    ax.set_xlabel("False Positive Rate (1 - Specificity)", fontsize=10)
    ax.set_ylabel("True Positive Rate (Sensitivity)", fontsize=10)
    ax.set_title("A. ATM Splice Benchmark ROC", fontsize=11, fontweight="bold")
    ax.legend(loc="lower right", fontsize=8.3, frameon=True)
    ax.grid(alpha=0.25)

    # Panel B: Precision-Recall
    ax = axes[1]
    for label, mask, col, ls in [
        (f"All Pathogenic/LP (n={n_all})", is_pos_all, "#1f4e79", "-"),
        (f"Non-Canonical + Synonymous (n={n_nc})", is_pos_nc, "#d95f02", "--"),
    ]:
        sub = scored[mask | is_neg]
        y = mask.loc[sub.index].astype(int).to_numpy()
        s = sub["avi_phred"].to_numpy(dtype=float)
        rec, prec, auprc = pr_curve_np(y, s)
        ax.plot(rec, prec, color=col, linestyle=ls, linewidth=2.4, label=f"{label}\nAUPRC = {auprc:.4f}")
    ax.set_xlabel("Recall (Sensitivity)", fontsize=10)
    ax.set_ylabel("Precision", fontsize=10)
    ax.set_title("B. ATM Splice Benchmark PR Curve", fontsize=11, fontweight="bold")
    ax.legend(loc="lower left", fontsize=8.3, frameon=True)
    ax.grid(alpha=0.25)

    # Panel C: Phred score distributions + clean, non-overlapping landmark labels
    ax = axes[2]
    neg_vals = scored[is_neg]["avi_phred"].to_numpy()
    pos_nc_vals = scored[is_pos_nc]["avi_phred"].to_numpy()
    bins = np.linspace(0, 38, 30)
    ax.hist(neg_vals, bins=bins, alpha=0.55, color="#4daf4a", label=f"Benign/LB Controls (n={n_neg})", density=True)
    ax.hist(pos_nc_vals, bins=bins, alpha=0.55, color="#e41a1c", label=f"Non-Canon/Syn Pathogenic (n={n_nc})", density=True)
    ax.axvline(20.0, color="#333333", linestyle="--", linewidth=1.3, label=f"Phred=20 ({spec20:.2f}% Spec)")
    ax.axvline(25.0, color="#000000", linestyle=":", linewidth=1.4, label=f"Phred=25 ({spec25:.2f}% Spec)")

    # Carefully spaced (x_pt, y_pt, x_txt, y_txt, ha) well inside xlim=(0, 39.5) and ylim=(0, 0.215)
    marks = [
        ("c.5763-1050A>G (UK PE)",   18.44, 0.088, 17.4, 0.104, "right", "#984ea3"),
        ("c.8152-260G>A (NIH UDN)",  22.52, 0.150, 21.8, 0.172, "right", "#0072b2"),
        ("c.497-3809A>G (Novel PE)", 24.98, 0.122, 26.0, 0.145, "left",  "#0072b2"),
        ("c.7865C>T (Atipeksen)",    31.30, 0.080, 30.8, 0.102, "center","#984ea3"),
    ]
    ax.set_xlim(0, 41.5)
    ax.set_ylim(0, 0.215)
    for txt, xv, yv, xt, yt, ha, c in marks:
        ax.scatter([xv], [yv], color=c, s=55, zorder=6, edgecolor="white", linewidth=0.9)
        ax.annotate(
            txt, (xv, yv), xytext=(xt, yt),
            fontsize=7.3, color=c, fontweight="bold", ha=ha, va="bottom",
            arrowprops=dict(arrowstyle="-", color=c, lw=0.85, alpha=0.75),
            bbox=dict(boxstyle="round,pad=0.20", facecolor="white", edgecolor=c, alpha=0.92, lw=0.65),
        )

    ax.set_xlabel("AlphaGenome AVI Phred Score", fontsize=10)
    ax.set_ylabel("Density", fontsize=10)
    ax.set_title("C. Calibration & Novel VUS Placement", fontsize=11, fontweight="bold")
    ax.legend(loc="upper left", fontsize=7.4, frameon=True, framealpha=0.92)
    ax.grid(alpha=0.25)

    plt.tight_layout()
    out_p = FIG_DIR / "fig1_atm_calibration_benchmark.png"
    fig.savefig(out_p, facecolor="white", transparent=False, dpi=180, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {out_p}")


def build_atm_transcript_standalone() -> transcript.Transcript:
    """Build ATM MANE Select Transcript directly from our tracked 1-based JSON (zero external plugins!)."""
    ref = json.load(open(REF_JSON))
    assert ref["coordinate_system"] == "GRCh38_1based_closed"
    chrom = ref["chromosome"]
    # genome.Interval uses 0-based half-open [start_1b - 1, end_1b)
    ex_ivs = [genome.Interval(chrom, int(e["start_1b"]) - 1, int(e["end_1b"]), strand="+") for e in ref["exons"]]
    cds_ivs = [genome.Interval(chrom, int(c["start_1b"]) - 1, int(c["end_1b"]), strand="+") for c in ref["cds"]]
    return transcript.Transcript(
        exons=ex_ivs,
        cds=cds_ivs,
        transcript_id=ref["transcript_id"],
        gene_id=ref["gene_id"],
        uniprot_id=ref["uniprot_id"],
        info={"gene_name": "ATM", "transcript_name": ref["refseq_mane"]},
    )


def make_flagship_sashimi_plots():
    dotenv.load_dotenv(os.path.expanduser("~/.env"))
    client = dna_client.create(os.environ["ALPHAGENOME_API_KEY"], timeout=60)
    atm_tx = build_atm_transcript_standalone()

    flagships = [
        ("3068446", "c.8152-260G>A (Novel NIH UDN A-T VUS — 160bp Pseudoexon, Intron 55)", "chr11:108335585:G>A", 108334900, 108336100),
        ("3624657", "c.2169G>A (p.Val723=, A-T ClinVar-lag [Lee 2025] — Exon 14 Cryptic Acceptor, -46nt)", "chr11:108256259:G>A", 108253800, 108256600),
        ("3131080", "c.8584+607A>G (Novel Deep-Intronic VUS — 77bp Pseudoexon, Intron 58)", "chr11:108346515:A>G", 108345700, 108347500),
        ("3131075", "c.497-3809A>G (Novel Deep-Intronic VUS — 160bp Pseudoexon, Intron 5)", "chr11:108240144:A>G", 108235600, 108244200),
    ]

    for cid, title, vstr, w_s, w_e in flagships:
        variant = genome.Variant.from_str(vstr)
        interval = variant.reference_interval.resize(dna_client.SEQUENCE_LENGTH_1MB)
        var_out = client.predict_variant(
            interval=interval,
            variant=variant,
            condition="UBERON:0002037",
            requested_outputs=[
                dna_client.OutputType.RNA_SEQ,
                dna_client.OutputType.SPLICE_SITES,
                dna_client.OutputType.SPLICE_SITE_USAGE,
                dna_client.OutputType.SPLICE_JUNCTIONS,
            ],
        )

        plot_iv = genome.Interval("chr11", w_s, w_e)
        ref_rna = var_out.reference.rna_seq.filter_to_positive_strand().slice_by_interval(plot_iv, match_resolution=True)
        alt_rna = var_out.alternate.rna_seq.filter_to_positive_strand().slice_by_interval(plot_iv, match_resolution=True)
        ref_su = var_out.reference.splice_site_usage.filter_to_positive_strand().slice_by_interval(plot_iv, match_resolution=True)
        alt_su = var_out.alternate.splice_site_usage.filter_to_positive_strand().slice_by_interval(plot_iv, match_resolution=True)
        ref_j = var_out.reference.splice_junctions.filter_to_strand("+").intersect_with_interval(plot_iv)
        alt_j = var_out.alternate.splice_junctions.filter_to_strand("+").intersect_with_interval(plot_iv)

        # Keep clean single primary ENCODE Cerebellum polyA+ RNA-seq track (index 0) per modality so tracks are
        # cleanly labeled and Sashimi count annotations have generous vertical breathing room (zero overlap!).
        rna_idx = [0]
        su_idx = [0]
        j_mask = np.zeros(ref_j.num_tracks, dtype=bool)
        j_mask[0] = True
        ref_rna_1 = ref_rna.select_tracks_by_index(rna_idx)
        alt_rna_1 = alt_rna.select_tracks_by_index(rna_idx)
        ref_su_1 = ref_su.select_tracks_by_index(su_idx)
        alt_su_1 = alt_su.select_tracks_by_index(su_idx)
        ref_j_1 = ref_j.filter_tracks(j_mask)
        alt_j_1 = alt_j.filter_tracks(j_mask)

        rna_name = str(ref_rna_1.metadata["name"].iloc[0])
        j_name = str(ref_j_1.names[0])

        components = [
            plot_components.TranscriptAnnotation([atm_tx], fig_height=0.8),
            plot_components.OverlaidTracks(
                tdata={"REF": ref_rna_1, "ALT": alt_rna_1},
                colors={"REF": "#4c72b0", "ALT": "#dd3428"},
                ylabel_template=f"RNA-seq (+)\n{rna_name}",
                track_height=1.5,
            ),
            plot_components.OverlaidTracks(
                tdata={"REF": ref_su_1, "ALT": alt_su_1},
                colors={"REF": "#4c72b0", "ALT": "#dd3428"},
                ylabel_template="Splice Usage (+)\nCerebellum",
                track_height=1.4,
            ),
            plot_components.Sashimi(
                junction_track=ref_j_1,
                ylabel_template=f"REF Junctions\n{j_name}",
                fig_height=2.3,
                filter_threshold=0.35,
                annotate_counts=True,
                normalize_values=False,
                interval_contained=True,
            ),
            plot_components.Sashimi(
                junction_track=alt_j_1,
                ylabel_template=f"ALT Junctions\n{j_name}",
                fig_height=2.3,
                filter_threshold=0.35,
                annotate_counts=True,
                normalize_values=False,
                interval_contained=True,
            ),
        ]

        fig = plot_components.plot(
            components=components,
            interval=plot_iv,
            fig_width=18.5,
            fig_height_scale=1.0,
            title=f"ATM ClinVar {cid} — {title} | {vstr} (AlphaGenome 2 Observed Cerebellum)",
            annotations=[plot_components.VariantAnnotation([variant])],
            hspace=0.45,
        )
        out_p = FIG_DIR / f"fig2_clinvar_{cid}_cerebellum_sashimi.png"
        fig.savefig(out_p, facecolor="white", transparent=False, dpi=160, bbox_inches="tight")
        plt.close(fig)
        print(f"Saved {out_p} (RNA track={rna_name}, Junc track={j_name})")


if __name__ == "__main__":
    make_calibration_figure()
    make_flagship_sashimi_plots()
