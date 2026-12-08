"""Build manuscript and figures from processed pipeline outputs."""
import argparse
from pathlib import Path

from docx import Document
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("results", type=Path)
parser.add_argument("manuscript", type=Path)
parser.add_argument("out", type=Path)
args = parser.parse_args()
args.out.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({"font.size": 9, "pdf.fonttype": 42, "axes.spines.top": False,
                     "axes.spines.right": False, "savefig.facecolor": "white"})
blue = "#236A8D"
orange = "#AF4C21"

def save(fig, name):
    for extension in ("pdf", "png"):
        fig.savefig(args.out / f"{name}.{extension}", dpi=300)
    plt.close(fig)

rna_qc = pd.read_csv(args.results / "rna_sample_qc.csv")
protein_qc = pd.read_csv(args.results / "protein_qc/sample_qc.csv")
fig, axes = plt.subplots(2, 1, figsize=(8.2, 5.4), layout="constrained")
for index, (ax, qc, metric, ylabel, color) in enumerate([
    (axes[0], rna_qc, rna_qc["counts"] / 1e6, "RNA feature counts (millions)", blue),
    (axes[1], protein_qc, 100 * protein_qc["missing_fraction"], "Unavailable protein values (%)", orange),
]):
    groups = list(qc.groupby("condition", sort=False).groups.values())
    for x, positions in enumerate(groups):
        values = metric.iloc[positions].to_numpy()
        ax.scatter(x + np.linspace(-.16, .16, len(values)), values, color=color, s=24)
    ax.set_xticks(range(len(groups)), [qc.condition.iloc[g[0]] for g in groups], rotation=20, ha="right")
    ax.set_ylabel(ylabel)
    ax.set_ylim(bottom=0)
    ax.set_title("A  QuantSeq" if index == 0 else "B  Proteomics", loc="left", fontweight="bold")
save(fig, "Figure_1_technical_QC")

matched = pd.read_csv(args.results / "matched_effects.csv.gz")
concordance = pd.read_csv(args.results / "concordance.csv")
fig, axes = plt.subplots(2, 2, figsize=(8.2, 6.5), sharex=True, sharey=True, layout="constrained")
max_x = np.abs(matched.rna_log2_fc).max() * 1.05
max_y = np.abs(matched.protein_log2_fc).max() * 1.05
for panel, ax, row in zip("ABCD", axes.flat, concordance.itertuples()):
    points = matched.loc[matched.cell_line.eq(row.cell_line) & matched.time.eq(row.rna_time)]
    assert len(points) == row.genes
    ax.axhline(0, color=".6", linewidth=.7)
    ax.axvline(0, color=".6", linewidth=.7)
    ax.scatter(points.rna_log2_fc, points.protein_log2_fc, s=4, color=blue, alpha=.27, rasterized=True)
    ax.set_title(f"{panel}  {row.cell_line} · RNA {row.rna_time}", loc="left", fontweight="bold")
    ax.text(.03, .97, f"ρ = {row.spearman_rho:.3f}\nn = {row.genes:,} genes",
            transform=ax.transAxes, va="top")
    ax.set(xlim=(-max_x, max_x), ylim=(-max_y, max_y))
fig.supxlabel("RNA log₂ fold change (5 Gy / control)")
fig.supylabel("Protein log₂ fold change (5 Gy / control)")
save(fig, "Figure_2_RNA_protein_concordance")

ranked = pd.read_excel(args.results / "lncRNA_5Gy_rankings.xlsx", sheet_name="All ranked")
top = ranked.loc[ranked["rank"].le(3)].copy()
fig, axes = plt.subplots(3, 2, figsize=(8.2, 6.8), sharex=True, layout="constrained")
for panel, ax, (line, time) in zip("ABCDEF", axes.flat, (
    (line, time) for line in ("SK-mel-5", "SK-mel-28", "A375") for time in ("6h", "24h")
)):
    panel_data = top.loc[top.cell_line.eq(line) & top.time.eq(time)].sort_values("rank")
    effect = panel_data.rna_log2_fc
    ax.axvline(0, color=".35", linewidth=.8)
    labels = [f"{row.rank}. {row.symbol}" for row in panel_data.itertuples()]
    bars = ax.barh(labels, effect, color=np.where(effect.ge(0), blue, orange))
    ax.bar_label(bars, labels=[f"{value:+.2f}" for value in effect], padding=3, fontsize=8)
    extent = top.rna_log2_fc.abs().max() + 1.1
    ax.set_xlim(-extent, extent)
    ax.invert_yaxis()
    ax.set_title(f"{panel}  {line} · {time}", loc="left", fontweight="bold")
fig.supxlabel("RNA log₂ fold change (5 Gy / control)")
save(fig, "Figure_3_lncRNA_candidates")
concordance.to_csv(args.out / "Table_1_RNA_protein_concordance.csv", index=False)
top.to_csv(args.out / "Table_2_top_lncRNA_candidates.csv", index=False)
ranked.to_csv(args.out / "Table_S1_all_ranked_lncRNAs.csv", index=False)
matched.to_csv(args.out / "Table_S2_matched_RNA_protein_effects.csv.gz", index=False,
               compression={"method": "gzip", "mtime": 0})

doc = Document()
for line in args.manuscript.read_text().splitlines():
    if not line.strip():
        continue
    if line.startswith("#"):
        heading, title = line.split(" ", 1)
        doc.add_heading(title, level=len(heading) - 1)
    else:
        doc.add_paragraph(line)
doc.save(args.out / "Manuscript.docx")
