"""Build manuscript and figures from processed pipeline outputs."""
import argparse
from pathlib import Path
from matplotlib.colors import TwoSlopeNorm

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
parser.add_argument("--candidate-pairs", type=Path,
                    default=Path(__file__).resolve().parent / "paper/candidate_pairs.csv")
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
def display_condition(condition):
    if condition.endswith("_5gy"):
        return condition.removesuffix("_5gy") + " · 5 Gy, 24 h"
    if condition.endswith("_0gy"):
        return condition.removesuffix("_0gy") + " · control"
    line, time = condition.rsplit("-", 1)
    return f"{line} · control" if time == "C" else f"{line} · 5 Gy, {time[:-1]} h"

for index, (ax, qc, metric, ylabel, color) in enumerate([
    (axes[0], rna_qc, rna_qc["counts"] / 1e6, "RNA feature counts (millions)", blue),
    (axes[1], protein_qc, 100 * protein_qc["missing_fraction"], "Unavailable protein values (%)", orange),
]):
    groups = list(qc.groupby("condition", sort=False).groups.values())
    for x, positions in enumerate(groups):
        values = metric.iloc[positions].to_numpy()
        ax.scatter(x + np.linspace(-.16, .16, len(values)), values, color=color, s=24)
    ax.set_xticks(range(len(groups)), [display_condition(qc.condition.iloc[g[0]]) for g in groups], rotation=27, ha="right", fontsize=8)
    ax.set_ylabel(ylabel)
    ax.set_ylim(bottom=0)
    ax.set_title("A  QuantSeq · 3 technical measurements" if index == 0 else "B  Proteomics · 4 technical measurements", loc="left", fontweight="bold")
save(fig, "Figure_1_technical_QC")

matched = pd.read_csv(args.results / "matched_effects.csv.gz")
concordance = pd.read_csv(args.results / "concordance.csv")
fig, axes = plt.subplots(1, 2, figsize=(8.2, 3.9), sharex=True, sharey=True, layout="constrained")
max_x = np.abs(matched.rna_log2_fc).max() * 1.05
max_y = np.abs(matched.protein_log2_fc).max() * 1.05
comparison_order = concordance.set_index(["rna_time", "cell_line"]).loc[
    [("24h", line) for line in ("SK-mel-5", "SK-mel-28")]
].reset_index()
for panel, ax, row in zip("AB", axes, comparison_order.itertuples()):
    points = matched.loc[matched.cell_line.eq(row.cell_line) & matched.time.eq(row.rna_time)]
    assert len(points) == row.genes
    ax.axhline(0, color=".6", linewidth=.7)
    ax.axvline(0, color=".6", linewidth=.7)
    ax.scatter(points.rna_log2_fc, points.protein_log2_fc, s=4, color=blue, alpha=.27, rasterized=True)
    ax.set_title(f"{panel}  {row.cell_line} · 24 h matched", loc="left", fontweight="bold")
    ax.text(.03, .97, f"ρ = {row.spearman_rho:.3f}\nn = {row.genes:,} genes",
            transform=ax.transAxes, va="top")
    ax.set(xlim=(-max_x, max_x), ylim=(-max_y, max_y))
fig.supxlabel("24 h RNA log₂ fold change (5 Gy / control)")
fig.supylabel("24 h protein log₂ fold change (5 Gy / control)")
save(fig, "Figure_2_RNA_protein_concordance")

ranked = pd.read_excel(args.results / "lncRNA_5Gy_rankings.xlsx", sheet_name="All ranked")
top = ranked.loc[ranked["rank"].le(20)].copy()
fig, axes = plt.subplots(3, 2, figsize=(11, 15), sharex=True, layout="constrained")
fig.suptitle("Top 20 lncRNAs per RNA comparison", fontweight="bold")
for panel, ax, (line, time) in zip("ABCDEF", axes.flat, (
    (line, time) for line in ("SK-mel-5", "SK-mel-28", "A375") for time in ("24h", "6h")
)):
    panel_data = top.loc[top.cell_line.eq(line) & top.time.eq(time)].sort_values("rank")
    effect = panel_data.rna_log2_fc
    ax.axvline(0, color=".35", linewidth=.8)
    labels = [f"{row.rank}. {row.symbol}" for row in panel_data.itertuples()]
    bars = ax.barh(labels, effect, color=np.where(effect.ge(0), blue, orange))
    ax.bar_label(bars, labels=[f"{value:+.2f}" for value in effect], padding=3, fontsize=6)
    ax.tick_params(axis="y", labelsize=7)
    extent = top.rna_log2_fc.abs().max() + 1.1
    ax.set_xlim(-extent, extent)
    ax.invert_yaxis()
    ax.set_title(f"{panel}  {line} · RNA {time[:-1]} h", loc="left", fontweight="bold")
fig.supxlabel("RNA log₂ fold change (5 Gy / control)")
save(fig, "Figure_3_lncRNA_candidates")
concordance.to_csv(args.out / "Table_1_RNA_protein_concordance.csv", index=False)
top.loc[top["rank"].le(3)].to_csv(args.out / "Table_2_top_lncRNA_candidates.csv", index=False)
ranked.to_csv(args.out / "Table_S1_all_ranked_lncRNAs.csv", index=False)
matched.to_csv(args.out / "Table_S2_matched_RNA_protein_effects.csv.gz", index=False,
               compression={"method": "gzip", "mtime": 0})

# Compare directions only where both assays meet the descriptive magnitude cutoff.
cutoff = np.log2(1.5)
large = matched.loc[matched.rna_log2_fc.abs().ge(cutoff)
                    & matched.protein_log2_fc.abs().ge(cutoff)].copy()
large["direction_pattern"] = (
    np.where(large.rna_log2_fc.gt(0), "RNA up", "RNA down") + pd.Series(
        np.where(large.protein_log2_fc.gt(0), ", protein up", ", protein down"),
        index=large.index,
    )
)
large.to_csv(args.out / "Table_S3_large_matched_effects.csv", index=False)
patterns = ["RNA up, protein up", "RNA down, protein down",
            "RNA up, protein down", "RNA down, protein up"]
directions = (large.groupby(["cell_line", "time", "direction_pattern"]).size()
              .unstack(fill_value=0).reindex(columns=patterns, fill_value=0))
directions.to_csv(args.out / "Table_3_matched_direction_counts.csv")

definitions = pd.read_csv(args.candidate_pairs)
candidate_rna = ranked[[
    "entrez_id", "cell_line", "time", "rank", "rna_log2_fc",
    "control_pooled_counts", "dose_pooled_counts",
]].rename(columns={"entrez_id": "lncrna_entrez_id", "rna_log2_fc": "lncrna_log2_fc"})
rna_neighbor = pd.read_csv(args.results / "rna_effects.csv.gz")[[
    "entrez_id", "cell_line", "time", "rna_log2_fc",
]].dropna(subset=["entrez_id"])
rna_neighbor = rna_neighbor.drop_duplicates(["entrez_id", "cell_line", "time"], keep=False)
rna_neighbor = rna_neighbor.rename(columns={"entrez_id": "neighbor_entrez_id",
                                           "rna_log2_fc": "neighbor_rna_log2_fc"})
protein_neighbor = pd.read_csv(args.results / "protein_effects.csv.gz")[[
    "entrez_id", "cell_line", "protein_log2_fc",
]].rename(columns={"entrez_id": "neighbor_entrez_id"})
protein_neighbor["cell_line"] = protein_neighbor.cell_line.map({"Mel5": "SK-mel-5", "Mel28": "SK-mel-28"})
pairs = definitions.merge(candidate_rna, on="lncrna_entrez_id", validate="one_to_many")
pairs = pairs.loc[pairs.cell_line.isin(protein_neighbor.cell_line)].copy()
pairs = pairs.merge(rna_neighbor, on=["neighbor_entrez_id", "cell_line", "time"],
                    how="left", validate="many_to_one")
pairs = pairs.merge(protein_neighbor, on=["neighbor_entrez_id", "cell_line"],
                    how="left", validate="many_to_one")
pairs["protein_status"] = np.where(pairs.protein_log2_fc.notna(),
                                   "quantified", "no qualifying estimate")
pairs = pairs.sort_values(["lncrna", "cell_line", "time"], key=lambda field: (
    field.map({"6h": 6, "24h": 24}) if field.name == "time" else field
))
pairs.to_csv(args.out / "Table_4_lncrna_neighbor_comparisons.csv", index=False)

fig, axes = plt.subplots(1, 2, figsize=(10.8, 5), layout="constrained",
                         gridspec_kw={"width_ratios": [1, 1.25]})
ordered = [(row.cell_line, row.rna_time) for row in comparison_order.itertuples()]
direction_plot = directions.reindex(ordered, fill_value=0)
direction_plot.index = [f"{line} · 24 h matched" for line, _ in ordered]
direction_plot.plot.barh(stacked=True, color=[blue, "#448C84", orange, "#D78C57"],
                         width=.64, ax=axes[0])
axes[0].invert_yaxis()
axes[0].set(xlabel="Matched genes changing ≥1.5-fold in both assays", ylabel="")
axes[0].set_title("A  Direction of large matched effects", loc="left", fontweight="bold")
axes[0].legend(loc="upper center", bbox_to_anchor=(.5, -.14), ncol=2, fontsize=7, frameon=False)

effect_columns = ["lncrna_log2_fc", "neighbor_rna_log2_fc", "protein_log2_fc"]
matched_pairs = pairs.loc[pairs.time.eq("24h")]
values = matched_pairs[effect_columns].to_numpy()
palette = plt.colormaps["RdBu"].copy()
palette.set_bad("#e9e9e9")
limit = max(1, np.nanmax(np.abs(values)))
heat = axes[1].imshow(values, cmap=palette, norm=TwoSlopeNorm(0, -limit, limit), aspect="auto")
axes[1].set_xticks(range(3), ["lncRNA", "Neighbor mRNA", "Protein 24 h"])
axes[1].set_yticks(range(len(matched_pairs)), [
    f"{row.lncrna} / {row.neighbor}\n{row.cell_line} · RNA {row.time}"
    for row in matched_pairs.itertuples()
], fontsize=8)
for (row, col), value in np.ndenumerate(values):
    label = "NA" if np.isnan(value) else f"{value:+.2f}"
    axes[1].text(col, row, label, ha="center", va="center", fontsize=8,
                 color="white" if np.isfinite(value) and abs(value) > .65 * limit else "#222222")
axes[1].set_title("B  lncRNA–neighbor pairs at matched 24 h", loc="left", fontweight="bold")
axes[1].set_xlabel("Only pairs passing the 24 h RNA count filter")
fig.colorbar(heat, ax=axes[1], label="Log₂ fold change")
save(fig, "Figure_4_matched_directions_and_lncrna_neighbors")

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
