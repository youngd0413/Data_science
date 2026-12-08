"""Join a manually reviewed PubMed evidence table to 5 Gy RNA and protein effects."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import pearsonr, spearmanr

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("results", type=Path)
parser.add_argument("evidence", type=Path)
parser.add_argument("search_audit", type=Path)
parser.add_argument("out", type=Path)
args = parser.parse_args()
args.out.mkdir(parents=True, exist_ok=True)

ranked = pd.read_excel(args.results / "lncRNA_5Gy_rankings.xlsx", sheet_name="All ranked")
top = ranked.loc[ranked["rank"].le(20)].copy()
search = json.loads(args.search_audit.read_text())
evidence = pd.read_csv(args.evidence, dtype={"pmid": str})
protein = pd.read_csv(args.results / "protein_effects.csv.gz").rename(
    columns={"entrez_id": "protein_entrez_id", "Gene Symbol": "observed_protein_symbol"}
)
protein["cell_line"] = protein.cell_line.map({"Mel5": "SK-mel-5", "Mel28": "SK-mel-28"})
all_lncs = top[["symbol", "entrez_id"]].drop_duplicates()
audit = all_lncs.assign(
    pubmed_hits=all_lncs.symbol.map(lambda s: search.get(s, {}).get("count")),
    pubmed_records_returned=all_lncs.symbol.map(lambda s: len(search.get(s, {}).get("ids", []))),
    query=all_lncs.symbol.map(lambda s: search.get(s, {}).get("query", "")),
    retrieval_error=all_lncs.symbol.map(lambda s: search.get(s, {}).get("error", "")),
    retained_references=all_lncs.symbol.map(evidence.groupby("symbol").pmid.nunique()).fillna(0).astype(int),
)
audit["review_status"] = np.select(
    [audit.retained_references.gt(0), audit.retrieval_error.ne(""),
     audit.pubmed_hits.astype(str).eq("0")],
    ["retained protein evidence", "search incomplete", "no exact-term PubMed hits"],
    default="no protein evidence retained in this screen",
)
top = top.merge(audit[["symbol", "pubmed_hits", "retained_references", "review_status"]],
                on="symbol", validate="many_to_one")
top.to_csv(args.out / "Table_5_top20_lncrnas.csv", index=False)
audit.to_csv(args.out / "Table_S4_literature_search_coverage.csv", index=False)
with pd.ExcelWriter(args.out / "Top20_lncrnas_and_references.xlsx", engine="openpyxl") as workbook:
    for (line, time), subset in top.groupby(["cell_line", "time"]):
        subset.sort_values("rank").to_excel(workbook, sheet_name=f"{line} {time}", index=False)
    audit.to_excel(workbook, sheet_name="Search audit", index=False)
    evidence.to_excel(workbook, sheet_name="Protein references", index=False)
    for sheet in workbook.book:
        sheet.freeze_panes = "A2"
        sheet.auto_filter.ref = sheet.dimensions

fig, axes = plt.subplots(3, 2, figsize=(10, 15), layout="constrained", sharex=True)
for ax, (line, time) in zip(axes.flat, (
    (line, time) for line in ("SK-mel-5", "SK-mel-28", "A375") for time in ("24h", "6h")
)):
    subset = top.loc[top.cell_line.eq(line) & top.time.eq(time)].sort_values("rank")
    labels = [f"{row.rank}. {row.symbol}" for row in subset.itertuples()]
    effect = subset.rna_log2_fc
    ax.barh(labels, effect, color=np.where(effect.ge(0), "#236A8D", "#AF4C21"))
    ax.axvline(0, color=".5", linewidth=.7)
    ax.invert_yaxis()
    ax.tick_params(axis="y", labelsize=7)
    ax.set_title(f"{line} · RNA {time[:-1]} h")
fig.supxlabel("lncRNA log₂ fold change (5 Gy / control)")
for ext in ("pdf", "png"):
    fig.savefig(args.out / f"Figure_S1_top20_lncrnas.{ext}", dpi=300)
plt.close(fig)


edges = top.merge(evidence, on="symbol", how="inner")
edges = edges.merge(protein, on=["cell_line", "protein_entrez_id"], how="left",
                    validate="many_to_one")
edges["comparison_status"] = np.select(
    [edges.cell_line.eq("A375"), edges.protein_log2_fc.isna(), edges.time.eq("24h")],
    ["RNA-only cell line", "no qualifying protein estimate", "time-matched 24 h"],
    default="cross-time RNA 6 h vs protein 24 h",
)
edges.to_csv(args.out / "Table_S5_literature_edges_and_protein_effects.csv", index=False)

primary = edges.loc[edges.comparison_status.eq("time-matched 24 h")].drop_duplicates(
    ["cell_line", "symbol", "protein_entrez_id"]
)
summary = []
fig, axes = plt.subplots(1, 2, figsize=(8.8, 4.1), layout="constrained", sharex=True, sharey=True)
for ax, line in zip(axes, ("SK-mel-5", "SK-mel-28")):
    subset = primary.loc[primary.cell_line.eq(line)]
    units = subset.groupby("symbol", as_index=False).agg(
        rna_log2_fc=("rna_log2_fc", "first"),
        median_linked_protein_log2_fc=("protein_log2_fc", "median"),
        measured_proteins=("protein_entrez_id", "nunique"),
    )
    x, y = units.rna_log2_fc, units.median_linked_protein_log2_fc
    enough = len(units) >= 3 and min(x.nunique(), y.nunique()) >= 2
    binding = subset.loc[subset.evidence_type.eq("binding")].groupby("symbol").agg(
        rna=("rna_log2_fc", "first"), protein=("protein_log2_fc", "median"))
    binding_enough = len(binding) >= 3 and min(binding.nunique()) >= 2
    summary.append({"cell_line": line, "rna_and_protein_time": "24h",
                    "unique_edges": len(subset), "lncrnas": len(units),
                    "unique_proteins": subset.protein_entrez_id.nunique(),
                    "binding_only_lncrnas": len(binding),
                    "binding_only_spearman": spearmanr(binding.rna, binding.protein).statistic
                    if binding_enough else np.nan,
                    "pearson_r_descriptive": pearsonr(x, y).statistic if enough else np.nan,
                    "spearman_rho_descriptive": spearmanr(x, y).statistic if enough else np.nan})
    ax.axhline(0, color=".6", linewidth=.7)
    ax.axvline(0, color=".6", linewidth=.7)
    ax.scatter(x, y, color="#236A8D", s=26)
    for row in units.itertuples():
        ax.annotate(row.symbol, (row.rna_log2_fc, row.median_linked_protein_log2_fc),
                    xytext=(4, 4), textcoords="offset points", fontsize=7)
    if units.empty:
        ax.text(.5, .5, "No qualifying measured edges", ha="center", transform=ax.transAxes)
    ax.set_title(f"{line} · 24 h matched")
    rho = summary[-1]["spearman_rho_descriptive"]
    rho_label = f"ρ = {rho:.2f}" if np.isfinite(rho) else "ρ unavailable"
    ax.text(.04, .96, f"{len(units)} lncRNAs · {rho_label}", transform=ax.transAxes,
            va="top", fontsize=8)
    ax.margins(.2)
    units.assign(cell_line=line).to_csv(args.out / f"literature_{line}_plot_points.csv", index=False)
fig.supxlabel("lncRNA log₂ fold change (5 Gy / control)")
fig.supylabel("Median linked-protein log₂ fold change at 24 h")
for ext in ("pdf", "png"):
    fig.savefig(args.out / f"Figure_5_literature_linked_proteins.{ext}", dpi=300)
pd.DataFrame(summary).to_csv(args.out / "Table_6_literature_concordance_24h.csv", index=False)
