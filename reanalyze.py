"""Summarize technical repeats and compare radiation response profiles."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import openpyxl
import pandas as pd
from scipy import stats

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("rna_workbook", type=Path)
parser.add_argument("proteomics_results", type=Path,
                    help="Directory containing normalized_proteins.csv and sample_qc.csv")
parser.add_argument("out", type=Path)
args = parser.parse_args()
args.out.mkdir(parents=True, exist_ok=True)

def entrez(series):
    return series.astype("string").str.strip().str.extract(r"^(\d+)(?:\.0)?$", expand=False)

def unique_genes(frame):
    return frame.loc[frame.entrez_id.notna() & ~frame.entrez_id.duplicated(keep=False)]

book = openpyxl.load_workbook(args.rna_workbook, read_only=True, data_only=True)
rows = book["Data"].values
sections, headers = next(rows), next(rows)
if sections[31] != "Normalized RC (log2)" or sections[58] != "Raw data (RC)" or headers[85] != "Entrez ID":
    raise ValueError("Unexpected QuantSeq layout.")
rna = pd.DataFrame(tuple(row[i] for i in [1, 85, *range(31, 85)]) for row in rows)
book.close()
samples = list(headers[31:58])
norm = rna.iloc[:, 2:29].apply(pd.to_numeric, errors="raise").set_axis(samples, axis=1)
counts = rna.iloc[:, 29:].apply(pd.to_numeric, errors="raise").set_axis(samples, axis=1)
if not (np.isfinite(counts) & counts.ge(0) & counts.mod(1).eq(0)).all().all():
    raise ValueError("Invalid raw counts.")
annotation = pd.DataFrame({"entrez_id": entrez(rna[1]), "rna_symbol": rna[0]})
annotation.index.name = "rna_row"
rna_qc = pd.DataFrame({"sample": samples, "condition": [x.rsplit("-", 1)[0] for x in samples],
                      "counts": counts.sum().to_numpy(), "detected": counts.gt(0).sum().to_numpy(),
                      "zero_fraction": counts.eq(0).mean().to_numpy()})
rna_qc.to_csv(args.out / "rna_sample_qc.csv", index=False)
rna_correlations = norm.corr()
rna_correlations.to_csv(args.out / "rna_sample_pearson.csv")
qc_figure, qc_axes = plt.subplots(1, 3, figsize=(15, 5), layout="constrained")
qc_figure.suptitle("QuantSeq technical QC · control and 6/24 h after 5 Gy")
qc_axes[0].bar(samples, rna_qc["counts"] / 1e6, color="#236A8D")
qc_axes[0].set_ylabel("Reported counts (millions)")
qc_axes[1].bar(samples, rna_qc.detected, color="#236A8D")
qc_axes[1].set_ylabel("Features with nonzero counts")
for ax in qc_axes[:2]:
    ax.tick_params(axis="x", rotation=90, labelsize=6)
matrix = qc_axes[2].imshow(rna_correlations, cmap="viridis", vmin=0, vmax=1)
qc_axes[2].set_xticks(range(len(samples)), samples, rotation=90, fontsize=5)
qc_axes[2].set_yticks(range(len(samples)), samples, fontsize=5)
qc_figure.colorbar(matrix, ax=qc_axes[2], label="Pearson r")
qc_figure.savefig(args.out / "rna_qc.pdf")
plt.close(qc_figure)

# Center each feature across samples before PCA of normalized expression.
complete = norm.dropna()
variable = complete.loc[complete.var(axis=1).gt(0)]
centered = variable.sub(variable.mean(axis=1), axis=0).to_numpy().T
u, singular, _ = np.linalg.svd(centered, full_matrices=False)
variance = singular**2 / sum(singular**2)
scores = pd.DataFrame(u[:, :2] * singular[:2], index=pd.Index(samples, name="sample"),
                      columns=["PC1", "PC2"])
conditions = rna_qc.set_index("sample").condition
scores.join(conditions).to_csv(args.out / "rna_pca_scores.csv")
pca_figure, pca_axis = plt.subplots(figsize=(8, 5), layout="constrained")
for condition, labels in conditions.groupby(conditions, sort=False):
    line, time = condition.rsplit("-", 1)
    label = f"{line} · control" if time == "C" else f"{line} · 5 Gy, {time[:-1]} h"
    points = scores.loc[labels.index]
    pca_axis.scatter(points.PC1, points.PC2, label=label)
pca_axis.set(xlabel=f"PC1 ({variance[0]:.1%})", ylabel=f"PC2 ({variance[1]:.1%})",
             title="QuantSeq PCA of technical measurements")
pca_axis.legend(fontsize=7)
pca_figure.savefig(args.out / "rna_pca.pdf")
plt.close(pca_figure)

p = pd.read_csv(args.proteomics_results / "normalized_proteins.csv")
meta = pd.read_csv(args.proteomics_results / "sample_qc.csv")
p["entrez_id"] = entrez(p["Entrez Gene ID"])
protein = unique_genes(p.loc[p["Protein FDR Confidence: Combined"].eq("High")])
protein_annotation = ["protein_row", "entrez_id", "Gene Symbol", "Accession"]
rna_effects, protein_effects, matched, summaries, ranges = [], [], [], [], []
fig, axes = plt.subplots(2, 2, figsize=(10, 9), layout="constrained")

for line in ("SK-mel-5", "SK-mel-28", "A375"):
    protein_line = {"SK-mel-5": "Mel5", "SK-mel-28": "Mel28"}.get(line)
    if protein_line:
        p_control = meta.loc[meta.condition.eq(f"{protein_line}_0gy"), "sample"].tolist()
        p_dose = meta.loc[meta.condition.eq(f"{protein_line}_5gy"), "sample"].tolist()
        if len(p_control) != 4 or len(p_dose) != 4:
            raise ValueError(f"Expected four technical measurements per protein condition for {protein_line}.")
        log_protein = np.log2(protein[p_control + p_dose].where(lambda values: values.gt(0)))
        p_effect = protein[protein_annotation].assign(
            cell_line=protein_line,
            control_detected=log_protein[p_control].count(axis=1),
            dose_detected=log_protein[p_dose].count(axis=1),
            protein_log2_fc=log_protein[p_dose].mean(axis=1, skipna=False)
                            - log_protein[p_control].mean(axis=1, skipna=False),
        )
        protein_effects.append(p_effect)
        effects_by_omission = {}
        for omitted in p_control + p_dose:
            treated = log_protein[[sample for sample in p_dose if sample != omitted]]
            untreated = log_protein[[sample for sample in p_control if sample != omitted]]
            effects_by_omission[omitted] = treated.mean(axis=1) - untreated.mean(axis=1)
        omitted_effects = pd.DataFrame(effects_by_omission).set_index(protein.entrez_id)
    for hour in ("6h", "24h"):
        control = [x for x in samples if x.rsplit("-", 1)[0] == f"{line}-C"]
        dose = [x for x in samples if x.rsplit("-", 1)[0] == f"{line}-{hour}"]
        if len(control) != 3 or len(dose) != 3:
            raise ValueError(f"Expected three technical measurements for {line} {hour}.")
        c_counts, d_counts = counts[control].sum(axis=1), counts[dose].sum(axis=1)
        r_effect = annotation.assign(
            cell_line=line, time=hour, control_pooled_counts=c_counts,
            dose_pooled_counts=d_counts,
            rna_log2_fc=norm[dose].mean(axis=1, skipna=False) - norm[control].mean(axis=1, skipna=False),
            rna_log2_fc_pooled_cpm=np.log2(d_counts / d_counts.sum() * 1e6 + .5)
                                   - np.log2(c_counts / c_counts.sum() * 1e6 + .5),
        )
        rna_effects.append(r_effect)
        if not protein_line:
            continue
        pairs = unique_genes(r_effect).merge(p_effect.drop(columns="cell_line"), on="entrez_id",
                                              validate="one_to_one")
        pairs = pairs.loc[(pairs.control_pooled_counts.ge(10) | pairs.dose_pooled_counts.ge(10))
                          & pairs.rna_log2_fc.notna() & pairs.protein_log2_fc.notna()].copy()
        matched.append(pairs)
        x, y = pairs.rna_log2_fc, pairs.protein_log2_fc
        both = x.ne(0) & y.ne(0)
        same = np.sign(x).eq(np.sign(y))
        both_large = x.abs().ge(np.log2(1.5)) & y.abs().ge(np.log2(1.5))
        rho = stats.spearmanr(x, y).statistic
        summaries.append({
            "cell_line": line, "rna_time": hour, "genes": len(pairs),
            "pearson_r": stats.pearsonr(x, y).statistic, "spearman_rho": rho,
            "spearman_rho_pooled_cpm": stats.spearmanr(pairs.rna_log2_fc_pooled_cpm, y).statistic,
            "nonzero_both": both.sum(), "same_direction": (same & both).sum(),
            "both_at_least_1_5x": both_large.sum(), "same_direction_at_least_1_5x": (same & both_large).sum(),
        })
        for omitted in omitted_effects:
            other_y = omitted_effects.loc[pairs.entrez_id, omitted]
            ranges.append({"cell_line": line, "rna_time": hour, "omitted_column": omitted,
                           "spearman_rho": stats.spearmanr(x, other_y).statistic})
        ax = axes[0 if hour == "24h" else 1, 0 if line == "SK-mel-5" else 1]
        ax.scatter(x, y, s=7, alpha=.25, rasterized=True)
        ax.axhline(0, color=".6", lw=.7)
        ax.axvline(0, color=".6", lw=.7)
        comparison = "24 h matched" if hour == "24h" else "6 h RNA vs 24 h protein"
        ax.set(title=f"{line} · {comparison}\nρ={rho:.3f}, n={len(pairs):,}",
               xlabel="RNA log2 (5 Gy / control)", ylabel="Protein log2 (5 Gy / control)")
fig.savefig(args.out / "concordance.pdf", dpi=300)
for name, frames in [("rna_effects", rna_effects), ("protein_effects", protein_effects),
                     ("matched_effects", matched)]:
    pd.concat(frames, ignore_index=True).to_csv(args.out / f"{name}.csv.gz", index=False,
                                               compression={"method": "gzip", "mtime": 0})
pd.DataFrame(summaries).to_csv(args.out / "concordance.csv", index=False)
pd.DataFrame(ranges).to_csv(args.out / "omit_one_protein_measurement.csv", index=False)
