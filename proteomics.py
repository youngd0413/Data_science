"""Extract processed-data QC and vendor differential results."""
import argparse
from pathlib import Path
import re

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("workbook", type=Path)
parser.add_argument("out", type=Path)
args = parser.parse_args()
args.out.mkdir(parents=True, exist_ok=True)
source = pd.read_excel(args.workbook, sheet_name="Proteins")
normalized = [c for c in source if c.startswith("Abundances (Normalized):")]
if len(normalized) != 16:
    raise ValueError(f"Expected 16 normalized sample columns, found {len(normalized)}")
metadata = pd.DataFrame(
    [re.fullmatch(r"Abundances \(Normalized\): (F\d+): Sample, (.+)", c).groups()
     for c in normalized], columns=["sample", "condition"]
).set_index("sample")
identity = source[["Accession", "Gene Symbol", "Ensembl Gene ID", "Entrez Gene ID",
                   "Protein FDR Confidence: Combined", "# Unique Peptides"]].copy()
identity.index.name = "protein_row"
numeric = source[normalized].apply(pd.to_numeric, errors="coerce")
numeric.columns = metadata.index
positive = numeric.where(np.isfinite(numeric) & (numeric > 0))
log = np.log2(positive)
qc = metadata.assign(
    numeric_values=numeric.notna().sum(), nonpositive_values=(numeric <= 0).sum(),
    detected_proteins=positive.count(), missing_fraction=positive.isna().mean(),
    median_log2_abundance=log.median(),
)
qc.to_csv(args.out / "sample_qc.csv")
identity.join(positive).to_csv(args.out / "normalized_proteins.csv")
log.corr(method="pearson", min_periods=10).to_csv(args.out / "sample_pearson.csv")
available = positive.notna().astype(int)
(available.T @ available).to_csv(args.out / "sample_pairwise_overlap.csv")
group_qc = []
for condition, samples in metadata.groupby("condition", sort=False):
    block = positive[samples.index]
    complete = block.dropna()
    cvs = 100 * complete.std(axis=1, ddof=1) / complete.mean(axis=1)
    group_qc.append({
        "condition": condition, "samples": len(samples),
        "proteins_detected_any": block.notna().any(axis=1).sum(),
        "proteins_detected_all": len(complete), "median_cv_percent_complete": cvs.median(),
    })
pd.DataFrame(group_qc).to_csv(args.out / "condition_qc.csv", index=False)

ratio_prefix = "Abundance Ratio: "
p_prefix = "Abundance Ratio Adj. P-Value: "
contrasts = [c.removeprefix(ratio_prefix) for c in source if c.startswith(ratio_prefix)]
summary = []
differential = []
for contrast in contrasts:
    ratio = pd.to_numeric(source[ratio_prefix + contrast], errors="coerce")
    p = pd.to_numeric(source[p_prefix + contrast], errors="coerce")
    valid_ratio = ratio.where(np.isfinite(ratio) & (ratio > 0))
    valid_p = p.where(p.between(0, 1))
    table = identity.assign(contrast=contrast, log2_fc=np.log2(valid_ratio),
                            vendor_adjusted_p=valid_p)
    differential.append(table)
    threshold = np.log2(1.5)
    significant = valid_p.lt(.05) & valid_ratio.notna()
    summary.append({
        "contrast": contrast, "valid_ratio": valid_ratio.count(),
        "valid_adjusted_p": valid_p.count(), "adjusted_p_lt_0_05": valid_p.lt(.05).sum(),
        "significant_with_valid_ratio": significant.sum(),
        "significant_up": (significant & table.log2_fc.gt(0)).sum(),
        "significant_down": (significant & table.log2_fc.lt(0)).sum(),
        "significant_abs_fc_ge_1_5": (significant & table.log2_fc.abs().ge(threshold)).sum(),
        "minimum_adjusted_p": valid_p.min(),
    })
pd.concat(differential).to_csv(args.out / "protein_differential.csv")
pd.DataFrame(summary).to_csv(args.out / "contrast_summary.csv", index=False)
source["Protein FDR Confidence: Combined"].value_counts(dropna=False).to_csv(
    args.out / "identification_confidence.csv", header=["proteins"]
)

fig, axes = plt.subplots(1, 3, figsize=(13, 4.6), layout="constrained")
samples = list(log)
axes[0].boxplot([log[c].dropna() for c in samples], showfliers=False)
axes[0].set_xticks(range(1, len(samples)+1), samples, rotation=60)
axes[0].set_ylabel("Log2 normalized abundance")
axes[1].bar(samples, qc.missing_fraction * 100)
axes[1].tick_params(axis="x", rotation=60)
axes[1].set_ylabel("Unavailable abundance (%)")
corr = log.corr(min_periods=10)
matrix = axes[2].imshow(corr, cmap="viridis", vmin=0, vmax=1)
axes[2].set_xticks(range(len(samples)), samples, rotation=60, fontsize=7)
axes[2].set_yticks(range(len(samples)), samples, fontsize=7)
fig.colorbar(matrix, ax=axes[2], label="Pearson r")
fig.suptitle("Proteomics technical QC · control vs 24 h after 5 Gy")
for ext in ("pdf", "png"):
    fig.savefig(args.out / f"proteomics_qc.{ext}", dpi=300)
