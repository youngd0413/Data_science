import argparse
from pathlib import Path

import openpyxl
import numpy as np
import pandas as pd

parser = argparse.ArgumentParser(description="Rank HGNC lncRNAs by observed fold change.")
parser.add_argument("rna_workbook", type=Path)
parser.add_argument("rna_effects", type=Path)
parser.add_argument("hgnc_table", type=Path)
parser.add_argument("output", type=Path)
args = parser.parse_args()
hgnc = pd.read_csv(args.hgnc_table, sep="\t", dtype={"entrez_id": "string"}, low_memory=False)
hgnc = hgnc.loc[hgnc.locus_type.eq("RNA, long non-coding"),
                ["entrez_id", "hgnc_id", "symbol", "name"]].dropna(subset=["entrez_id"])
hgnc = hgnc.drop_duplicates(subset=["entrez_id"], keep=False)
effects = pd.read_csv(args.rna_effects, dtype={"entrez_id": "string"})
book = openpyxl.load_workbook(args.rna_workbook, read_only=True, data_only=True)
rows = book["Data"].values
sections, headers = next(rows), next(rows)
if sections[58] != "Raw data (RC)" or headers[85] != "Entrez ID":
    raise ValueError("Unexpected QuantSeq layout.")
counts = pd.DataFrame(
    ((*row[58:85], row[85], row[1]) for row in rows),
    columns=[*headers[58:85], "entrez_id", "gene_symbol"],
)
book.close()
counts["entrez_id"] = counts.entrez_id.astype("string").str.strip().str.extract(
    r"^(\d+)(?:\.0)?$", expand=False
)
assert len(effects) == 6 * len(counts)
tables = []
for (line, time), subset in effects.groupby(["cell_line", "time"], sort=True):
    data = subset.reset_index(drop=True).copy()
    assert data.entrez_id.equals(counts.entrez_id) and data.rna_symbol.equals(counts.gene_symbol)
    for condition, label in [("C", "control"), (time, "dose")]:
        columns = [column for column in counts if column.rsplit("-", 1)[0] == f"{line}-{condition}"]
        assert len(columns) == 3
        data[f"{label}_detect_ge5"] = counts[columns].ge(5).sum(axis=1)
        assert data[f"{label}_pooled_counts"].eq(counts[columns].sum(axis=1)).all()
    data = data.loc[data.entrez_id.notna() & ~data.entrez_id.duplicated(keep=False)]
    data = data.merge(hgnc, on="entrez_id", validate="one_to_one")
    data["passes_count_qc"] = (
        (data.control_pooled_counts.ge(30) & data.control_detect_ge5.ge(2)) |
        (data.dose_pooled_counts.ge(30) & data.dose_detect_ge5.ge(2))
    )
    data["fold_ratio_5gy_vs_control"] = np.exp2(data.rna_log2_fc)
    data["abs_log2_fc"] = data.rna_log2_fc.abs()
    data["direction_agrees_with_pooled_cpm"] = np.sign(data.rna_log2_fc).eq(np.sign(data.rna_log2_fc_pooled_cpm))
    tables.append(data)
full = pd.concat(tables, ignore_index=True)
rank = full.loc[full.passes_count_qc].sort_values(
    ["cell_line", "time", "abs_log2_fc", "symbol"], ascending=[True, True, False, True]).copy()
rank.insert(0, "rank", rank.groupby(["cell_line", "time"]).cumcount() + 1)
order = ["rank", "cell_line", "time", "symbol", "rna_symbol", "hgnc_id", "entrez_id",
         "rna_log2_fc", "abs_log2_fc", "fold_ratio_5gy_vs_control",
         "control_pooled_counts", "dose_pooled_counts", "control_detect_ge5", "dose_detect_ge5",
         "rna_log2_fc_pooled_cpm", "direction_agrees_with_pooled_cpm", "passes_count_qc", "name"]
rank = rank[order]
summary = rank.loc[rank["rank"].le(3)]
print(summary[["cell_line","time","rank","symbol","rna_log2_fc","control_pooled_counts","dose_pooled_counts",
               "direction_agrees_with_pooled_cpm"]].to_string(index=False))
print(rank.groupby(["cell_line", "time"]).size().to_string())
print("HGNC matches", full.symbol.nunique(), "passing at least one contrast", rank.symbol.nunique())
methods = pd.DataFrame({"Methods": [
    "RNA 5 Gy vs control, grouped by cell line and post-irradiation time.",
    "Log2 fold change is the difference of the reported normalized log2 means across three technical measurements.",
    "HGNC long non-coding RNA classification joined using a unique Entrez Gene ID.",
    "Ranked genes require at least 30 pooled counts and at least 5 counts in two technical columns of the same arm.",
    "Ranking uses absolute normalized log2 fold change, with HGNC symbol as a tie-break.",
    "A pooled CPM estimate is provided for sensitivity, with 0.5 CPM offset.",
    "Technical replicates provide no estimate of biological variance. This is descriptive prioritization.",
    "HGNC source: https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt",
]})
destination = args.output
with pd.ExcelWriter(destination, engine="openpyxl") as writer:
    methods.to_excel(writer, sheet_name="Methods", index=False)
    rank.to_excel(writer, sheet_name="All ranked", index=False)
    for (line, time), table in rank.groupby(["cell_line", "time"], sort=False):
        table.to_excel(writer, sheet_name=f"{line} {time}", index=False)
    full.to_excel(writer, sheet_name="All matched incl low counts", index=False)
    for sheet in writer.book:
        sheet.freeze_panes = "A2"
        sheet.auto_filter.ref = sheet.dimensions
        for column in sheet.columns:
            key = column[0].column_letter
            sheet.column_dimensions[key].width = min(65, max(12, len(str(column[0].value)) + 2))
print(destination)
