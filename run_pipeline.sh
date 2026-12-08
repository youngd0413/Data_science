#!/usr/bin/env bash
set -euo pipefail
if [[ "$#" -ne 4 ]]; then
    echo "Usage: $0 PROTEOMICS.xlsx QUANTSEQ.xlsx HGNC.tsv OUTPUT_DIR" >&2
    exit 2
fi
repo_dir="$(cd "$(dirname "$0")" && pwd)"
protein_work="$(mktemp -d)"
trap 'rm -rf "$protein_work"' EXIT
export MPLCONFIGDIR="${MPLCONFIGDIR:-$protein_work/matplotlib}"
python "$repo_dir/proteomics.py" "$1" "$protein_work"
python "$repo_dir/reanalyze.py" "$2" "$protein_work" "$4"
mkdir -p "$4/protein_qc"
for file in sample_qc.csv condition_qc.csv sample_pearson.csv sample_pairwise_overlap.csv proteomics_qc.pdf; do
    cp "$protein_work/$file" "$4/protein_qc/"
done
python "$repo_dir/rank_lncrna.py" "$2" "$4/rna_effects.csv.gz" "$3" "$4/lncRNA_5Gy_rankings.xlsx"
python "$repo_dir/make_paper_materials.py" "$4" "$repo_dir/paper/manuscript.md" "$4/paper"

python "$repo_dir/literature_integration.py" "$4" "$repo_dir/paper/literature_evidence.csv" "$repo_dir/paper/pubmed_search.json" "$4/paper"
