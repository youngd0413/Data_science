# Melanoma response to 5 Gy irradiation

Each condition is represented by one biological sample measured three times for RNA and four times for protein. QuantSeq compares 6 h and 24 h after 5 Gy against control. Proteomics compares 5 Gy against control at an unknown collection time. Each RNA time point is compared separately against the same protein contrast for the corresponding cell line. A375 is RNA-only.

## Study workflow

1. **Quantify RNA–protein concordance.** Compare the 5 Gy response across genes measured in both assays, separately for RNA at 6 h and 24 h in SK-mel-5 and SK-mel-28. The strongest observed rank association was weak (SK-mel-5 at 24 h, Spearman ρ = 0.140). [Concordance results](results/concordance.csv)
2. **Prioritize lncRNAs from the RNA response.** Use the RNA effects from stage 1, including transcripts outside the matched RNA–protein gene set. Apply HGNC lncRNA annotation and a count filter, then rank absolute log2 fold changes within each cell line and time point. This RNA-only analysis also includes A375. [Candidate rankings](results/lncRNA_5Gy_rankings.xlsx)

The first analysis establishes the extent of agreement among shared features. The second extends the analysis to non-coding transcripts using their own RNA measurements. The results are descriptive because each condition has one biological sample.

## Paper materials

- [Editable English manuscript](paper/Manuscript.docx) and [Markdown source](paper/manuscript.md) include an abstract, methods, results, discussion and figure and table legends.
- [Figure 1 — technical QC](paper/Figure_1_technical_QC.pdf), [Figure 2 — RNA–protein concordance](paper/Figure_2_RNA_protein_concordance.pdf) and [Figure 3 — lncRNA candidates](paper/Figure_3_lncRNA_candidates.pdf) are available as PDF and 300 DPI PNG.
- [Main and supplementary tables](paper/) and the [data dictionary](paper/data_dictionary.md) document the reported values and analysis units.

## Run the full pipeline

Install the Python requirements and supply the two original workbooks and the HGNC table. Use a separate output directory for a rerun.

```sh
python -m pip install -r requirements.txt
curl -fLsS https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt -o hgnc.tsv
./run_pipeline.sh /path/to/proteomics.xlsx /path/to/QuantSeq.xlsx hgnc.tsv run_output
```

The pipeline generates processed QC, per-feature effects, RNA–protein concordance, lncRNA rankings and paper materials. The Word document is rendered from the manuscript source, which describes the supplied study and its published results. Scripts for the individual analysis stages are documented below.

## Reproduce stage 1 — RNA–protein concordance

With Python 3.12 and the two original workbooks:

```sh
python -m pip install -r requirements.txt
python proteomics.py /path/to/proteomics.xlsx work_protein
python reanalyze.py /path/to/QuantSeq.xlsx work_protein results
```

The first command extracts the processed proteomics matrix and QC. Any vendor p-values it extracts are archival. The reanalysis uses measurement columns to estimate effect sizes. It does not use vendor significance calls or treat technical measurements as independent biological observations.

## Outputs

- `results/concordance.csv` and `results/concordance.pdf` report cross-gene Pearson and Spearman coefficients and their scatterplots.
- `results/omit_one_protein_measurement.csv` tracks leave-one-out sensitivity on the same gene set. It does not estimate biological uncertainty.
- `results/rna_effects.csv.gz`, `results/protein_effects.csv.gz` and `results/matched_effects.csv.gz` report effect sizes and supporting detection counts.
- `results/protein_qc/` and the RNA QC files summarize processed sample quality. RNA QC illustrations are carried forward from the same input workbook.
- `manuscript_notes.md` contains English manuscript text.

Raw workbook files are external inputs. The output package does not include the source Excel files.

## Reproduce stage 2 — lncRNA candidate ranking

After stage 1 generates `results/rna_effects.csv.gz`, run the ranking below. The published [rankings workbook](results/lncRNA_5Gy_rankings.xlsx) lists candidates by cell line and time. The script joins unique Entrez IDs to the HGNC long non-coding RNA class and ranks absolute observed log2 fold changes. In at least one arm, an entry must have at least 30 total reads and at least five reads in two technical measurements. These rankings describe observed changes under the experimental conditions.

```sh
curl -fLsS https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt -o hgnc.tsv
python rank_lncrna.py /path/to/QuantSeq.xlsx results/rna_effects.csv.gz hgnc.tsv results/lncRNA_5Gy_rankings.xlsx
```

Use the HGNC archive corresponding to the release used for this workbook when reproducing its exact annotation. The archived input table's SHA-256 is recorded below.
e6f1e245ac6bf195bb71f5b7f0f19f0eff29aebb566efa93a75caae8d0d90526
