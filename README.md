# Melanoma response to 5 Gy irradiation

This technical-replicate reanalysis supersedes the earlier exploratory report. Each condition is represented by one biological sample measured three times for RNA and four times for protein. QuantSeq compares 6 h and 24 h after 5 Gy against control. Proteomics compares 5 Gy against control at an unknown collection time. Each RNA time point is compared separately against the same protein contrast for the corresponding cell line. A375 is RNA-only.

## Reproduce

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

## lncRNA candidate ranking

The published [rankings workbook](results/lncRNA_5Gy_rankings.xlsx) lists candidates by cell line and time. The script joins unique Entrez IDs to the HGNC long non-coding RNA class and ranks absolute observed log2 fold changes. In at least one arm, an entry must have at least 30 total reads and at least five reads in two technical measurements. These rankings describe observed changes under the experimental conditions.

```sh
curl -fLsS https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt -o hgnc.tsv
python rank_lncrna.py /path/to/QuantSeq.xlsx results/rna_effects.csv.gz hgnc.tsv results/lncRNA_5Gy_rankings.xlsx
```

Use the HGNC archive corresponding to the release used for this workbook when reproducing its exact annotation. The archived input table's SHA-256 is recorded below.
e6f1e245ac6bf195bb71f5b7f0f19f0eff29aebb566efa93a75caae8d0d90526
