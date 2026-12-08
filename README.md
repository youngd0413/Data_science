# Melanoma transcriptome and proteome reanalysis after 5 Gy irradiation

**Status. Completed and reproduced end to end on 2026-12-08.** The Bash and Python workflow ran with both original Excel workbooks and the HGNC annotation table. The rerun reproduced the published concordance results and all 4,088 lncRNA ranking entries. [Execution and result review](paper/result_review.md)

Across four RNA–protein comparisons, **4,634–4,768 genes** passed the matching and measurement criteria per comparison. The strongest observed rank correlation was weak (**Spearman ρ = 0.140** for SK-mel-5 RNA at 24 h). The RNA analysis ranked **1,010 distinct lncRNAs** across six contrasts and highlighted **PINCR**, **MRPS30-DT** and **DDX11-AS1** in multiple contrasts.

[English manuscript (Word)](paper/Manuscript.docx) · [Manuscript text](paper/manuscript.md) · [Figures and supplementary tables](paper/) · [lncRNA rankings (Excel)](results/lncRNA_5Gy_rankings.xlsx)

## Study design

| Cell line | QuantSeq | Proteomics |
| --- | --- | --- |
| SK-mel-5 | Control, 6 h after 5 Gy, 24 h after 5 Gy | Control and 5 Gy |
| SK-mel-28 | Control, 6 h after 5 Gy, 24 h after 5 Gy | Control and 5 Gy |
| A375 | Control, 6 h after 5 Gy, 24 h after 5 Gy | — |

Each assay condition contains one biological sample measured three times for QuantSeq or four times for proteomics. The protein collection time is unknown, so both RNA time points are compared separately against the same protein contrast within each cell line.

## Pipeline

1. Read the original workbooks and check RNA count integrity, protein abundance completeness and technical measurement agreement.
2. Summarize technical measurements within each condition and calculate log₂ fold changes for 5 Gy versus control.
3. Match unique Entrez Gene IDs across RNA and high-confidence protein records. Apply RNA count and protein detection filters before calculating Pearson and Spearman correlations.
4. Check correlation sensitivity using RNA effects from pooled counts per million and by omitting one protein measurement at a time.
5. Use the RNA effects across all three cell lines for lncRNA ranking. Join HGNC annotations, apply the RNA count filter and rank absolute log₂ fold changes by cell line and time point.
6. Export derived analysis data, QC tables, PDF and 300 DPI PNG figures, and an English Word manuscript rendered from [the manuscript source](paper/manuscript.md).

## Main results

| Cell line | RNA time | Matched genes | Pearson r | Spearman ρ |
| --- | ---: | ---: | ---: | ---: |
| SK-mel-5 | 6 h | 4,764 | 0.067 | 0.074 |
| SK-mel-5 | 24 h | 4,768 | 0.122 | 0.140 |
| SK-mel-28 | 6 h | 4,634 | −0.017 | −0.016 |
| SK-mel-28 | 24 h | 4,640 | <0.001 in magnitude | 0.012 |

![Four scatterplots comparing RNA and protein log2 fold changes in SK-mel-5 and SK-mel-28](paper/Figure_2_RNA_protein_concordance.png)

### Top-ranked lncRNAs

Each panel shows ranks 1–3 by absolute log₂ fold change for one cell line and RNA time point. Bar labels show the signed effect. Blue indicates higher RNA abundance after 5 Gy, and orange indicates lower abundance. [Full rankings (Excel)](results/lncRNA_5Gy_rankings.xlsx)

![Top three lncRNAs ranked in each of the six RNA comparisons](paper/Figure_3_lncRNA_candidates.png)

## Run

Use Bash, Python 3.12, the two original Excel workbooks and an HGNC complete-set TSV. Run from the repository root. The [execution review](paper/result_review.md) records the checks performed on the published run.

```sh
python -m pip install -r requirements.txt
curl -fLsS https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt -o hgnc.tsv
./run_pipeline.sh /path/to/proteomics.xlsx /path/to/QuantSeq.xlsx hgnc.tsv run_output
```

The HGNC URL serves the current annotation table. For an exact annotation match, use the HGNC snapshot whose checksum is recorded in the [execution review](paper/result_review.md). The original research workbooks are held outside the public repository and are required for a full rerun.

## Outputs

| Material | Location |
| --- | --- |
| Editable English manuscript and legends | [Word](paper/Manuscript.docx) · [Markdown](paper/manuscript.md) |
| Publication figures | [Technical QC](paper/Figure_1_technical_QC.pdf) · [RNA–protein concordance](paper/Figure_2_RNA_protein_concordance.pdf) · [Top lncRNAs](paper/Figure_3_lncRNA_candidates.pdf) |
| Main tables | [Concordance](paper/Table_1_RNA_protein_concordance.csv) · [Top lncRNAs](paper/Table_2_top_lncRNA_candidates.csv) |
| Supplementary data | [All ranked lncRNAs (CSV)](paper/Table_S1_all_ranked_lncRNAs.csv) · [Matched RNA–protein effects (CSV.GZ)](paper/Table_S2_matched_RNA_protein_effects.csv.gz) |
| Processed technical QC and effect sizes | [Analysis results](results/) |
| Output fields and interpretation | [Data dictionary](paper/data_dictionary.md) |

## Limitations

Technical measurements characterize within-sample variability. With one biological sample per condition, biological differential expression and population-level concordance significance cannot be assessed. The correlations and rankings describe the observed samples. The unknown protein collection time prevents time-matched cross-omics interpretation, and the lncRNA rankings do not establish regulation of the protein response. Read-level RNA and instrument-level mass spectrometry QC require additional source data.
