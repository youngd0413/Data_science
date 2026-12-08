# Integrated melanoma transcriptome and proteome analysis after 5 Gy irradiation

**Status. Completed and reproduced end to end on 2026-12-08.** The Bash and Python workflow ran with both original Excel workbooks and the HGNC annotation table. The rerun reproduced the published concordance results and all 4,088 lncRNA ranking entries. [Execution and result review](paper/result_review.md)

**Primary 24 h comparison.** Time-matched RNA–protein Spearman correlations were **0.140** across 4,768 genes in SK-mel-5 and **0.012** across 4,640 genes in SK-mel-28. The top 20 of each of six RNA contrasts yielded 98 distinct lncRNA candidates for a PubMed evidence screen.

[English manuscript (Word)](paper/Manuscript.docx) · [Manuscript text](paper/manuscript.md) · [Figures and supplementary tables](paper/) · [lncRNA rankings (Excel)](results/lncRNA_5Gy_rankings.xlsx)

## Research question

Which irradiation-associated RNA changes appear in the proteome, and which non-coding RNA responses warrant follow-up? The workflow connects matched RNA–protein changes to an RNA-only lncRNA ranking, then examines annotated neighboring genes in the RNA and protein measurements.

## Study design

| Cell line | QuantSeq | Proteomics |
| --- | --- | --- |
| SK-mel-5 | Control, 6 h after 5 Gy, 24 h after 5 Gy | Control and 24 h after 5 Gy |
| SK-mel-28 | Control, 6 h after 5 Gy, 24 h after 5 Gy | Control and 24 h after 5 Gy |
| A375 | Control, 6 h after 5 Gy, 24 h after 5 Gy | — |

Each assay condition contains one biological sample measured three times for QuantSeq or four times for proteomics. The investigator confirmed that treated proteomics samples were collected 24 h after 5 Gy. The main analysis compares RNA and protein at 24 h. The RNA 6 h comparison uses the 24 h proteome as a cross-time reference.

## Pipeline

1. Read the original workbooks and check RNA count integrity, protein abundance completeness and technical measurement agreement.
2. Summarize technical measurements within each condition and calculate log₂ fold changes for 5 Gy versus control.
3. Match unique Entrez Gene IDs across RNA and high-confidence protein records. Apply RNA count and protein detection filters before calculating Pearson and Spearman correlations.
4. Check correlation sensitivity using RNA effects from pooled counts per million and by omitting one protein measurement at a time.
5. Summarize same- and opposite-direction changes among genes that changed at least 1.5-fold in both assays.
6. Use the RNA effects across all three cell lines for lncRNA ranking. Join HGNC annotations, apply the RNA count filter and rank absolute log₂ fold changes by cell line and time point. Compare selected annotated lncRNA–neighbor pairs across RNA and protein measurements.
7. Screen PubMed for the top 20 lncRNAs per RNA contrast. Record evidence types and PMIDs, join protein effects by Entrez ID, and summarize measured links at matched 24 h.
8. Export derived data, figures, supplementary tables and the [English manuscript](paper/manuscript.md).

## Main results

| Cell line | RNA time (protein at 24 h) | Matched genes | Pearson r | Spearman ρ |
| --- | ---: | ---: | ---: | ---: |
| SK-mel-5 | 6 h | 4,764 | 0.067 | 0.074 |
| SK-mel-5 | **24 h** | 4,768 | 0.122 | 0.140 |
| SK-mel-28 | 6 h | 4,634 | −0.017 | −0.016 |
| SK-mel-28 | **24 h** | 4,640 | <0.001 in magnitude | 0.012 |

Figure 2 shows the primary 24 h matched comparisons in the top row and the cross-time comparisons in the bottom row.

![Four scatterplots comparing RNA and protein log2 fold changes in SK-mel-5 and SK-mel-28](paper/Figure_2_RNA_protein_concordance.png)

### Shared and opposing changes

Among the 145 SK-mel-5 genes that changed by at least 1.5-fold in both assays in the RNA 24 h comparison, **104 moved in the same direction** (36 higher and 68 lower in both assays), and **41 moved in opposite directions**. The effect-size cutoff defines this descriptive subset. [Direction counts](paper/Table_3_matched_direction_counts.csv) · [Gene-level subset](paper/Table_S3_large_matched_effects.csv)

### Top-ranked lncRNAs

Each panel shows ranks 1–3 by absolute log₂ fold change for one cell line and RNA time point. Bar labels show the signed effect. Blue indicates higher RNA abundance after 5 Gy, and orange indicates lower abundance. [Full rankings (Excel)](results/lncRNA_5Gy_rankings.xlsx)

![Top three lncRNAs ranked in each of the six RNA comparisons](paper/Figure_3_lncRNA_candidates.png)

### Annotated lncRNA–neighbor comparisons

The RNA ranking was followed by a comparison of three selected annotated pairs. In SK-mel-5, MRPS30-DT increased at both RNA time points, while MRPS30 protein log₂ fold change was approximately zero (−0.04). In SK-mel-28 at RNA 6 h, SMC2-DT increased (+3.78), with smaller changes in SMC2 mRNA (+0.01) and protein (+0.16). DDX11-AS1 was compared with DDX11 mRNA, and no DDX11 protein value met the analysis criteria. [Pair definitions](paper/candidate_pairs.csv) · [Three-layer comparison table](paper/Table_4_lncrna_neighbor_comparisons.csv)

![Direction counts and annotated lncRNA, neighboring mRNA and protein fold changes](paper/Figure_4_matched_directions_and_lncrna_neighbors.png)

### Literature-linked proteins at matched 24 h

The PubMed screen retained 78 evidence records for 43 of 98 distinct candidates. Binding, regulatory, activity and other reported connections are labeled in the evidence table. Twenty-one candidates returned no records under the recorded queries, and 34 others had no retained protein evidence. A375 has RNA profiles only. [Top 20 per contrast and references (Excel)](paper/Top20_lncrnas_and_references.xlsx) · [Search audit](paper/Table_S4_literature_search_coverage.csv) · [PMID-indexed evidence and measured effects](paper/Table_S5_literature_edges_and_protein_effects.csv)

| Cell line | lncRNAs with measured links | Unique links | Spearman ρ with median linked protein |
| --- | ---: | ---: | ---: |
| SK-mel-5 | 9 | 18 | 0.250 |
| SK-mel-28 | 4 | 4 | −0.400 |

![Time-matched lncRNA effects versus median literature-linked protein effects](paper/Figure_5_literature_linked_proteins.png)

Each point uses a candidate's RNA log₂ fold change and the median change of its measured linked proteins. These small, selected sets describe the observed abundance profiles. See the [detailed figure legends and discussion](paper/manuscript.md) and [top-20 panels for all six contrasts](paper/Figure_S1_top20_lncrnas.pdf).

## Run

Use Bash, Python 3.12, the two original Excel workbooks and an HGNC complete-set TSV. Run from the repository root. The [execution review](paper/result_review.md) records the checks performed on the published run.

```sh
python -m pip install -r requirements.txt
curl -fLsS https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt -o hgnc.tsv
./run_pipeline.sh /path/to/proteomics.xlsx /path/to/QuantSeq.xlsx hgnc.tsv run_output
```

The HGNC URL serves the current annotation table. For an exact annotation match, use the HGNC snapshot whose checksum is recorded in the [execution review](paper/result_review.md). The original research workbooks are held outside the public repository and are required for a full rerun. The [PubMed search snapshot](paper/pubmed_search.json) and [reviewed evidence table](paper/literature_evidence.csv) are fixed inputs. Run search_pubmed.py separately to refresh retrieval, then review new literature links before adding them to the evidence table.

## Outputs

| Material | Location |
| --- | --- |
| Editable English manuscript and legends | [Word](paper/Manuscript.docx) · [Markdown](paper/manuscript.md) |
| Publication figures | [Technical QC](paper/Figure_1_technical_QC.pdf) · [RNA–protein concordance](paper/Figure_2_RNA_protein_concordance.pdf) · [Top lncRNAs](paper/Figure_3_lncRNA_candidates.pdf) · [Direction counts and lncRNA–neighbor comparisons](paper/Figure_4_matched_directions_and_lncrna_neighbors.pdf) |
| Main tables | [Concordance](paper/Table_1_RNA_protein_concordance.csv) · [Top lncRNAs](paper/Table_2_top_lncRNA_candidates.csv) · [Direction counts](paper/Table_3_matched_direction_counts.csv) · [lncRNA–neighbor comparisons](paper/Table_4_lncrna_neighbor_comparisons.csv) |
| Supplementary data | [All ranked lncRNAs (CSV)](paper/Table_S1_all_ranked_lncRNAs.csv) · [Matched RNA–protein effects (CSV.GZ)](paper/Table_S2_matched_RNA_protein_effects.csv.gz) · [Large matched effects (CSV)](paper/Table_S3_large_matched_effects.csv) |
| Processed technical QC and effect sizes | [Analysis results](results/) |
| Output fields and interpretation | [Data dictionary](paper/data_dictionary.md) |

## Limitations

Technical measurements characterize within-sample variability. With one biological sample per condition, biological differential expression and population-level concordance significance cannot be assessed. The correlations and rankings describe the observed samples. The 6 h RNA comparison is cross-time. The 24 h literature links come from the source studies and do not establish regulation in these melanoma samples. Total protein abundance does not measure phosphorylation, binding or secretion. Read-level RNA and instrument-level mass spectrometry QC require additional source data.
