# Data dictionary

## Analysis units

The RNA workbook contains three technical measurements per biological condition, and the proteomics workbook contains four. Each condition has one biological sample. RNA 6 h and 24 h are sampling times after 5 Gy irradiation. Treated protein samples were collected at 24 h after 5 Gy. Correlation and direction tables use the matched 24 h measurements. Candidate-level evidence may include RNA 6 h with an explicit cross-time label. A375 contributes RNA-only lncRNA results.

## Table 1 — RNA–protein concordance

Each row is one cell line and RNA sampling time.

| Field | Meaning |
|---|---|
| cell_line, rna_time | Cell line and RNA time after 5 Gy irradiation |
| genes | Unique matched Entrez IDs passing the count and complete protein detection filters |
| pearson_r, spearman_rho | Descriptive cross-gene correlations of signed log₂ fold changes |
| spearman_rho_pooled_cpm | Rank correlation using RNA effects estimated from pooled counts per million |
| nonzero_both, same_direction | Count of genes with nonzero effects in both assays and the subset with the same sign |
| both_at_least_1_5x, same_direction_at_least_1_5x | Count meeting a 1.5-fold magnitude in both modalities and its same-sign subset |

## Tables 2 and S1 — lncRNA ranking

Each row is one lncRNA in one cell-line and time contrast. Table 2 reports the top three per contrast. Table S1 reports all entries that pass the count filter.

| Field | Meaning |
|---|---|
| rank | Position within the contrast by descending absolute log₂ fold change |
| symbol, rna_symbol | HGNC-approved symbol and original workbook symbol |
| hgnc_id, entrez_id, name | HGNC identifier, Entrez Gene identifier and HGNC name |
| rna_log2_fc, abs_log2_fc, fold_ratio_5gy_vs_control | Signed change, absolute change and 2 raised to the signed log₂ change |
| control_pooled_counts, dose_pooled_counts | Sums of the three technical raw count measurements in each arm |
| control_detect_ge5, dose_detect_ge5 | Number of technical columns with at least five counts in each arm |
| rna_log2_fc_pooled_cpm | Sensitivity effect estimated using pooled CPM with a 0.5 CPM offset |
| direction_agrees_with_pooled_cpm | Whether the primary and pooled-CPM effect signs agree |
| passes_count_qc | Whether one arm has at least 30 pooled counts and at least two columns with five counts each |

## Table S2 — matched RNA–protein effects

Each row is a uniquely matched Entrez gene in one cross-omics comparison. RNA columns give the source feature symbol, pooled counts and signed effects. Protein columns give the source protein record, accession, symbol, numbers of usable technical measurements in each condition, and the signed protein effect. Protein rows are indexed from zero in the extracted workbook table.

## Interpretation

All changes are oriented as 5 Gy versus control. Signs indicate higher or lower measurements after irradiation. Effect sizes and ranks describe these samples. The technical repeats provide no estimate of between-biological-sample variance.

## Tables 3 and S3 — direction of large matched effects

Table 3 counts four direction patterns per cell line and RNA time point. Table S3 lists the corresponding matched genes. These tables require an absolute log₂ fold change of at least log₂(1.5) in both RNA and protein. The direction pattern joins the sign of the RNA effect and the sign of the protein effect. A count is a gene-by-contrast observation.

## Table 4 — annotated lncRNA–neighbor comparisons

Each row is one selected pair in a cell-line and RNA time contrast that passed the lncRNA count filter and had a corresponding cell-line proteomics comparison. The pair definitions and annotation source are in [candidate_pairs.csv](candidate_pairs.csv). Control and dose counts refer to the lncRNA, and rank refers to its position within that RNA contrast. The three effect columns correspond to the lncRNA, neighboring mRNA and corresponding protein. Blank protein effects indicate no qualifying estimate and are displayed as NA. The same protein effect may appear for two RNA times because the 24 h protein contrast was reused as a cross-time reference for RNA at 6 h.

## Tables 5, 6, S4 and S5 — top-20 evidence screen

Table 5 contains the top 20 candidates for each RNA contrast and search coverage fields. Table S4 records one row per candidate with its PubMed query, hit count, returned IDs count and retained citation count. An empty evidence result may reflect symbol variants, abstract scope, the screening limit or sparse indexing.

Table S5 contains the literature records and their applicable RNA contrasts. The review note and publication title describe the source evidence. Protein effects are joined by Entrez ID and cell line, and comparison status distinguishes matched 24 h, cross-time, A375 RNA-only and missing protein estimates.

Table 6 summarizes the measured 24 h subset. Unique links are distinct lncRNA–protein pairs regardless of reference count. Each lncRNA contributes its RNA log₂ fold change and the median change across its unique linked measured proteins. A sensitivity analysis retains binding or complex-association evidence only. A blank coefficient indicates insufficient points or variation.
