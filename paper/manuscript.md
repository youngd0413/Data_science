# RNA–protein concordance and lncRNA prioritization after 5 Gy irradiation in melanoma cell lines

## Abstract

We characterized expression changes in melanoma cell lines following 5 Gy irradiation by comparing transcriptome and proteome responses and by prioritizing long non-coding RNAs (lncRNAs) from QuantSeq. The study included one biological sample per condition, measured three times for RNA and four times for protein. Across 4,634–4,768 matched genes per contrast, Spearman correlations ranged from −0.016 to 0.140. The largest value occurred for SK-mel-5 RNA at 24 h. RNA-based ranking highlighted PINCR, MRPS30-DT and DDX11-AS1 across multiple comparisons. Among 145 matched SK-mel-5 genes with at least 1.5-fold change in both assays for the RNA 24 h comparison, 104 changed in the same direction and 41 in opposite directions. Selected lncRNA–neighbor comparisons showed that large lncRNA changes could coexist with small changes in the neighboring mRNA and protein. These descriptive findings provide candidates for validation in independently replicated experiments.

## Study objective

We first assessed whether irradiation-associated RNA and protein abundance changes agreed across genes measured in both assays. We then extended the RNA analysis to long non-coding RNAs (lncRNAs), using expression changes within each cell line and time point to prioritize candidates for validation.

## Methods

QuantSeq profiles were obtained at 6 h and 24 h after irradiation at 5 Gy, with a control condition. Proteomic profiles compared 5 Gy against control, with an unknown collection time. The experiment had one biological sample per condition, with three technical measurements per RNA sample and four per proteomic sample. We averaged the exported quantile-normalized log2 RNA values across the three technical measurements per condition and subtracted the control mean. For protein, we took log2 of the positive normalized intensities, required observations in all four technical measurements in both conditions, and subtracted the control mean from the treated mean. The resulting log2 fold changes therefore express the ratio of geometric mean normalized values.

We retained high-confidence protein identifications, excluded ambiguous duplicate Entrez IDs within either modality, and matched features by Entrez Gene ID. RNA features required at least 10 pooled raw counts in at least one of the two conditions for integration. We used Pearson r to estimate linear association and Spearman rho to estimate rank association across matched genes. For sensitivity, we recomputed RNA effects using pooled raw counts scaled to counts per million with an offset of 0.5 CPM, and also recalculated Spearman correlations after omitting one protein measurement at a time while holding the matched feature set fixed. The 1.5-fold magnitude threshold was used to describe effect sizes.

### RNA-based lncRNA prioritization

We used the RNA fold changes generated in the first stage for all three cell lines and joined unique Entrez Gene IDs to the HGNC long non-coding RNA class. We retained entries with at least 30 pooled counts and at least five counts in two or more technical measurements within the same arm. We ranked absolute observed log2 fold change separately by cell line and time point. Eligibility depended on RNA expression and annotation, so transcripts absent from the matched RNA–protein set could still enter the ranking.

### Directional agreement and annotated lncRNA–neighbor comparisons

For each matched comparison, we classified genes with absolute log₂ fold change of at least log₂(1.5) in both assays into four categories based on the signs of the RNA and protein effects. We also selected three ranked lncRNAs with annotated divergent or antisense neighbors and compared their effects with neighboring mRNA and protein estimates by Entrez ID. We included the contrasts in which the lncRNA passed the RNA count filter and proteomics was available for the cell line. A missing protein estimate indicates that the neighboring protein did not qualify for this analysis. The same protein estimate applies to both RNA time points within a cell line.

## Statistical interpretation

Technical repetition characterizes measurement variation within a biological sample. With one biological sample per condition, between-sample variability cannot be estimated. We report observed effect sizes and descriptive cross-gene concordance. There are no biological differential-expression p-values, FDR calls, or population-level associations in this reanalysis. The exploratory comparison of RNA time points against the same protein profile cannot establish a proteomic collection time or distinguish temporal delay from other sources of assay and sample differences.

## Processed-data QC

The 27 RNA measurement columns had 12.09–49.05 million total reported counts and 14,684–16,750 nonzero features per column. Within-condition Pearson correlations of the normalized RNA measurements were 0.970–0.981. Across 16 protein measurement columns, the unavailable abundance fraction ranged from 10.2% to 14.3%. Within-condition log-abundance correlations were 0.927–0.970 and medians of within-condition coefficients of variation for fully observed proteins were 16.9–21.5%. These metrics describe technical agreement in the processed exports. Read-level RNA metrics and acquisition-level mass-spectrometry QC require original instrument or alignment data.

## Concordance results

For SK-mel-5, the 6 h and 24 h RNA comparisons included 4,764 and 4,768 matched genes, with Pearson r of 0.067 and 0.122 and Spearman rho of 0.074 and 0.140, respectively. For SK-mel-28, the corresponding matched sets contained 4,634 and 4,640 genes, with Pearson r of −0.017 and approximately 0.000 and Spearman rho of −0.016 and 0.012. Pooled-CPM sensitivity estimates had the same overall pattern (Spearman rho of 0.077 and 0.141 for SK-mel-5, and −0.012 and 0.004 for SK-mel-28). In the SK-mel-5 24 h comparison, 104 of 145 genes with at least 1.5-fold change in each modality changed in the same direction. Of these 104 genes, 36 increased and 68 decreased in both assays. The remaining 41 changed in opposite directions. This feature subset is descriptive and conditioned on the observed magnitudes.

## lncRNA results

Cross-omics concordance was weak or near zero across the matched gene sets. We next used the RNA profiles to assess the non-coding response, which is represented by a distinct set of transcripts. The count-filtered rankings contained 1,010 distinct lncRNAs across six contrasts. PINCR ranked first in A375 at both 6 h and 24 h (log2 fold changes of +4.93 and +6.02) and second in SK-mel-5 at 24 h (+5.13). MRPS30-DT ranked among the top three in SK-mel-5 at both times (+4.39 and +5.43), with zero reported control counts. DDX11-AS1 was among the top three at 6 h in both SK-mel-5 (+4.42) and SK-mel-28 (+3.70). These observations prioritize candidates for follow-up. A regulatory link between these lncRNAs and the protein changes remains untested.

## Annotated lncRNA–neighbor results

In SK-mel-5, MRPS30-DT showed RNA log₂ fold changes of +4.39 at 6 h and +5.43 at 24 h. In the corresponding RNA comparisons, MRPS30 mRNA changed by −0.39 and −0.14, and the protein contrast was −0.04. In SK-mel-28 at 6 h, SMC2-DT changed by +3.78, SMC2 mRNA by +0.01 and SMC2 protein by +0.16. In these cell lines, the MRPS30-DT and SMC2-DT control samples had zero reported counts, which limits interpretation of the magnitude of the lncRNA fold changes. DDX11-AS1 changed by +4.42 and +3.70 in SK-mel-5 and SK-mel-28 at 6 h, respectively. DDX11 mRNA changes were −0.32 and +0.15, and there was no qualifying DDX11 protein estimate. These annotated pairs support a descriptive comparison of nearby transcripts and gene products. A regulatory relationship remains untested.

## Discussion

The weak positive concordance for SK-mel-5 at 24 h was similar when RNA fold changes were estimated from pooled counts per million. The SK-mel-28 comparisons showed near-zero concordance under both normalization approaches. Proteomic sampling time was unknown, and both RNA time points were compared against the same proteomic contrast within each cell line. These data are insufficient to resolve a time lag between RNA and protein or to determine whether the observed concordance generalizes across biological samples.

The lncRNA ranking extends coverage to non-coding transcripts measured by QuantSeq. Candidate selection used RNA counts and effect sizes. Fold changes for candidates with very low or zero controls should be interpreted alongside count support. Studies using independently irradiated cultures and known time-matched sampling can evaluate the reproducibility of candidate responses and assess their relation to protein changes.

## Figure legends

Figure 1. Processed-data quality across technical measurements. (A) Sums of raw feature counts from the QuantSeq report. (B) Percentage of protein rows without a usable positive normalized abundance in each measurement. Each point represents one technical measurement.

Figure 2. RNA–protein fold-change concordance following 5 Gy irradiation. Each point is one matched Entrez gene. Panels show the RNA time point at 6 h or 24 h for SK-mel-5 or SK-mel-28. The same protein 5 Gy versus control contrast is used for both RNA time points within a cell line. The protein collection time is unknown. Axes are identical across panels. The displayed Spearman coefficients are descriptive, and n counts matched genes.

Figure 3. Top-ranked lncRNAs at 6 h and 24 h after 5 Gy irradiation. Each panel shows the three largest absolute log2 fold changes after applying the minimum RNA count filter. Labels give the rank and signed effect size. Blue bars indicate higher RNA abundance after irradiation, and orange bars indicate lower abundance. A375 was measured by RNA only.

Figure 4. Directional agreement and selected annotated lncRNA–neighbor comparisons. (A) Counts of matched genes with at least 1.5-fold change in both assays, grouped by the signs of their effects. (B) Signed log₂ fold changes for each selected lncRNA, neighboring mRNA and corresponding protein. Gray cells indicate no qualifying estimate. Protein collection time was unknown.

## Table legends

Table 1. Gene counts and descriptive correlation coefficients per cross-omics comparison, with pooled-CPM sensitivity and direction agreement summaries.

Table 2. The three highest-ranked lncRNAs in each RNA contrast, including count support and signed log2 fold change.

Table 3. Counts of same- and opposite-direction changes for genes meeting the effect-size threshold in both assays.

Table 4. Annotated lncRNA–neighbor pairs, including all qualifying RNA contrasts, control and irradiated lncRNA counts, neighboring mRNA and protein effects, and the protein estimate status.

Table S1. Full count-filtered lncRNA rankings by cell line and time, with current symbols, source symbols, identifiers, counts and both RNA effect estimates.

Table S2. Gene-level RNA–protein matches used in the concordance analysis, including effect sizes and measurement support.

Table S3. Gene-level subset used for direction classification, including signed effects and assigned direction.

## Data and code availability

Analysis code, derived data, figure files and supplementary tables are available in the public Data_science repository at https://github.com/youngd0413/Data_science. The original Excel workbooks are required for a full rerun and are held outside the repository. HGNC annotations are available from https://www.genenames.org/download/archive/.
