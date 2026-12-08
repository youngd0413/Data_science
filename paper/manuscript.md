# RNA–protein concordance and lncRNA prioritization after 5 Gy irradiation in melanoma cell lines

## Abstract

We characterized expression changes in melanoma cell lines following 5 Gy irradiation by comparing transcriptome and proteome responses and by prioritizing long non-coding RNAs (lncRNAs) from QuantSeq. The study included one biological sample per condition, measured three times for RNA and four times for protein. For the matched 24 h comparison, Spearman correlations were 0.140 across 4,768 genes in SK-mel-5 and 0.012 across 4,640 genes in SK-mel-28. The 6 h RNA comparisons used the 24 h proteome as a cross-time reference. RNA-based ranking highlighted PINCR, MRPS30-DT and DDX11-AS1 across multiple comparisons. Among 145 matched SK-mel-5 genes with at least 1.5-fold change in both assays for the RNA 24 h comparison, 104 changed in the same direction and 41 in opposite directions. Selected lncRNA–neighbor comparisons showed that large lncRNA changes could coexist with small changes in the neighboring mRNA and protein. The top 20 lncRNAs in each RNA contrast comprised 98 distinct candidates. PubMed-supported links yielded qualifying protein measurements for nine lncRNAs in SK-mel-5 and four in SK-mel-28 at 24 h. These descriptive findings provide candidates for validation in independently replicated experiments.

## Study objective

We first assessed whether irradiation-associated RNA and protein abundance changes agreed across genes measured in both assays. We then extended the RNA analysis to long non-coding RNAs (lncRNAs), using expression changes within each cell line and time point to prioritize candidates for validation.

## Methods

QuantSeq profiles were obtained at 6 h and 24 h after irradiation at 5 Gy, with a control condition. Proteomic profiles compared the 24 h post-5 Gy condition against control, as confirmed by the study investigator. The primary cross-omics comparisons aligned the RNA and protein sampling times at 24 h. RNA at 6 h versus protein at 24 h was a secondary cross-time analysis. The experiment had one biological sample per condition, with three technical measurements per RNA sample and four per proteomic sample. We averaged the exported quantile-normalized log2 RNA values across the three technical measurements per condition and subtracted the control mean. For protein, we took log2 of the positive normalized intensities, required observations in all four technical measurements in both conditions, and subtracted the control mean from the treated mean. The resulting log2 fold changes therefore express the ratio of geometric mean normalized values.

We retained high-confidence protein identifications, excluded ambiguous duplicate Entrez IDs within either modality, and matched features by Entrez Gene ID. RNA features required at least 10 pooled raw counts in at least one of the two conditions for integration. We used Pearson r to estimate linear association and Spearman rho to estimate rank association across matched genes. For sensitivity, we recomputed RNA effects using pooled raw counts scaled to counts per million with an offset of 0.5 CPM, and also recalculated Spearman correlations after omitting one protein measurement at a time while holding the matched feature set fixed. The 1.5-fold magnitude threshold was used to describe effect sizes.

### RNA-based lncRNA prioritization

We used the RNA fold changes generated in the first stage for all three cell lines and joined unique Entrez Gene IDs to the HGNC long non-coding RNA class. We retained entries with at least 30 pooled counts and at least five counts in two or more technical measurements within the same arm. We ranked absolute observed log2 fold change separately by cell line and time point. Eligibility depended on RNA expression and annotation, so transcripts absent from the matched RNA–protein set could still enter the ranking.

### Directional agreement and annotated lncRNA–neighbor comparisons

For each matched comparison, we classified genes with absolute log₂ fold change of at least log₂(1.5) in both assays into four categories based on the signs of the RNA and protein effects. We also selected three ranked lncRNAs with annotated divergent or antisense neighbors and compared their effects with neighboring mRNA and protein estimates by Entrez ID. We included the contrasts in which the lncRNA passed the RNA count filter and proteomics was available for the cell line. A missing protein estimate indicates that the neighboring protein did not qualify for this analysis. The same protein estimate applies to both RNA time points within a cell line.

### PubMed evidence and integration with the 24 h proteome

We retained the top 20 count-filtered lncRNAs by absolute log₂ fold change from each of six RNA contrasts. For each distinct HGNC symbol, we queried PubMed Title/Abstract through NCBI E-utilities and retrieved up to 20 relevance-ranked records. The PINCR query also included its expanded name. We screened returned records to retain clearly described protein partners and study-context-specific protein or coding-gene responses. Binding or complex association, expression regulation, upstream regulation, phosphorylation/activity and secretion were recorded separately. Genes were normalized to HGNC Entrez IDs. The screen prioritized interpretable abstract-supported links, and does not cover all publications, aliases or full-text evidence. The retained evidence table includes one PMID and a specific evidence note per protein–lncRNA record.

We joined each literature protein by Entrez ID to the 24 h proteomics effect for the corresponding SK-mel cell line, recording missing estimates explicitly. The 6 h RNA and A375 links were tabulated as cross-time and RNA-only, respectively. In each matched 24 h line, we took the median across unique measured literature-linked proteins per lncRNA, then calculated descriptive Pearson and Spearman coefficients across lncRNAs with at least three evaluable points. A sensitivity analysis retained binding or association links only. This summary treats each lncRNA as one point, although lncRNAs may share protein endpoints and their effects come from the same samples. We did not calculate inferential p-values.

## Statistical interpretation

Technical repetition characterizes measurement variation within a biological sample. With one biological sample per condition, between-sample variability cannot be estimated. We report observed effect sizes and descriptive cross-gene concordance. There are no biological differential-expression p-values, FDR calls, or population-level associations in this reanalysis. The secondary 6 h RNA versus 24 h protein comparison cannot distinguish temporal delay from other sources of assay and sample differences.

## Processed-data QC

The 27 RNA measurement columns had 12.09–49.05 million total reported counts and 14,684–16,750 nonzero features per column. Within-condition Pearson correlations of the normalized RNA measurements were 0.970–0.981. Across 16 protein measurement columns, the unavailable abundance fraction ranged from 10.2% to 14.3%. Within-condition log-abundance correlations were 0.927–0.970 and medians of within-condition coefficients of variation for fully observed proteins were 16.9–21.5%. These metrics describe technical agreement in the processed exports. Read-level RNA metrics and acquisition-level mass-spectrometry QC require original instrument or alignment data.

## Concordance results

For SK-mel-5, the 6 h and 24 h RNA comparisons included 4,764 and 4,768 matched genes, with Pearson r of 0.067 and 0.122 and Spearman rho of 0.074 and 0.140, respectively. For SK-mel-28, the corresponding matched sets contained 4,634 and 4,640 genes, with Pearson r of −0.017 and approximately 0.000 and Spearman rho of −0.016 and 0.012. Pooled-CPM sensitivity estimates had the same overall pattern (Spearman rho of 0.077 and 0.141 for SK-mel-5, and −0.012 and 0.004 for SK-mel-28). In the SK-mel-5 24 h comparison, 104 of 145 genes with at least 1.5-fold change in each modality changed in the same direction. Of these 104 genes, 36 increased and 68 decreased in both assays. The remaining 41 changed in opposite directions. This feature subset is descriptive and conditioned on the observed magnitudes.

## lncRNA results

Cross-omics concordance was weak or near zero across the matched gene sets. We next used the RNA profiles to assess the non-coding response, which is represented by a distinct set of transcripts. The count-filtered rankings contained 1,010 distinct lncRNAs across six contrasts. PINCR ranked first in A375 at both 6 h and 24 h (log2 fold changes of +4.93 and +6.02) and second in SK-mel-5 at 24 h (+5.13). MRPS30-DT ranked among the top three in SK-mel-5 at both times (+4.39 and +5.43), with zero reported control counts. DDX11-AS1 was among the top three at 6 h in both SK-mel-5 (+4.42) and SK-mel-28 (+3.70). These observations prioritize candidates for follow-up. A regulatory link between these lncRNAs and the protein changes remains untested.

## Annotated lncRNA–neighbor results

In SK-mel-5, MRPS30-DT showed RNA log₂ fold changes of +4.39 at 6 h and +5.43 at 24 h. In the corresponding RNA comparisons, MRPS30 mRNA changed by −0.39 and −0.14, and the protein contrast was −0.04. In SK-mel-28 at 6 h, SMC2-DT changed by +3.78, SMC2 mRNA by +0.01 and SMC2 protein by +0.16. In these cell lines, the MRPS30-DT and SMC2-DT control samples had zero reported counts, which limits interpretation of the magnitude of the lncRNA fold changes. DDX11-AS1 changed by +4.42 and +3.70 in SK-mel-5 and SK-mel-28 at 6 h, respectively. DDX11 mRNA changes were −0.32 and +0.15, and there was no qualifying DDX11 protein estimate. These annotated pairs support a descriptive comparison of nearby transcripts and gene products. A regulatory relationship remains untested.

## PubMed-linked proteins at 24 h

The six top-20 lists contained 120 rows and 98 distinct candidates. The search retained 78 protein evidence records covering 43 lncRNAs, 67 distinct protein symbols and 59 PubMed references. Twenty-one candidates returned zero records under their queries. For 34 other candidates, no clear protein link was retained under this screen. These coverage counts do not establish the absence of other biological associations.

At 24 h, 18 measured links connected nine SK-mel-5 lncRNAs to 17 distinct proteins. The lncRNA-level median-protein analysis yielded Pearson r = −0.144 and Spearman ρ = 0.250. In SK-mel-28, four links connected four lncRNAs to four proteins (r = −0.876, ρ = −0.400). The SK-mel-28 values summarize only four points and are especially sensitive to individual observations and evidence selection. The binding-only analysis gave Spearman ρ = 0.310 for eight SK-mel-5 lncRNAs. SK-mel-28 had one binding-only lncRNA with a qualifying protein estimate, so a coefficient was unavailable.

In SK-mel-5, PINCR increased by +5.13 log₂ units. Its reported binding partner MATR3 increased by +0.18, while its literature-linked downstream proteins RRM2B and GPX1 changed by +0.75 and −0.38. The supporting study used colorectal cancer models (PMID 28580901). MRPS30-DT increased by +5.43, while COPS5, a candidate linked by knockdown in breast cancer (PMID 31788446), changed by +0.13. B4GALT1-AS1 and its reported partner YAP1 decreased by −3.54 and −1.23, respectively (PMID 30912138). Binding and altered activity can occur with little change in total protein abundance. In SK-mel-28, BISPR increased by +3.35 and total STAT1 increased by +0.21. Its reference describes phosphorylation (PMID 41275794); the current proteome does not test that endpoint. All retained references are indexed in the evidence table.

## Discussion

The weak positive concordance for SK-mel-5 at 24 h was similar when RNA fold changes were estimated from pooled counts per million. The SK-mel-28 comparisons showed near-zero concordance under both normalization approaches. Proteomics was collected at 24 h. The 6 h RNA panels reuse that protein contrast as a cross-time reference. These data are insufficient to resolve a time lag between RNA and protein or to determine whether the observed concordance generalizes across biological samples.

The lncRNA ranking extends coverage to non-coding transcripts measured by QuantSeq. Candidate selection used RNA counts and effect sizes. Fold changes for candidates with very low or zero controls should be interpreted alongside count support. Studies using independently irradiated cultures and known time-matched sampling can evaluate the reproducibility of candidate responses and assess their relation to protein changes.

## Figure legends

Figure 1. Processed-data quality across technical measurements. (A) Sums of raw feature counts from the QuantSeq report. (B) Percentage of protein rows without a usable positive normalized abundance in each measurement. Each point represents one technical measurement. Treated protein samples correspond to 24 h after irradiation.

Figure 2. RNA–protein fold-change concordance following 5 Gy irradiation. Each point is one matched Entrez gene. Panels A and B show the primary 24 h matched-time comparisons for SK-mel-5 and SK-mel-28. Panels C and D show 6 h RNA against the 24 h proteome for the same cell lines. The protein contrast is 24 h after 5 Gy versus control. Panels with RNA at 24 h are matched in elapsed time, and panels with RNA at 6 h show a cross-time comparison. Axes are identical across panels. The displayed Spearman coefficients are descriptive, and n counts matched genes.

Figure 3. Top-ranked lncRNAs at 6 h and 24 h after 5 Gy irradiation. For each cell line the left panel shows 24 h and the right panel shows 6 h. Each panel shows the three largest absolute log2 fold changes after applying the minimum RNA count filter. Labels give the rank and signed effect size. Blue bars indicate higher RNA abundance after irradiation, and orange bars indicate lower abundance. A375 was measured by RNA only.

Figure 4. Directional agreement and selected annotated lncRNA–neighbor comparisons. (A) Counts of matched genes with at least 1.5-fold change in both assays, grouped by the signs of their effects. The 24 h matched comparisons are shown first. (B) Signed log₂ fold changes for each selected lncRNA, neighboring mRNA and corresponding protein. Gray cells indicate no qualifying estimate. Protein was collected at 24 h. The 6 h RNA comparisons are cross-time.

Figure 5. Descriptive comparison of 24 h lncRNA effects with literature-linked protein abundance effects. Each point represents one lncRNA that entered the top 20 of its 24 h contrast and had at least one qualifying literature-linked protein estimate. The x-axis shows its RNA log₂ fold change, and the y-axis shows the median log₂ fold change of its unique measured linked proteins. Panels show nine points in SK-mel-5 and four in SK-mel-28. Shared targets, differences in evidence type and the lack of biological replication constrain interpretation. Total protein abundance does not measure binding, secretion or phosphorylation.

Figure S1. Top 20 lncRNAs ranked by absolute log₂ fold change across each RNA contrast. Bar direction and color distinguish increases (blue) from decreases (orange). These six panels include RNA-only A375. The 24 h results appear to the left of the 6 h results for each cell line.

## Table legends

Table 1. Gene counts and descriptive correlation coefficients per cross-omics comparison, with pooled-CPM sensitivity and direction agreement summaries.

Table 2. The three highest-ranked lncRNAs in each RNA contrast, including count support and signed log2 fold change.

Table 3. Counts of same- and opposite-direction changes for genes meeting the effect-size threshold in both assays.

Table 4. Annotated lncRNA–neighbor pairs, including all qualifying RNA contrasts, control and irradiated lncRNA counts, neighboring mRNA and protein effects, and the protein estimate status.

Table S1. Full count-filtered lncRNA rankings by cell line and time, with current symbols, source symbols, identifiers, counts and both RNA effect estimates.

Table S2. Gene-level RNA–protein matches used in the concordance analysis, including effect sizes and measurement support.

Table S3. Gene-level subset used for direction classification, including signed effects and assigned direction.

Table 5. Top 20 lncRNAs per RNA contrast with fold changes, count support, and literature evidence coverage.

Table 6. Descriptive time-matched literature-link concordance by cell line, with a binding-only sensitivity analysis.

Table S4. PubMed search and evidence retention audit for all unique top-20 candidates.

Table S5. Literature protein links with PMID, evidence category, RNA fold change, proteomic effect and match status.

## Data and code availability

Analysis code, derived data, figure files and supplementary tables are available in the public Data_science repository at https://github.com/youngd0413/Data_science. The original Excel workbooks are required for a full rerun and are held outside the repository. HGNC annotations are available from https://www.genenames.org/download/archive/.
