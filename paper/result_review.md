# Execution and result review

## Execution status

The complete Bash and Python pipeline, including the PubMed-linked analysis, was executed on 2026-12-08 in the Codex Cloud workspace with Python 3.12.14. It completed with exit code 0. [Pinned Python dependencies](../requirements.txt)

The inputs were the original Proteins workbook, the original QuantSeq workbook and the HGNC complete-set TSV. Raw research workbooks are retained outside this public repository. [HGNC annotation downloads](https://www.genenames.org/download/archive/)

HGNC TSV SHA-256

```text
e6f1e245ac6bf195bb71f5b7f0f19f0eff29aebb566efa93a75caae8d0d90526
```

## Checks completed

| Check | Verified result |
| --- | --- |
| Cross-omics concordance | Both matched 24 h comparison rows reproduced the previously published 24 h estimates |
| Matched effects | 9,408 total matched 24 h gene-by-comparison rows (4,768 in SK-mel-5 and 4,640 in SK-mel-28) |
| lncRNA rankings | All 4,088 regenerated ranking entries agreed with the published Excel sheet |
| Direction classification | 167 matched 24 h gene-by-contrast entries passed the 1.5-fold threshold in both assays. Their sign totals agreed with the concordance summary |
| Annotated lncRNA–neighbor comparisons | Seven cell-line and time comparisons across three annotated pairs, with two protein estimates explicitly missing |
| Candidate summary | 18 entries, with three ranked lncRNAs for each of six RNA contrasts |
| Top-20 literature screen | Six groups of 20, 98 distinct candidates, 78 retained evidence records and 22 measured matched-time links |
| Manuscript and figures | The Word document opened programmatically, all five publication PNGs passed image integrity checks, and each PDF contained one page |

These checks verify computational reproducibility of the published results. The statistical analysis remains descriptive because there is one biological sample per condition. [Study design and limitations](../README.md#limitations) · [Data dictionary](data_dictionary.md)
