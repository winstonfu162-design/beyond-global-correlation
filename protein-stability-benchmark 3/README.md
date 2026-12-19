# Beyond Global Correlation: Disentangling Positional Sensitivity and Substitution-Specific Discrimination in Protein Stability Prediction

**Winston Fu** · Research Article prepared for *PROTEINS: Structure, Function, and Bioinformatics*

## Guide for editors and reviewers

A predictor can identify positions where mutations tend to be disruptive yet struggle to rank different substitutions at the same position. This study examines both abilities using published FoldX and RaSP scores, Human Domainome abundance measurements and Tsuboyama folding-energy estimates.

| To review | Start here |
|---|---|
| Primary cohorts and correlation estimates | [Table 1](results/reference/Table_1.csv) and [Figures 1–2](figures/) |
| Comparisons using the same substitutions and scores across outcomes | [Table S1](results/reference/Table_S1.csv) and [Figures 3–4](figures/) |
| Sensitivity analyses and selection criteria | [Supporting methods and Tables S1–S4](documentation/Supporting_information.pdf) |
| Eligibility of all 16 candidate construct pairs | [Table S5](documentation/Supporting_table_S5_Matched_eligibility_flow.pdf) |
| Reproduction steps and completed checks | [Reproduction guide](documentation/REPRODUCTION.md) and [verification report](documentation/PUBLIC_SOURCE_CHECK.md) |

## Interpreting the results

The within-position comparison subtracts the Spearman correlation for Grantham distance from the correlation for each predictor. Positive values favor the predictor. On average, these differences were negative for abundance and positive for folding energy in the cohorts studied.

The contrast persisted when the same substitutions and predictor scores were evaluated against both outcomes. The original folding comparison included seven construct pairs from five families. None had identical full-length construct sequences. The small number of families, nonrandom missing measurements and uncertain predictor training overlap limit generalization. The folding datasets share experimental observations. These comparisons cannot isolate a causal effect of the assay or establish clinical validity.

## Data and code

The [source manifest](reconstruction/upstream/source_manifest.tsv) lists the original inputs, download URLs and checksums. The [data dictionary](reconstruction/Data_dictionary.tsv) defines the analysis fields. Follow the [reproduction guide](documentation/REPRODUCTION.md) from the repository root to rebuild the tables and figures in a separate working directory.

The manuscript and cover letter are supplied separately to the journal. The [earlier repository revision](https://github.com/winstonfu162-design/protein-stability-benchmark/tree/1256710b2f2ebde16439c19c91d0a00dc2379c52) preserves the original analysis files. Use the revision of this repository cited in the manuscript for the corrected supporting information.

[Citation metadata](CITATION.cff) · [License scope](LICENSE_SCOPE.md) · [Source attribution](reconstruction/SOURCE_ATTRIBUTION.md) · [Historical records](historical/)
