# M6.0 repository readiness and reproducibility report
**Date:** 17 December 2026. **Status:** private release candidate, not cleared for public deposition or actual journal submission.

## Scope and provenance
Read the M6.0 repository staging, administrative, initial submission and production asset folder inventories. Retrieved 23 files (six ZIP archives, four production TIFFs, three current PDFs including the manuscript and two supporting PDFs, and ten metadata/administrative records). The four private frozen S1/S2/S3/upstream archives contain 108 entries in total; overlapping paths have identical bytes. Their byte sizes and SHA-256 values all match Archive_manifest.tsv. All four internal member checksum lists passed against a clean combined extraction. The earlier 48-member reconstruction-candidate archive was inventoried but superseded by the source-only candidate. The 41-file source-only candidate (40 checksummed members plus manifest) passed its own hash checker. All 40 verified members have been preserved in reconstruction/ without changes. The active manuscript title and the title on Supporting Table S5 match M6.0.

| Current snapshot | SHA-256 |
|---|---|
| Original M6.0 source-only candidate ZIP | f871e7dae80953600e313554b0ab4ea14fdf8c3f73c78c74c8c701bbe17a574c |
| Current manuscript PDF (read privately, not included) | 4c6393f40685e1588cb91d75051c42c2739b3fe7b701b7aad17d5da0aeaf2311 |
| Current Supporting Information PDF | 7d9d01c13f65f8f00e42b5ba822b534973e0a1bc6de2dec3de5256555f502d79 |
| Current S5 PDF | e10771364c0135fa3f909e006b0bba1519e72d1b0231f48d1bea20d7b888dfe6 |

Scope is the current manuscript-linked frozen reproducibility package, not a re-audit of every historical DDHD2 experiment or all 353 early project files. No original Drive files were modified.

## Fresh tests, performed in a separate extraction (not a new research milestone)

Environment: Python 3.12.16, NumPy 2.3.5, pandas 2.2.3, SciPy 1.17.0, Matplotlib 3.10.8, Pillow 13.0.0; Biopython absent. Set OPENBLAS_NUM_THREADS=1 and MPLBACKEND=Agg. All code compiled syntactically. Original inputs, methods and seeds preserved.

| Check | Result | Evidence/limits |
|---|---|---|
| Frozen archive identity | PASS, 4/4 | SHA-256 and file size; individual internal manifest lists also passed. |
| Source-only candidate integrity | PASS, 40/40 | upstream/check_bundle.py. |
| Primary cohort counts, covariance and rank statistics | PASS, 45/45 | m4/replay.py recalculated from original eligible rows, abs tol 1e-10. This does not regenerate raw-source preprocessing. |
| Containment search and crossed-input matching | PASS | director_C1/verify_independent.py independently calculated all 16 candidates and matched 18,370 keys, 108 metric rows; max paired difference error 2.7755575615628914e-16. |
| Primary cluster-bootstrap replay | PASS, 86 rows | Added check_primary_bootstrap.py repeats original 44 abundance, 28 original folding and 14 Figure3 draw/metric rows; abundance from eligible variants; folding from frozen construct summaries. Preserves seeds, group and RNG order. The first independent attempt read WT_cluster as numeric rather than original string; 14 WT-cluster intervals differed. Reading original string labels restored all 86 rows within 1e-10. No original analysis or manuscript number changed. |
| Matched exact family and seeded alternative clusters | PASS, 16 rows | director_C1/bootstrap_independent.py re-executed. |
| Common-site and leave-family-out sensitivity | PASS, 24 + 36 rows | Recomputed by independent matching script. |
| Matched cluster, WT composition and outcome-range sensitivities | PASS, 16 + 80 + 24 rows | scientific_correction/sensitivity.py re-executed and compared. |
| RaSP overlap exclusion | PASS conditionally, 4 rows | scientific_correction/final_sensitivity.py re-executed using frozen overlap labels, not freshly inferred alignments; three-source comparison also re-executed. |
| Duplicate/missingness summaries | ARCHIVE MATCH, 8 + 4 rows | Compared frozen aggregate summaries to source-only candidate; raw-source adjudication not freshly rerun. |
| All candidate expected CSV files | PASS, 10/10 | Numeric comparisons of computed or frozen records as distinguished above. |
| Four publication figures | PASS, 4/4 byte-identical | Original m6/build_figures.py regenerated TIFFs; SHA-256 matched downloaded production files. |
| Main and supporting tables | PASS, six CSV exports | New presentation-only export script tested against fresh second export. S1 and S2: eight rows each; S3: 14 rows; S4: three; S5: 16 x 26 fields (416 cells, exact including zero-join candidates). All S5 counts reconstructed from frozen eligible records, join rows and independently calculated common sites. S1–S4: all 186 displayed numeric fields checked against supporting PDFs at their rounding precision; main table against manuscript. |
| Source retrieval and checksum enforcement | NOT FULLY RUN | 231 unique, well-formed manifest entries (5 Zenodo; 226 raw GitHub) totaling 1,457,578,388 bytes. Fresh source-only verify-only intentionally stopped on absent first source. No full public download or raw-source regeneration performed here. |
| Fresh alignment-based training overlap | NOT RUN | Biopython unavailable; frozen overlap labels replayed conditionally. |
| New wrapper complete raw-source end-to-end run | NOT RUN | scripts/reproduce.sh was syntax checked; component scripts tested on frozen inputs. Earlier M6.0 report records a successful cached-source core rebuild; not counted as a new independent run here. |

The primary interval data are not independent validation of predictors. No new protein measurements, molecular inference or clinical predictions were generated. Computational reproducibility does not itself establish scientific validity or human authorship/accountability.

## Scientific checkpoints
Abundance FoldX delta -0.049939; abundance RaSP -0.145667; original finite RaSP +0.245957; Figure3 FoldX +0.212418; Figure3 RaSP +0.230894. All five cohort counts match manuscript Table 1. Crossed original finite RaSP contrasts are +0.405162 and +0.416761 (fixed abundance or folding vector). The 7 retained pairs represent only 5 families. The two folding representations are overlapping; the DDHD2 FoldX exception, source provenance, nonrandom missingness and training-overlap caveats remain documented.

## Files and release scope

The candidate excluded raw input archives, variant tables, structures, sequences, model weights and private administrative files. The manuscript and cover letter are not redistributed. See the [rights assessment](../documentation/RIGHTS_AUDIT.md), [original release checklist](RELEASE_CHECKLIST.md) and [current inventory](../documentation/FILE_INVENTORY.tsv).

This report describes the earlier frozen replay. The [subsequent public-source check](../documentation/PUBLIC_SOURCE_CHECK.md) records which steps were later completed. Neither computational check establishes independent human replication.
