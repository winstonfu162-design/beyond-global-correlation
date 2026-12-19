# Public-source check · 19 December 2026

The fresh computational check started from the analysis files at 7d72d3684899d164738b09c37903ff1e56262c4d. It did not use the historical private S1–S3 archives. All 231 source files (1,457,578,388 bytes) matched the pinned byte counts and SHA-256 digests. The five Zenodo objects also matched publisher metadata for size and MD5 identifier. The original check used the 40-file bundle at that revision. For the current presentation, follow the [installation steps](REPRODUCTION.md) and run `bash scripts/reproduce.sh` in a clean checkout. Allow additional space for intermediate tables. No model inference is performed.

## Numerical comparisons

The four 1,200 dpi TIFFs matched byte for byte. All six exported tables and 86 primary bootstrap rows matched reference values. The fresh run matched all ten expected CSV summaries and all 45 primary counts and statistics using absolute tolerance 1e-10. The alternative matched analysis reconstructed 18,370 joined keys and 108 metric rows. Maximum absolute paired difference error was 2.78e-16. All 16 candidate mappings were recovered. The Grantham lookup agrees with AAindex2 GRAR740104 (https://www.genome.jp/entry/aaindex:GRAR740104). This checks values, not the historical origin of the CSV.

Local alignments were recomputed for 686 constructs against 45 training chains with the original scoring and first-maximum tie rule. Eight abundance and eleven external constructs met the identity and query coverage thresholds. Five external IDs appeared in the cavity list, none in downstream IDs. The four overlap sensitivity rows matched the archived aggregate. Per-query historical alignments were not in the public archive. Screening is heuristic and cannot establish training independence or recover deployed model weights.

## File history

At the time of the check, the Supporting Information PDF supersedes the earlier repository copy (SHA-256 7d9d01c13f65f8f00e42b5ba822b534973e0a1bc6de2dec3de5256555f502d79). It updates source navigation and table explanations. S5 is unchanged. The manifest now hashes the published historical report as it stands. The source ledger has no changed inputs. This is a computational consistency check, with no new experimental validation or independent human replication.

## Presentation revision

Version 1.0.0 expands score-source labels in Tables S1–S2 and Figures 3–4 and clarifies the source of the Rmd workflow in the supporting methods. The earlier byte comparisons refer to the earlier revision. Internal analysis keys remain unchanged. Subsequent audit and editorial checks do not constitute independent human validation.
