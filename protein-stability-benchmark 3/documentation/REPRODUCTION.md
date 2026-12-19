# Reproducing the benchmark

Start at the repository root in a fresh checkout.

```bash
cd "protein-stability-benchmark 3"
python3 scripts/check_release_manifest.py
```

Run all subsequent commands from this project directory unless a step explicitly changes directory. The [source manifest](../reconstruction/upstream/source_manifest.tsv) pins inputs. Consult [source terms](../reconstruction/SOURCE_ATTRIBUTION.md) before downloading. The [public-source check](PUBLIC_SOURCE_CHECK.md) records the completed run and its limitations.

## Software and installation

Use Python 3.12.16, a C++ compiler callable as `g++`, Liberation Sans fonts, and at least 8 GB free disk (the pinned raw sources alone occupy 1,457,578,388 bytes). On a Mac or Linux terminal, from the project directory containing requirements.txt:

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python reconstruction/upstream/check_bundle.py
```

Pinned analysis requirements: NumPy 2.3.5, pandas 2.2.3, SciPy 1.17.0, Biopython 1.89, Matplotlib 3.10.8. Pillow 13.0.0 is the observed figure dependency in the completed replay. The original requirement file is unchanged. System fonts, compiler and transitive packages can affect rendering; numerical tolerance is absolute 1e-10 unless the preserved scripts use a stricter check.

## Reproduction from public sources

Consult the source license ledger first. Follow the source terms and keep downloaded data local. Run in a new extraction. With the environment activated:

```bash
bash scripts/reproduce.sh
```

This copies the source-only package to ignored `.work/reconstruction`, validates the 40 versioned bundle hashes, obtains the pinned sources (every byte verified), reconstructs the primary and matched cohorts, runs sensitivity and verification scripts, builds the figures, exports Tables S1–S5, independently checks the 86 primary bootstrap rows and compares output files to frozen references. A failed checksum or unavailable source is a hard stop. If a local source cache already exists, use:

```bash
bash scripts/reproduce.sh --cache /absolute/path/to/verified-raw-cache
```

If Biopython cannot be installed, the optional training-overlap stage may be skipped explicitly with `bash scripts/reproduce.sh --core-only`; this does not verify training overlap or its dependent final sensitivity. Core mode still verifies raw source hashes and requires the defined raw inputs. For manual acquisition or resume after a failed network step, start in the project directory and run:

```bash
cd .work/reconstruction
python upstream/rebuild.py --acquire-only
python upstream/rebuild.py --verify-only
python upstream/rebuild.py
python m6/build_figures.py
cd ../..
python scripts/check_primary_bootstrap.py --analysis-root .work/reconstruction
python scripts/export_tables.py --analysis-root .work/reconstruction --out .work/tables
python scripts/verify_outputs.py
```

The cache flag may be added to acquisition or rebuild; do not use `--acquire-only` or `--verify-only` with the complete wrapper. If restarting the wrapper, move the old .work directory aside rather than destroying its contents. Do not commit .work or resulting raw/variant-level files.

## Workflow and scientific settings

| Task | Frozen entry point |
|---|---|
| Domainome primary cohort and 5,000-draw intervals | comparative_position/analyze.py; scientific_correction/duplicates.py |
| Dutton, original finite folding, Figure 3 cohorts | external_validation/analyze.py, verify_raw.py, foldx_figure3.py; scientific_correction/missing.py |
| Covariance decomposition and within-position ranks | scientific_correction/common.py; m4/replay.py |
| Exact/unique containment and crossed-input analysis | scientific_correction/matched.py; director_C1/verify_independent.py |
| Matched uncertainty | scientific_correction/sensitivity.py; director_C1/bootstrap_independent.py |
| Duplicate/missingness, saturation, WT/range and overlap sensitivity | duplicates.py, missing.py, sensitivity.py, provenance.py, final_sensitivity.py under scientific_correction/ |
| Figure/Table 1 rendering | m6/build_figures.py |
| Supporting Tables S1–S5 | scripts/export_tables.py (presentation-only, new); compare using scripts/verify_outputs.py |

The rebuild wrapper runs the original scripts in dependency order. The primary eligibility rule is ≥10 substitutions per site, ≥30 eligible sites per construct and ≥50% coverage; matched pairs require ≥10 shared informative sites, with at least 10 substitutions per site. The exact/unique containment rule, loss-oriented signs, equal-site/equal-construct weighting, finite-value and duplicate treatment, paired Spearman estimands, family/edit clustering and random seeds are preserved. Primary bootstrap: 5,000 draws, seeds 20261216 and 20261217; matched exhaustive family bootstrap 5^5 or 4^4 ordered draws; alternative edit-cluster comparison 50,000 draws, seed 98123. No censored measurement is imputed. See the submitted-format supporting methods for full settings and limitations.

## Expected outputs

Five primary cohort/predictor comparisons (45 scalar fields); 16 candidate pairs, 18,370 aligned rows across the three overlapping representations; 108 matched metric rows; 24 common-site sensitivity rows; 16 bootstrap rows; 36 leave-family-out rows; four TIFF figures; Table 1 and Supporting Tables S1–S5. Three folding representations overlap and must not be counted as independent experiments.

| Cohort | Predictor | Constructs | Sites | Substitutions | Paired delta |
|---|---|---:|---:|---:|---:|
| Abundance | FoldX | 422 | 24,760 | 458,453 | -0.049939 |
| Abundance | RaSP | 422 | 24,760 | 458,453 | -0.145667 |
| Original finite folding | RaSP | 148 | 8,022 | 145,775 | +0.245957 |
| Figure 3 folding | FoldX | 101 | 5,563 | 102,040 | +0.212418 |
| Figure 3 folding | RaSP | 101 | 5,563 | 102,040 | +0.230894 |

Primary matched original-folding contrast: seven pairs / five families, 342 positions and 6,053 retained substitutions. RaSP contrasts were +0.405162 with abundance-source scores and +0.416761 with folding-source scores. DDHD2 FoldX contradiction, nonrandom missingness, few matched families, imperfect construct matching and uncertain predictor training independence remain limitations.


Original deposits: [Domainome](https://doi.org/10.5281/zenodo.14356805), [Tsuboyama](https://doi.org/10.5281/zenodo.7992926), [Elwes](https://doi.org/10.5281/zenodo.19099618), [Dutton benchmark](https://github.com/PeptoneLtd/proteinmpnn_ddg/tree/98302b5e7d6b2962aa03336cf950196c33f2c3a1). Exact source paths, versions, recorded licenses and hashes are in the manifest. Deposited quantities are not newly inferred. Source downloads are not included; source metadata, derived summaries and graphics are outside the software license.
