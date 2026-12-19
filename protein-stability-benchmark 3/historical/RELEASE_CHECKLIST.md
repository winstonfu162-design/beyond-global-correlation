# GitHub and optional Zenodo release guide

**Suggested repository:** protein-stability-benchmark  
**Description:** Reproducible covariance decomposition and matched-substitution benchmarking of deposited protein stability predictors across abundance and folding-energy datasets.  
**Current draft:** v1.0.0-rc.3, M6.0. Proposed final release: v1.0.0.
**Public repository.** The MIT license covers original software only. The following checklist concerns future releases.

## Before any upload
- Confirm author rights and publisher/account eligibility (including guardian support where required) and the scope of all data/metadata rights. Zenodo terms do not resolve minor eligibility on their face; obtain confirmation rather than bypassing terms.
- Before release, verify the final submission documents against the research record. Computational checks do not establish independent human validation.
- Review the versioned source manifest; rerun source acquisition/full mode in an eligible, network-enabled environment or disclose the untested portions accurately.
- Retain the MIT license for original code, review separate data and documentation rights, and correct CITATION.cff version to 1.0.0 only once this is the final manuscript-corresponding commit.
- Do not upload private frozen data or a working directory. Read REVIEWER data-access route requirements and obtain author authorization for any external action.

## GitHub (after authorization)
1. Extract the ZIP. Review its files, including documentation/FILE_INVENTORY.tsv. Verify `python scripts/check_release_manifest.py` before editing. Make approved metadata/rights changes and regenerate inventory and manifest. Inspect the files before sharing.
2. Use the existing private protein-stability-benchmark repository if authorized; if a new repository is necessary, choose New repository, use the description above, select **Private** for initial staging, and do not initialize a README, license or .gitignore; those are already supplied or pending.
3. For a new empty repository only, in a terminal at the extracted repository root, initialize locally as below. For an existing repository with commits, clone it first and review the file differences before committing revised files; do not overwrite history or force-push:
   ```bash
   git init -b main
   git add .
   git status --short
   git diff --cached --stat
   git diff --cached --name-only
   git commit -m "Stage M6.0 manuscript reproducibility materials"
   ```
   Before commit ensure no .work, raw inputs, private data, tokens, credentials or unrelated files are staged. Authenticate through GitHub's supported workflow, never paste credentials into files. Only after the approved private repository exists and upload is explicitly authorized:
   ```bash
   git remote add origin https://github.com/<YOUR-APPROVED-USERNAME>/protein-stability-benchmark.git
   git push -u origin main
   ```
   Replace the placeholder with actual account URL. From the web interface, Add file > Upload files is an alternative, but check that directory hierarchy and dotfiles are retained; the ZIP itself is not a substitute for the individual files.
4. Confirm remote file listing and final commit hash; review private sharing for authorized reviewers only and ensure journal-approved access. Do not change visibility until publication permission and privacy review are explicit.
5. For final release after the gates are cleared, use Releases > Draft a new release > Choose a tag > create v1.0.0 > choose the verified commit/branch. Name it "M6.0 manuscript reproducibility package". Mark draft until rights and metadata are confirmed. Include release notes identifying manuscript version, source manifest, supported workflows and known limits. Publish only after authorization. A private release is not automatically accessible to reviewers or public readers.

Official instructions:
- https://docs.github.com/en/repositories/creating-and-managing-repositories/creating-a-new-repository
- https://docs.github.com/en/repositories/working-with-files/managing-files/adding-a-file-to-a-repository
- https://docs.github.com/en/repositories/releasing-projects-on-github/managing-releases-in-a-repository

## Zenodo optional archival (after eligibility and approval)
1. Confirm Zenodo terms and approved account arrangements with parent/guardian as necessary. A GitHub release alone does not create a Zenodo DOI.
2. Link the approved GitHub account to Zenodo and visit the GitHub integration page. Sync repositories and enable only the explicitly approved repository. Check access scope carefully; enabling may automatically ingest subsequent releases.
3. Create the authorized GitHub release v1.0.0 after enabling the integration, or independently deposit the approved archive on Zenodo if eligible. Verify the exact files, authorship, title, version, rights and license before any release is public.
4. Verify that the resulting Zenodo record is actually accessible and has a version DOI. Use the specific version DOI in the manuscript rather than inventing or guessing it. Add repository URL and DOI to CITATION.cff and manuscript data availability only once assigned. Do not falsely claim the DOI or publication date prior to completion.
Official guide: https://help.zenodo.org/docs/vcs/enable-repository/ ; terms: https://about.zenodo.org/terms/.

## Candidate data-availability statement — use only after actual arrangements
The underlying experimental measurements and deposited predictor scores are available from the versioned Human Domainome (https://doi.org/10.5281/zenodo.14356805), Tsuboyama (https://doi.org/10.5281/zenodo.7992926), and Elwes (https://doi.org/10.5281/zenodo.19099618) deposits and the pinned Dutton benchmark repository (https://github.com/PeptoneLtd/proteinmpnn_ddg/tree/98302b5e7d6b2962aa03336cf950196c33f2c3a1). Analysis and source-reconstruction code, source identifiers and checksums, aggregate reference outputs and supporting tables are available at [APPROVED_GITHUB_REPOSITORY_URL] (release [APPROVED_RELEASE_TAG]; archived version DOI [ACTUAL_ZENODO_DOI_IF_ASSIGNED]). Third-party predictor-bearing datasets for which redistribution permissions have not been established are not redistributed; the documented workflow reconstructs analysis inputs from the original public sources. No new experimental measurements or predictor inference were generated.

Remove unused DOI clause if not assigned and replace placeholders only when the stated access is real. The repository is public. Use the actual repository URL and distinguish the working copy from an archived release.
