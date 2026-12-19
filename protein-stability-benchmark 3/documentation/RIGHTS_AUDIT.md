# Data redistribution and licensing audit — approval required

## Current software license

The repository is now public. The author approved MIT for original software only. The assessment below records the earlier private staging review. Its pending software license decision is superseded. Third-party source restrictions remain separate.

## Historical decision
Use the exact M6.0 source-retrieval candidate, not the mixed private archives. The repository is a **private proposed release**. This screening is not a blanket legal determination or a grant of rights.

| Material | Evidence | Decision |
|---|---|---|
| Domainome record 14356805 | Archived Zenodo metadata explicitly lists CC BY 4.0; exact record DOI identifies release (historical ledger labels v5, metadata version field null). | Retrieve via pinned source; do not redistribute original tables containing predictor values pending scope/third-party rights review. |
| Tsuboyama record 7992926 (v2_230420) | Archived metadata CC BY 4.0. | Retrieve via pinned checksum; do not redistribute mixed tables. |
| Elwes record 19099618 (v1) | Archived metadata CC BY 4.0. | Retrieve via pinned checksum; do not redistribute mixed score tables. |
| Dutton benchmark at 98302b5e7d6b2962aa03336cf950196c33f2c3a1 | Prior source ledger reports MIT code license; exact pinned LICENSE not retrieved. | Fetch files from their original locations, avoid redistributing predictor/coordinate data. |
| RaSP at 72ebd012e1f99f24d0cb3a2c4fed1ce23d6f70a4 | Prior ledger reports Apache-2.0 code/model license; actual pinned license body unverified. | Retain only public Git tree metadata needed for deterministic path selection and obtain original files; no source weights or structural payloads distributed. |
| Grantham distance lookup | Factual matrix associated with Grantham 1974; exact CSV provenance unverified. | Keep candidate matrices for scientific traceability and cite original; author to confirm matrix rights/source attribution before release. |
| Original analytical code + packaging helpers | 40-member original archive verified; additional wrappers separately identified. | Retain pending author confirmation of rights and chosen software license. No new license granted. |
| Aggregate outputs, candidate-level IDs/counts, four TIFFs, supporting PDFs | Derived descriptive outputs and original publication-intended presentation; no raw variant measurements. | Keep in private candidate; approve their dissemination separately including any third-party/database rights. |
| S1_Data.zip, S2_Data.zip, S3_Data.zip, Upstream_reconstruction_v1.zip | Match private archive ledger; include raw-derived individual records, predictor-bearing values, source sequences, and/or mixed metadata. | EXCLUDED. No public or reviewer redistribution clearance inferred. |
| Older Reconstruction_code_and_aggregate_candidates.zip | Historical staging, not standalone. | EXCLUDED. |
| Internal author contributions, correspondence, audit records, original manuscript, cover letter | Private editorial and author materials. | EXCLUDED. Only intended citation identity (name and ORCID) retained. |

Archived source attribution ledger is preserved at reconstruction/SOURCE_ATTRIBUTION.md. Original deposit metadata was inspected from the private upstream ZIP, all three state CC BY 4.0. Attempted current source page and pinned Git license retrieval through web search; those pages could not be retrieved. Do not claim their current license bodies were verified. See license terms https://creativecommons.org/licenses/by/4.0/ and Zenodo terms https://about.zenodo.org/terms/. Preserve attribution, source identifiers, and transformation descriptions. License scope over third-party predictor columns remains unresolved even when deposit metadata says CC BY.

## Security and privacy
The final candidate contains no variant-level gzipped datasets, original source ZIPs, PDB coordinates, model weights, raw sequences, email addresses, residential addresses, reviewer details or original manuscript/cover letter. Source manifest contains 231 distinct relative paths, all SHA-256 values well formed, with HTTPS source domains zenodo.org and raw.githubusercontent.com and no URL credentials or query tokens. The preserved RaSP JSON is a public repository tree index, not the training dataset. Static scans for common private-key/access-token patterns are useful but not a proof of absence of all sensitive content. .gitignore and ignored working directory protect against accidentally committing downloaded input; always inspect staged files before upload.

## Release gates
1. Explicit author permission and publisher/repository eligibility/guardian requirements verified.
2. Confirm rights to original code and documentation, decide license and retain third-party notices.
3. Verify precise Grantham provenance and source license scope as needed; exclude anything not cleared.
4. Agree to journal-approved reviewer access arrangements, accurate disclosures and data availability wording.
5. Verify the exact approved commit, file inventory, hash manifest and absence of raw data before any release.
6. Only then create an actual release or DOI. Repository ownership, reuse rights and copyright protection are not inferred.
