# Input datasets, versions and access

Use the exact original resources; do not substitute a newer quarterly release. The repository code license, when approved, does not relicense third-party data. The original source files and reconstructed full matrices are not part of this public-staging archive. Download them directly from their custodians under their applicable terms.

| Resource | Version/file | Source | Recorded lock |
|---|---|---|---|
| Broad DepMap | Public 24Q4, CRISPRGeneEffect.csv | https://doi.org/10.25452/figshare.plus.27993248.v1 ; https://ndownloader.figshare.com/files/51064667 | MD5 6edf7ade09b9b34199210b559d4745d3, 428678699 bytes |
| DepMap metadata | Model.csv | https://ndownloader.figshare.com/files/51065297 | same release; see v21 input manifest and original notebooks |
| Controls | AchillesCommonEssentialControls.csv | https://ndownloader.figshare.com/files/51063560 | same release |
| Controls | AchillesNonessentialControls.csv | https://ndownloader.figshare.com/files/51063566 | same release |
| Project DRIVE | v5 ATARiS, DRIVE_ATARiS_data.rds | https://doi.org/10.17632/y3ds55n88r.5 | verify recorded v21 input manifest |
| Achilles RNAi | DEMETER2 Data v6, D2_Achilles_gene_dep_scores.csv | https://doi.org/10.6084/m9.figshare.6025238.v6 ; https://ndownloader.figshare.com/files/11489669 | MD5 0a27af7890020e90809fb7b354c8cf94; SHA256 479466c7287b11207132ae41985ca97ddcd297dd3d94074aef7a41f6861430b5; 140008254 bytes |
| Sanger Project Score | essentiality_matrices.zip, EssentialityMatrices/01_corrected_logFCs.tsv | https://cog.sanger.ac.uk/cmp/download/essentiality_matrices.zip | ZIP SHA256 52bc7a58e39cbe8b973a82868057431f4b645c325d4994d20f11531a875c9d46; TSV SHA256 860a6052f6ee58e33b8d7efa32662600b43f631e9545b5804e0f6c35b2f71547 |
| GDSC2 | release 8.5, GDSC2_fitted_dose_response_27Oct23.xlsx, LN_IC50 | https://cog.sanger.ac.uk/cancerrxgene/GDSC_release8.5/GDSC2_fitted_dose_response_27Oct23.xlsx | SHA256 f950a7027be265f8a7a74220a27fd18cbd368485349bd8c2048e88bb1cd07560 |
| PRISM feasibility only | 19Q4 metadata, file IDs 20237718, 20237715 | https://depmap.org/repurposing/ | no response values used |

See DATA_RIGHTS.md for release-specific permissions and outstanding confirmations. No raw or derived data are included in the code-only staging package. For reconstruction, obtain the five files in the CCA workflow and place them in `cca/data`. Recover or regenerate the exact five v27/v31 lock CSVs, two primary JSONs, and input hash record as described in README. Recreate historical outputs using the original notebooks. The full private v0.8 archive is the retained reference; no public access is claimed for it.
