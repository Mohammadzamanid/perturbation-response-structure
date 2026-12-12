# Input datasets, versions and access

Use the exact original resources; do not substitute a newer quarterly release. The repository code license, does not relicense third-party data. The original source files and reconstructed full matrices are not part of this release candidate. Download them directly from their custodians under their applicable terms.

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


## Rights and acquisition
Original inputs are obtained independently from the cited custodians. Project DRIVE v5 lists CC BY 4.0; attribute E. Robert McDonald, Antoine de Weck, Michael R Schlabach, Eric Billy, Konstantinos J Mavrakis and Gregory R Hoffman, DOI above. Attribute DepMap Public 24Q4 to Broad DepMap and cite its release DOI. The earlier review recorded CC BY 4.0 for that release; the exact deposit could not be reopened on 12 December 2026. Recheck release/file-specific conditions before distributing paired derived scores. DEMETER2 v6 exact licensing remains unverified. Sanger data use policy: https://depmap.sanger.ac.uk/documentation/data-usage-policy/ . Research use is permitted, but unrestricted redistribution is not established. This package excludes underlying matrices, model/feature locks and individual held-out CCA scores. No permission reply is claimed.

For CCA reconstruction, regenerate the historical locks and complete frozen result JSONs using historical notebooks v21–v32 under their original paths; place the required locks and original_results files into cca/. The reduced figure JSONs here are not a substitute for complete frozen results. The exact ICLAC audit is a separately retained private input. Contact the corresponding authors to discuss access under provider terms.
