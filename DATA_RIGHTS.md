# Data rights and publication boundaries

Audit date: 2026-12-11. Scope: the original research code and third-party data used for the Communications Biology manuscript v0.8.1. This is a conservative release decision, not a legal opinion or a determination that publication is prohibited.

## Author-approved licensing

The submitting author approved MIT for original software and CC BY 4.0 (https://creativecommons.org/licenses/by/4.0/) for original independent research documentation, in each case only to the extent the authors own or control the necessary rights. The existing MIT LICENSE covers original software and associated software documentation. Independent research protocols and documentation intended for CC BY release must be identified explicitly at the file or directory level after ownership and third-party content review. No blanket license is granted over upstream software, provider data, mixed-content files, manuscript publication rights or data-derived outputs. Retain all applicable upstream notices; confirm rights of other contributors or institutions where relevant.

## Provider review

| Resource | Release | Evidence / decision |
|---|---|---|
| Broad DepMap | Public 24Q4 | Exact deposit https://plus.figshare.com/articles/dataset/DepMap_24Q4_Public/27993248 explicitly displays CC BY 4.0 and confirms public distribution under the selected license. DOI https://doi.org/10.25452/figshare.plus.27993248.v1. Attribute Broad DepMap, cite the DOI, indicate transformations and retain notices. Check file-specific third-party exceptions. No raw files included. |
| Project DRIVE | v5 | Exact deposit https://data.mendeley.com/datasets/y3ds55n88r/5 explicitly lists CC BY 4.0. Attribute McDonald et al., cite https://doi.org/10.17632/y3ds55n88r.5, identify transformations and preserve notices if shared. No raw files included. |
| Achilles RNAi | DEMETER2 Data v6 | https://doi.org/10.6084/m9.figshare.6025238.v6 ; exact deposit, Figshare version API and DataCite DOI lookup could not be retrieved during this audit. The original paper and other literature document availability, not the exact release license. Ask depmap@broadinstitute.org to confirm the terms for D2_Achilles_gene_dep_scores.csv and derived outputs. No raw files included. |
| Sanger Project Score | corrected logFC archive | Current Sanger DepMap policy https://depmap.sanger.ac.uk/documentation/data-usage-policy/ expressly lists CC BY-NC-ND 4.0 and attribution to Genome Research Limited. General Sanger terms https://www.sanger.ac.uk/terms-of-use/ (revised 12 October 2026) extend that default to Sanger-hosted datasets unless otherwise specified. Exact historical archive terms and scope for sharing specific derived outputs remain to be confirmed. |
| GDSC2 | release 8.5 | Historical https://www.cancerrxgene.org/legal was inaccessible during review. Current Sanger general terms and DepMap policy support a conservative hold on adapted datasets until release-specific terms are clarified. Ask Sanger whether the exact 27Oct23 fitted-dose-response workbook has different terms and whether specific derived outputs may be shared. |
| PRISM | 19Q4 metadata | https://depmap.org/repurposing/ ; metadata only for feasibility; no PRISM drug-response matrix was used. Exact metadata license not confirmed. No provider metadata redistributed pending review. |

CC BY-NC-ND is not a blanket prohibition on publishing original statistical findings. The applicability of copyright and database rights depends on the output; see https://creativecommons.org/faq/ (data and databases). Do not interpret scholarly precedent, public download availability or the license of a related article/software package as a license to redistribute the exact dataset.

## Current decision

- Stage original software and acquisition instructions only. Preserve all provider citations and recorded input checksums.
- The existing staging README describes a code-only tree. No raw input matrices, reconstructed NPZ matrices, row-level assay values, model-level scores, feature/model locks, numeric figure data, figures or prior result files are intended for inclusion in this stage. This review inspected README, LICENSE, DATA_SOURCES and SOURCE_DATA_INDEX; it did not independently verify every file or the Git history.
- Preserve the full v0.8 archive in its existing private project location. Historical notebooks with embedded outcome-derived source gene ordering are withheld pending review.
- Review original aggregate correlations, R-squared summaries, rank curves, permutation distributions and other independently calculated figure outputs separately from record-level values and substantial database extracts. Keep ambiguous files private until clearance.
- Ask depmap@sanger.ac.uk to confirm whether scholarly redistribution of derived figure-level numerical outputs, cell-line identifiers, feature-selection locks and held-out canonical scores is permitted for the exact Project Score/GDSC2 releases, including deposition under a suitable license in GitHub/Zenodo and journal source-data supplements. Do not send raw matrices. Ask Broad to confirm the exact Achilles license.
- Communications Biology requires an accurate data-availability and code-availability statement: https://www.nature.com/commsbio/submit/policy . Disclose provider restrictions and access steps to editors, and make permitted materials available for review. The publisher determines whether arrangements satisfy its policy.

## Before public release

Record provider responses and exact licenses; review any derived files for rights and identifiers; confirm code ownership and documentation/data licensing separately; verify clean Git history; build and checksum the approved release; publish and archive the release with a real DOI. Until then keep this repository private. No DOI has been minted. No provider permission is claimed by this record.

Status: author licensing approval recorded; release-specific desk review performed; outstanding provider confirmations and file-level release audit remain open.
