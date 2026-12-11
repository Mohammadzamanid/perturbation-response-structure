# Data rights and publication boundaries

Audit date: 2026-12-11. Scope: the original research code and third-party data used for the manuscript. This is a conservative release decision, not a legal opinion or a determination that publication is prohibited.

## Software
The MIT license applies only to original software the author has the right to license, and accompanying software documentation. It does not grant rights over upstream software packages, data, third-party materials, or data-derived outputs. Retain all applicable upstream notices. No blanket CC BY grant is made for independent research protocols or derived data at this stage.

## Provider review
| Resource | Release | Evidence / decision |
|---|---|---|
| Project DRIVE | v5 | https://data.mendeley.com/datasets/y3ds55n88r/5 explicitly lists CC BY 4.0. Attribute contributors and DOI, identify transformations and preserve notices if shared. |
| Broad DepMap | 24Q4 | https://doi.org/10.25452/figshare.plus.27993248.v1 ; Broad historically reports CC BY 4.0 for its own data (https://forum.depmap.org/t/finding-data-licenses/1243). The exact Figshare record/license could not be opened during this audit; do not extend general terms to individual contributed files. No raw files included. |
| Achilles RNAi | DEMETER2 Data v6 | https://doi.org/10.6084/m9.figshare.6025238.v6 ; exact deposit license could not be retrieved; no raw files included. |
| Sanger Project Score | corrected logFC archive | https://www.sanger.ac.uk/tool/project-score-database/ and https://depmap.sanger.ac.uk/documentation/data-usage-policy/ provide research/education use on non-transferable terms; do not assume public redistribution of original matrices or substantial derived extracts. |
| GDSC2 | release 8.5 | https://www.cancerrxgene.org/legal and https://depmap.sanger.ac.uk/documentation/data-usage-policy/ ; public redistribution rights for this exact release and its detailed derivatives not established. |
| PRISM | 19Q4 metadata | https://depmap.org/repurposing/ ; metadata only for feasibility; no PRISM drug-response matrix was used. Exact metadata license not confirmed. |

## Current decision
- Stage original software and acquisition instructions only.
- No raw input matrices, reconstructed NPZ matrices, row-level assay values, model-level scores, feature/model locks, numeric figure data, figures or prior result files are included in this stage. No restricted data are to be committed to Git history.
- Preserve the full v0.8 archive in its existing private project location. Historical notebooks with embedded outcome-derived source gene ordering are withheld pending review.
- Ask depmap@sanger.ac.uk to confirm whether noncommercial scholarly redistribution of derived, figure-level numerical outputs, cell-line identifiers, feature-selection locks and held-out canonical scores is permitted for the exact Project Score/GDSC2 releases. Do not send raw matrices. Confirm the Broad and Achilles release-specific licenses; identify any provider-specific conditions separately. If needed, use provider access links, reproduction code and an approved subset of figure data rather than redistribution of the full inputs.
- Communications Biology requires an accurate data-availability and code-availability statement: https://www.nature.com/commsbio/submit/policy . Disclose provider restrictions and access steps to editors, and make permitted materials available for review. The publisher determines whether arrangements satisfy its policy.

## Before public release
Record provider responses and exact licenses; review any derived files for rights and identifiers; confirm code ownership and documentation/data licensing separately; verify clean Git history; build and checksum the approved release; publish and archive the release with a real DOI. Until then keep this repository private. No DOI has been minted.
