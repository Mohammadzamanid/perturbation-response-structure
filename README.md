# Shared structure across genetic and pharmacological measures of cancer-cell vulnerability

**Version 0.8.6-rc2 — submission/reviewer staging; not yet a published or DOI-registered release.** Companion to manuscript v0.8.6 and Supplementary Information v0.8.5.

This archive contains original software, research protocols, exact data provenance and independent aggregate statistical outputs for the main and supplementary figures and the retrospective ICLAC-exclusion test. It excludes the original experimental response matrices, individual paired susceptibility scores (Figure 1a), individual canonical scores, full cell/gene/drug selection tables and private ICLAC audit. The original scientific results have not been altered. See DATA_SOURCES.md, DATA_RIGHTS.md and LICENSE_SCOPE.md.

## Verify and plot

1. Install the pinned packages in `cca/requirements.txt` in a clean Python environment (Python 3.12 used in the original CCA audit).
2. Run `python checks/verify_release.py` from this root before creating local data or plots.
3. Run `python make_figures.py`. Without the local Figure 1a score file, the script intentionally omits Figure 1 and generates the other ten original figure sets; no fabricated data are substituted. The rank curve in Figure 1b remains available in `source_data/v24_oracle_normalized_transport.csv`.
4. To reproduce Figure 1, rerun the historical v21 matched-gene notebook on the exact DepMap/DRIVE inputs and copy its `v21_same_models_matched_gene_states.csv` into `source_data/` locally. The plotting function uses only the `depmap_broad` and `drive_broad` columns. Do not commit this local file. `python make_figures.py` then plots all eleven figure sets. These plotting operations do not refit models.

## Scientific refitting and reviewer access

Obtain the exact provider inputs from DATA_SOURCES.md, check the hashes, and use historical notebooks in dependency order (v21 → v23 → v24 → v25; v27.0.2 → v28; v30 → v31 → v32). The CCA scripts need the original locks and full frozen JSONs, not the reduced plot-only summaries. Regenerate those files through the historical notebooks or request permitted supporting files from the corresponding authors. `checks/check_raw.py` checks the pinned assay inputs and `checks/verify_outputs.py` checks the full original archive, not the reduced plot package. The sensitivity script requires the original archive and exact exclusion audit, both retained separately. The sensitivity script preserves the historical Colab paths; set ICLAC_INPUT to the folder containing checksum-valid authorized local inputs. See REVIEWER_ACCESS.md for access details and limitations. Full raw-to-result execution of this reduced package was not independently repeated; the original CCA and ICLAC refits were performed separately.

## License and attribution

MIT for author-owned original software and associated software documentation; CC BY 4.0 for author-owned independent research documentation. See LICENSE_SCOPE.md and RELEASE_INVENTORY.tsv for the file-level scopes. Numerical outputs are identified separately; no blanket license is asserted over upstream data or derived source data. Provider replies are not a universal prerequisite for submission; actual access limitations must be disclosed to editors. Confirm ownership and applicable conditions before public deposition.
