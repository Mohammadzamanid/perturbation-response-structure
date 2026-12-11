# Shared structure across genetic and pharmacological measures of cancer-cell vulnerability

Private staging repository for the Communications Biology manuscript (v0.8). Not a public release, DOI or assertion of journal acceptance.

Original analysis software is licensed under MIT, as approved by the author. Third-party inputs and outputs derived from those inputs are not relicensed. See [DATA_RIGHTS.md](DATA_RIGHTS.md).

## Reproduction status

The archived v0.8 package reproduced all five main and six supplementary figure sets and independently reran the CCA analysis. This code-only staging tree does not contain that archive's original numerical outputs, feature/model locks, assay matrices or cached CCA inputs. Those files remain in the private project archive pending release review. Running the code requires acquiring the pinned inputs and restoring/rebuilding the locks and result tables as specified below. No new scientific run or public DOI is claimed by this commit.

- `historical/notebooks/`: original output-cleared v21–v33 analysis notebooks, with their original Colab paths. v27.0.2 and v31 are the frozen primary validations; v28/v32 are retrospective diagnostics, v29/v33 are feasibility-only routes. Earlier Feng/v16/v17/v18 notebooks remain in the private full archive pending review of embedded source-derived panels.
- `cca/`: original CCA analysis, nested prediction, rank-order checks and matrix reconstruction code. The CCA analysis is retrospective and not a new independent biological validation.
- `checks/`: integrity and numerical verification scripts.
- `make_figures.py`: generates the manuscript's figure sets using archived/recomputed tables indexed in `SOURCE_DATA_INDEX.csv`.

## Running after access to inputs

Use Python 3.12 and `pip install -r cca/requirements.txt`. Obtain the exact releases in [DATA_SOURCES.md](DATA_SOURCES.md). Historical Colab notebooks can recreate the model, gene and drug locks in their original result directories. For CCA, place the five required provider files in `cca/data/`, the v27 and v31 lock CSVs in `cca/locks/`, the two frozen primary JSONs in `cca/original_results/`, and the input hash JSON in `cca/results/`. These are not currently bundled. See the reconstruction notes in `DATA_SOURCES.md`. Run `python checks/check_raw.py` first, then `cd cca && python prepare_data.py && python run_cca.py && python check_rank_order.py && python make_figure.py`. To regenerate the original main and supplementary plots, restore the required derived tables from the private archive or reproduce them with the historical notebooks, then execute `python checks/verify_outputs.py` and `python make_figures.py` from the root. Do not infer the archive contains any missing files from the existence of these scripts.

The full v0.8 private archive contains the additional earlier notebooks, frozen protocols, locks, derived outputs, and original reproducibility audit. The exact publication package will be defined after data-rights review. The repository must remain private until the publication checklist is cleared.
