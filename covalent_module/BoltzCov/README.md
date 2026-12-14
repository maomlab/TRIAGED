# BoltzCov

Core Python package for covalent docking with Boltz-2. Provides preprocessing utilities, job management, and structural/ML analysis tools.

All scripts are intended to be imported by the top-level pipeline scripts (`0_main.py`, `1_organize.py`, `2_analysis.py`) or used interactively via the tutorial notebook. **Do not run these modules directly as entry points.**

---

## Submodules

### `preprocessing/`
Converts raw protein/ligand inputs into the YAML format Boltz-2 requires.

| File | Purpose |
|------|---------|
| `setup_cov_yamls.py`    | Builds YAML input files for **covalent** ligands |
| `setup_noncov_yamls.py` | Builds YAML input files for **non-covalent** ligands |
| `make_csv_for_yaml.py`  | Prepares intermediate CSV consumed by YAML setup scripts |
| `ccd_utils.py`          | Creates CCD pkl files from SMILES; handles leaving-group removal |
| `covalent_utils.py`     | Detects warhead type and covalent attachment atom |
| `fasta_utils.py`        | Extracts FASTA sequences from PDB files |
| `pdb_to_fasta.py`       | CLI wrapper for `fasta_utils` |

### `run_boltz/`
Manages Boltz-2 model weights and SLURM job submission.

| File | Purpose |
|------|---------|
| `pull_boltz2_weights.py` | Downloads / verifies Boltz-2 model weights |
| `submit_job.py`          | Generates per-ligand SLURM scripts and submits them |

### `update_ligands/`
Keeps the local prediction records in sync with CDD Vault and reorganizes Boltz-2 output.

| File | Purpose |
|------|---------|
| `pull_cdd_ligs.py`       | Fetches ligands and experimental readouts from CDD Vault |
| `update_predictions.py`  | Parses Boltz-2 output, reorganizes CIF/YAML files, updates `predictions.csv` |

### `featurization/`
Generates structural and chemical features from docking predictions.

| File | Purpose |
|------|---------|
| `0_featurization.py`  | Orchestrates IFP generation and R-group decomposition |
| `get_files.py`        | Collects `.cif` / `.pdb` prediction files |
| `get_preds.py`        | Loads predictions CSV |
| `ifp_processing.py`   | Post-processes PLIP interaction fingerprints |
| `r_decomp.py`         | R-group decomposition and fragment-level property calculation |
| `r_group.ipynb`       | Interactive R-group visualization |

### `model_analysis/`
Trains and evaluates ML models that predict activity from structural features.

| File | Purpose |
|------|---------|
| `0_ablation.py`    | Feature ablation study across model types |
| `1_models.py`      | Full model training, cross-validation, and export |
| `metrics.py`       | Classification and regression metric helpers |
| `plotting.py`      | Shared plotting utilities for model outputs |
| `SAR.py`           | Structure–activity relationship analysis and visualization |
| `shap_analysis.py` | SHAP feature importance for trained models |

### `analysis/`
Structural and confidence-score analysis of Boltz-2 predictions.

| File | Purpose |
|------|---------|
| `analyze_boltz_preds.py` | Parses confidence scores, ranks compounds, generates plots |
| `analysis_utils.py`      | Metric calculation, affinity scatter plots, curve fitting |
| `rmsd.py`                | RMSD calculation between predicted and reference structures |
| `run_plip.py`            | Runs PLIP and collects per-residue interaction fingerprints |

---

## Tutorial

A worked example using the **5MAJ** crystal structure is in [`tutorial/`](tutorial/). It walks through both a single-ligand run and a small virtual-screening batch, and includes example input files so you can reproduce the run without any external data.

See [`tutorial/README.md`](tutorial/README.md) for setup and usage instructions.

---

## Environment

The `ccd_pkl` conda environment is required for all modules in this package. Install it from the project root:

```bash
conda env create -f covalent_module/ccd_pkl.yml
```

Boltz-2 inference itself requires the separate `boltz2` environment (GPU required). See the [top-level README](../README.md) for full setup instructions.
