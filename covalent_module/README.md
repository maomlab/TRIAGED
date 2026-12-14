# covalent_module

A pipeline for covalent (and non-covalent) docking of small-molecule ligands to protein targets using [Boltz-2](https://github.com/jwohlwend/boltz), with downstream structural analysis and ML-based SAR modeling.

Developed in the [MaomLab](https://github.com/maomlab) for TgCPL / HsCPL docking campaigns.

---

## Overview

```
covalent_module/
├── 0_main.py           # Full docking pipeline (input → SLURM → predictions)
├── 1_organize.py       # Reorganize completed Boltz-2 predictions
├── 2_analysis.py       # Downstream analysis: metrics, plots, PLIP fingerprints
└── BoltzCov/           # Core Python package (preprocessing, docking, analysis)
    ├── preprocessing/  # YAML setup, FASTA generation, CCD utilities
    ├── run_boltz/      # SLURM job submission and weight management
    ├── update_ligands/ # CDD Vault integration and prediction tracking
    ├── featurization/  # IFP generation and R-group decomposition
    ├── model_analysis/ # ML models, SHAP, SAR, ablation studies
    ├── analysis/       # RMSD, PLIP, confidence score parsing
    └── tutorial/       # Worked example with 5MAJ
```

---

## Environments

Two conda environments are required:

| Environment | Used for |
|-------------|----------|
| `ccd_pkl`   | All preprocessing, YAML setup, job submission, analysis |
| `boltz2`    | GPU inference (Boltz-2 itself) |

### Setup

```bash
# Boltz-2 inference environment
conda create --name boltz2 python=3.12
pip install boltz[cuda] -U
module load cuda cudnn

# Preprocessing / analysis environment
conda create --name ccd_pkl python=3.12
cd covalent_module/
conda env create -f ccd_pkl.yml
```

---

## Quick Start

All scripts are run from the **project root** (e.g., `TRIAGED/`) with the `ccd_pkl` environment active.

### 1. Configure your run

Create a JSON config file (see format below). Most paths and settings live here rather than on the command line.

```json
{
    "PROTEIN_NAME":   "5MAJ",
    "PDB":            "path/to/protein.pdb",
    "RES_IDX":        25,
    "LIG_CHAIN":      "A",
    "MSA_PATH":       "path/to/5MAJ_msa.csv",
    "RECORD_PATH":    "path/to/records/",
    "RUN_CACHE":      "path/to/tmp_cache/",
    "BOLTZ_CACHE":    "path/to/boltz_weights/",
    "OUTPUT":         "path/to/output/",
    "COVALENT":       true,
    "VERBOSE":        true,

    "LIGAND_CSV":     "path/to/ligands.csv"
}
```

Ligand input — choose one mode:
- **Local CSV** (`LIGAND_CSV`): CSV with columns `substance_id, smiles`
- **Single SMILES** (`SMILES_INPUT`): bare SMILES string (assigned ID `LIG_0001`)
- **CDD Vault** (`CDD_API_KEY` + `VAULT_ID` + `READOUT_QUERY` + `MOL_QUERY`): pulls ligands from CDD automatically

### 2. Run docking

```bash
conda activate ccd_pkl
python -m covalent_module.0_main --json_file config.json
```

This script will:
1. Pull / verify Boltz-2 model weights
2. Fetch or load ligands
3. Generate CCD pkl files for each ligand
4. Write per-ligand Boltz-2 YAML input files
5. Submit SLURM jobs (or run locally if no SLURM template is set)

### 3. Reorganize predictions

Once SLURM jobs finish:

```bash
python -m covalent_module.1_organize --json_file config.json
```

This collects `.cif` structure files and confidence CSVs, logs any failed predictions, and copies files into a clean output directory.

### 4. Analyze predictions

```bash
python -m covalent_module.2_analysis --json_file config.json
```

Generates:
- Confidence score distributions and rank plots
- Affinity correlation scatter plots (if experimental data is available)
- PLIP interaction fingerprints
- Per-compound metric CSVs

---

## BoltzCov Package

The `BoltzCov/` subdirectory is a Python package containing all reusable modules. See [`BoltzCov/README.md`](BoltzCov/README.md) for details on each submodule and the low-level API.

A self-contained tutorial using the crystal structure **5MAJ** lives in [`BoltzCov/tutorial/`](BoltzCov/tutorial/).

---

## Output Structure

After a complete run the output directory will contain:

```
OUTPUT/
├── records/
│   ├── predictions.csv      # Confidence scores per compound
│   └── errored.csv          # Compounds with missing predictions
├── main_preds/              # .cif structure files (one per compound)
└── results/                 # Plots and analysis outputs
```

---

## Citation / Dependencies

- **Boltz-2**: [github.com/jwohlwend/boltz](https://github.com/jwohlwend/boltz)
- **PLIP**: [github.com/pharmai/plip](https://github.com/pharmai/plip)
- **RDKit**: [rdkit.org](https://www.rdkit.org)
