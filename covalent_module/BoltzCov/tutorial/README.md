# Tutorial

Step-by-step walkthrough of the BoltzCov pipeline using the **5MAJ** crystal structure (HsCPL / TgCPL cysteine protease).

---

## Contents

```
tutorial/
├── README.md                       # This file
├── boltz_cov_tutorial.ipynb        # Interactive notebook
└── example_input/
    ├── 5MAJ.pdb                    # Crystal structure (chain A)
    ├── 5MAJ_msa.csv                # Pre-computed MSA (ColabFold format)
    ├── test_ligs.csv               # Small ligand set: vault_id, SMILES
    └── compound_records.csv        # Maps vault_id → 5-char compound_id
```

---

## Setup

Before running the notebook, make sure you have both environments installed (see the [top-level README](../../README.md)):

```bash
conda activate ccd_pkl
```

Then open the notebook from the **project root** (e.g., `TRIAGED/`):

```bash
jupyter notebook covalent_module/BoltzCov/tutorial/boltz_cov_tutorial.ipynb
```

> **Important:** All paths inside the notebook assume the working directory is the project root (`TRIAGED/`). If you launch Jupyter from a different location, update the `sys.path.append` call and the file paths in the `argparse.Namespace` blocks accordingly.

---

## What the notebook covers

### Part 1 — Single ligand inference

Docks one ligand (compound `VM834`) covalently into residue 25 (Cys25) of 5MAJ using `single_inference.main()`.

Inputs:
- `example_input/5MAJ.pdb` — protein structure
- `example_input/5MAJ_msa.csv` — pre-computed MSA (skips the MSA server)
- SMILES string provided inline

Output written to: `BoltzCov/tutorial/example_output/5MAJ/`

### Part 2 — Virtual screening batch

Runs the full submission workflow for the ligands in `test_ligs.csv` using `submit_job.main()`, which generates one YAML and one SLURM job per compound.

Inputs:
- `example_input/5MAJ.pdb`
- `example_input/5MAJ_msa.csv`
- `example_input/test_ligs.csv` — columns: `vault_id, SMILES`
- `example_input/compound_records.csv` — columns: `compound_id, vault_id`

> The batch submission section requires access to a SLURM cluster. Set `SLURM_TEMPLATE` in your `.env` file (use `covalent_module/covalent_slurm.sh` as a template) or omit it to run locally.

---

## Environment variables (`.env`)

Create `TRIAGED/covalent_module/.env` with the following (adjust paths to your system):

```ini
# Required
BOLTZ_CACHE=/path/to/boltz/weights

# Optional — for batch / SLURM runs
SLURM_TEMPLATE=/path/to/covalent_slurm.sh
CCD_DB=/path/to/boltz/ccd_pkls/mols
COMPOUND_RECORD=/path/to/compound_records.csv
LIGAND_CSV=/path/to/ligands.csv

# Debugging
VERBOSE=True
DEBUG=False
```

---

## Input file formats

**`test_ligs.csv`** — ligand list for virtual screening:
```
vault_id,SMILES
7KH,[H]/N=C/c1nc(nc(n1)N(Cc2cn3ccccc3n2)C4CCCC4)N5CCOCC5
```

**`compound_records.csv`** — maps vault IDs to 5-character compound IDs (used for CCD pkl naming):
```
compound_id,vault_id
XXXXXX,7KH
```

**`5MAJ_msa.csv`** — ColabFold-format MSA. If omitted, Boltz-2 will query the MSA server automatically (requires internet access).
