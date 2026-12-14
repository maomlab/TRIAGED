# filter_pipeline_smiles.py
# Tests each compound through the actual pipeline preprocessing steps.
# Run on HPC: python filter_pipeline_smiles.py

import sys, os
sys.path.insert(0, "/home/ymanasa/turbo/ymanasa/opt/maom_boltz/covalent_module")

import pandas as pd
import tempfile
from BoltzCov.preprocessing import ccd_utils, covalent_utils

IN  = "/home/ymanasa/turbo/ymanasa/campaigns/tgcpl-martin-campaign/intermediate_data/ENAMINE/20261022_clustering/cluster_pick/picked_ligands_screened.csv"   # ← update
OUT_PASS = "/home/ymanasa/turbo/ymanasa/campaigns/tgcpl-martin-campaign/intermediate_data/ENAMINE/20261022_clustering/cluster_pick/picked_ligands_screened1.csv"
OUT_FAIL = "/home/ymanasa/turbo/ymanasa/campaigns/tgcpl-martin-campaign/intermediate_data/ENAMINE/20261022_clustering/cluster_pick/picked_ligands_failed.csv"

df = pd.read_csv(IN)
print(f"Loaded {len(df)} compounds")

passed, failed = [], []
tmp_db = tempfile.mkdtemp()   # throwaway pkl dir

for i, row in df.iterrows():
    sid  = str(row['substance_id'])
    smi  = str(row['smiles'])

    # Stage 1: leaving group removal (replicates pipeline exactly)
    try:
        smiles_no_lg, lig_atom, wh_found = ccd_utils.remove_leaving_group(smi)
    except Exception as e:
        failed.append({**row, 'fail_reason': f'lg_removal_error: {e}', 'smiles_no_lg': ''})
        continue

    if wh_found is None:
        failed.append({**row, 'fail_reason': 'no_warhead_found', 'smiles_no_lg': ''})
        continue

    # Stage 2: 3D conformer generation on smiles_no_lg (replicates pipeline exactly)
    try:
        covalent_utils.process_covalent_smiles(
            ccd_db=tmp_db, smiles=smiles_no_lg, compound_id=f"TMP{i:05d}"
        )
        passed.append(row)
    except (ValueError, RuntimeError) as e:
        failed.append({**row, 'fail_reason': f'conformer_failed: {e}', 'smiles_no_lg': smiles_no_lg})

    if (i + 1) % 250 == 0:
        print(f"  {i+1}/{len(df)}  pass={len(passed)}  fail={len(failed)}")

pd.DataFrame(passed).to_csv(OUT_PASS, index=False)
pd.DataFrame(failed).to_csv(OUT_FAIL, index=False)
print(f"\nPass: {len(passed)}  Fail: {len(failed)}")
if failed:
    for r in pd.DataFrame(failed).itertuples():
        print(f"  [{r.fail_reason}] {r.substance_id}  {r.smiles}")