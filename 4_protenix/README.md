# Protenix batch: domain vs. PIP moiety screen

Protenix predictions to rank which protein domains show promising ipTM scores against PIP moieties.

- **Author:** Visnu
- **Lab / PI:** Schmitz Lab/ Karl Schmitz
- **Status:** in-progress
- **Last updated:** 2026-12-10 

---

## 0. To do

- [x] Install on lab server (WS2) 
- [x] Test run on WS2: MSA remote 
- [x] Test run on WS2: MSA local (colabfold_db)
- [x] Install on HPC cluster (BIOMIX)
- [ ] Test run on BIOMIX
- [ ] Decide: lab server or HPC for the full batch
- [ ] Run batch
- [ ] Summarise ipTM and pick domains for bench validation

---

## 1. Log

Install Protenix on lab server (WS2) and BIOMIX. 

```bash

# ========================================
#   INSTALL
# ========================================

# ----------------------------------------
#   WS2 (lab server)
# ----------------------------------------

# navigate to target directory 
cd /fast_disk/visnu

# download and install miniconda into /fast_disk/visnu/miniconda3
wget https://repo.anaconda.com/miniconda/Miniconda3-latest-Linux-x86_64.sh -O miniconda.sh
bash miniconda.sh -b -p /fast_disk/visnu/miniconda3
rm miniconda.sh

# create clean Python 3.11 environment named protenix_env
/fast_disk/visnu/miniconda3/bin/conda create -n protenix_env python=3.11 -y

# clone protenix repository
git clone https://github.com/bytedance/Protenix.git
cd Protenix

# perform an editable installation using the environment's explicit pip binary
/fast_disk/visnu/miniconda3/envs/protenix_env/bin/pip install -e .

# verifying protinex status 
/fast_disk/visnu/miniconda3/envs/protenix_env/bin/python -c "
import torch
import protenix
print('CUDA Available:', torch.cuda.is_available())
print('Protenix Path:', protenix.__file__)
"

# ----------------------------------------
#   BIOMIX 
# ----------------------------------------

# Set up local directory structure
mkdir -p /home/pritom/schmitzLab/tools
cd /home/pritom/schmitzLab/tools

# Download and install Miniconda (if not already present)
wget https://repo.anaconda.com/miniconda/Miniconda3-latest-Linux-x86_64.sh -O miniconda.sh
bash miniconda.sh -b -p /home/pritom/schmitzLab/tools/miniconda3
rm miniconda.sh

# Source conda and create a clean Python 3.11 environment
source /home/pritom/schmitzLab/tools/miniconda3/etc/profile.d/conda.sh
conda create -n protenix_env python=3.11 -y
conda activate protenix_env

# Clone the repository (or navigate to your existing local clone)
cd /home/pritom/schmitzLab/tools
git clone https://github.com/bytedance/Protenix.git
cd Protenix

# Perform an editable installation
pip install -e .

# Save this script as /home/pritom/schmitzLab/tools/run_protenix.sbatch:
#!/bin/bash
#SBATCH --job-name=protenix_job
#SBATCH --partition=gpu
#SBATCH --qos=gpu
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --output=protenix_%j.out
#SBATCH --error=protenix_%j.err

# Source local conda profile and activate environment
source /home/pritom/schmitzLab/tools/miniconda3/etc/profile.d/conda.sh
conda activate protenix_env

# Run your Protenix inference or command here
protenix --help

sbatch /home/pritom/schmitzLab/tools/run_protenix.sbatch
squeue -u pritom
```

Trimming ligand (for this case, removing the fatty acid tails).

```bash 

# ========================================
#   Ligand trimming (Fatty acid chains)
# ========================================

# ----------------------------------------
#    Install ligand trimming tool
# ----------------------------------------

# activate virtual python env 
source /home/visnu/venvPyAnalysis/bin/activate

# install rdkit 
pip install rdkit

# conf rdkit is functional 
python3 -c "from rdkit import Chem; print('OK')"

# running the script
python3 pip_trimmer_v0.py -s ligands_smiles.tsv


# ----------------------------------------
#    Check ligand trimming stat
# ----------------------------------------

# compare original and trimmed ligands 
python3 ligand_checker_v0.py -o ligands_smiles.tsv -n trimmed_headgroups_out.tsv --out-img ligand_checks.png

# manual check with GUI tools: https://pubchem.ncbi.nlm.nih.gov//edit3/index.html

```

Protenix complete local run, with `colabfold_db` on BIOMIX through `MMseq2`. 

```bash 

# ========================================
# 	Protenix total local (BIOMIX)
# ========================================

# ----------------------------------------
# 	multifasta & submit job
# ----------------------------------------

# get domain amino acid seqs with ChmeraX
# Open PDB in UCSF ChimeraX; in terminal select full seq 
sequence chain #1/A 
# save as fasta 
save <lpg2529_l4h.fasta> alignment 1/A

# to stick to the submission dir to read and write 
sed -i 's|^SCRIPT_DIR=.*|SCRIPT_DIR="${SLURM_SUBMIT_DIR:-$PWD}"|' submit_msa_locally_biomix.slurm
    
# submit the job 
sbatch submit_msa_locally_biomix_v0.slurm

# check msa run/completion status 
sacct -j <jobid> --format=JobID,State,ExitCode,Elapsed,MaxRSS
# look for status "completed" & exit code "0.0", suggestive of clean run 

# ----------------------------------------
# 	JSON script for protenix engine 
# ----------------------------------------

# ligand smiles to make ligands_smiles.tsv
# PI3P: query: phosphatidylinositol 3-phosphate; Compound CID:446005
# PI4P: query: phosphatidylinositol 4-phosphate; Compound CID:643965
# PI(4,5)P2: query: phosphatidylinositol 4,5-phosphate; Compound CID:178202108
# PI (-ve control): query: phosphatidylinositol; Compound CID:15488999

# put the following dirs/files in same dir as the python script: 
# 	fasta-seq, msa-files, ligands_smiles.tsv

# then call script 
python3 make_json_input_v1.py --fasta-dir ./fastas --ligands ./ligands_smiles.tsv --msa-dir ./msa_files -o batch.json

# ----------------------------------------
# 	call protenix engine 
# ----------------------------------------

# activate protenix env 
source /fast_disk/visnu/miniconda3/bin/activate protenix_env

# check GPU status
nvidia-smi

# call protenix engine in no hang-up mode 
PYTHONNOUSERSITE=1 CUDA_VISIBLE_DEVICES=0 nohup \
    /fast_disk/visnu/miniconda3/envs/protenix_env/bin/protenix pred \
    -i batch.json \
    -o ./protenix_out \
    --seeds 101 \
    > protenix.log 2>&1 &

# protenix will use remote server by default for MSA, if no local files found 

# ----------------------------------------
# 	get ipTMd: from protenix_out/ 
# ----------------------------------------

python3 -c '
import csv, json, pathlib

root = pathlib.Path(".")
rows = []

for p in sorted(root.rglob("*summary_confidence*sample*.json")):
    d = json.loads(p.read_text())
    rows.append({
        "file": str(p.relative_to(root)),
        "iptm": d.get("iptm"),
        "ranking_score": d.get("ranking_score"),
        "has_clash": d.get("has_clash"),
        "chain_iptm": json.dumps(d.get("chain_iptm")),
        "chain_pair_iptm": json.dumps(d.get("chain_pair_iptm")),
    })

out = pathlib.Path("all_iptm_scores.csv")
with out.open("w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=["file", "iptm", "ranking_score", "has_clash", "chain_iptm", "chain_pair_iptm"])
    w.writeheader()
    w.writerows(rows)

print(f"Wrote {len(rows)} rows to {out}")
'     
```

```bash 
    # PI(4,5)P2: 
        # query: phosphatidylinositol 4,5-phosphate; Compound CID:178202108
    # PI (-ve control): 
        # query: phosphatidylinositol; Compound CID:15488999

# running on WS2 (lab server)
    # initiate protenix env 
    source /fast_disk/visnu/miniconda3/bin/activate protenix_env
    # checking GPU status 
    nvidia-smi
    # check for JSON batch file in the dir 
    ls batch.json

# running protenix engine 
PYTHONNOUSERSITE=1 CUDA_VISIBLE_DEVICES=0 nohup \
  /fast_disk/visnu/miniconda3/envs/protenix_env/bin/protenix pred \
  -i batch.json \
  -o ./protenix_out \
  --seeds 101 \
  > protenix.log 2>&1 &
    # PYTHONNOUSERSITE=1 :to make Python ignore user site dir 
    # /absolute/path/of/protenix :skips path lookup and to use the working version 
# check progress
tail -f protenix.log

# ---

### PROTENIX RUN: MSA with colabfold search: local (BIOMIX)

# make multifasta file

# make slurm script to submit MSA job on BIOMIX 
    # to stick to the submission dir to read and write 
    sed -i 's|^SCRIPT_DIR=.*|SCRIPT_DIR="${SLURM_SUBMIT_DIR:-$PWD}"|' submit_msa_locally_biomix.slurm
    
    # submit the job 
    sbatch submit_msa_locally_biomix_v0.slurm

# check msa run/completion status 
    sacct -j <jobid> --format=JobID,State,ExitCode,Elapsed,MaxRSS
    # look for status "completed" & exit code "0.0", suggestive of clean run 

# make JSON script for protenix engine 
    # put the following dirs/files in same dir as the python script: fasta-seq, msa-files, ligands_smiles.tsv
    # call the script like this 
    python3 make_json_input_v1.py --fasta-dir ./fastas --ligands ./ligands_smiles.tsv --msa-dir ./msa_files -o batch.json

# activate env and call protenix
    # activate protenix env with 
    source /fast_disk/visnu/miniconda3/bin/activate protenix_env
    # call protenix engine in no hang-up mode like before  
    PYTHONNOUSERSITE=1 CUDA_VISIBLE_DEVICES=0 nohup \
        /fast_disk/visnu/miniconda3/envs/protenix_env/bin/protenix pred \
        -i batch.json \
        -o ./protenix_out \
        --seeds 101 \
        > protenix.log 2>&1 &

# get ipTM scores: from inside protenix_out/ 

python3 -c '
import csv, json, pathlib

root = pathlib.Path(".")
rows = []

for p in sorted(root.rglob("*summary_confidence*sample*.json")):
    d = json.loads(p.read_text())
    rows.append({
        "file": str(p.relative_to(root)),
        "iptm": d.get("iptm"),
        "ranking_score": d.get("ranking_score"),
        "has_clash": d.get("has_clash"),
        "chain_iptm": json.dumps(d.get("chain_iptm")),
        "chain_pair_iptm": json.dumps(d.get("chain_pair_iptm")),
    })

out = pathlib.Path("all_iptm_scores.csv")
with out.open("w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=["file", "iptm", "ranking_score", "has_clash", "chain_iptm", "chain_pair_iptm"])
    w.writeheader()
    w.writerows(rows)

print(f"Wrote {len(rows)} rows to {out}")
'     


# ===
# ===

### Protenix: Interpretation 
# tabulate the data 
cd protenix_out
python - <<'EOF' > scores.tsv
import json, glob, os
print("complex\tsample\trank\tiptm\tptm\tclash\tchain_pair_iptm")
for f in sorted(glob.glob("*/seed_101/predictions/*summary_confidence*.json")):
    d = json.load(open(f))
    name = f.split("/")[0]
    s = f.split("sample_")[-1].replace(".json","")
    print(name, s, round(d["ranking_score"],3), round(d["iptm"],3), round(d["ptm"],3),
          d.get("has_clash"), d.get("chain_pair_iptm"), sep="\t")
EOF
# GFP is showing an overall high ipTM with all ligands
# but for the other PIP binders there is a decreasing trend of ipTMs relative to the negative control 


```

What question is this answering? One or two sentences.

> Example: Which protein domains show high ipTM with PIP moieties, so we can prioritise them for bench validation?

## 2. Where it runs

| Machine | Path | Notes |
|---|---|---|
| Lab server (WS2) | `/fast_disk/visnu/protenix` | RTX 4070 Ti SUPER (16 GB VRAM), no sudo |
| UD HPC | `<path on cluster>` | fallback for large batches (SLURM) |

## 3. Environment

```bash
conda create -p /fast_disk/visnu/protenix_env python=3.11 -y
conda activate /fast_disk/visnu/protenix_env
git clone https://github.com/bytedance/protenix.git
cd protenix
pip install -e .
```
- Protenix version / commit: `85767b8`
- Python: `Python 3.11.11`
- PyTorch / CUDA: `2.7.1+cu126 12.6`
- NVIDIA driver: `580.178.04, NVIDIA GeForce RTX 4070 Ti SUPER`
- Model checkpoint used: `Protenix v2.0.0 official pretrained weights`
- Weights / data location: `/fast_disk/visnu/Protenix/`

Quick check that the GPU is visible:

```bash
python -c "import torch; print(torch.cuda.is_available(), torch.cuda.get_device_name(0))"
```

## 4. Inputs

- Protein domains: `<where the sequences/domain definitions come from, e.g. domain segmentation output>`
- PIP moieties (ligands): `<how they are specified, e.g. CCD code or SMILES>`
- Input format: Protenix JSON, one entry per domain/ligand pair
- Number of jobs: `<N>`
- Size range (residues): `<min> to <max>`

## 5. Directory layout

```
.
├── README.md
├── inputs/          # JSON files and domain FASTA files
├── msa/             # precomputed MSAs (if used)
├── scripts/         # numbered scripts, run in order
│   ├── 01_make_inputs.py
│   ├── 02_run_protenix.sh
│   └── 03_collect_scores.py
├── outputs/         # predictions (do not commit large files)
├── results/         # summary tables and plots
└── logs/
```

## 6. How to run

```bash
conda activate /fast_disk/visnu/protenix_env

# 1. build inputs
python scripts/01_make_inputs.py

# 2. run predictions
bash scripts/02_run_protenix.sh

# 3. collect ipTM and other confidence scores
python scripts/03_collect_scores.py
```

Settings used (fill in): seeds `<>`, dtype `<bf16/fp32>`, diffusion samples `<>`, other flags `<>`.

## 7. Outputs

- Predictions: `outputs/<job_name>/seed_<n>/predictions/`
- Summary table: `results/iptm_summary.csv` (columns: domain, ligand, ipTM, pTM, ranking score, ...)

## 8. Results so far

| Domain | Ligand | ipTM | Notes |
|---|---|---|---|
| | | | |

Short interpretation: `<what stands out, what to validate next>`

## 9. Log of what I did

Newest first. One line per commit-worthy step.

- 2026-11-10: 


- YYYY-MM-DD: GPU not usable (driver/library mismatch), reboot requested
- YYYY-MM-DD: ...

## 10. Problems and fixes

| Problem | Fix |
|---|---|
| `nvidia-smi` driver/library mismatch | server needs a reboot (admin) |
| | |

## 12. References

- Chen X. et al. Protenix - Advancing Structure Prediction Through a Comprehensive AlphaFold3 Reproduction. bioRxiv (2025). https://doi.org/10.1101/2025.01.08.631967
- Protenix: https://github.com/bytedance/protenix
