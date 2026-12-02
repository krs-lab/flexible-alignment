# SWORD2: Protein Domain Slicing :white_check_mark:

Hierarchical protein domain segmentation and structural partitioning using [SWORD2](https://github.com/DSIMB/SWORD2) via Protein Units (PUs) and Protein Peeling.

- **Author:** Visnu Chowdhury
- **Lab / PI:** Schmitz Lab / Karl Schmitz
- **Status:** in progress
- **Last updated:** 2026-11-23

---

## 0. To do :white_check_mark:

- [x] Install on WS2 under 
- [x] Test run on WS2
- [ ] Install on BIOMIX
- [ ] Test on BIOMIX 
- [ ] Compare WS2 and BIOMIX
- [ ] Batch run on WS2/BIOMIX
- [ ] Scale up 

---

## 1. Log 

```bash
# ===

### file transfer: CLI alternative to FileZilla GUI  
# remote to local 
rsync -avP krslab@server.ip:/remote/location/address/ .
# local to remote 
rsync -avP local_dir krslab@server.ip:/remote/location/address/

# ===

### Sword2.0 

## install in lab server - WS2 

# clone SWORD2 
cd /fast_disk/visnu
git clone https://github.com/DSIMB/SWORD2.git
cd /fast_disk/visnu/SWORD2

# create conda env
source /fast_disk/visnu/miniconda3/etc/profile.d/conda.sh
conda create -p /fast_disk/visnu/miniconda3/envs/sword2 -f environment.yml
conda activate /fast_disk/visnu/miniconda3/envs/sword2

# compile SWORD2 dependencies 
bash install.sh

# create /fast_disk/visnu/sword2_env.sh pointing to /fast_disk/visnu/miniconda3
cat << 'EOF' > /fast_disk/visnu/sword2_env.sh
source /fast_disk/visnu/miniconda3/etc/profile.d/conda.sh
conda activate /fast_disk/visnu/miniconda3/envs/sword2
export SWORD2_HOME="/fast_disk/visnu/SWORD2"
export SWORD2_PY="/fast_disk/visnu/miniconda3/envs/sword2/bin/python"
EOF
chmod +x /fast_disk/visnu/sword2_env.sh

# verify SWORD2_PY and run test in a local dir 
mkdir -p /fast_disk/visnu/sword2_ws2_test
"$SWORD2_PY" "${SWORD2_HOME}/SWORD2.py" -p 1jx4 -o /fast_disk/visnu/sword2_ws2_test --disable-energies --disable-plots
ls -lh /fast_disk/visnu/sword2_ws2_test

# ---

## install on BIOMIX 

# ===

## Running on lab server 

# load sword env 
source /fast_disk/visnu/sword2_env.sh
# call sword2
INPUT_DIR="pdb_containing_dir"
OUT_DIR="$PWD/output_sword2"
mkdir -p "$OUT_DIR"

shopt -s nullglob
files=("$INPUT_DIR"/*.pdb "$INPUT_DIR"/*.cif)

for f in "${files[@]}"; do
  echo "=== Running SWORD2 on: $f ==="
  "$SWORD2_PY" "${SWORD2_HOME}/SWORD2.py" \
    -i "$f" \
    -o "$OUT_DIR" \
    --disable-energies --disable-plots
done
```

---

## References :white_check_mark:

- Cretin G. et al. SWORD2: hierarchical analysis of protein 3D structures. Nucleic Acids Res (2022). https://doi.org/10.1093/nar/gkac370
- Postic G. et al. An ambiguity principle for assigning protein structural domains. Sci Adv (2017). https://doi.org/10.1126/sciadv.1600552

