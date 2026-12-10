#!/bin/bash
#SBATCH --job-name=cf_msa_search
#SBATCH --partition=gpu
#SBATCH --qos=gpu
#SBATCH --nodes=1
#SBATCH --gres=gpu:1
#SBATCH --nodelist=biomix64,biomix66,biomix61,biomix62,biomix63,biomix65,biomix67,biomix68,biomix70
#SBATCH --cpus-per-task=32
#SBATCH --mem=256G
#SBATCH --time=12:00:00
#SBATCH --output=slurm_%j.log
#SBATCH --error=slurm_%j.err

set -e

# BIOMIX path of ColabFold DB 
DB_DIR="/mnt/biostore-all/DBIit/colabfold_db"

if [ ! -e "$DB_DIR/uniref30_2302_db.dbtype" ]; then echo "ERROR: DB not found at $DB_DIR (check uniref30 name/version)"; exit 1; fi

SCRIPT_DIR="$( cd "$( dirname "${BASH_SOURCE[0]}" )" && pwd )"
FASTA="$SCRIPT_DIR/seqs_for_protenix.fasta"
OUT_DIR="$SCRIPT_DIR/msa_out"

export PATH="/home/pritom/schmitzLab/main/pipBinders/colabfold/localcolabfold/.pixi/envs/default/bin:$PATH"

mkdir -p "$OUT_DIR"

echo "Starting local MSA search at $(date)"
echo "mmseqs: $(which mmseqs)"

# to handle whole multi-FASTA (no splitting needed)
colabfold_search "$FASTA" "$DB_DIR" "$OUT_DIR" \
    --mmseqs "$(which mmseqs)" \
    --threads "$SLURM_CPUS_PER_TASK"

# remove stray null bytes that can break protenix a3m parsing
for f in "$OUT_DIR"/*.a3m; do
    tr -d '\0' < "$f" > "$f.tmp" && mv "$f.tmp" "$f"
done

echo "MSA counts (sequences per a3m):"
grep -c '>' "$OUT_DIR"/*.a3m

echo "Finished at $(date)"
