#!/bin/bash -l
# Build per-session covariate files + SNP ID pool for one session.
#   SESSION=ses-02A sbatch prep_session_covars.SLURM
# Writes (under $FCSTOPO / $BASE):
#   Covars2_<ses>.csv, CovarsMASH_<ses>.tsv, filtered_ids_<ses>.tsv
# Depends on compilePcons.SLURM having produced pconns_<ses>.parquet
# (update_filtered_ids.py intersects GRMs x gordon x proba parquets; for
# later sessions proba is baseline-only, so PROBA points at the baseline
# parquet and the pool is effectively gordon_<ses> ∩ baseline proba subjects).
#SBATCH --time=2:00:00
#SBATCH --ntasks=1
#SBATCH --mem=32g
#SBATCH --mail-type=ALL
#SBATCH --mail-user=coffm049@umn.edu
#SBATCH --job-name=prep_covars
#SBATCH --output=/users/4/coffm049/papers/functionalBrainHerit/logs/prep_covars_%j.out
#SBATCH --error=/users/4/coffm049/papers/functionalBrainHerit/logs/prep_covars_%j.err

SESSION=${SESSION:-ses-00A}
REPO=/users/4/coffm049/papers/functionalBrainHerit
BASE=/projects/standard/rando149/coffm049
FCSTOPO=$BASE/ABCD/Workflow/02_Phenotypes/FCsTopo

cd "$REPO"
source /users/4/coffm049/miniconda3/etc/profile.d/conda.sh
conda activate MASH

test -s "$FCSTOPO/pconns_${SESSION}.parquet" || { echo "ERROR: missing $FCSTOPO/pconns_${SESSION}.parquet (run compilePcons.SLURM first)"; exit 1; }

python make_covars_by_session.py --sessions "$SESSION"

SESSION="$SESSION" \
  GORDON="$FCSTOPO/pconns_${SESSION}.parquet" \
  PROBA="$FCSTOPO/probaConns.parquet" \
  IDS="$BASE/filtered_ids_${SESSION}.tsv" \
  python update_filtered_ids.py
