#!/bin/bash
# Submit the full per-session Gordon FC heritability pipeline, in order,
# with sbatch dependencies so each stage waits for the previous one.
#
#   bash run_sessions.sh [--sessions "ses-02A ses-04A ses-06A"] [--methods "AdjHE:RE GCTA:GCTA"]
#   bash run_sessions.sh --dry-run
#
# Per session, in order:
#   1. compilePcons.SLURM      -> pconns_<ses>.parquet        (compile pheno)
#   2. prep_session_covars     -> Covars2_<ses>.csv, CovarsMASH_<ses>.tsv,
#                                 filtered_ids_<ses>.tsv      (afterok 1)
#   3. MASH SNP estimation     -> results/FCs/gordon/<ses>/   (afterok 2)
#   4. twin ACE estimation     -> results/FCs/gordon/<ses>/herit_<i>.Rds (afterok 1:2)
#
# Proba FC and SA topography have no later-year phenotype sources, so this
# runner is Gordon-only for ses-02A/04A/06A.
set -euo pipefail

REPO=/users/4/coffm049/papers/functionalBrainHerit
SESSIONS="ses-02A ses-04A ses-06A"
METHODS="AdjHE:RE GCTA:GCTA"
DRY_RUN=false

while [ $# -gt 0 ]; do
  case "$1" in
    --sessions) SESSIONS=$2; shift 2 ;;
    --methods)  METHODS=$2;  shift 2 ;;
    --dry-run)  DRY_RUN=true; shift ;;
    *) echo "Unknown argument: $1"; exit 1 ;;
  esac
done

cd "$REPO"
mkdir -p logs

jobid() { grep -o '[0-9]*$'; }   # sbatch prints "Submitted batch job <id>"

for SESSION in $SESSIONS; do
  echo "=== $SESSION ==="

  # 1) compile phenotypes for this session
  if [ "$DRY_RUN" = true ]; then
    echo "  would: SESSION=$SESSION sbatch compilePcons.SLURM"
    J1=compile
  else
    J1=$(SESSION="$SESSION" sbatch compilePcons.SLURM | jobid)
    echo "  compile pheno        job $J1"
  fi

  # 2) covariates + ID pool (needs the parquet for the ID intersection)
  if [ "$DRY_RUN" = true ]; then
    echo "  would: SESSION=$SESSION sbatch --dependency=afterok:J1 prep_session_covars.SLURM"
    J2=prep
  else
    J2=$(SESSION="$SESSION" sbatch --dependency="afterok:${J1}" prep_session_covars.SLURM | jobid)
    echo "  covars + ids         job $J2 (afterok $J1)"
  fi

  # 3) MASH SNP heritability (needs parquet + covars + ids)
  for MK in $METHODS; do
    METHOD=${MK%%:*}; KIND=${MK##*:}
    if [ "$DRY_RUN" = true ]; then
      echo "  would: SESSION=$SESSION bash FCs/gordon/submit_session.sh $METHOD $KIND <J2>"
    else
      J=$(SESSION="$SESSION" bash FCs/gordon/submit_session.sh "$METHOD" "$KIND" "$J2" | jobid)
      echo "  MASH $METHOD/$KIND     job $J (afterok $J2)"
    fi
  done

  # 4) twin ACE (needs parquet + Covars2_<ses>.csv; independent of MASH)
  if [ "$DRY_RUN" = true ]; then
    echo "  would: SESSION=$SESSION sbatch --dependency=afterok:J1:J2 FCs/gordon/twinEsts.SLURM"
  else
    J=$(SESSION="$SESSION" sbatch --dependency="afterok:${J1}:${J2}" \
          --export=ALL,SESSION="$SESSION" \
          --job-name="gordon_twin_${SESSION}" \
          FCs/gordon/twinEsts.SLURM | jobid)
    echo "  twin ACE             job $J (afterok $J1:$J2)"
  fi
done

echo "Done. Watch: squeue -u \$USER"
