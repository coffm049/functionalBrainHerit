#!/bin/bash
# Submit MASH SNP heritability for ONE session (Gordon FC).
# usage: SESSION=ses-02A bash FCs/gordon/submit_session.sh <AdjHE|GCTA|HEreg> <FE|RE|GCTA|HEreg> [DEPENDS_ON_JOBID]
#
# Rewrites the baseline template paths to this session's parquet / covar /
# ids / out dir into templates_<ses>/, generates chunk configs into
# temp_<ses>/ (via ../make_configs.py), submits run.slurm array.
# Chunk sizes/times mirror submit.sh exactly.
set -euo pipefail

METHOD=$1
KIND=$2
DEPENDS_ON=${3:-}
SESSION=${SESSION:-ses-00A}
REPO=/users/4/coffm049/papers/functionalBrainHerit
WORKINGDIRECTORY=$REPO/FCs/gordon
BASE=/projects/standard/rando149/coffm049
FCSTOPO=$BASE/ABCD/Workflow/02_Phenotypes/FCsTopo
cd "$WORKINGDIRECTORY"

case "$KIND" in
  FE)   TEMPLATE=feExample2.json;   CHUNK=208; TIME=12:00:00; MEM=64g ;;
  RE)   TEMPLATE=reExample2.json;   CHUNK=208; TIME=12:00:00; MEM=64g ;;
  GCTA) TEMPLATE=gctaExample.json;  CHUNK=100; TIME=3:00:00;  MEM=48g ;;
  HEreg) TEMPLATE=heExample.json;   CHUNK=208; TIME=12:00:00; MEM=64g ;;
  *) echo "KIND must be FE, RE, GCTA or HEreg"; exit 1 ;;
esac

mkdir -p "$REPO/results/FCs/gordon/$SESSION" "$REPO/logs" "templates_${SESSION}" "temp_${SESSION}"

python3 - "$TEMPLATE" "templates_${SESSION}/${TEMPLATE}" "$SESSION" "$FCSTOPO" "$REPO" "$BASE" <<'PY'
import json, sys
src, dst, ses, fcstopo, repo, base = sys.argv[1:]
cfg = json.load(open(src))
cfg["pheno"] = f"{fcstopo}/pconns.parquet" if ses == "ses-00A" else f"{fcstopo}/pconns_{ses}.parquet"
cfg["covar"] = f"{base}/ABCD/Workflow/02_Phenotypes/CovarsMASH_{ses}.tsv"
cfg["ids"]   = f"{base}/filtered_ids.tsv" if ses == "ses-00A" else f"{base}/filtered_ids_{ses}.tsv"
cfg["out"]   = f"{repo}/results/FCs/gordon/{ses}/pconn.0"
json.dump(cfg, open(dst, "w"), indent=2)
print(f"wrote {dst}: pheno={cfg['pheno']} covar={cfg['covar']} ids={cfg['ids']} out={cfg['out']}")
PY

source /users/4/coffm049/miniconda3/etc/profile.d/conda.sh
conda activate MASH

NJOBS=$(python ../make_configs.py --template "templates_${SESSION}/${TEMPLATE}" \
  --method "$METHOD" --kind "$KIND" --chunk "$CHUNK" --total 61776 \
  --prefix pconns --outdir "temp_${SESSION}" --all)

ARGS=(--time="$TIME" --mem="$MEM" --array=0-$((NJOBS - 1)))
ARGS+=(--export=ALL,METHOD="$METHOD",KIND="$KIND",WORKINGDIRECTORY="$WORKINGDIRECTORY",CONFIGDIR="temp_${SESSION}")
ARGS+=(--job-name="FCgordon_${SESSION}_${METHOD}_${KIND}")
ARGS+=(--output="$REPO/logs/FCgordon_${SESSION}_${METHOD}_${KIND}_%A_%a.out")
ARGS+=(--error="$REPO/logs/FCgordon_${SESSION}_${METHOD}_${KIND}_%A_%a.err")
[ -n "$DEPENDS_ON" ] && ARGS+=(--dependency="afterok:${DEPENDS_ON}")

echo "Submitting $NJOBS jobs: Gordon $SESSION $METHOD $KIND (chunk=$CHUNK) depends_on=${DEPENDS_ON:-none}"
sbatch "${ARGS[@]}" run.slurm
