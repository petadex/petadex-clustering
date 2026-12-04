#!/bin/bash
set -euo pipefail

CONDA_ENV="esm_env"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
INPUT="${SCRIPT_DIR}/family_representatives.csv"
OUTPUT="${SCRIPT_DIR}/family_embeddings.npz"
BATCH_SIZE=64

PYTHON="/home/ec2-user/miniconda3/envs/${CONDA_ENV}/bin/python"

echo "================================================"
echo "ESM2 embedding job"
echo "  Input   : ${INPUT}"
echo "  Output  : ${OUTPUT}"
echo "  Batch   : ${BATCH_SIZE}"
echo "  Started : $(date)"
echo "================================================"

"${PYTHON}" "${SCRIPT_DIR}/embed_families.py" \
    --input      "${INPUT}"      \
    --output     "${OUTPUT}"     \
    --batch_size "${BATCH_SIZE}"

echo "================================================"
echo "  Finished: $(date)"
echo "================================================"