#!/bin/bash
# All 50 pre-registered layouts (jobs.txt), 24 at a time, then metrics. Logs in logs/.
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=16 OMP_NUM_THREADS=16 NUMBA_NUM_THREADS=16 MKL_NUM_THREADS=16 NTHREADS=16
PY=~/.conda/envs/manifold/bin/python
xargs -P 24 -L 1 sh -c "$PY embed.py \$0 \$1 \$2 \$3 > logs/\$0__\$1__\$2__s\$3.log 2>&1 || { echo FAIL \$0 \$1 \$2 \$3; exit 255; }" < jobs.txt
n=$(ls coords/*.npy | wc -l); echo "layouts: $n"; test "$n" -eq 50
OPENBLAS_NUM_THREADS=32 OMP_NUM_THREADS=32 $PY metrics.py > logs/metrics.log 2>&1
grep -q "METRICS DONE" logs/metrics.log && echo ALL DONE
