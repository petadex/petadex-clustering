#!/usr/bin/env bash
# One-off driver: finish C003 90 % from saved state with linear second round, then the normal pipeline
# picks up C003 60/30/control (L90 is .done so it is skipped) and builds the combined products.
set -euo pipefail
cd /watson/rnalab/dzhu/petadex-clustering
T=150 MEM=300 CLUSTER_EXTRA="--cluster-steps faster_lin fast_lin" ./scripts/resume_c003_L90.sh
rmdir work/.locks/C003
WID=5 T=200 MEM=300 ./scripts/cluster_pipeline.sh
