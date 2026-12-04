#!/bin/bash
cd /watson/rnalab/dzhu/petadex-clustering/unid30_run
printf '%s\n' peptidase-s8-s53 betalactamase cytochrome-p450 trypsin-like amidase-signature metallo-phosphatase d-ala-esterase sgnh-hydrolase cupredoxins acid-protease cytochromec-like oxygenase-like \
 | DIAMOND_THREADS=50 DIAMOND_MEM=80G xargs -P 4 -I{} sh -c './run_domain.sh {} > logs/run.{}.out 2>&1 || echo "[$(date "+%F %T")] {} FAILED" >> logs/progress.log'
echo "[$(date '+%F %T')] queue finished" >> logs/progress.log
