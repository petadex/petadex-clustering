#!/bin/bash
# Full Run 2 launch (2026-10-26). abhydrolase alone on ~200 cores; the rest 3 at a time, largest first.
# DIAMOND_MEM caps each DIAMOND process (-M); total stays under watson's 754 GB.
cd /watson/rnalab/dzhu/petadex-clustering/run2
fail() { echo "[$(date '+%F %T')] CHAIN $1 FAILED" >> logs/chain.log; }
export -f fail
DIAMOND_THREADS=200 DIAMOND_MEM=350G P6=10 T6=20 ./run_chain.sh abhydrolase > logs/chain.abhydrolase.out 2>&1 \
  && echo "[$(date '+%F %T')] CHAIN abhydrolase done" >> logs/chain.log || fail abhydrolase &
printf '%s\n' cytochrome-p450 betalactamase amidase-signature peptidase-s8-s53 metallo-phosphatase trypsin-like cupredoxins \
  d-ala-esterase acid-protease sgnh-hydrolase cytochromec-like oxygenase-like gh-deacetylase peroxidase \
  | DIAMOND_THREADS=80 DIAMOND_MEM=120G P6=4 T6=20 xargs -P 3 -I{} bash -c './run_chain.sh {} > logs/chain.{}.out 2>&1 && echo "[$(date "+%F %T")] CHAIN {} done" >> logs/chain.log || fail {}'
wait
echo "[$(date '+%F %T')] ALL CHAINS FINISHED" >> logs/chain.log
