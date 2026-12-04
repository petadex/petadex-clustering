#!/bin/bash
# Run 2 relaunch (2026-10-26, option A; first launch archived in archive_20261026/). Non-linear deepclust runs one at a
# time under logs/.heavy.lock with HEAVY_MEM (run_unit.sh); disk_guard.sh kills it below 400 GB free.
# abhydrolase starts first so it takes the heavy lock for its L90 nr clustering alone; the other chains then run
# 3 at a time, doing their non-heavy steps meanwhile and queueing for the lock.
# Memory: HEAVY_MEM 580G + small DIAMOND_MEM caps for the rest stays under watson's 754 GB.
cd /watson/rnalab/dzhu/petadex-clustering/run2
export HEAVY_MEM=580G HEAVY_THREADS=200
fail() { echo "[$(date '+%F %T')] CHAIN $1 FAILED" >> logs/chain.log; }
export -f fail
pgrep -u $USER -f 'run2/disk_guard.sh' > /dev/null || nohup setsid ./disk_guard.sh > logs/disk_guard.out 2>&1 < /dev/null &
echo "[$(date '+%F %T')] RELAUNCH (option A)" >> logs/chain.log
DIAMOND_THREADS=120 DIAMOND_MEM=40G P6=6 T6=20 ./run_chain.sh abhydrolase > logs/chain.abhydrolase.out 2>&1 \
  && echo "[$(date '+%F %T')] CHAIN abhydrolase done" >> logs/chain.log || fail abhydrolase &
for i in $(seq 60); do grep -q 'L90 abhydrolase step 3 holding heavy lock' L90/logs/progress.log && break; sleep 5; done
printf '%s\n' cytochrome-p450 betalactamase amidase-signature peptidase-s8-s53 metallo-phosphatase trypsin-like cupredoxins \
  d-ala-esterase acid-protease sgnh-hydrolase cytochromec-like oxygenase-like gh-deacetylase peroxidase \
  | DIAMOND_THREADS=64 DIAMOND_MEM=40G P6=4 T6=16 xargs -P 3 -I{} bash -c './run_chain.sh {} > logs/chain.{}.out 2>&1 && echo "[$(date "+%F %T")] CHAIN {} done" >> logs/chain.log || fail {}'
wait
echo "[$(date '+%F %T')] ALL CHAINS FINISHED" >> logs/chain.log
