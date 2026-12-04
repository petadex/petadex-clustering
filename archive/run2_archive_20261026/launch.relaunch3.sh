#!/bin/bash
# Run 2 launcher, third version (2026-10-26 16:xx). Earlier versions are in archive_20261026/.
# The abhydrolase chain from the previous launcher is still running (pid $ABH_PID); this script does not restart it,
# it only waits for it before writing ALL CHAINS FINISHED.
# Two pools:
#   big   - domains whose L90 nr clustering needs the heavy lock (>= SMALL_MAX seqs); 3 at a time, mostly queued
#   small - domains whose heavy steps are all < SMALL_MAX seqs and skip the lock; 3 at a time x 80 threads, using
#           the ~280 cores the lock leaves idle
# Memory: abhydrolase heavy step <= 580G; small pool 3 x 24G deepclust caps.
cd /watson/rnalab/dzhu/petadex-clustering/run2
export HEAVY_MEM=580G HEAVY_THREADS=200 SMALL_MAX=250000
: ${ABH_PID:=3508285}
fail() { echo "[$(date '+%F %T')] CHAIN $1 FAILED" >> logs/chain.log; }
export -f fail
pgrep -u $USER -f 'run2/disk_guard.sh|\./disk_guard.sh' > /dev/null || nohup setsid ./disk_guard.sh > logs/disk_guard.out 2>&1 < /dev/null &
echo "[$(date '+%F %T')] RELAUNCH 3: small domains skip the heavy lock" >> logs/chain.log
pool() { xargs -P 3 -I{} bash -c './run_chain.sh {} > logs/chain.{}.out 2>&1 && echo "[$(date "+%F %T")] CHAIN {} done" >> logs/chain.log || fail {}'; }
export -f pool
printf '%s\n' cytochrome-p450 betalactamase amidase-signature peptidase-s8-s53 trypsin-like \
  | DIAMOND_THREADS=64 DIAMOND_MEM=40G P6=4 T6=16 pool &   # raised live to -P 5 via SIGUSR1 at 16:2x
printf '%s\n' cupredoxins metallo-phosphatase sgnh-hydrolase d-ala-esterase gh-deacetylase acid-protease \
  oxygenase-like cytochromec-like peroxidase \
  | DIAMOND_THREADS=80 DIAMOND_MEM=24G P6=4 T6=20 pool &
wait
while kill -0 $ABH_PID 2>/dev/null; do sleep 60; done
echo "[$(date '+%F %T')] ALL CHAINS FINISHED" >> logs/chain.log
