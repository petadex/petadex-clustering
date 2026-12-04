#!/bin/bash
# Run 2 follow-up (2026-10-28, after lifting the drain). The chains still running started on older run_unit.sh versions
# whose Logan step (6) has no chunk resume; betalactamase and amidase-signature lost chunks to the 10-27 19:52 /dev/shm
# fill and will fail at the end of step 6. This waits until every running chain has exited, then reruns, once, every
# domain without a "CHAIN <d> done" line on the current run_unit.sh (finished steps and chunks are kept), and writes
# "ALL CHAINS FINISHED (final)" -- the only finish line notify_watch.sh acts on.
cd /watson/rnalab/dzhu/petadex-clustering/run2
export HEAVY_MEM=580G HEAVY_THREADS=200 SMALL_MAX=250000 FORCE_LINEAR_NR="L90:amidase-signature"
fail() { echo "[$(date '+%F %T')] CHAIN $1 FAILED" >> logs/chain.log; }
export -f fail
while pgrep -u $USER -f 'run_chain\.sh' > /dev/null; do sleep 120; done
pending=$(for d in $(cat domains); do grep -q "CHAIN $d done" logs/chain.log || echo $d; done)
touch logs/.followup_started
if [[ -n $pending ]]; then
  pgrep -u $USER -f 'run2/disk_guard.sh|\./disk_guard.sh' > /dev/null || nohup setsid ./disk_guard.sh > logs/disk_guard.out 2>&1 < /dev/null &
  echo "[$(date '+%F %T')] FOLLOW-UP: rerun $(echo $pending) on chunk-resuming run_unit.sh" >> logs/chain.log
  printf '%s\n' $pending | DIAMOND_THREADS=64 DIAMOND_MEM=40G P6=5 T6=20 \
    xargs -P $(wc -w <<< "$pending") -I{} bash -c './run_chain.sh {} > logs/chain.{}.out 2>&1 && echo "[$(date "+%F %T")] CHAIN {} done" >> logs/chain.log || fail {}'
fi
echo "[$(date '+%F %T')] ALL CHAINS FINISHED (final)" >> logs/chain.log
