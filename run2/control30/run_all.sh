#!/bin/bash
# Control: 30 % recipe per component, largest first.
cd /watson/rnalab/dzhu/petadex-clustering/run2/control30
for c in $(cat domains); do echo "$(cat reps60/*/${c}_*.fa | grep -c '>') $c"; done | sort -rn | awk '{print $2}' \
  | DIAMOND_THREADS=48 P6=4 T6=12 xargs -P 6 -I{} sh -c './run_unit.sh L30 {} > logs/run.{}.out 2>&1 || echo "[$(date "+%F %T")] {} FAILED" >> L30/logs/progress.log'
echo "[$(date '+%F %T')] queue finished" >> L30/logs/progress.log
