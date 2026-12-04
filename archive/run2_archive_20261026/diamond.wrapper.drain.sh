#!/bin/bash
# Pass-through to DIAMOND 2.2.4. Only two changes vs Benjamin's environment:
#  - thread count from $DIAMOND_THREADS (his scripts rely on DIAMOND's default = all cores)
#  - `-M 2000G` (his machine) capped at $DIAMOND_MEM, since watson has 754 GB
# Run 2 ops: $DIAMOND_OOM_ADJ (if set) makes this DIAMOND process a preferred OOM-killer victim. Set on the small pool
# only, so an OOM takes one small step rather than a heavy step or the launcher/xargs (2026-10-27 relaunch 4).
# Run 2 drain (2026-10-27): while run2/DRAIN exists, a new DIAMOND run waits here instead of starting, so work in
# flight finishes and nothing new begins; stop_run2.sh can then kill the run without losing finished steps or chunks.
while [[ -e /watson/rnalab/dzhu/petadex-clustering/run2/DRAIN ]]; do sleep 30; done
[[ -n $DIAMOND_OOM_ADJ ]] && echo "$DIAMOND_OOM_ADJ" > /proc/self/oom_score_adj 2>/dev/null
args=()
while [[ $# -gt 0 ]]; do
  if [[ $1 == -M && $2 == 2000G ]]; then args+=(-M "${DIAMOND_MEM:-500G}"); shift 2; continue; fi
  args+=("$1"); shift
done
exec /watson/rnalab/dzhu/bin/diamond "${args[@]}" --threads "${DIAMOND_THREADS:-64}"
