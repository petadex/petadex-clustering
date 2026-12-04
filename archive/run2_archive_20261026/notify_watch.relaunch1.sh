#!/bin/bash
# Standalone Run 2 watcher (start with nohup setsid). Sends ntfy status messages via ~/bin/notify.sh:
#   each domain chain done / failed, any step FAILED or CHECK FAILED, launcher exit, all done, low disk.
# Messages carry only domain names, step names and disk GB.
R=/watson/rnalab/dzhu/petadex-clustering/run2
N=~/bin/notify.sh
touch $R/logs/chain.log
c0=$(wc -l < $R/logs/chain.log)
declare -A seen
low_sent=0
$N "Run 2 watcher started" "Watching the clustering run on watson." 2
while true; do
  c=$(wc -l < $R/logs/chain.log)
  if (( c > c0 )); then
    tail -n $((c - c0)) $R/logs/chain.log | while read -r l; do
      case "$l" in
        *"ALL CHAINS FINISHED"*) $N "Run 2 finished" "All domains done (90/60/30). $l" 4 ;;
        *"DISK GUARD"*|*RELAUNCH*) ;;  # disk_guard.sh sends its own messages
        *FAILED*)               $N "Run 2 domain FAILED" "$l" 5 ;;
        *)                      $N "Run 2 domain done" "$l" 3 ;;
      esac
    done
    c0=$c
    grep -q "ALL CHAINS FINISHED" $R/logs/chain.log && exit 0
  fi
  while read -r l; do
    [[ -z $l || -n ${seen[$l]} ]] && continue
    seen[$l]=1; case "$l" in *"falling back"*) $N "Run 2 abhydrolase fallback" "$l" 4 ;; *) $N "Run 2 step FAILED" "$l" 5 ;; esac
  done < <(grep -h "FAILED\|falling back" $R/L90/logs/progress.log $R/L60/logs/progress.log $R/L30/logs/progress.log 2>/dev/null | grep -v "^\[2026-10-2[45]")
  a=$(df -BG --output=avail /watson | tail -1 | tr -dc 0-9)
  if (( a < 800 && low_sent == 0 )); then $N "watson disk low" "/watson has ${a} GB free." 5; low_sent=1; fi
  (( a > 1000 )) && low_sent=0
  if ! pgrep -f "run2/launch.sh|\./launch.sh" > /dev/null; then
    $N "Run 2 launcher stopped" "The launcher is no longer running and not all domains reported done." 5; exit 1
  fi
  sleep 120
done
