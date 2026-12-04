#!/bin/bash
# Standalone Run 2 watcher (start with nohup setsid). Sends ntfy pushes via ~/bin/notify.sh for:
#   a domain chain done / FAILED, a step FAILED (tagged OOM if the kernel OOM-killed something since the last check),
#   a linear-mode fallback (abhydrolase, amidase-signature), any kernel OOM kill on watson while Run 2 runs, /watson < 800 GB free,
#   launcher exit, all done.
# Only "CHAIN <d> done|FAILED" and "ALL CHAINS FINISHED" lines in chain.log count; other lines (notes, guard) are
# ignored. Messages carry only domain, level, step, state and exit code, never raw log lines.
# (2026-10-26 rewrite: the old version sent every chain.log line, so manual notes went out as "domain done".)
R=${RUN2_DIR:-/watson/rnalab/dzhu/petadex-clustering/run2}
N=~/bin/notify.sh
ndom=$(wc -l < $R/domains)
touch $R/logs/chain.log
c0=$(wc -l < $R/logs/chain.log)
declare -A seen
low_sent=0
oom() { awk '/^oom_kill /{print $2}' ${VMSTAT:-/proc/vmstat}; }
oom0=$(oom)
# progress.log FAILED lines already present when the watcher starts are not re-sent
while read -r l; do seen[$l]=1; done < <(grep -h "FAILED\|falling back" $R/L90/logs/progress.log $R/L60/logs/progress.log $R/L30/logs/progress.log 2>/dev/null)
while true; do
  o=$(oom); oom_new=0
  if (( o > oom0 )); then
    oom_new=1
    $N "watson OOM kill during Run 2" "The kernel killed $((o - oom0)) process(es) for lack of memory. A Run 2 step may fail next." 5
    oom0=$o
  fi
  c=$(wc -l < $R/logs/chain.log)
  if (( c > c0 )); then
    tail -n $((c - c0)) $R/logs/chain.log | while read -r l; do
      if [[ $l =~ CHAIN\ ([a-z0-9-]+)\ done ]]; then
        n=$(grep -c 'CHAIN [a-z0-9-]* done' $R/logs/chain.log)
        $N "Run 2: ${BASH_REMATCH[1]} done" "All three levels finished ($n of $ndom domains)." 3
      elif [[ $l =~ CHAIN\ ([a-z0-9-]+)\ FAILED ]]; then
        $N "Run 2: ${BASH_REMATCH[1]} FAILED" "Domain chain failed; other domains continue." 5
      elif [[ $l == *"ALL CHAINS FINISHED"* ]]; then
        $N "Run 2 finished" "All domain chains have exited (90/60/30)." 4
      fi
    done
    c0=$c
    grep -q "ALL CHAINS FINISHED" $R/logs/chain.log && exit 0
  fi
  while read -r l; do
    [[ -z $l || -n ${seen[$l]} ]] && continue
    seen[$l]=1
    read -r _ _ lvl d _ <<< "$l"
    if [[ $l == *"falling back"* ]]; then
      $N "Run 2: $d fallback" "$lvl $d step 3 was killed; rerunning in linear mode." 4
    else
      ex=$(grep -o 'exit [0-9]*' <<< "$l"); st=$(grep -o 'step [0-9a-z]*' <<< "$l")
      tag=""; (( oom_new )) && tag=" Likely OOM: the kernel killed a process just before."
      [[ $ex == "exit 137" ]] && tag=" Exit 137 = SIGKILL, likely OOM."
      $N "Run 2: $d $lvl FAILED" "${st:-a step} failed${ex:+ ($ex)}.$tag" 5
    fi
  done < <(grep -h "FAILED\|falling back" $R/L90/logs/progress.log $R/L60/logs/progress.log $R/L30/logs/progress.log 2>/dev/null)
  a=$(df -BG --output=avail /watson | tail -1 | tr -dc 0-9)
  if (( a < 800 && low_sent == 0 )); then $N "watson disk low" "/watson has ${a} GB free." 5; low_sent=1; fi
  (( a > 1000 )) && low_sent=0
  if ! pgrep -f "run2/launch.sh|\./launch.sh" > /dev/null; then
    $N "Run 2 launcher stopped" "The launcher is no longer running and not all domains reported done." 5; exit 1
  fi
  sleep ${WATCH_SLEEP:-60}
done
