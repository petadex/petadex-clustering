#!/bin/bash
# Run 2 /dev/shm guard (2026-10-29). Logan back-map chunks (6.sh, DIAMOND -t /dev/shm) keep temp files in the 378 GB
# tmpfs; when it fills they fail ("No space left on device", 34 chunks lost 10-27 19:52). Every 30 s: below $LOW GB free,
# SIGSTOP the newest running Run 2 chunk (it keeps its files but stops growing); above $HIGH GB free, SIGCONT the
# oldest paused one. Lossless: a paused chunk just finishes later. Exits when followup_run2.sh is gone and nothing is
# paused. notify_watch.sh pushes separately if /dev/shm still drops below 15 GB.
R=/watson/rnalab/dzhu/petadex-clustering/run2
: ${LOW:=25} ${HIGH:=70}
log() { echo "[$(date '+%F %T')] SHM GUARD $*" >> $R/logs/chain.log; }
free_gb() { df -BG --output=avail /dev/shm | tail -1 | tr -dc 0-9; }
paused=()
chunks() { for p in $(pgrep -u $USER -x diamond); do   # running Run 2 chunk DIAMONDs, oldest first
             [[ $(readlink /proc/$p/cwd 2>/dev/null) == $R/* ]] || continue
             tr '\0' ' ' < /proc/$p/cmdline 2>/dev/null | grep -q -- '-t /dev/shm' || continue
             [[ $(awk '{print $3}' /proc/$p/stat) == T ]] && continue
             [[ $(readlink /proc/$p/exe 2>/dev/null) == *bash ]] && continue   # still waiting at the bin/diamond gate
             echo "$(awk '{print $22}' /proc/$p/stat) $p"; done | sort -n | awk '{print $2}'; }
log "started (pause below ${LOW} GB free, resume above ${HIGH} GB)"
while pgrep -u $USER -f 'followup_run2\.sh' > /dev/null || (( ${#paused[@]} > 0 )); do
  live=(); for p in "${paused[@]}"; do kill -0 $p 2>/dev/null && live+=($p); done; paused=("${live[@]}")
  f=$(free_gb)
  if (( f < LOW )); then
    p=$(chunks | tail -1)
    if [[ -n $p ]]; then kill -STOP $p; paused+=($p); log "/dev/shm ${f} GB free: paused chunk pid $p (${#paused[@]} paused)"; fi
  elif (( f > HIGH && ${#paused[@]} > 0 )); then
    p=${paused[0]}; kill -CONT $p; paused=("${paused[@]:1}"); log "/dev/shm ${f} GB free: resumed chunk pid $p (${#paused[@]} paused)"
  fi
  sleep 30
done
log "exiting"
