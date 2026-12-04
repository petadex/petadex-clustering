#!/usr/bin/env bash
# g5.2xlarge boot script: ESM C 600M embeddings of the FULL-LENGTH Run 2 L30 centroids (65,769), then upload and terminate.
# Ephemeral: state lives in S3, local disk is scratch. Cost guards = a hard shutdown timer plus
# shutdown-behaviour=terminate on the instance, so a hang still ends in a terminated instance.
set -uo pipefail
B=s3://automated-metadata/embedding-umap/l30_full_v1
export AWS_REGION=us-east-1 AWS_DEFAULT_REGION=us-east-1 HOME=/root
T0=$SECONDS; exec >> /var/log/emb-boot.log 2>&1
say() { echo "[$(date '+%F %T')] $*"; }
dur() { local s=$((SECONDS - T0)); printf '%dh%02dm' $((s / 3600)) $((s % 3600 / 60)); }
TOPIC=$(aws ssm get-parameter --name /pmd-v260701/ntfy_topic --with-decryption --query Parameter.Value --output text 2>/dev/null)
notify() {  # title, message, priority — job name / state / run time / exit code only, never data
  [[ -n ${TOPIC:-} ]] && curl -s -m 20 -o /dev/null -H "Title: $1" -H "Priority: ${3:-3}" -d "$2" "https://ntfy.sh/$TOPIC"
}
fail() { say "FAILED: $1"; aws s3 cp /var/log/emb-boot.log $B/logs/boot.log --only-show-errors
         shutdown -h now; exit 1; }

shutdown -h +180     # cost guard: 3 h ceiling per boot
say "boot $(uname -r)"
nvidia-smi -L || fail "no GPU visible"

W=/mnt/emb; mkdir -p $W; cd $W
aws s3 cp $B/inputs.faa . --only-show-errors || fail "input download"
aws s3 cp $B/embed_esmc.py . --only-show-errors || fail "script download"

if [[ ! -x /opt/venv/bin/python ]]; then
  curl -LsSf https://astral.sh/uv/install.sh | env UV_INSTALL_DIR=/usr/local/bin sh || fail "uv install"
  uv venv -q -p 3.12 /opt/venv || fail "venv"
  VIRTUAL_ENV=/opt/venv uv pip install -q torch --index-url https://download.pytorch.org/whl/cu124 || fail "torch"
  VIRTUAL_ENV=/opt/venv uv pip install -q esm==3.4.2 numpy || fail "esm"
fi
say "env ready ($(dur))"

# progress + partial results every 5 min, so an interrupted run loses at most one chunk
( while sleep 300; do aws s3 sync --only-show-errors $W/out $B/out
    aws s3 cp /var/log/emb-boot.log $B/logs/boot.log --only-show-errors; done ) &

# GPU/host OOM alert (standing rule): the kernel counter, not a guess
( base=$(awk '/^oom_kill /{print $2}' /proc/vmstat); while sleep 30; do
    n=$(awk '/^oom_kill /{print $2}' /proc/vmstat)
    (( n > base )) && { notify "esmc-l30-full: OOM kill" "kernel OOM killer fired on the embedding instance after $(dur)" 5; base=$n; }
  done ) &

export PYTORCH_CUDA_ALLOC_CONF=expandable_segments:True
# smoke test first: catches a wrong call signature or an OOM in seconds, not after a full chunk
EMB_LIMIT=64 EMB_CHUNK=64 /opt/venv/bin/python -u embed_esmc.py inputs.faa smoke || fail "smoke test"
say "smoke test passed ($(dur))"

say "embedding start"
/opt/venv/bin/python -u embed_esmc.py inputs.faa out; rc=$?
aws s3 sync --only-show-errors $W/out $B/out
aws s3 cp /var/log/emb-boot.log $B/logs/boot.log --only-show-errors
(( rc != 0 )) && fail "embed_esmc.py exit $rc"

n=$(ls $W/out/emb_*.npy 2>/dev/null | wc -l)
aws s3 cp - $B/status/DONE --only-show-errors <<< "chunks=$n elapsed=$(dur)"
say "DONE $n chunks ($(dur))"
shutdown -h now
