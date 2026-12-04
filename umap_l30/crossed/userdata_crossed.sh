#!/usr/bin/env bash
# g5.2xlarge boot script, crossed model x input test for the atlas-vs-L30 comparison:
#   1. ESM-2 t30 150M (fair-esm, the atlas's own embed_families.py, unchanged) on the 65,769 L30 cores
#   2. ESM C 600M (embed_esmc.py, as the L30 run) on the 64,730 atlas family representatives
# Two venvs: fair-esm and EvolutionaryScale esm both install the module `esm`.
# Cost guards: 3 h shutdown timer + shutdown-behaviour=terminate. Done/failed are reported by the
# watson-side watchjob (DONE marker / instance gone); only the kernel OOM kill is pushed from here.
set -uo pipefail
B=s3://automated-metadata/embedding-umap/crossed_v1
export AWS_REGION=us-east-1 AWS_DEFAULT_REGION=us-east-1 HOME=/root
T0=$SECONDS; exec >> /var/log/emb-boot.log 2>&1
say() { echo "[$(date '+%F %T')] $*"; }
dur() { local s=$((SECONDS - T0)); printf '%dh%02dm' $((s / 3600)) $((s % 3600 / 60)); }
TOPIC=$(aws ssm get-parameter --name /pmd-v260701/ntfy_topic --with-decryption --query Parameter.Value --output text 2>/dev/null)
notify() { [[ -n ${TOPIC:-} ]] && curl -s -m 20 -o /dev/null -H "Title: $1" -H "Priority: ${3:-3}" -d "$2" "https://ntfy.sh/$TOPIC"; }
up() { aws s3 cp /var/log/emb-boot.log $B/logs/boot.log --only-show-errors; }
fail() { say "FAILED: $1"; up; shutdown -h now; exit 1; }

shutdown -h +180
say "boot $(uname -r)"
nvidia-smi -L || fail "no GPU visible"
W=/mnt/emb; mkdir -p $W; cd $W
for f in l30_reps.csv atlas_reps.faa embed_families.py embed_esmc.py; do
  aws s3 cp $B/in/$f . --only-show-errors || fail "download $f"; done

curl -LsSf https://astral.sh/uv/install.sh | env UV_INSTALL_DIR=/usr/local/bin sh || fail "uv install"
uv venv -q -p 3.12 /opt/esmc || fail "venv esmc"
VIRTUAL_ENV=/opt/esmc uv pip install -q torch --index-url https://download.pytorch.org/whl/cu124 || fail "torch esmc"
VIRTUAL_ENV=/opt/esmc uv pip install -q esm==3.4.2 numpy || fail "esm"
uv venv -q -p 3.12 /opt/esm2 || fail "venv esm2"
VIRTUAL_ENV=/opt/esm2 uv pip install -q torch --index-url https://download.pytorch.org/whl/cu124 || fail "torch esm2"
VIRTUAL_ENV=/opt/esm2 uv pip install -q fair-esm==2.0.0 numpy || fail "fair-esm"
say "envs ready ($(dur))"

mkdir -p out_esm2_l30 out_esmc_atlas
( while sleep 300; do aws s3 sync --only-show-errors $W/out_esm2_l30 $B/out_esm2_l30
    aws s3 sync --only-show-errors $W/out_esmc_atlas $B/out_esmc_atlas; up; done ) &
( base=$(awk '/^oom_kill /{print $2}' /proc/vmstat); while sleep 30; do
    n=$(awk '/^oom_kill /{print $2}' /proc/vmstat)
    (( n > base )) && { notify "crossed-embed: OOM kill" "kernel OOM killer fired on the embedding instance after $(dur)" 5; base=$n; }
  done ) &
export PYTORCH_CUDA_ALLOC_CONF=expandable_segments:True

# smoke tests, both models, before any full run
head -65 l30_reps.csv > smoke.csv
/opt/esm2/bin/python -u embed_families.py --input smoke.csv --output smoke_esm2.npz --batch_size 64 || fail "esm2 smoke"
EMB_LIMIT=64 EMB_CHUNK=64 /opt/esmc/bin/python -u embed_esmc.py atlas_reps.faa smoke_esmc || fail "esmc smoke"
say "smoke tests passed ($(dur))"

say "ESM-2 on L30 start"
/opt/esm2/bin/python -u embed_families.py --input l30_reps.csv --output out_esm2_l30/l30_esm2.npz --batch_size 64 \
  || fail "embed_families.py exit $?"
aws s3 sync --only-show-errors $W/out_esm2_l30 $B/out_esm2_l30
say "ESM-2 on L30 done ($(dur)); ESM C on atlas start"
/opt/esmc/bin/python -u embed_esmc.py atlas_reps.faa out_esmc_atlas || fail "embed_esmc.py exit $?"
aws s3 sync --only-show-errors $W/out_esmc_atlas $B/out_esmc_atlas
up
aws s3 cp - $B/status/DONE --only-show-errors <<< "elapsed=$(dur)"
say "DONE ($(dur))"; up
shutdown -h now
