#!/usr/bin/env bash
# Driver: Run 2 L30 centroids -> ESM C 600M embeddings on an iGEM g5.2xlarge -> UMAP + figures on watson.
# Launch through watchjob (one watcher for the whole pipeline). Resumable: skips upload/launch if
# S3 already has DONE, re-polls an instance id already in fulllength/instance_id.txt if it is still alive.
set -euo pipefail
cd "$(dirname "$0")/.."
export AWS_PROFILE=igem-dennis AWS_REGION=us-east-1 AWS_DEFAULT_REGION=us-east-1
B=s3://automated-metadata/embedding-umap/l30_full_v1
say() { echo "[$(TZ=America/New_York date '+%F %T %Z')] $*"; }

aws sts get-caller-identity >/dev/null || { say "AWS SSO session expired: run 'aws sso login --profile igem-dennis'"; exit 3; }

if aws s3 ls $B/status/DONE >/dev/null 2>&1; then
  say "DONE marker already on S3; skipping launch"
else
  state=none
  [[ -s fulllength/instance_id.txt ]] && state=$(aws ec2 describe-instances --instance-ids "$(cat fulllength/instance_id.txt)" \
      --query 'Reservations[0].Instances[0].State.Name' --output text 2>/dev/null || echo none)
  if [[ $state != pending && $state != running ]]; then
    aws s3 cp fulllength/inputs_full.faa $B/inputs.faa --only-show-errors
    aws s3 cp ec2/embed_esmc.py $B/embed_esmc.py --only-show-errors
    # same launch spec as the 2026-10-30 hit-space run (CloudTrail RunInstances of i-0b39fb8a59defafb3),
    # tried across the default VPC's subnets because g5 capacity varies by AZ (1d was out on 2026-11-05)
    : > fulllength/instance_id.txt
    for SUB in subnet-0f7c9ab9affdbed92 subnet-09247051a39d1bf88 subnet-0ecc8cbad699ca526 \
               subnet-003535ba7a24c5382 subnet-0247b8e8562d8a8dd; do      # 1a 1b 1c 1f 1d
      if aws ec2 run-instances --image-id ami-0f964da32f9793d2b --instance-type g5.2xlarge --count 1 \
        --subnet-id $SUB --security-group-ids sg-0246b58f19557bf12 \
        --iam-instance-profile Name=emb-umap-ec2 --instance-initiated-shutdown-behavior terminate \
        --block-device-mappings '[{"DeviceName":"/dev/xvda","Ebs":{"VolumeSize":100,"VolumeType":"gp3","DeleteOnTermination":true}}]' \
        --tag-specifications 'ResourceType=instance,Tags=[{Key=Name,Value=emb-umap-l30-full},{Key=project,Value=emb-umap}]' \
                             'ResourceType=volume,Tags=[{Key=project,Value=emb-umap}]' \
        --user-data file://fulllength/userdata_full.sh --query 'Instances[0].InstanceId' --output text > fulllength/instance_id.txt 2> work/launch_full.err
      then break; fi
      say "no launch in $SUB: $(grep -o 'InsufficientInstanceCapacity\|[A-Za-z]*Exception\|[A-Za-z]*Error' work/launch_full.err | head -1)"
      grep -q InsufficientInstanceCapacity work/launch_full.err || { cat work/launch_full.err; exit 4; }
    done
    [[ -s fulllength/instance_id.txt ]] || { say "no g5.2xlarge capacity in any AZ"; exit 5; }
    say "launched $(cat fulllength/instance_id.txt)"
  else
    say "re-attaching to $(cat fulllength/instance_id.txt) ($state)"
  fi
  ID=$(cat fulllength/instance_id.txt)
  for i in $(seq 480); do           # 4 h ceiling (instance self-terminates at 3 h)
    aws s3 ls $B/status/DONE >/dev/null 2>&1 && break
    st=$(aws ec2 describe-instances --instance-ids "$ID" --query 'Reservations[0].Instances[0].State.Name' --output text 2>/dev/null || echo unknown)
    if [[ $st == terminated || $st == shutting-down || $st == stopped ]]; then
      sleep 60; aws s3 ls $B/status/DONE >/dev/null 2>&1 && break
      aws s3 cp $B/logs/boot.log fulllength/boot.log --only-show-errors || true
      say "instance $st without DONE; boot log in fulllength/boot.log"; exit 1
    fi
    (( i % 10 == 0 )) && say "waiting ($st)"
    sleep 30
  done
  aws s3 ls $B/status/DONE >/dev/null 2>&1 || { say "timeout waiting for DONE"; exit 2; }
fi

say "embeddings done: $(aws s3 cp $B/status/DONE - 2>/dev/null)"
aws s3 sync $B/out fulllength/out --only-show-errors
aws s3 cp $B/logs/boot.log fulllength/boot.log --only-show-errors || true
say "UMAP fit"
conda run --no-capture-output -n umapviz python -u fulllength/umap_full.py
say "PIPELINE DONE"
