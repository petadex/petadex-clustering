#!/usr/bin/env bash
# One-off: finish C003's 90 % level from the saved tier-3 leftovers (work/C003/L90/tmp/left_3.fa).
# The first attempt's `diamond cluster` on these 9,051,662 Logan cores was SIGKILLed in round 2
# (all-vs-all on 3.04M round-1 representatives, "Computing alignments"); CLUSTER_EXTRA limits that stage.
# Mirrors the tail of tiered_level() in cluster_pipeline.sh, including its invariant check.
set -euo pipefail
T=${T:-150}
MEM=${MEM:-300}
CLUSTER_EXTRA=${CLUSTER_EXTRA:-}
ROOT=/watson/rnalab/dzhu/petadex-clustering
IN=/watson/rnalab/tquigley/petadex.v260701/dataset_generation/7_petadex_clustering/output
DM=/watson/rnalab/dzhu/bin/diamond
od=$ROOT/work/C003/L90
log() { echo "[$(date '+%F %T')] resume $*" | tee -a $ROOT/logs/pipeline.log; }
nseq() { if [[ -s $1 ]]; then grep -c '^>' "$1" || true; else echo 0; fi; }

[[ -f $od/.done ]] && { log "C003 L90 already done"; exit 0; }
[[ -s $od/tmp/left_3.fa && -s $od/tmp/assign_3.tsv ]] || { log "FAIL: saved tier-3 state missing"; exit 1; }
grep -q '^assign_t3' $od/steps.tsv || { log "FAIL: assign_t3 not recorded"; exit 1; }
grep -q '^cluster_t3' $od/steps.tsv && { log "FAIL: cluster_t3 already recorded, state unclear"; exit 1; }

# members.tsv must already hold tiers 1-2 (every PAZy + nr core) plus the tier-3 assignments
expect=$(( $(nseq $IN/plasticome_catalytic_domain_per_component/petadex-plasticome.v260701.catalytic_domain.C003.fastaa) \
         + $(nseq $IN/nr_catalytic_domain_per_component/petadex-nr.v260701.catalytic_domain.C003.fastaa) \
         + $(wc -l < $od/tmp/assign_3.tsv) ))
have=$(wc -l < $od/members.tsv)
[[ $have -eq $expect ]] || { log "FAIL: members.tsv has $have rows, expected $expect"; exit 1; }

left=$od/tmp/left_3.fa
nl=$(nseq $left)
log "C003 L90 cluster_t3 on $nl leftovers, T=$T MEM=${MEM}G extra='$CLUSTER_EXTRA'"
rm -rf $od/tmp/diamond-tmp-* $od/tmp/cluster_3.tsv
t0=$SECONDS
$DM cluster -d $left -o $od/tmp/cluster_3.tsv --approx-id 90 --member-cover 90 $CLUSTER_EXTRA -p $T -M ${MEM}G \
  -t $od/tmp > $od/tmp/cluster_3.log 2>&1
awk -F'\t' -v OFS='\t' '{print $2,$1}' $od/tmp/cluster_3.tsv >> $od/members.tsv
cut -f1 $od/tmp/cluster_3.tsv | sort -u > $od/tmp/cent_3.ids
awk 'NR==FNR{a[">"$1];next} /^>/{p=($1 in a)} p' $od/tmp/cent_3.ids $left >> $od/centroids.fa
echo -e "cluster_t3\t$nl\t$(wc -l < $od/tmp/cent_3.ids)\t$((SECONDS-t0))" >> $od/steps.tsv

# same invariant as tiered_level: every input sequence exactly once
nin=0
for f in $IN/plasticome_catalytic_domain_per_component/*.C003.fastaa $IN/nr_catalytic_domain_per_component/*.C003.fastaa \
         $IN/logan_catalytic_domain_per_component/*.C003.fastaa; do nin=$((nin + $(nseq $f))); done
nm=$(wc -l < $od/members.tsv); nu=$(cut -f1 $od/members.tsv | sort -u -S 20G --parallel=16 | wc -l)
if [[ $nin -ne $nm || $nm -ne $nu ]]; then log "INVARIANT FAIL C003 L90: inputs=$nin rows=$nm unique=$nu"; exit 1; fi
rm -rf $od/tmp
touch $od/.done
log "C003 L90 done: $(nseq $od/centroids.fa) centroids, cluster_t3 $((SECONDS-t0))s"
