#!/usr/bin/env bash
# Assemble release products and check them against the inputs.
set -euo pipefail
ROOT=${ROOT:-/watson/rnalab/dzhu/petadex-clustering}
OUT=$ROOT/results
mkdir -p $OUT
python3 -I "$(dirname "$(readlink -f "$0")")/build_products.py" | tee $OUT/summary.log

# --- checks ---
N_IN=$(awk -F'\t' 'NR>1{s+=$2+$3+$4} END{print s}' $OUT/summary_by_component.tsv)
N_H=$(( $(wc -l < $OUT/hierarchy.tsv) - 1 ))
EXPECT=${EXPECT:-$((503 + 6764617 + 291922243))}
for lvl in 90 60 30; do
  a=$(grep -c '^>' $OUT/centroids_$lvl.faa); b=$(( $(wc -l < $OUT/cluster_stats_$lvl.tsv) - 1 ))
  [[ $a -eq $b ]] || { echo "CHECK FAIL: centroids_$lvl.faa=$a vs cluster_stats_$lvl=$b"; exit 1; }
done
[[ $N_H -eq $EXPECT && $N_IN -eq $EXPECT ]] || { echo "CHECK FAIL: hierarchy=$N_H summary=$N_IN expected=$EXPECT"; exit 1; }
echo "checks passed: $N_H domains, every one placed at 90/60/30" | tee -a $OUT/summary.log

( cd $OUT && md5sum *.faa *.tsv > MD5SUMS )
