#!/bin/bash
# Exact-duplicate sequences in the clustering input (run2/input90), per CATH domain.
# Writes data/diagnostics/distinct_sequences_by_domain.tsv: domain, cores, distinct sequences (all sources),
# distinct PAZy + NR, distinct Logan. Distinct counts are per domain; their sum is an upper bound for the whole input.
# About 7 min on watson (in-memory sort, 5 domains at a time, up to ~250 GB RAM).
set -euo pipefail
ROOT=$(cd "$(dirname "$0")/../.." && pwd)
IN=$ROOT/run2/input90; OUT=$ROOT/data/diagnostics; TMP=$(mktemp -d); trap 'rm -rf $TMP' EXIT
export IN TMP
one() {
  d=$1
  seqs() { awk '/^>/{if(s!="")print s; s=""; next}{s=s $0} END{if(s!="")print s}' "$@"; }
  n=$(cat $IN/pazy/${d}_*.fa $IN/nr/${d}_*.fa $IN/logan/${d}_*.fa | grep -c '^>')
  all=$(seqs $IN/pazy/${d}_*.fa $IN/nr/${d}_*.fa $IN/logan/${d}_*.fa | LC_ALL=C sort -u -S 50G --parallel=16 -T $TMP | wc -l)
  kn=$(seqs $IN/pazy/${d}_*.fa $IN/nr/${d}_*.fa | LC_ALL=C sort -u -S 4G -T $TMP | wc -l)
  lg=$(seqs $IN/logan/${d}_*.fa | LC_ALL=C sort -u -S 50G --parallel=16 -T $TMP | wc -l)
  printf '%s\t%s\t%s\t%s\t%s\n' $d $n $all $kn $lg
}
export -f one
{ printf 'domain\tcores\tdistinct_all\tdistinct_pazy_nr\tdistinct_logan\n'
  cat $ROOT/run2/domains | xargs -P 5 -I{} bash -c 'one {}'; } > $OUT/distinct_sequences_by_domain.tsv.tmp
mv $OUT/distinct_sequences_by_domain.tsv.tmp $OUT/distinct_sequences_by_domain.tsv
awk -F'\t' 'NR>1{c+=$2;a+=$3} END{printf "cores %d, distinct %d (%.1f%% exact copies)\n",c,a,100*(c-a)/c}' $OUT/distinct_sequences_by_domain.tsv
