#!/usr/bin/env bash
# Run 2 L30 centroids (65,769 catalytic cores) -> work/inputs.faa (">domain|ID") + work/meta.tsv
set -euo pipefail
cd "$(dirname "$0")"
R=~/petadex-clustering/run2/L30/reps
: > work/inputs.faa
printf 'id\tdomain\tsource\tcomponent\tlength\n' > work/meta.tsv
for src in pazy nr logan; do
  for f in $R/$src/*_catalytic_domains.fa; do
    dom=$(basename "$f"); dom=${dom%%_*}
    awk -v d="$dom" -v s="$src" -v M=work/meta.tsv '
      function flush(){ if(id!=""){ print ">" d "|" id; print seq; printf "%s\t%s\t%s\t%s\t%d\n", id,d,s,comp,length(seq) >> M } }
      /^>/{ flush(); split(substr($0,2),a,"|"); id=a[1]; comp=a[2]; seq=""; next }
      { seq=seq $0 }
      END{ flush() }' "$f" >> work/inputs.faa
  done
done
n=$(grep -c '>' work/inputs.faa); u=$(grep '>' work/inputs.faa | cut -d'|' -f2 | sort -u | wc -l)
echo "records=$n unique_ids=$u"; [[ $n == 65769 && $u == 65769 ]]
