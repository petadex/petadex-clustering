#!/bin/bash
# Pass C: why is a 30% centroid a singleton? Align every 30% singleton centroid (and an equal-size random sample of
# non-singleton 30% centroids as a control) against all 30% centroids of its domain, then classify the best neighbour.
#   classes: A id>=30 & query cover>=90 | B id>=30 & cover 50-90 | C id>=30 & cover<50 | D best id<30 | E no hit
R=/watson/rnalab/dzhu/petadex-clustering/run2; ROOT=$(dirname $(dirname $(dirname $(readlink -f $0)))); OUT=$ROOT/data/diagnostics
W=${WORK:-/tmp/pairwise_work}; mkdir -p $W; export PATH=/watson/rnalab/dzhu/.conda/envs/unid-clustering/bin:$PATH
DIA=/watson/rnalab/dzhu/bin/diamond; T=${THREADS:-32}
: > $OUT/pairwise_30.tsv
for d in $(cut -f1 $R/L30/counts.tsv); do
  cat $R/L30/reps/*/${d}_*.fa > $W/$d.reps.fa
  awk -F'\t' '$1!=p{ if(n) print p"\t"n; p=$1; n=0 } {n++} END{ if(n) print p"\t"n }' $R/L30/$d.all.tsv > $W/$d.sizes
  awk -F'\t' '$2==1{print $1}' $W/$d.sizes > $W/$d.single.ids
  ns=$(wc -l < $W/$d.single.ids)
  awk -F'\t' '$2>1{print $1}' $W/$d.sizes | shuf -n $ns --random-source=<(yes 7) > $W/$d.ctrl.ids
  cat $W/$d.single.ids $W/$d.ctrl.ids > $W/$d.q.ids
  seqtk subseq $W/$d.reps.fa $W/$d.q.ids > $W/$d.q.fa
  $DIA makedb --in $W/$d.reps.fa -d $W/$d.db --threads $T --quiet >/dev/null 2>&1
  $DIA blastp -d $W/$d.db -q $W/$d.q.fa --more-sensitive -k 12 -e 1e-3 --ext full --comp-based-stats 0 --masking 0 \
        -f 6 qseqid sseqid pident qcovhsp scovhsp bitscore --threads $T --quiet -o $W/$d.hits >/dev/null 2>&1
  LC_ALL=C awk -F'\t' -v d=$d 'FILENAME==ARGV[1]{ s[$1]=1; next } FILENAME==ARGV[2]{ c[$1]=1; next }
     $1!=$2 { q=$1; seen[q]=1; if($3>=30 && $4>=90) A[q]=1; if($3>=30 && $4>=50) B[q]=1; if($3>=30) C[q]=1 }
     END{ for(q in s){ cl=(q in A)?"A":(q in B)?"B":(q in C)?"C":(q in seen)?"D":"E"; n[substr(q,1,2)"\tsingleton\t"cl]++ }
          for(q in c){ cl=(q in A)?"A":(q in B)?"B":(q in C)?"C":(q in seen)?"D":"E"; n[substr(q,1,2)"\tcontrol\t"cl]++ }
          for(k in n) print d"\t"k"\t"n[k] }' $W/$d.single.ids $W/$d.ctrl.ids $W/$d.hits >> $OUT/pairwise_30.tsv
  echo "$d done $(date +%T)" >> $OUT/diag.log
  rm -f $W/$d.db.dmnd $W/$d.hits
done
sed -i '1i domain\tsource\tgroup\tclass\tn' $OUT/pairwise_30.tsv; echo DONE > $OUT/diag_C.done
