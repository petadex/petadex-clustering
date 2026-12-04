#!/bin/bash
# Runs Benjamin's unid/ steps 1-15 for one domain, in order, from the unid30/ directory (as his scripts expect:
# cfg.sh in cwd, ../domains). Steps 5/9 (hard-coded to his 11 domain names) and the array jobs 6/10 are driven here
# with the same split sizes; every other step is his script, unchanged.
set -euo pipefail
R=/watson/rnalab/dzhu/petadex-clustering/unid30_run
export PATH=$R/bin:$R/unid:/watson/rnalab/dzhu/.conda/envs/unid-clustering/bin:$PATH
export LC_ALL=C
d=$1
cd $R/unid30
source cfg.sh
line=$(grep -nx "$d" ../domains | cut -d: -f1)
log() { echo "[$(date '+%F %T')] $d $*" | tee -a $R/logs/progress.log; }
step() { local n=$1; shift; local t0=$SECONDS; "$@" > $R/logs/$d.$n.log 2>&1; log "step $n done $((SECONDS-t0))s"; }
nseq() { if [[ -s $1 ]]; then grep -c '^>' "$1" || true; else echo 0; fi; }

log "begin (line $line)"
step 1 ../unid/1-cluster-pazy.sh $d
step 2 ../unid/2-map-nr-vs-pazy.sh $d
step 3 ../unid/3-cluster-nr.sh $d
step 4 ../unid/4-mapback-logan-lin.sh $d

# step 5 (split, sizes as in 5-split.sh via cfg.sh)
case $d in amidase-signature) s5=$split_amidase;; abhydrolase|betalactamase|trypsin-like) s5=$split_abhydrolase;; *) s5=$split_arylesterase;; esac
rm -rf split-$d
if [[ $(nseq logan_vs_nr_$d.unmapped.faa) -gt 0 ]]; then
  split-fasta logan_vs_nr_$d.unmapped.faa $s5 split-$d seqs > $R/logs/$d.5.log 2>&1
  # step 6 over every split file of this domain
  t0=$SECONDS
  for f in split-$d/seqs_*.fasta; do i=${f##*_}; i=${i%.fasta}; ../unid/6.sh $line $i >> $R/logs/$d.6.log 2>&1; done
  log "step 6 done $((SECONDS-t0))s ($(ls split-$d/seqs_*.fasta | wc -l) chunks)"
else
  mkdir -p split-$d; : > split-$d/out_0; log "step 5/6 skipped: no Logan left after step 4"
fi
step 7 ../unid/7-get-unmapped2.sh $d

if [[ $(nseq logan_vs_nr_$d.unmapped2.faa) -gt 0 ]]; then
  step 8 ../unid/8-linclust.sh $d
  # the reps line that 8-linclust.sh has commented out; step 9 needs this file
  seqtk subseq logan_vs_nr_$d.unmapped2.faa <(cut -f1 logan_vs_nr_$d.unmapped2.clust | uniq) > logan_vs_nr_$d.unmapped2.clust.reps.faa
  # step 9 (split, sizes as in 9-split.sh); clear step-6 outputs so 11-concat only sees step-10 alignments
  case $d in amidase-signature) s9=5000000;; betalactamase) s9=50000000;; *) s9=5000000000;; esac
  rm -rf split-$d
  split-fasta logan_vs_nr_$d.unmapped2.clust.reps.faa $s9 split-$d seqs > $R/logs/$d.9.log 2>&1
  t0=$SECONDS
  for f in split-$d/seqs_*.fasta; do i=${f##*_}; i=${i%.fasta}; ../unid/10.sh $line $i >> $R/logs/$d.10.log 2>&1; done
  log "step 10 done $((SECONDS-t0))s ($(ls split-$d/seqs_*.fasta | wc -l) chunks)"
  step 11 ../unid/11-concat.sh $d
  step 12 ../unid/12-gvc.sh $d
  step 13 ../unid/13-merge.sh $d
else
  : > logan_vs_nr_$d.unmapped2.clust; : > logan_vs_nr_$d.unmapped2.clust_merged; log "steps 8-13 skipped: no Logan left after step 6"
fi
step 14 ../unid/14-merge-all.sh $d
mkdir -p reps/pazy reps/nr reps/logan
step 15 ../unid/15-get-reps.sh $d
n_in=$(( $(nseq $data_dir/pazy/${d}_pazy_catalytic_domains.fa) + $(nseq $data_dir/nr/${d}_blastnr_catalytic_domains.fa) + $(nseq $data_dir/logan/${d}_logan_catalytic_domains.fa) ))
log "done: input $n_in, all.tsv rows $(wc -l < $d.all.tsv), members $(cut -f2 $d.all.tsv | sort -u | wc -l), clusters $(cut -f1 $d.all.tsv | sort -u | wc -l)"
