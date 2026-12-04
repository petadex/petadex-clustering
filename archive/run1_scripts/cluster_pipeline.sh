#!/usr/bin/env bash
# PETadex catalytic-core priority clustering (petadex.v260701, Thomas's 7_petadex_clustering inputs).
#
# Per CATH component (46), at each identity level L in 90 -> 60 -> 30:
#   tiers are clustered in priority order PAZy (PL) -> nr (NR) -> Logan (LG):
#     tier k is first assigned to the existing centroids (blastp, best hit, approx-id L, member cover 90);
#     the unassigned rest is clustered (diamond cluster, approx-id L, member cover 90) and its
#     centroids are appended to the centroid set.
#   Level 90 input = catalytic-core domains; level 60 input = the 90 centroids; level 30 = the 60 centroids.
#   Control: 90 centroids clustered straight to 30 with the same tiering.
# Resumable: every finished step leaves a .done marker.
set -euo pipefail

T=${T:-192}                 # threads
MEM=${MEM:-400}             # diamond cluster memory limit, GB
COV=90                      # uni-directional (member) coverage, as agreed with Benjamin
ROOT=${ROOT:-/watson/rnalab/dzhu/petadex-clustering}
IN=${IN:-/watson/rnalab/tquigley/petadex.v260701/dataset_generation/7_petadex_clustering/output}
DM=/watson/rnalab/dzhu/bin/diamond
WORK=$ROOT/work
mkdir -p $WORK $ROOT/logs

log() { echo "[$(date '+%F %T')] w${WID:-1} $*" | tee -a $ROOT/logs/pipeline.log; }
nseq() { if [[ -s $1 ]]; then grep -c '^>' "$1" || true; else echo 0; fi; }

# assignment sensitivity per level (diamond cluster picks its own cascade internally)
assign_mode() { case $1 in 90) echo ${ASSIGN90:---fast};; 60) echo --sensitive;; 30) echo --more-sensitive;; esac; }

# pull records whose ID is listed in $1 out of fasta $2
fasta_subset() { awk 'NR==FNR{a[">"$1];next} /^>/{p=($1 in a)} p' "$1" "$2"; }

# assign_tier <query.fa> <outdir> <k> <L> <n>: best-hit assignment of a tier to the current centroids.
# Large tiers are split round-robin into SPLIT_P chunks run as parallel DIAMOND processes: on highly
# repetitive families (C003) a single process spends hours with most threads idle on a few huge seed buckets.
assign_tier() {
  local q=$1 od=$2 k=$3 L=$4 n=$5
  local args="$(assign_mode $L) --approx-id $L --query-cover $COV -k1 --max-hsps 1 -f 6 qseqid sseqid"
  if [[ $n -le ${SPLIT_MIN:-500000} ]]; then
    $DM blastp -q "$q" -d $od/tmp/cent -o $od/tmp/assign_$k.tsv --un $od/tmp/left_$k.fa --unfmt fasta \
      $args -p $T -t $od/tmp > $od/tmp/assign_$k.log 2>&1
    return
  fi
  local P=${SPLIT_P:-40} sd=$od/tmp/split_$k
  mkdir -p $sd
  awk -v P=$P -v d=$sd '/^>/{f=sprintf("%s/q%03d.fa", d, (i++)%P)} {print > f}' "$q"
  ls $sd/q*.fa | xargs -P $P -I{} sh -c \
    "$DM blastp -q {} -d $od/tmp/cent -o {}.tsv --un {}.un --unfmt fasta $args -p $(( (T + P - 1) / P )) -t $sd > {}.log 2>&1"
  cat $sd/q*.fa.tsv > $od/tmp/assign_$k.tsv
  cat $sd/q*.fa.un > $od/tmp/left_$k.fa
  cat $sd/q*.fa.log > $od/tmp/assign_$k.log
  rm -rf $sd
}

# tiered_level  <outdir> <L> <tier1.fa> <tier2.fa> <tier3.fa>
#   writes <outdir>/members.tsv (member \t centroid, every input seq exactly once, centroids map to self)
#          <outdir>/centroids.fa
#          <outdir>/steps.tsv    (step, n_in, n_out, wall_s)
tiered_level() {
  local od=$1 L=$2; shift 2
  [[ -f $od/.done ]] && return 0
  rm -rf $od; mkdir -p $od/tmp
  : > $od/members.tsv; : > $od/centroids.fa; : > $od/steps.tsv
  local k=0 tier
  for tier in "$@"; do
    k=$((k+1))
    local n; n=$(nseq "$tier"); [[ $n -eq 0 ]] && continue
    local left=$tier t0
    if [[ -s $od/centroids.fa ]]; then
      t0=$SECONDS
      $DM makedb --in $od/centroids.fa -d $od/tmp/cent -p $T > $od/tmp/makedb_$k.log 2>&1
      assign_tier "$tier" $od $k $L $n
      cut -f1,2 $od/tmp/assign_$k.tsv >> $od/members.tsv
      echo -e "assign_t$k\t$n\t$(wc -l < $od/tmp/assign_$k.tsv)\t$((SECONDS-t0))" >> $od/steps.tsv
      left=$od/tmp/left_$k.fa
    fi
    local nl; nl=$(nseq "$left"); [[ $nl -eq 0 ]] && continue
    t0=$SECONDS
    $DM cluster -d "$left" -o $od/tmp/cluster_$k.tsv --approx-id $L --member-cover $COV -p $T -M ${MEM}G \
      -t $od/tmp > $od/tmp/cluster_$k.log 2>&1
    # diamond cluster: centroid \t member  -> member \t centroid
    awk -F'\t' -v OFS='\t' '{print $2,$1}' $od/tmp/cluster_$k.tsv >> $od/members.tsv
    cut -f1 $od/tmp/cluster_$k.tsv | sort -u > $od/tmp/cent_$k.ids
    fasta_subset $od/tmp/cent_$k.ids "$left" >> $od/centroids.fa
    echo -e "cluster_t$k\t$nl\t$(wc -l < $od/tmp/cent_$k.ids)\t$((SECONDS-t0))" >> $od/steps.tsv
  done
  # invariant: every input sequence appears exactly once
  local nin=0 f; for f in "$@"; do nin=$((nin + $(nseq "$f"))); done
  local nm nu; nm=$(wc -l < $od/members.tsv); nu=$(cut -f1 $od/members.tsv | sort -u -S 20G --parallel=16 | wc -l)
  if [[ $nin -ne $nm || $nm -ne $nu ]]; then log "INVARIANT FAIL $od: inputs=$nin rows=$nm unique=$nu"; exit 1; fi
  rm -rf $od/tmp
  touch $od/.done
}

# split a centroid fasta into the three source tiers by ID prefix
split_tiers() { local fa=$1 pre=$2
  awk -v p=$pre '/^>/{o=(substr($0,2,2)=="PL")?p".PL.fa":(substr($0,2,2)=="NR")?p".NR.fa":p".LG.fa"} {print > o}' $fa
  touch $pre.PL.fa $pre.NR.fa $pre.LG.fa; }

COMPS=$(ls $IN/plasticome_catalytic_domain_per_component $IN/nr_catalytic_domain_per_component $IN/logan_catalytic_domain_per_component \
        | grep -oE 'C[0-9]{3}' | sort -u)
# largest first: with several workers the biggest components are the critical path
ORDER=$(for c in $COMPS; do echo "$(stat -c %s $IN/*/*.$c.fastaa 2>/dev/null | awk "{s+=\$1} END{print s}") $c"; done | sort -rn | awk '{print $2}')
# several workers may run this script at once (WID=1,2,...); a component belongs to whoever creates its lock
LOCKS=$WORK/.locks; mkdir -p $LOCKS

log "start T=$T MEM=${MEM}G components=$(echo $ORDER | wc -w) diamond=$($DM version | head -1)"
for c in $ORDER; do
  w=$WORK/$c; mkdir -p $w
  [[ -f $w/.done ]] && continue
  mkdir $LOCKS/$c 2>/dev/null || continue
  log "$c begin"
  pl=$IN/plasticome_catalytic_domain_per_component/petadex-plasticome.v260701.catalytic_domain.$c.fastaa
  nr=$IN/nr_catalytic_domain_per_component/petadex-nr.v260701.catalytic_domain.$c.fastaa
  lg=$IN/logan_catalytic_domain_per_component/petadex-logan.v260701.catalytic_domain.$c.fastaa
  for f in pl nr lg; do [[ -f ${!f} ]] || { : > $w/empty.$f.fa; eval "$f=$w/empty.$f.fa"; }; done

  tiered_level $w/L90 90 $pl $nr $lg
  log "$c L90 $(cat $w/L90/steps.tsv | tr '\t\n' ' ;')"
  split_tiers $w/L90/centroids.fa $w/c90
  tiered_level $w/L60 60 $w/c90.PL.fa $w/c90.NR.fa $w/c90.LG.fa
  split_tiers $w/L60/centroids.fa $w/c60
  tiered_level $w/L30 30 $w/c60.PL.fa $w/c60.NR.fa $w/c60.LG.fa
  tiered_level $w/L90to30 30 $w/c90.PL.fa $w/c90.NR.fa $w/c90.LG.fa      # control
  rm -f $w/c90.*.fa $w/c60.*.fa
  log "$c done: c90=$(nseq $w/L90/centroids.fa) c60=$(nseq $w/L60/centroids.fa) c30=$(nseq $w/L30/centroids.fa) c90to30=$(nseq $w/L90to30/centroids.fa)"
  touch $w/.done
done
n_done=$(ls $WORK/*/.done 2>/dev/null | wc -l); n_all=$(echo $ORDER | wc -w)
if [[ $n_done -lt $n_all ]]; then log "worker finished; $n_done/$n_all components done, others still running"; exit 0; fi
mkdir $LOCKS/build 2>/dev/null || exit 0
log "all components clustered"
"$(dirname "$(readlink -f "$0")")/build_products.sh"
log "PIPELINE DONE"
