#!/usr/bin/env bash
# Validate one per-component catalytic-domain FASTA: prints  file comp n bad_len bad_comp empty dup_ids min_len mean_len max_len
f=$1
comp=$(basename "$f" | grep -oE 'C[0-9]{3}')
awk -v comp="$comp" -v f="$(basename $f)" '
/^>/ { h=substr($0,2); n++; split(h,a,"|"); s=a[4]; e=a[5];
       if (a[6]!=comp || length(a)!=6) bc++;
       if (h in seen) dup++; seen[h]=1; next }
{ L=length($0); if (L==0) emp++; if (L!=e-s+1) bl++; tot+=L; if(min==""||L<min)min=L; if(L>max)max=L }
END { printf "%s\t%s\t%d\t%d\t%d\t%d\t%d\t%d\t%.1f\t%d\n", f, comp, n, bl, bc, emp, dup, min, tot/n, max }' "$f"
