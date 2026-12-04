#!/usr/bin/env python3
"""Compare the new 30 % centroids (catalytic cores, 2026-10-15) with the old ones (full ORFs, clustered 2026-05-26).

A pair "matches" when identity >= 30 % and the alignment covers >= 80 % of the CATALYTIC CORE (the new sequence):
qcov for new->old, scov for old->new. Coverage of the old full ORF is not required, since the core is a sub-range of it.
"""
import csv
from collections import Counter, defaultdict

B = "/watson/rnalab/dzhu/petadex-clustering/compare_old_c30"
NEW_STATS = "/watson/rnalab/dzhu/petadex-clustering/results/cluster_stats_30.tsv"
ID, COV = 30.0, 80.0

new = {r["centroid"]: r for r in csv.DictReader(open(NEW_STATS), delimiter="\t")}
old = {}
for r in csv.DictReader(open(f"{B}/old.tsv"), delimiter="\t"):
    old[r["centroid_orf_id"]] = r
TOT_NEW = sum(int(r["n_domains"]) for r in new.values())
TOT_OLD = sum(int(r["member_count"]) for r in old.values())


def best_hits(path):
    best = {}
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        q, s, pid, bits = f[0], f[1], float(f[2]), float(f[12])
        qcov, scov = float(f[13]), float(f[14])
        if q not in best or bits > best[q][3]:
            best[q] = (s, pid, (qcov, scov), bits)
    return best


def old_id(hdr):
    return hdr.split("|", 1)[0]


def pct(a, b):
    return f"{100 * a / b:5.1f}%" if b else "  n/a"


out = []
p = out.append

# ---------- new -> old ----------
nb = best_hits(f"{B}/new_vs_old.tsv")
match = {q: v for q, v in nb.items() if v[1] >= ID and v[2][0] >= COV}
p("NEW 30 % centroids -> OLD 30 % centroids  (match = id>=30 and >=80 % of the new core aligned)")
p(f"  new centroids {len(new):,}: any hit (e<=1e-5) {len(nb):,} {pct(len(nb), len(new))}; "
  f"match {len(match):,} {pct(len(match), len(new))}; no hit {len(new) - len(nb):,} {pct(len(new) - len(nb), len(new))}")
dom_match = sum(int(new[q]["n_domains"]) for q in match)
dom_hit = sum(int(new[q]["n_domains"]) for q in nb)
p(f"  domain-weighted: domains under a matching centroid {pct(dom_match, TOT_NEW)}, under any-hit centroid {pct(dom_hit, TOT_NEW)}")

p("  by cluster size (domains under the new centroid):")
bins = [(1, 1), (2, 5), (6, 100), (101, 10_000), (10_001, 10**12)]
for lo, hi in bins:
    ids = [c for c, r in new.items() if lo <= int(r["n_domains"]) <= hi]
    m = sum(1 for c in ids if c in match)
    h = sum(1 for c in ids if c in nb)
    lab = f"{lo}-{hi}" if hi < 10**12 else f">{lo - 1}"
    p(f"    {lab:>12} domains: {len(ids):7,} centroids, match {pct(m, len(ids))}, any hit {pct(h, len(ids))}")
p("  by centroid source:")
for src in ("pazy", "nr", "logan"):
    ids = [c for c, r in new.items() if r["centroid_source"] == src]
    m = sum(1 for c in ids if c in match)
    p(f"    {src:>6}: {len(ids):7,} centroids, match {pct(m, len(ids))}")
idb = Counter()
for q, (s, pid, cov, bits) in nb.items():
    idb[min(int(pid // 10) * 10, 90)] += 1
p("  best-hit identity: " + "  ".join(f"{k}-{k + 9}%:{idb[k]:,}" for k in sorted(idb)))

# splitting: how many new centroids map (match) onto each old centroid
per_old = Counter(old_id(v[0]) for v in match.values())
p(f"  old centroids that receive >=1 matching new centroid: {len(per_old):,} of {len(old):,} {pct(len(per_old), len(old))}")
dist = Counter()
for n in per_old.values():
    dist["1" if n == 1 else "2-5" if n <= 5 else "6-20" if n <= 20 else "21-100" if n <= 100 else ">100"] += 1
p("  new centroids per old centroid (among receivers): " + "  ".join(f"{k}:{dist[k]:,}" for k in ("1", "2-5", "6-20", "21-100", ">100")))
top = per_old.most_common(5)
p("  most-split old centroids: " + "; ".join(
    f"{o} ({old[o]['centroid_domain_name']}, {int(old[o]['member_count']):,} members) <- {n:,} new" for o, n in top))

# ---------- old -> new ----------
ob = best_hits(f"{B}/old_vs_new.tsv")
omatch = {old_id(q): v for q, v in ob.items() if v[1] >= ID and v[2][1] >= COV}
ohit = {old_id(q) for q in ob}
p("")
p("OLD 30 % centroids -> NEW 30 % centroids  (match = id>=30 and >=80 % of the new core aligned)")
p(f"  old centroids {len(old):,}: any hit {len(ohit):,} {pct(len(ohit), len(old))}; match {len(omatch):,} {pct(len(omatch), len(old))}")
mem_match = sum(int(old[o]["member_count"]) for o in omatch)
p(f"  member-weighted: old members under a matched old centroid {pct(mem_match, TOT_OLD)}")
for src in ("PAZy", "NR", "SRA"):
    ids = [o for o, r in old.items() if r["centroid_source"] == src]
    p(f"    old {src:>4} centroids {len(ids):6,}: matched {pct(sum(1 for o in ids if o in omatch), len(ids))}")
miss = [o for o in old if o not in ohit]
mm = sum(int(old[o]["member_count"]) for o in miss)
p(f"  old centroids with no hit at all: {len(miss):,}, holding {mm:,} members {pct(mm, TOT_OLD)}; "
  f"of them single-member: {sum(1 for o in miss if old[o]['member_count'] == '1'):,}")

# ---------- component consistency ----------
p("")
p("COMPONENTS: old component (2026-05 scheme) of each old centroid vs new component of its best matching new centroid")
xt = defaultdict(Counter)
for o, (s, pid, cov, bits) in omatch.items():
    xt[old[o]["centroid_component"]][new[s]["component"]] += 1
pure = sum(c.most_common(1)[0][1] for c in xt.values())
p(f"  matched old centroids whose new component = their old component's majority new component: {pct(pure, len(omatch))}")
for oc in sorted(xt, key=lambda k: -sum(xt[k].values()))[:10]:
    c = xt[oc]
    tot = sum(c.values())
    p(f"    old comp {oc:>3} ({tot:5,} matched) -> " + ", ".join(f"{k} {pct(v, tot).strip()}" for k, v in c.most_common(3)))

# ---------- per domain: old centroids placed by the domain of their best new hit ----------
import re
dom_of = {}
for r in csv.DictReader(open("/watson/rnalab/tquigley/petadex.v260701/s3/3_msa_cleaning/plasticome.v2.sequence_annotations.csv")):
    for c in re.findall(r"C\d{3}", r["component_ids"]):
        dom_of[c] = r["PETadex Domain Name"].strip()
new_by_dom = Counter(dom_of[r["component"]] for r in new.values())
old_by_dom = Counter(dom_of[new[v[0]]["component"]] for v in ob.values())
old_by_dom["(no hit)"] = len(old) - len(ob)
p("")
p("PER DOMAIN: 30 % centroids, new vs old (old placed by the domain of its best new hit, any e<=1e-5 hit)")
p(f"  {'domain':40s} {'new':>8} {'old':>7} {'ratio':>6}  {'new comps':>9}")
comps_by_dom = Counter(dom_of[c] for c in set(r["component"] for r in new.values()))
for d in sorted(set(new_by_dom) | set(old_by_dom), key=lambda d: -new_by_dom.get(d, 0)):
    n, o = new_by_dom.get(d, 0), old_by_dom.get(d, 0)
    p(f"  {d:40s} {n:8,} {o:7,} {(f'{n / o:5.1f}x' if o else '   n/a'):>6}  {comps_by_dom.get(d, 0):9}")

text = "\n".join(out)
print(text)
open(f"{B}/comparison_summary.txt", "w").write(text + "\n")
