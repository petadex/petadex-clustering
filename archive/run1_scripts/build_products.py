#!/usr/bin/env python3
"""Assemble the per-component clustering into release products.

results/
  centroids_90.faa, centroids_60.faa, centroids_30.faa      centroid catalytic cores
  control_90to30_centroids.faa                               control: 90 centroids straight to 30
  hierarchy.tsv        domain_id petadex_id source component c90 c60 c30   (one row per input domain)
  map_90_to_60.tsv, map_60_to_30.tsv, map_90_to_30_direct.tsv   centroid -> parent centroid
  cluster_stats_{90,60,30}.tsv   centroid component centroid_source n_children n_domains n_PL n_NR n_LG
  summary_by_component.tsv, summary.tsv, step_timings.tsv
"""
import os
import sys
from collections import Counter, defaultdict
from multiprocessing import Pool

ROOT = os.environ.get("ROOT", "/watson/rnalab/dzhu/petadex-clustering")
WORK = f"{ROOT}/work"
OUT = f"{ROOT}/results"
SRC = {"PL": "pazy", "NR": "nr", "LG": "logan"}


def read_map(path):
    m = {}
    with open(path) as fh:
        for line in fh:
            member, cent = line.rstrip("\n").split("\t")
            m[member] = cent
    return m


def src(domain_id):
    return SRC[domain_id[:2]]


def do_component(comp):
    w = f"{WORK}/{comp}"
    m60 = read_map(f"{w}/L60/members.tsv")       # c90 -> c60
    m30 = read_map(f"{w}/L30/members.tsv")       # c60 -> c30
    m9030 = read_map(f"{w}/L90to30/members.tsv")  # c90 -> c30 direct

    stats = {lvl: defaultdict(Counter) for lvl in ("90", "60", "30")}
    direct = {lvl: Counter() for lvl in ("90", "60", "30")}
    n_by_src = Counter()
    with open(f"{w}/L90/members.tsv") as fh, open(f"{w}/hierarchy.tsv", "w") as out:
        for line in fh:
            dom, c90 = line.rstrip("\n").split("\t")
            c60 = m60[c90]
            c30 = m30[c60]
            s = src(dom)
            n_by_src[s] += 1
            out.write(f"{dom}\t{dom.split('|', 1)[0]}\t{s}\t{comp}\t{c90}\t{c60}\t{c30}\n")
            for lvl, c in (("90", c90), ("60", c60), ("30", c30)):
                stats[lvl][c][s] += 1
            direct["90"][c90] += 1
    for c90, c60 in m60.items():
        direct["60"][c60] += 1
    for c60, c30 in m30.items():
        direct["30"][c30] += 1

    for lvl in ("90", "60", "30"):
        with open(f"{w}/stats_{lvl}.tsv", "w") as out:
            for c, cnt in stats[lvl].items():
                out.write(f"{c}\t{comp}\t{src(c)}\t{direct[lvl][c]}\t{sum(cnt.values())}"
                          f"\t{cnt['pazy']}\t{cnt['nr']}\t{cnt['logan']}\n")

    singletons = {lvl: sum(1 for c in stats[lvl].values() if sum(c.values()) == 1) for lvl in stats}
    return {
        "component": comp,
        "n_pazy": n_by_src["pazy"], "n_nr": n_by_src["nr"], "n_logan": n_by_src["logan"],
        "c90": len(stats["90"]), "c60": len(stats["60"]), "c30": len(stats["30"]),
        "c90to30_direct": len(set(m9030.values())),
        "singleton_domains_c90": singletons["90"], "singleton_domains_c60": singletons["60"],
        "singleton_domains_c30": singletons["30"],
    }


def concat(paths, dest, header=None):
    with open(dest, "w") as out:
        if header:
            out.write(header + "\n")
        for p in paths:
            with open(p) as fh:
                while chunk := fh.read(1 << 24):
                    out.write(chunk)


def main():
    os.makedirs(OUT, exist_ok=True)
    comps = sorted(d for d in os.listdir(WORK) if d.startswith("C") and os.path.exists(f"{WORK}/{d}/.done"))
    if len(comps) != int(os.environ.get("N_COMP", 46)):
        sys.exit(f"expected 46 finished components, found {len(comps)}")

    # largest components first so the pool doesn't end on C016
    comps_by_size = sorted(comps, key=lambda c: -os.path.getsize(f"{WORK}/{c}/L90/members.tsv"))
    with Pool(12) as pool:
        rows = pool.map(do_component, comps_by_size, chunksize=1)
    rows.sort(key=lambda r: r["component"])

    concat([f"{WORK}/{c}/hierarchy.tsv" for c in comps], f"{OUT}/hierarchy.tsv",
           "domain_id\tpetadex_id\tsource\tcomponent\tc90\tc60\tc30")
    for c in comps:
        os.remove(f"{WORK}/{c}/hierarchy.tsv")
    stats_hdr = "centroid\tcomponent\tcentroid_source\tn_children\tn_domains\tn_pazy\tn_nr\tn_logan"
    for lvl in ("90", "60", "30"):
        concat([f"{WORK}/{c}/stats_{lvl}.tsv" for c in comps], f"{OUT}/cluster_stats_{lvl}.tsv", stats_hdr)
    for lvl, d in (("90", "L90"), ("60", "L60"), ("30", "L30")):
        concat([f"{WORK}/{c}/{d}/centroids.fa" for c in comps], f"{OUT}/centroids_{lvl}.faa")
    concat([f"{WORK}/{c}/L90to30/centroids.fa" for c in comps], f"{OUT}/control_90to30_centroids.faa")
    concat([f"{WORK}/{c}/L60/members.tsv" for c in comps], f"{OUT}/map_90_to_60.tsv", "c90\tc60")
    concat([f"{WORK}/{c}/L30/members.tsv" for c in comps], f"{OUT}/map_60_to_30.tsv", "c60\tc30")
    concat([f"{WORK}/{c}/L90to30/members.tsv" for c in comps], f"{OUT}/map_90_to_30_direct.tsv", "c90\tc30")

    with open(f"{OUT}/step_timings.tsv", "w") as out:
        out.write("component\tlevel\tstep\tn_in\tn_out\twall_s\n")
        for c in comps:
            for lvl in ("L90", "L60", "L30", "L90to30"):
                with open(f"{WORK}/{c}/{lvl}/steps.tsv") as fh:
                    for line in fh:
                        out.write(f"{c}\t{lvl}\t{line}")

    keys = list(rows[0])
    with open(f"{OUT}/summary_by_component.tsv", "w") as out:
        out.write("\t".join(keys) + "\n")
        for r in rows:
            out.write("\t".join(str(r[k]) for k in keys) + "\n")
    tot = {k: sum(r[k] for r in rows) for k in keys[1:]}
    with open(f"{OUT}/summary.tsv", "w") as out:
        for k, v in tot.items():
            out.write(f"{k}\t{v}\n")
    print("\n".join(f"{k}\t{v:,}" for k, v in tot.items()))


if __name__ == "__main__":
    main()
