"""Full-length proteins for the 65,769 Run 2 L30 centroids.

Sources (Thomas's v260701 build, /watson/rnalab/tquigley/petadex.v260701/s3/):
  LG  6_logan_search_qc/petadex-logan.v260701.proteins.fastaa   500 GB, single-line, sorted by LG number
      -> binary search on byte offsets (no full scan)
  NR  5_creating_logan_query/petadex-nr.v260701.proteins.fastaa  3.8 GB, streamed once
  PL  2_nr_search/petadex-plasticome.v260701.proteins.fastaa
Check: each centroid's catalytic core (work/inputs.faa) must equal full[start-1:end], with start/end taken
from the centroid's own header in run2/L30/reps (ID|comp|evalue|start|end|comp).
Output: fulllength/full_length.faa (">domain|ID", same order as work/inputs.faa) + fulllength/full_length_check.tsv
"""
import os
import re
import sys
from pathlib import Path

S3 = Path("/watson/rnalab/tquigley/petadex.v260701/s3")
LOGAN = S3 / "6_logan_search_qc/petadex-logan.v260701.proteins.fastaa"
NR = S3 / "5_creating_logan_query/petadex-nr.v260701.proteins.fastaa"
PL = S3 / "2_nr_search/petadex-plasticome.v260701.proteins.fastaa"
D = Path(__file__).resolve().parents[1]
OUT = D / "fulllength"

# centroid order + cores
order, core = [], {}
name = None
for line in open(D / "work/inputs.faa"):
    line = line.rstrip()
    if line.startswith(">"):
        dom, cid = line[1:].split("|", 1); order.append((dom, cid)); name = cid; core[cid] = []
    else:
        core[name].append(line)
core = {k: "".join(v) for k, v in core.items()}
rng = {}
for f in (Path.home() / "petadex-clustering/run2/L30/reps").glob("*/*.fa"):
    for line in open(f):
        if line.startswith(">"):
            p = line[1:].strip().split("|"); rng[p[0]] = (int(p[3]), int(p[4]))
ids = [c for _, c in order]
print(f"{len(ids):,} centroids", flush=True)

full = {}
# ---- PL
cur = None
for line in open(PL):
    if line.startswith(">"):
        cur = line[1:].split("|", 1)[0]
    elif cur in core:
        full[cur] = full.get(cur, "") + line.strip()
# ---- NR (single-line)
want = {c for c in ids if c.startswith("NR")}
with open(NR) as fh:
    for line in fh:
        if line.startswith(">"):
            cur = line[1:line.index("|")]
            if cur in want:
                full[cur] = next(fh).strip()
print(f"PL+NR found {len(full):,}", flush=True)

# ---- LG: binary search on byte offsets
num = re.compile(rb"^>LG(\d+)\|")
size = os.path.getsize(LOGAN)
fh = open(LOGAN, "rb")


def record_at(off, aligned=False):
    """first complete record starting at or after byte offset off -> (lg_number, header_start, header, seq).
    aligned=True: off is known to be a line start (continuing a scan), so nothing is skipped."""
    fh.seek(off)
    if off and not aligned:
        fh.readline()                         # skip partial line
    while True:
        pos = fh.tell(); line = fh.readline()
        if not line:
            return None
        m = num.match(line)
        if m:
            return int(m.group(1)), pos, line, fh.readline().rstrip(b"\n")


def find(target):
    lo, hi = 0, size
    while hi - lo > 1_000_000:                # narrow to ~1 MB, then scan
        mid = (lo + hi) // 2
        r = record_at(mid)
        if r is None or r[0] > target:
            hi = mid
        else:
            lo = mid
    off, aligned = lo, False
    while True:
        r = record_at(off, aligned)
        if r is None or r[0] > target:
            return None
        if r[0] == target:
            return r[3].decode()
        off, aligned = fh.tell(), True


lg = sorted((int(c[2:]), c) for c in ids if c.startswith("LG"))
for k, (n, c) in enumerate(lg):
    s = find(n)
    if s is not None:
        full[c] = s
    if k % 5000 == 0:
        print(f"LG {k:,}/{len(lg):,}", flush=True)

# ---- verify + write
bad, missing = 0, 0
with open(OUT / "full_length.faa", "w") as fo, open(OUT / "full_length_check.tsv", "w") as fc:
    fc.write("id\tdomain\tcore_len\tfull_len\tcore_start\tcore_end\tcore_matches\n")
    for dom, c in order:
        s = full.get(c)
        if s is None:
            missing += 1; fc.write(f"{c}\t{dom}\t{len(core[c])}\tNA\tNA\tNA\tmissing\n"); continue
        a, b = rng[c]
        ok = s[a - 1:b] == core[c]
        bad += not ok
        fc.write(f"{c}\t{dom}\t{len(core[c])}\t{len(s)}\t{a}\t{b}\t{ok}\n")
        fo.write(f">{dom}|{c}\n{s}\n")
print(f"DONE written={len(order) - missing:,} missing={missing} core_mismatch={bad}", flush=True)
sys.exit(1 if missing or bad else 0)
