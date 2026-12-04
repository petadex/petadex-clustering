"""ESM C 600M mean-pooled embeddings for the UMAP visualization. Runs on the g5.2xlarge (A10G).

Deliberately NOT gLM2: that is the model the search itself uses, so embedding the hits with it
would make the plot circular. ESM C 600M (Dec 2024) is an independent protein language model.

Input : inputs.faa  (headers "<method>|<id>", one record per 50 % cluster centroid)
Output: emb_<start>.npy per chunk (fp16, [n, 1152]) + index.tsv (row order -> method, id)
Resumable: a chunk whose .npy already exists is skipped, so a respawn re-does at most one chunk.
"""
import os
import sys
import time
from pathlib import Path

import numpy as np
import torch
from esm.models.esmc import ESMC
from esm.tokenization import EsmSequenceTokenizer

IN = Path(sys.argv[1] if len(sys.argv) > 1 else "inputs.faa")
OUT = Path(sys.argv[2] if len(sys.argv) > 2 else "out")
LIMIT = int(os.environ.get("EMB_LIMIT", "0"))          # >0 = timing test on a sample
CHUNK = int(os.environ.get("EMB_CHUNK", "10000"))      # sequences per saved .npy
TOK_BUDGET = int(os.environ.get("EMB_TOK_BUDGET", "32768"))   # tokens per forward pass
PAD, CLS, EOS = 1, 0, 2
OUT.mkdir(parents=True, exist_ok=True)


def read_faa(path):
    name, buf = None, []
    for line in open(path):
        line = line.rstrip()
        if line.startswith(">"):
            if name:
                yield name, "".join(buf)
            name, buf = line[1:], []
        else:
            buf.append(line)
    if name:
        yield name, "".join(buf)


records = list(read_faa(IN))
if LIMIT:
    records = records[::max(1, len(records) // LIMIT)][:LIMIT]
names = [n for n, _ in records]
seqs = [s for _, s in records]
with open(OUT / "index.tsv", "w") as f:
    f.write("row\tmethod\tid\n")
    for i, n in enumerate(names):
        method, _, sid = n.partition("|")
        f.write(f"{i}\t{method}\t{sid}\n")
print(f"{len(seqs):,} sequences, longest {max(map(len, seqs)):,} aa", flush=True)

device = "cuda" if torch.cuda.is_available() else "cpu"
wrapper = ESMC.from_pretrained("esmc_600m").to(device).eval()
if device == "cuda":
    wrapper = wrapper.to(torch.bfloat16)
# Call the native module, not ESMC.forward: that wrapper hardcodes output_hidden_states=True and
# stacks all 36 layers, which needs ~36x the activation memory and OOMs the A10G (2026-10-30).
net = wrapper.model
tok = EsmSequenceTokenizer()
print(f"model loaded on {device}", flush=True)

t0 = time.time()
for c0 in range(0, len(seqs), CHUNK):
    out_npy = OUT / f"emb_{c0:07d}.npy"
    if out_npy.exists():
        continue
    part = list(range(c0, min(c0 + CHUNK, len(seqs))))
    order = sorted(part, key=lambda i: len(seqs[i]))   # length-sorted: far less padding
    vecs, batch = {}, []
    for i in order + [None]:
        if i is not None:
            batch.append(i)
            width = len(seqs[batch[0]]) if len(batch) == 1 else len(seqs[i])
            if (width + 2) * len(batch) < TOK_BUDGET:
                continue
        if not batch:
            break
        enc = tok([seqs[j] for j in batch], return_tensors="pt", padding=True)
        ids = enc["input_ids"].to(device)
        with torch.inference_mode():
            h = net(input_ids=ids, attention_mask=(ids != PAD), output_hidden_states=False,
                    return_dict=True).last_hidden_state.float()
        m = ((ids != PAD) & (ids != CLS) & (ids != EOS)).unsqueeze(-1).float()
        v = (h * m).sum(1) / m.sum(1).clamp(min=1)
        for j, row in zip(batch, v.cpu().numpy().astype(np.float16)):
            vecs[j] = row
        batch = []
    np.save(out_npy, np.stack([vecs[j] for j in part]))
    done = min(c0 + CHUNK, len(seqs))
    rate = done / (time.time() - t0)
    print(f"{done:,}/{len(seqs):,}  {rate:.0f} seq/s  eta {(len(seqs)-done)/max(rate,1e-9)/60:.0f} min",
          flush=True)
print("DONE", flush=True)
