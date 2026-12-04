## embed_families.py
"""
Embed family representative sequences using ESM2 (esm2_t30_150M_UR50D).
Uses fair-esm (not HuggingFace transformers).
Outputs a .npz file with family_ids and embeddings arrays.
"""

import argparse
import csv
import numpy as np
import torch
import esm

MODEL_LAYER = 30          # last layer of esm2_t30_150M_UR50D
EMBEDDING_DIM = 640       # hidden dim for 150M model
MAX_SEQ_LEN = 1022        # ESM2 hard limit minus BOS/EOS tokens
DEFAULT_INPUT = "family_representatives.csv"
DEFAULT_OUTPUT = "family_embeddings.npz"
DEFAULT_BATCH_SIZE = 32

# Map non-standard IUPAC amino acid codes to ESM2-safe equivalents
_AA_REMAP = str.maketrans({
    "J": "L",   # Leu/Ile ambiguity → Leu
    "B": "X",   # Asp/Asn ambiguity → unknown
    "Z": "X",   # Glu/Gln ambiguity → unknown
    "U": "C",   # Selenocysteine → Cys
    "O": "K",   # Pyrrolysine → Lys
})


def clean_seq(seq):
    return seq.upper().translate(_AA_REMAP)


def load_csv(path):
    family_ids, sequences = [], []
    with open(path, newline="") as f:
        reader = csv.DictReader(f)
        for row in reader:
            family_ids.append(int(row["family_id"]))
            sequences.append(clean_seq(row["sequence"][:MAX_SEQ_LEN]))
    return family_ids, sequences


def chunked(lst, size):
    for i in range(0, len(lst), size):
        yield lst[i : i + size]


CHECKPOINT_SUFFIX = ".ckpt.npz"


def load_checkpoint(output_path, n_total):
    """Return (all_embeddings, start_idx) from a checkpoint if it exists."""
    ckpt_path = output_path + CHECKPOINT_SUFFIX
    if not __import__("os").path.exists(ckpt_path):
        return np.empty((n_total, EMBEDDING_DIM), dtype=np.float32), 0
    data = np.load(ckpt_path)
    start_idx = int(data["done"])
    all_embeddings = np.empty((n_total, EMBEDDING_DIM), dtype=np.float32)
    all_embeddings[:start_idx] = data["embeddings"][:start_idx]
    print(f"  Resuming from checkpoint: {start_idx}/{n_total} already done")
    return all_embeddings, start_idx


def save_checkpoint(output_path, all_embeddings, done, family_ids):
    ckpt_path = output_path + CHECKPOINT_SUFFIX
    np.savez_compressed(ckpt_path, embeddings=all_embeddings, done=done,
                        family_ids=np.array(family_ids))


def embed(input_path, output_path, batch_size, device):
    print(f"Loading data from {input_path}")
    family_ids, sequences = load_csv(input_path)
    print(f"  {len(sequences)} sequences loaded")

    all_embeddings, start_idx = load_checkpoint(output_path, len(sequences))

    print("Loading ESM2 model: esm2_t30_150M_UR50D")
    model, alphabet = esm.pretrained.esm2_t30_150M_UR50D()
    batch_converter = alphabet.get_batch_converter()
    model.eval()
    model.to(device)
    print(f"  Model loaded, running on {device}")

    pairs = list(zip(family_ids, sequences))
    total_batches = (len(pairs) + batch_size - 1) // batch_size

    with torch.no_grad():
        for batch_idx, batch in enumerate(chunked(pairs[start_idx:], batch_size)):
            global_idx = start_idx + batch_idx * batch_size
            labels, _, tokens = batch_converter(
                [(str(fid), seq) for fid, seq in batch]
            )
            tokens = tokens.to(device)

            out = model(tokens, repr_layers=[MODEL_LAYER], return_contacts=False)
            reps = out["representations"][MODEL_LAYER]  # (B, L+2, D)

            # Mean pool over residue tokens (exclude BOS at 0, EOS at seq_len+1)
            token_lens = (tokens != alphabet.padding_idx).sum(dim=1)  # includes BOS+EOS
            for i, seq_len in enumerate(token_lens):
                residue_reps = reps[i, 1 : seq_len - 1]   # strip BOS/EOS
                all_embeddings[global_idx + i] = residue_reps.mean(dim=0).cpu().float().numpy()

            done = min(global_idx + len(batch), len(sequences))
            if (batch_idx + 1) % 50 == 0 or done == len(sequences):
                print(f"  {done}/{len(sequences)} sequences embedded")
                save_checkpoint(output_path, all_embeddings, done, family_ids)

    print(f"\nEmbedding matrix shape: {all_embeddings.shape}")
    print(f"Saving to {output_path}")
    np.savez_compressed(
        output_path,
        family_ids=np.array(family_ids),
        embeddings=all_embeddings,
    )
    # Remove checkpoint after successful completion
    ckpt_path = output_path + CHECKPOINT_SUFFIX
    if __import__("os").path.exists(ckpt_path):
        __import__("os").remove(ckpt_path)
    print("Done.")


def main():
    parser = argparse.ArgumentParser(description="Embed protein sequences with ESM2")
    parser.add_argument("--input", default=DEFAULT_INPUT)
    parser.add_argument("--output", default=DEFAULT_OUTPUT)
    parser.add_argument("--batch_size", type=int, default=DEFAULT_BATCH_SIZE)
    parser.add_argument("--device", default=None, help="cuda / cpu (auto-detected if omitted)")
    args = parser.parse_args()

    if args.device:
        device = torch.device(args.device)
    else:
        device = torch.device("cuda" if torch.cuda.is_available() else "cpu")

    embed(args.input, args.output, args.batch_size, device)


if __name__ == "__main__":
    main()
