# PETadex v260701 centroids by level and CATH domain (2026-10-17)

Catalytic-core centroid sequences, one record per centroid, single-line FASTA.
Header: `>{petadex_id}|{hmm_name}|{hmm_evalue}|{hmm_start}|{hmm_end}|{component_id}`; `PL`/`NR`/`LG` prefix = PAZy / nr / Logan.

| File | Centroids | Source |
|---|---|---|
| `centroids_90.faa` | 30,453,501 | Run 1 (priority clustering per component) |
| `centroids_60.faa` | 2,928,810 | Run 1 |
| `centroids_30.faa` | 77,524 | Run 2: Benjamin Buchfink's `unid/` 30 % pipeline per CATH domain, on the Run 1 60 % centroids (recommended 30 % set) |
| `centroids_30_run1.faa` | 167,232 | Run 1 30 % level, kept for comparison |

`<level>_by_domain/<level>.<domain>.faa` splits each file into the 15 CATH domains, using the component → CATH mapping in
`plasticome.v2 (5).xlsx` (sheet `cath_domain_annotations`; component list in `../../unid30_run/component_domain.tsv`).
`counts_by_domain.tsv` gives the counts. Every sequence length equals `hmm_end − hmm_start + 1`.

Method details, caveats (C003 workarounds, Run 2 uses Run 1's 60 % input) and membership tables:
`../../results/README.md` and `../../unid30_run/results/README.md`.
