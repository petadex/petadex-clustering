# 30 % level re-clustered with Benjamin Buchfink's `unid/` pipeline (2026-10-15)

- Input: the 2,928,810 60 % centroids from `../../results/centroids_60.faa` (our component-wise 90/60 run),
  regrouped from 46 components into the 15 CATH domains of `plasticome.v2 (5).xlsx` (sheet `cath_domain_annotations`).
- Method: `~/clustering/unid/` steps 1–15 with `unid30/cfg.sh` (`--ultra-sensitive`, `--id 30`, `--ext full`,
  `--masking 0`, `--comp-based-stats 0`, cover 90). Driver `../run_domain.sh`. Deviations: thread count added and
  `-M 2000G` capped (wrapper `../bin/diamond`); steps 5/9 driven for our 15 domain names with his split sizes;
  step 8's commented-out reps line is run because step 9 needs it; step-6 outputs cleared before step 10.
- Result: 77,524 clusters at 30 % (79 PAZy / 8,496 nr / 68,949 Logan centroids); every input placed once.

Files: `map_60_to_30.unid.tsv` (c60, c30, domain), `centroids_30.unid.faa`, `clusters_by_domain.tsv`;
per-domain intermediates in `../unid30/` (`<domain>.all.tsv` = c30 <tab> c60 member).
