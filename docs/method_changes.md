# Methodological changes: Run 1 → v2 (Run 2)

**Run 1** (2026-10-14 to 10-15) is the self-written pipeline in `archive/run1_scripts/cluster_pipeline.sh`, described in
`docs/run_history.md`. **v2** (Run 2, 2026-10-24 to 11-04) is Benjamin Buchfink's `unid/` pipeline, code in `pipeline/` and
step-by-step reference in `docs/unid_pipeline_upstream.md`. Both use DIAMOND 2.2.4 on watson.

| | Run 1 | v2 |
|---|---|---|
| 90 / 60 / 30 % clusters | 30,453,501 / 2,928,810 / 167,232 | 32,022,716 / 3,230,662 / 65,769 |

## What stayed the same
- **Input source:** Thomas's per-component catalytic-core FASTAs (HMM hit range of a complete catalytic hit, i-evalue < 1e-5). nr
  (6,764,617) and Logan (291,922,243) cores are identical in both runs.
- **Hierarchy:** 90 % on all cores, 60 % on the 90 % centroids, 30 % on the 60 % centroids.
- **Priority order:** PAZy → nr → Logan at every level. Each source is first assigned to the existing centroids, and the unassigned
  rest is clustered, so a centroid always comes from the highest-priority source in its cluster.
- **Coverage rule:** one-directional, ≥ 90 % of the member covered (`--member-cover 90` for clustering, `--query-cover 90` for
  assignment). Assignment takes the single best hit.
- **DIAMOND version:** 2.2.4.

## What changed

### Input
| | Run 1 | v2 |
|---|---|---|
| PAZy cores | 503 cores from 487 proteins (Thomas's Oct 11 files: every complete hit per protein) | 486 cores from 486 proteins (Oct 18 rewrite: one best hit per protein, kept only if complete; PL559 lost, see `caveats.md`) |
| Total cores | 298,687,363 | 298,687,346 |

### Grouping
| | Run 1 | v2 |
|---|---|---|
| Unit clustered independently | **46 CATH components** | **15 CATH domains** (`pipeline/configs/component_domain.tsv` maps components to domains) |
| Consequence | sequences in different components can never share a cluster | components of the same domain are pooled, so they can cluster together (α/β hydrolase pools 27 components) |

A separate test (`run2/control30/`, `pipeline/compare_control.sh`) clustered Run 1's 60 % centroids at 30 % both ways with the same
recipe: per component gave 83,494 superfamilies, per domain 77,524 (`run2/control30/grouping_effect.tsv`). Grouping alone accounts for part, not most, of the drop from
Run 1's 167,232.

### Alignment settings (all steps)
| | Run 1 | v2 |
|---|---|---|
| Identity measure | `--approx-id` (DIAMOND's approximate identity) | `--id` (identity of the alignment) |
| Extension | DIAMOND default (banded) | `--ext full` (full dynamic-programming extension) |
| Masking | DIAMOND default (on) | `--masking 0` (off) |
| Composition-based statistics | DIAMOND default | `--comp-based-stats 0` (off) |

### Step by step
| Step | Run 1 | v2 |
|---|---|---|
| **PAZy clustering** | `diamond cluster --approx-id L --member-cover 90`, default cascade | all-vs-all `blastp --ultra-sensitive -k0` (edges: ≥ L % identity, ≥ 90 % query *or* subject covered), then `greedy-vertex-cover --member-cover 90` |
| **nr → PAZy assignment** | `blastp` at the level's sensitivity: `--fast` (90 %), `--sensitive` (60 %), `--more-sensitive` (30 %); `-k1 --max-hsps 1` | `blastp --ultra-sensitive -k1 -c1` at every level |
| **nr clustering** | `diamond cluster`, default cascade | `diamond deepclust`, steps per level: `default` (90 %, 60 %), `ultra-sensitive` (30 %) |
| **Logan → PAZy + nr assignment** | one pass at the level's sensitivity (as for nr) | **two passes:** (1) `--fast --linsearch` on all Logan cores; (2) the leftovers again, at `--fast` (90 %), default (60 %) or `--ultra-sensitive` (30 %), split into chunks |
| **Logan clustering** | `diamond cluster`, default cascade | `diamond deepclust`, steps per level: `faster_lin fast_lin shapes-30x10_lin` (90 %), `faster_lin default` (60 %), `ultra-sensitive` (30 %) |
| **Logan self-merge (upstream steps 9–13)** | n/a | not run: upstream's merge step does not read its output |

Net effect on sensitivity: v2 is more sensitive at the PAZy and nr steps at every level, and at 30 % for every step. At 90 % the
Logan clustering is *less* exhaustive than Run 1's (linear-time cascade instead of the default one).

### Exceptions to the standard settings
| | Run 1 | v2 |
|---|---|---|
| Large-family workarounds | C003 (amidase) at 90 %: Logan assignment with `--faster -g 512` (recovered 99.75 % of `--fast` assignments in a test); Logan leftovers clustered with `--cluster-steps faster_lin fast_lin` after the default was killed for memory (+2.9 % clusters in a test) | amidase-signature at 90 %: **nr** clustering (step 3) with `--cluster-steps faster_lin fast_lin` after the default mode was stopped twice for filling the disk (`pipeline/configs/deviations.tsv`) |
| Parallel splitting | assignment tiers > 500k queries split round-robin into 40 parallel DIAMOND processes (from 2026-10-15 10:47; on a test set this changed counts by −1 / −10 / −3 of ~18k / 2.6k / 1.5k) | Logan second-pass assignment split into ~40 chunks by residue count and run in parallel (replaces upstream's array job; same settings per chunk) |

### Controls and checks
| | Run 1 | v2 |
|---|---|---|
| 90 → 30 % direct control | yes: 90 % centroids clustered straight to 30 % (182,915 clusters) | not run |
| Built-in check | every input sequence appears exactly once per level (`tiered_level` invariant) | per domain and level: input count = rows = distinct members, clusters = centroid sequences (`run_unit.sh`) |
| Post-run check | product build checks (`build_products.sh`) | full uniqueness and nesting check across all 15 domains: one cluster per core, one cluster per centroid, exact nesting (`analysis/uniqueness_check.sh`) |

### Outputs
| | Run 1 | v2 |
|---|---|---|
| Cluster files | per component and level `members.tsv` (member, centroid); combined `hierarchy.tsv` and `map_*.tsv` | per domain and level `<domain>.all.tsv` (centroid, member); combined `run2/products/hierarchy_run2.parquet` (`pipeline/build_hierarchy_run2.py`) |
| Centroid sequences | `centroids_{90,60,30}.faa` | `run2/L*/reps/{pazy,nr,logan}/` per domain |

## For reference: v2 vs v1.1 (Benjamin's earlier run)
v1.1 used the same `unid/` design but is not a like-for-like comparison (details in `caveats.md`): it clustered **full ORFs**, not
catalytic cores; its input was older (211 PAZy / 4.72 M nr / 302.4 M Logan sequences); it covered 11 CATH domains (8 shared with v2);
and the configuration that actually produced it is not known (the upstream `unid90/cfg.sh` ships with `id_cutoff=60`).
