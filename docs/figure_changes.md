# Figure changes, 2026-11-05

Changes to the notebook figures (`figures/`) and the paper Figure 2 panels (`paper-figures/`) after commit `3436a03`.
The cluster results did not change; only figure styling, numbering, labels and one input check did.

## Notebook figures (`figures/`, `analysis/build_*.py`)

**Source colours now match paper Figure 2** in every figure coloured by source (fig0, 2, 3, 6, 7, S1):

| Source | Before | Now |
|---|---|---|
| Logan | `#D55E00` vermillion | `#679a79` green (light tint `#c1d6ca`) |
| nr | `#0072B2` blue | `#9d5e91` plum |
| PAZy | `#E69F00` orange | `#5e689e` blue |

The fig0 output boxes (steps 9–10) moved from green to `#cba945` so they no longer read as Logan. Colours that do not encode
source (domains in fig4, runs in fig5, levels in fig1) are unchanged.

**Renumbered in the order the notebook shows them:**

| Before | Now |
|---|---|
| `fig4_cluster_size_distribution` | `fig1_cluster_size_distribution` |
| `fig1_logan_adds` ("Figure 1") | `fig3_logan_adds` ("Figure 3"); builder `build_figure3.py`, table `data/figure3_logan_adds.tsv` |
| `fig3_domain_composition` | `fig4_domain_composition` |

fig0, fig2, fig5–7 and S1 kept their numbers.

**fig2 has an input bar.** A first bar shows the source of the 298,687,346 input cores (Logan 97.7 %, nr 2.3 %, PAZy 486)
before the 90 / 60 / 30 % centroid bars. nr is 2.3 % of the cores but about 12 % of the 60 % and 30 % centroids.

**fig3 panel A is one bar.** The "PAZy + nr alone" bar is gone. A single stacked bar of all 65,769 superfamilies remains,
with each segment labelled beside it: 8.1k PAZy + NR superfamilies (8,067), Logan-only with more than one family (38,878),
and Logan-only family-singletons (18,824). These labels replace the legend. The "+57,702 (8.2×)" annotation was removed with
the left bar. Panel B is unchanged.

## Paper Figure 2 (`paper-figures/`)

### 2C, hierarchy (`hierarchical-clustering/2c.hierarchical-clustering*.svg`)
- Counts checked against Run 2: 15 domains, 65,769 superfamilies, 3,230,662 families, 32,022,716 enzymes and 298,687,346 proteins
  all match `data/cluster_stats.tsv`, and the uniqueness and nesting reports pass.
- Counts now have one decimal: `n = 299M` → `298.7M`, `3.23M` → `3.2M`.
- The Protein label changed from "(non-redundant complete catalytic domain)" to **"(one complete catalytic domain per protein)"**.
  The input has unique IDs but not unique sequences: 33.5 % of the cores are exact copies of another core (see below).

### 2C with source breakdown (new: `2c.hierarchical-clustering.sources.*`, `build_2c_sources.py`)
A copy of 2C, 145 mm wide, with a 100 % bar to the right of each level: PAZy + NR on the left, Logan on the right. Protein uses
the input cores; Enzyme, Family and Superfamily use the 90 / 60 / 30 % centroids (the fig2 numbers). Domain has no bar. A y axis
labels each bar with its level's 2C shape and colour (circle, hexagon, pentagon, square). The percentages sit above each bar:
PAZy + NR over the left end and Logan over the right. There is no legend; the sources are named only beneath the top bar, with
the same alignment. The script splices the bars into a copy of the hand-drawn 2C, which it leaves untouched. The row positions
are fixed in mm, so they need re-measuring if 2C's layout changes.

| Level | Logan | PAZy + NR |
|---|---:|---:|
| Protein | 97.7 % | 2.3 % |
| Enzyme (90 %) | 92.6 % | 7.4 % |
| Family (60 %) | 87.2 % | 12.8 % |
| Superfamily (30 %) | 87.7 % | 12.3 % |

**Funnel version, in backup** (`hierarchical-clustering/backup/2c.hierarchical-clustering.sources.funnel.*`, standalone builder
`build_2c_sources_funnel.py`). This is the same figure at 183 mm (double column) plus a concave Sankey funnel. The funnel leaves
the right end of the top bar solid green and fans all 298.7M cores out to the kind of superfamily they end up in. The band into
PAZy + NR superfamilies stays flat along the top and shades to plum; the Logan band sits flush beneath it.

| Cores | → PAZy + NR superfamilies | → Logan superfamilies |
|---|---:|---:|
| PAZy + NR (6,765,103) | 6,765,103 (all, by definition) | 0 |
| Logan (291,922,243) | 263,485,722 | 28,436,521 |
| **Total** | **270.3M · 90.5 %** | **28.4M · 9.5 %** |

The flows come from `data/figure3_logan_adds.tsv`; the script checks that they sum to the Logan input. Five alternative flow
designs (funnel, Sankey by source, straight funnel, flowchart, three-stage alluvial) are drafts in `hierarchical-clustering/demo/`;
see its README.

### 2D, Logan contribution (`logan-contribution/build_2d.py`)
- Wording: "PAZy or nr" → "PAZy + NR"; "Logan-only superfamily" → "Logan superfamily".
- Percentages to one decimal: 263.5M · 90.3 % join a PAZy + NR superfamily, and 28.4M · 9.7 % form/join Logan superfamilies.
- The Logan superfamily segments are named: 38.9k multi-family and 18.8k family-singleton.
- `n = 292M` → `291.9M`.
- Nimbus Sans was added as a font fallback for the PNG on watson, where Ubuntu Sans is not installed. The SVGs still name Ubuntu Sans first.

A "family-singleton" is a superfamily (30 % cluster) containing exactly one family (60 % cluster), not one protein. Of the 18,824
Logan family-singletons, 11,296 hold a single core, and together they hold 161,098 cores (0.06 % of Logan). By domain, 38.7 % are α/β
hydrolase, 24.9 % trypsin-like and 11.1 % P450 (`data/diagnostics/lineage_by_class.tsv`, L30, LG, singleton = 1).

## Exact-duplicate sequences in the input

`analysis/diagnose/diag_distinct_sequences.sh` → `data/diagnostics/distinct_sequences_by_domain.tsv`

| | Cores | Distinct sequences | Exact copies |
|---|---:|---:|---:|
| All sources | 298,687,346 | 198,603,144 | 33.5 % |
| PAZy + NR | 6,765,103 | 6,010,456 | 11.2 % |
| Logan | 291,922,243 | 195,024,512 | 33.2 % |

By domain, exact copies range from 8.3 % (cytochrome c-like) to 52.9 % (trypsin-like). 2.43M Logan sequences are identical to
a PAZy or NR core. Distinct counts are per domain, so their sum is an upper bound. Identical copies fall into the same 90 %
cluster, so the cluster counts are unaffected. The duplication matters only when quoting the input as non-redundant.
