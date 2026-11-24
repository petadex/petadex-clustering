# Flow demos for 2C (sources version)

Alternative ways to show where the 298.7M input cores end up: PAZy + NR superfamilies (270.3M, 90.5 %) or Logan
superfamilies (28.4M, 9.5 %). Each file is the full 2C figure with source bars, 183 mm wide. Only the right-hand flow differs.
These are drafts. The main figure, `../2c.hierarchical-clustering.sources.svg`, is now bars only; the last funnel version is in `../backup/`.

| File | Representation |
|---|---|
| `v1_funnel` | The fast-opening funnel: from the end of the top bar, green fading to plum. |
| `v2_sankey_source` | The bar end is split by source. Three bands: PAZy + NR → PAZy + NR superfamilies (plum), Logan → PAZy + NR superfamilies (green to plum, labelled 263.5M), Logan → Logan superfamilies (green). |
| `v3_straight` | A straight-edged funnel with flat translucent fills; the PAZy + NR band is labelled with its composition. |
| `v4_flowchart` | A box for all cores, with arrows (width ∝ cores) into two superfamily boxes that give counts and composition. |
| `v5_alluvial` | Three stages: cores by source → cores by superfamily kind → superfamilies (count) by kind. It shows the inversion: 90.5 % of cores are in PAZy + NR superfamilies, but 87.7 % of superfamilies (57.7k of 65.8k) are Logan. The last link changes units, from cores to superfamilies. |

Rebuild: `python build_flow_demos.py` (conda env `embsearch`; needs cairosvg). PNGs are 300 dpi previews.
