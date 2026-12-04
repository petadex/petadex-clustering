"""Builds report/manifold_report.html from results/metrics_runs.tsv (numbers are filled in from the TSV, not typed)."""
from pathlib import Path
import pandas as pd
D = Path(__file__).resolve().parent
m = pd.read_csv(D / "results/metrics_runs.tsv", sep="\t")
inp = pd.read_csv(D / "results/input_space.tsv", sep="\t", index_col=0)
NAME = {("pca", "default"): "PCA", ("umap", "nn15"): "UMAP · nn 15 (atlas)", ("umap", "nn50"): "UMAP · nn 50",
        ("densmap", "nn15"): "densMAP", ("phate", "knn5"): "PHATE · knn 5 (default)", ("phate", "knn15"): "PHATE · knn 15",
        ("phate", "knn30"): "PHATE · knn 30", ("tsne", "perp30"): "t-SNE · perplexity 30", ("tsne", "perp100"): "t-SNE · perplexity 100",
        ("pacmap", "default"): "PaCMAP", ("trimap", "default"): "TriMap"}
COLS = [("trustworthiness", "Trust&shy;worthiness", 3), ("continuity", "Continuity", 3), ("knn_recall", "15-NN recall", 3),
        ("density_rho", "Density ρ", 2), ("pairdist_rho", "Pairwise ρ", 2), ("folddist_rho", "Fold–fold ρ", 2),
        ("discreteness_ratio", "Discreteness ratio", 2), ("fold_purity_macro", "Fold purity", 2), ("seconds", "Run time (s)", 0)]
g = m.groupby(["emb", "method", "setting"])
mean, lo, hi = g.mean(numeric_only=True), g.min(numeric_only=True), g.max(numeric_only=True)

def table(emb):
    rows = []
    for k in NAME:
        key = (emb,) + k
        if key not in mean.index:
            continue
        cells = []
        for c, _, dp in COLS:
            v, a, b = mean.loc[key, c], lo.loc[key, c], hi.loc[key, c]
            rng = "" if c == "seconds" or k[0] == "pca" else f'<span class="rng">{a:.{dp}f}–{b:.{dp}f}</span>'
            cells.append(f"<td>{v:.{dp}f}{rng}</td>")
        cls = ' class="hl"' if k in [("umap", "nn15"), ("phate", "knn5")] else ""
        rows.append(f"<tr{cls}><th scope=row>{NAME[k]}</th>{''.join(cells)}</tr>")
    head = "".join(f"<th scope=col>{h}</th>" for _, h, _ in COLS)
    return f'<div class="tbl"><table><thead><tr><th scope=col>Method · setting</th>{head}</tr></thead><tbody>{"".join(rows)}</tbody></table></div>'

V = lambda e, a, b, c: mean.loc[(e, a, b), c]
R = lambda e, a, b, c: hi.loc[(e, a, b), c] - lo.loc[(e, a, b), c]
ce2, ccz = inp.loc["cross_fold_edge_rate", "esm2"], inp.loc["cross_fold_edge_rate", "esmcz"]
f = {k: v for k, v in dict(
    ce2=f"{100*ce2:.2f}", ccz=f"{100*ccz:.1f}", br2=f"{100*inp.loc['bridge_share','esm2']:.2f}",
    u_dr=f"{V('esm2','umap','nn15','discreteness_ratio'):.2f}", u_drr=f"{R('esm2','umap','nn15','discreteness_ratio'):.2f}",
    u_ce=f"{100*V('esm2','umap','nn15','cross_fold_edge_rate'):.2f}",
    p_dr=f"{V('esm2','phate','knn5','discreteness_ratio'):.1f}", p_drr=f"{R('esm2','phate','knn5','discreteness_ratio'):.2f}",
    pca_dr=f"{V('esm2','pca','default','discreteness_ratio'):.0f}",
    u_t=f"{V('esm2','umap','nn15','trustworthiness'):.3f}", p_t=f"{V('esm2','phate','knn5','trustworthiness'):.3f}",
    t_t=f"{V('esm2','tsne','perp30','trustworthiness'):.3f}", t_dr=f"{V('esm2','tsne','perp30','discreteness_ratio'):.2f}",
    t_rec=f"{V('esm2','tsne','perp30','knn_recall'):.2f}", u_rec=f"{V('esm2','umap','nn15','knn_recall'):.2f}",
    u_pd=f"{V('esm2','umap','nn15','pairdist_rho'):.2f}", p_pd=f"{V('esm2','phate','knn5','pairdist_rho'):.2f}",
    pca_pd=f"{V('esm2','pca','default','pairdist_rho'):.2f}", pca_fd=f"{V('esm2','pca','default','folddist_rho'):.2f}",
    u_fd=f"{V('esm2','umap','nn15','folddist_rho'):.2f}", u_fdr=f"{R('esm2','umap','nn15','folddist_rho'):.2f}",
    p_fd=f"{V('esm2','phate','knn5','folddist_rho'):.2f}", pm_fd=f"{V('esm2','pacmap','default','folddist_rho'):.2f}",
    d_den=f"{V('esm2','densmap','nn15','density_rho'):.2f}", u_den=f"{V('esm2','umap','nn15','density_rho'):.2f}",
    d_dr=f"{V('esm2','densmap','nn15','discreteness_ratio'):.1f}",
    zu_dr=f"{V('esmcz','umap','nn15','discreteness_ratio'):.2f}", zp_dr=f"{V('esmcz','phate','knn5','discreteness_ratio'):.1f}",
    zu_t=f"{V('esmcz','umap','nn15','trustworthiness'):.3f}", zp_t=f"{V('esmcz','phate','knn5','trustworthiness'):.3f}",
    zu_fd=f"{V('esmcz','umap','nn15','folddist_rho'):.2f}",
).items()}
html = (D / "report_template.html").read_text()
for k, v in f.items():
    html = html.replace("{{" + k + "}}", v)
html = html.replace("{{TABLE_ESM2}}", table("esm2")).replace("{{TABLE_ESMCZ}}", table("esmcz"))
assert "{{" not in html, [l for l in html.splitlines() if "{{" in l][:3]
(D / "report/manifold_report.html").write_text(html)
print("REPORT", len(html))
