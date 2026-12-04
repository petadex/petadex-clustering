import pandas as pd
h = pd.read_parquet("results/hmm_check_per_centroid.parquet")
print("centroids hit by >=1 other-fold HMM:", f"{(h.other_fold_score>0).mean():.1%}", "| median other-fold score (bits):", h.loc[h.other_fold_score>0,'other_fold_score'].median(), "| median own score:", h.own_score.median())
print("min margin (bits):", h.margin_bits.min(), "| centroids with margin < 20 bits:", (h.margin_bits<20).sum())
trio = ["amidase-signature","metallo-phosphatase","sgnh-hydrolase","betalactamase","d-ala-esterase"]
h["clean"] = (h.own_cov >= 0.8) & (h.pipeline_evalue <= 1e-10)
t = h[h.domain.isin(trio)].groupby(["domain","clean"]).agg(n=("id","size"), esmc_misplaced=("esmc_misplaced","mean"), esm2_misplaced=("esm2_misplaced","mean"))
t[["esmc_misplaced","esm2_misplaced"]] = (100*t[["esmc_misplaced","esm2_misplaced"]]).round(1)
print(t.to_string())
m = h[h.esmc_misplaced]
print("\nESM C misplaced points that are 'clean' (cov>=0.8 & e<=1e-10):", f"{m.clean.mean():.1%}", "of", len(m))
