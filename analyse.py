"""Collate per-region results of a tile run and summarise them."""
import os, glob, json, re, numpy as np, pandas as pd
from scipy.stats import spearmanr, rankdata
import tiles

def collate(sample, gene, tag):
    out = os.path.join(tiles.cache_dir(), "tiles"); pat = re.compile(rf"^{sample}_{gene}_{re.escape(tag)}_(\d+)_(\d+)\.json$")
    T = pd.DataFrame([json.load(open(os.path.join(out, f))) for f in sorted(os.listdir(out)) if pat.match(f)])
    y = T["no re-uptake|ge120"]; T["rank_presence"] = rankdata(-T.posfrac, method="min"); T["rank_model"] = rankdata(-y, method="min")
    return T.sort_values(["i", "j"]).reset_index(drop=True)

def summary(T, label):
    w = T.n_tum.values; pool = lambda c: float(np.sum(T[c].values*w)/w.sum()); q = lambda s: np.round(np.nanpercentile(s, [0, 10, 50, 90, 100]), 3).tolist(); y = T["no re-uptake|ge120"]
    print(f"== {label}: regions {len(T)}, tumour cells {int(w.sum())}, regions without a vessel {int(T.get('no_vessel', pd.Series(dtype=float)).notna().sum())}")
    for pn in ("D1", "D10", "D100", "no re-uptake"):
        print(f"   pooled {pn:13s} >=10 nM {pool(pn+'|ge10'):.3f}  >=120 nM {pool(pn+'|ge120'):.3f}  >=500 nM {pool(pn+'|ge500'):.3f}")
    print("   across regions (min, 10th, median, 90th, max): no re-uptake >=120:", q(y), "| D10 >=120:", q(T["D10|ge120"]), "| vessel distance um:", q(T.dves_med))
    cv = T.cov25.dropna(); print(f"   all tumour cells target-positive in {int((T.posfrac == 1).sum())} regions; fixed-radius coverage defined in {len(cv)}, at least 0.99 in {int((cv >= 0.99).sum())}")
    for col in ("dves_med", "wall_per_area", "mean_count"):
        r, p = spearmanr(T[col], y); print(f"   Spearman of reach (no re-uptake) with {col}: {r:+.2f} (p {p:.0e})", end=";")
    full = T[T.posfrac == 1.0]; print(f"\n   among all-positive regions, reach runs {full['no re-uptake|ge120'].min():.3f} to {full['no re-uptake|ge120'].max():.3f}")
    big = full[full.n_tum >= 200].sort_values("no re-uptake|ge120")
    if len(big):
        e = big.iloc[0]; print(f"   example: region ({int(e.i)}, {int(e.j)}), {int(e.n_tum)} tumour cells, all positive; presence rank tied first with {int((T.rank_presence == 1).sum())-1} others; model rank {int(e.rank_model)} of {len(T)}; reach {e['no re-uptake|ge120']:.3f} without and {e['D10|ge120']:.3f} with re-uptake; vessel distance {e.dves_med:.0f} um (median region {T.dves_med.median():.0f}); transcripts per cell {e.mean_count:.1f}")
    return dict(pool_D10=pool("D10|ge120"), pool_none=pool("no re-uptake|ge120"), pool_D10_500=pool("D10|ge500"), pool_none_500=pool("no re-uptake|ge500"))
