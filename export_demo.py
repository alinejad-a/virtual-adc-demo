"""Pack region and per-cell results into docs/data.js for the interactive page.

Per-cell peak payload is stored in one byte on a log scale with 40 steps per decade, anchored at 120 nM:
    q = 128 + floor(40*log10(nM/120)), clipped to 1..255; q = 0 marks a cell that has no grid voxel.
A cell is at or above a threshold of 120*10**(k/40) nM exactly when q >= 128 + k, so the page's shares at
120 nM equal the shares in the region tables. Positions are stored in 2 um steps from the region's corner.
"""
import os, sys, json, base64, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import analyse, tiles

TAG, TAG_REVIEW = "5mgkg_1e6_strictves", "review2"
# page key -> (run, column in that run's per-region files)
PAY = {"d10": (TAG_REVIEW, "D10"), "kept": (TAG_REVIEW, "retained"), "slow": (TAG_REVIEW, "slow efflux"), "loss5h": (TAG_REVIEW, "loss 3.94e-5"),
       "none": (TAG_REVIEW, "no re-uptake"), "d1": (TAG, "D1"), "d100": (TAG, "D100")}
b64 = lambda a: base64.b64encode(np.ascontiguousarray(a, dtype=np.uint8).tobytes()).decode()

def qpay(v):
    v = np.asarray(v, float); out = np.zeros(len(v), np.uint8); ok = ~np.isnan(v)
    with np.errstate(divide="ignore"):
        q = 128 + np.floor(40*np.log10(np.maximum(v[ok], 1e-300)/120.0))
    out[ok] = np.clip(q, 1, 255); return out

def section(sample, gene, name, note, tile=500.0):
    cache = tiles.cache_dir(); out = os.path.join(cache, "tiles")
    d = dict(np.load(os.path.join(cache, f"{sample}_cells.npz"), allow_pickle=True)); T = analyse.collate(sample, gene, TAG)
    xy, tum, ves, cnt = d["xy"], d["tumour"], d["ves"], d[gene]; tx, ty = (xy[:, 0]//tile).astype(int), (xy[:, 1]//tile).astype(int); vx, vy = (ves[:, 0]//tile).astype(int), (ves[:, 1]//tile).astype(int)
    X, Y, C = [], [], []; P = {k: [] for k in PAY}; BX, BY = [], []; regs = []; off = 0; boff = 0
    for r in T.itertuples():
        z = {t: np.load(os.path.join(out, f"{sample}_{gene}_{t}_{r.i}_{r.j}.npz")) for t in (TAG, TAG_REVIEW)}; idx = z[TAG]["idx"]; o = np.array([r.i*tile, r.j*tile])
        assert np.array_equal(idx, z[TAG_REVIEW]["idx"]), "the two runs list different cells for a region"
        X.append(np.clip((xy[idx, 0]-o[0])//2, 0, 249)); Y.append(np.clip((xy[idx, 1]-o[1])//2, 0, 249)); C.append(np.clip(cnt[idx], 0, 255))
        for k, (t, col) in PAY.items(): P[k].append(qpay(z[t][col]))
        bg = np.where((tx == r.i) & (ty == r.j) & ~tum)[0]; BX.append(np.clip((xy[bg, 0]-o[0])//2, 0, 249)); BY.append(np.clip((xy[bg, 1]-o[1])//2, 0, 249))
        v = ves[(vx == r.i) & (vy == r.j)] - o
        regs.append(dict(i=int(r.i), j=int(r.j), n=int(len(idx)), off=off, bn=int(len(bg)), boff=boff, pos=round(float(r.posfrac), 4), cov=None if np.isnan(r.cov25) else round(float(r.cov25), 3),
                         dv=round(float(r.dves_med), 3), mc=round(float(r.mean_count), 1), ves=[[int(a//2), int(b//2)] for a, b in v]))
        off += len(idx); boff += len(bg)
    cat = lambda L: np.concatenate(L) if L else np.zeros(0)
    return dict(id=sample, name=name, note=note, gene=gene.upper(), nx=int(T.i.max())+1, ny=int(T.j.max())+1, cells_total=int(len(xy)), tumour_total=int(off), regions=regs,
                x=b64(cat(X)), y=b64(cat(Y)), c=b64(cat(C)), p={k: b64(cat(v)) for k, v in P.items()}, bx=b64(cat(BX)), by=b64(cat(BY)))

def main(dst):
    par = lambda t, col: (tiles.PAY_REVIEW if t == TAG_REVIEW else tiles.PAY)[col]
    pays = [dict(id=k, D=par(t, col)["D_pay"], k_in=par(t, col)["k_in"], k_out=float(par(t, col)["k_out"])) for k, (t, col) in PAY.items()]
    data = dict(payloads=pays, dose_mg_kg=5, hours=72, sections=[
        section("sample1strict", "erbb2", "Section 1", "167,780 cells"), section("sample2strict", "erbb2", "Section 2", "a different sample, 142,272 cells")])
    os.makedirs(os.path.dirname(dst), exist_ok=True)
    open(dst, "w").write("window.VADC = " + json.dumps(data, separators=(",", ":")) + ";\n"); return data

if __name__ == "__main__":
    main(os.path.join(os.path.dirname(os.path.abspath(__file__)), "docs", "data.js"))
