"""Tile runner: the transport model on 500 um tiles of a full section, each simulated with a halo."""
import os, json, time, numpy as np
from scipy.spatial import cKDTree
import vadc

def cache_dir():
    """Folder for downloaded data and per-region results: $VADC_CACHE, else ./cache."""
    p = os.environ.get("VADC_CACHE", "cache"); os.makedirs(p, exist_ok=True); return p

PB = dict(D_adc=15.0, P_adc=0.003, k_on=2e-4, k_off=1e-5, k_int=1e-4, k_deg=1e-4, phi_e=0.4,
          alpha=0.4, beta=0.6, tau_a=2*3600., tau_b=60*3600.)
PAY = {"D1": dict(D_pay=1.0, P_pay=1.0, k_out=1e-4, k_in=1e-3, DAR=4.0), "D10": dict(D_pay=10.0, P_pay=1.0, k_out=1e-4, k_in=1e-3, DAR=4.0),
       "D100": dict(D_pay=100.0, P_pay=1.0, k_out=1e-4, k_in=1e-3, DAR=4.0), "no re-uptake": dict(D_pay=10.0, P_pay=1.0, k_out=1e-4, k_in=0.0, DAR=4.0)}
# Payload set added by the pharmacology review. Non-bystander payloads do not re-enter cells (k_in = 0) and differ in how fast
# they are lost from the cell that released them: never (the source paper's own no-bystander case), with a 58 h half-life
# (middle of the 44-73 h efflux half-life measured for the T-DM1 catabolite, Maass et al. 2016), at 3.94e-5 /s (cytotoxin loss
# rate of the T-DM1 model of Menezes et al. 2020, which is where the 120 nM threshold comes from), or at 1e-4 /s (first version).
_B = dict(D_pay=10.0, P_pay=1.0, DAR=4.0)
PAY_REVIEW = {"D10": dict(_B, k_out=1e-4, k_in=1e-3), "no re-uptake": dict(_B, k_out=1e-4, k_in=0.0), "loss 3.94e-5": dict(_B, k_out=3.94e-5, k_in=0.0),
              "slow efflux": dict(_B, k_out=np.log(2)/(58*3600.0), k_in=0.0), "retained": dict(_B, k_out=0.0, k_in=0.0)}

def run_tile(d, counts, i, j, scale_nM, dose_nM, tile=500.0, halo=100.0, h=5.0, rc=8.0, dt=960.0, t_end=3*86400.0, payloads=PAY):
    """d: per-cell arrays of the section (xy, tumour, ves, dves). counts: target transcripts per cell.
    Returns summary numbers for the tile's core tumour cells and their per-cell values."""
    xy, tumour, ves = d["xy"], d["tumour"], d["ves"]
    x0, y0 = i*tile - halo, j*tile - halo; side = tile + 2*halo
    inb = (xy[:, 0] >= x0) & (xy[:, 0] < x0 + side) & (xy[:, 1] >= y0) & (xy[:, 1] < y0 + side)
    idx = np.where(inb)[0]; lxy = xy[idx] - [x0, y0]
    vin = (ves[:, 0] >= x0) & (ves[:, 0] < x0 + side) & (ves[:, 1] >= y0) & (ves[:, 1] < y0 + side); lves = ves[vin] - [x0, y0]
    shape = (int(side/h), int(side/h)); n = len(idx)
    core = (xy[idx, 0] >= i*tile) & (xy[idx, 0] < (i+1)*tile) & (xy[idx, 1] >= j*tile) & (xy[idx, 1] < (j+1)*tile) & tumour[idx]
    c = counts[idx].astype(float); res = dict(i=int(i), j=int(j), n_tum=int(core.sum()), n_ves_domain=int(len(lves)))
    pos, neg = core & (c >= 1), core & (c == 0)
    res.update(posfrac=float(pos.sum()/max(core.sum(), 1)), mean_count=float(c[core].mean()), n_neg=int(neg.sum()), dves_med=float(np.median(d["dves"][idx][core])))
    for r in (25.0, 50.0):
        res[f"cov{int(r)}"] = vadc.bystander_coverage(lxy[pos], lxy[neg], r) if neg.any() else float("nan")
    if len(lves) == 0:
        res["no_vessel"] = True; return res, None
    mask, sv = vadc.vessel_grid(shape, h, lves, rc); cell_of = vadc.cells_to_grid(shape, h, lxy, max_dist=10.0)
    ag = np.where(mask & (cell_of >= 0), (c*scale_nM)[np.clip(cell_of, 0, None)], 0.0)
    t0 = time.time(); o = vadc.simulate(mask, h, ag, sv, dict(PB, Cp0=dose_nM), t_end=t_end, dt=dt, payloads=payloads)
    with np.errstate(invalid="ignore", divide="ignore"):
        sat = vadc.per_cell(o["Bmax"]/np.where(ag > 0, ag, np.nan), cell_of, n)
    res.update(secs=time.time()-t0, voxels=int(mask.sum()), wall_per_area=float(sv[mask].sum()*h*h/(side*side)),
               pos_half_saturated=float(np.nanmean(sat[pos] >= 0.5)) if pos.any() else float("nan"), mean_sat=float(np.nanmean(sat[pos])) if pos.any() else float("nan"),
               adc_in=float(o["diag"]["adc_in"]), no_voxel=int(np.isnan(vadc.per_cell(o["Bmax"], cell_of, n)[core]).sum()))
    cells = dict(idx=idx[core], sat=sat[core])
    for pn in payloads:
        v = vadc.per_cell(o["pay"][pn]["Pimax"], cell_of, n)[core]; cells[pn] = v
        res.update({f"{pn}|ge10": float(np.nanmean(v >= 10)), f"{pn}|ge120": float(np.nanmean(v >= 120)), f"{pn}|ge500": float(np.nanmean(v >= 500)),
                    f"{pn}|median": float(np.nanmedian(v)), f"{pn}|p10": float(np.nanpercentile(v, 10)),
                    f"{pn}|washout": float(o["pay"][pn]["washout"]/max(o["pay"][pn]["released"], 1e-300))})
    return res, cells

def run_many(sample, gene, tiles, scale_nM, dose_nM, outdir, tag, **kw):
    cache = cache_dir(); d = dict(np.load(os.path.join(cache, f"{sample}_cells.npz"), allow_pickle=True))
    counts = d[gene]; os.makedirs(outdir, exist_ok=True); done = 0
    for (i, j) in tiles:
        fj = os.path.join(outdir, f"{sample}_{gene}_{tag}_{i}_{j}.json")
        if os.path.exists(fj): continue
        res, cells = run_tile(d, counts, i, j, scale_nM, dose_nM, **kw)
        if cells is not None: np.savez(fj[:-5] + ".npz", **cells)
        json.dump(res, open(fj + ".part", "w")); os.replace(fj + ".part", fj); done += 1
        if done % 10 == 0: print(f"{sample} {gene} {tag}: {done} tiles done", flush=True)
    print(f"{sample} {gene} {tag}: finished {done} new tiles", flush=True)
