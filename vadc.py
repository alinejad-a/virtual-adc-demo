"""virtual-adc: ADC and payload transport on a 2D voxel map of tissue.

Equations: Burton, Bottino & Secomb, AAPS J 2020;22:12 (doi:10.1208/s12248-019-0390-2), their
"Governing Equations", with the antigen concentration a map instead of one number, and one
intracellular payload pool per voxel. Concentrations are per total tissue volume (nM), lengths in
micrometres, time in seconds. The section is treated as a plane crossed by vessels at right angles,
so everything is per unit depth.
"""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla

def laplacian(mask, h):
    """5-point Laplacian on the voxels where mask is True; no flux across the mask edge."""
    ny, nx = mask.shape
    idx = -np.ones(mask.shape, dtype=np.int64); n = int(mask.sum()); idx[mask] = np.arange(n)
    rows, cols, vals = [], [], []; diag = np.zeros(n)
    for dy, dx in ((0, 1), (1, 0)):
        a = mask[:ny-dy, :nx-dx] & mask[dy:, dx:]
        i = idx[:ny-dy, :nx-dx][a]; j = idx[dy:, dx:][a]
        rows += [i, j]; cols += [j, i]; vals += [np.ones(i.size), np.ones(i.size)]
        np.add.at(diag, i, -1.0); np.add.at(diag, j, -1.0)
    rows.append(np.arange(n)); cols.append(np.arange(n)); vals.append(diag)
    L = sp.csc_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(n, n)) / h**2
    return L, idx

def plasma(t, p):
    if p.get("const_plasma"): return p["Cp0"]
    ln2 = np.log(2.0)
    return p["Cp0"] * (p["alpha"]*np.exp(-ln2*t/p["tau_a"]) + p["beta"]*np.exp(-ln2*t/p["tau_b"]))

def simulate(mask, h, Agtot, sv, p, t_end, dt, payloads=None, snapshots=(), newton_tol=1e-9, max_newton=40, refactor_every=3):
    """Advance the model from t=0 (no drug in tissue) to t_end with implicit Euler steps of dt.

    mask  : bool (ny, nx), tissue voxels.            Agtot : nM, total antigen per tissue volume (ny, nx).
    sv    : 1/um, vessel wall area per tissue volume in each voxel (0 away from vessels).
    p     : ADC parameters, plus default payload parameters (see SPEC.md).
    payloads : {name: {D_pay, P_pay, k_out, k_in, DAR}}; all share one ADC solution, which they do not affect.
    Returns fields on the grid, per-payload results under ["pay"][name], and conservation diagnostics.
    """
    L, idx = laplacian(mask, h); n = int(mask.sum()); I_ = sp.identity(n, format="csc")
    T = Agtot[mask].astype(float); s = sv[mask].astype(float)
    phe, phc = p["phi_e"], 1.0 - p["phi_e"]
    kap = p["k_on"]/phe; q = p["k_off"] + p["k_int"]; vol = h*h
    if payloads is None:
        payloads = {"default": {k: p[k] for k in ("D_pay", "P_pay", "k_out", "k_in", "DAR")}}
    C = np.zeros(n); B = np.zeros(n); In = np.zeros(n)
    A0 = (I_/dt - p["D_adc"]*L + sp.diags(s*p["P_adc"]/phe)).tocsc()
    pay = {}
    for name, pp in payloads.items():
        kin_t = (phc/phe)*pp["k_in"]                  # uptake of extracellular payload, tissue basis
        Mp = (I_/dt - pp["D_pay"]*L + sp.diags(np.full(n, kin_t) + s*pp["P_pay"]/phe
              - pp["k_out"]*kin_t*dt/(1.0 + dt*pp["k_out"]))).tocsc()
        pay[name] = dict(pp=pp, kin_t=kin_t, lu=spla.splu(Mp), Pi=np.zeros(n), Pe=np.zeros(n), Pimax=np.zeros(n),
                         Piauc=np.zeros(n), released=0.0, washout=0.0)
    d = dict(adc_in=0.0, adc_degraded=0.0, newton_iters=[])
    Bmax = np.zeros(n); satmax = np.zeros(n); snaps = {}
    nsteps = int(round(t_end/dt)); snap_steps = {int(round(ts/dt)): ts for ts in snapshots}
    for k in range(1, nsteps+1):
        t = k*dt; Cp = plasma(t, p)
        rhs0 = C/dt + s*p["P_adc"]*Cp; Bn = B.copy()
        for it in range(max_newton):
            a = kap*C; den = 1.0 + dt*(a + q)
            Bk = (Bn + dt*a*T)/den
            R = a*(T - Bk) - p["k_off"]*Bk
            F = A0 @ C + R - rhs0
            if it % refactor_every == 0:
                dBda = dt*(T*(1.0 + dt*q) - Bn)/den**2
                lu = spla.splu((A0 + sp.diags(kap*((T - Bk) - (a + p["k_off"])*dBda))).tocsc())
            delta = lu.solve(-F)
            C = np.maximum(C + delta, 0.0)
            if np.max(np.abs(delta)) <= newton_tol*(1e-12 + np.max(C)): break
        d["newton_iters"].append(it+1)
        a = kap*C; B = (Bn + dt*a*T)/(1.0 + dt*(a + q))
        In = (In + dt*p["k_int"]*B)/(1.0 + dt*p["k_deg"])
        d["adc_in"] += dt*vol*np.sum(s*p["P_adc"]*(Cp - C/phe))
        d["adc_degraded"] += dt*vol*np.sum(p["k_deg"]*In)
        Bmax = np.maximum(Bmax, B)
        for name, y in pay.items():
            pp = y["pp"]; S = pp["DAR"]*p["k_deg"]*In
            y["Pe"] = y["lu"].solve(y["Pe"]/dt + pp["k_out"]*(y["Pi"] + dt*S)/(1.0 + dt*pp["k_out"]))
            y["Pi"] = (y["Pi"] + dt*(S + y["kin_t"]*y["Pe"]))/(1.0 + dt*pp["k_out"])
            y["released"] += dt*vol*np.sum(S); y["washout"] += dt*vol*np.sum(s*pp["P_pay"]*y["Pe"]/phe)
            y["Pimax"] = np.maximum(y["Pimax"], y["Pi"]/phc); y["Piauc"] += dt*y["Pi"]/phc
        if k in snap_steps:
            snaps[snap_steps[k]] = dict(C=C.copy(), B=B.copy(), I=In.copy())
    d["adc_tissue"] = vol*np.sum(C + B + In)
    d["adc_balance_rel"] = (d["adc_in"] - d["adc_degraded"] - d["adc_tissue"])/max(abs(d["adc_in"]), 1e-300)
    def grid(v):
        g = np.full(mask.shape, np.nan); g[mask] = v; return g
    out = dict(C=grid(C), B=grid(B), I=grid(In), Bmax=grid(Bmax), diag=d, pay={},
               snaps={k_: {f: grid(v) for f, v in s_.items()} for k_, s_ in snaps.items()})
    for name, y in pay.items():
        tissue = vol*np.sum(y["Pi"] + y["Pe"])
        out["pay"][name] = dict(Pimax=grid(y["Pimax"]), Piauc=grid(y["Piauc"]), Pi=grid(y["Pi"]/phc), Pe=grid(y["Pe"]),
                                released=y["released"], washout=y["washout"],
                                balance_rel=(y["released"] - y["washout"] - tissue)/max(y["released"], 1e-300))
    return out

def krogh_grid(R, rc, h, ring=True):
    """Disc of radius R with one vessel of radius rc at the centre.
    ring=True: lumen voxels removed, wall area 2*pi*rc shared by the voxels that touch the lumen.
    ring=False: no hole; the same wall area put into the four voxels around the centre (a line source)."""
    m = int(np.ceil(R/h)); ax = (np.arange(-m, m) + 0.5)*h; X, Y = np.meshgrid(ax, ax); r = np.hypot(X, Y)
    disc = r <= R; sv = np.zeros(disc.shape)
    if ring:
        lumen = r < rc; mask = disc & ~lumen
        nb = np.zeros_like(lumen)
        nb[1:, :] |= lumen[:-1, :]; nb[:-1, :] |= lumen[1:, :]; nb[:, 1:] |= lumen[:, :-1]; nb[:, :-1] |= lumen[:, 1:]
        wall = nb & mask; sv[wall] = 2*np.pi*rc/(wall.sum()*h*h)
    else:
        mask = disc; c = (r < h*0.8); sv[c] = 2*np.pi*rc/(c.sum()*h*h)
    return mask, sv, r

def bystander_coverage(xy_pos, xy_neg, radius):
    """Fixed-radius score: share of target-negative tumour cells within `radius` of a target-positive one."""
    from scipy.spatial import cKDTree
    if len(xy_neg) == 0: return np.nan
    if len(xy_pos) == 0: return 0.0
    dmin, _ = cKDTree(xy_pos).query(xy_neg, k=1)
    return float(np.mean(dmin <= radius))


def vessel_grid(shape, h, centers, rc):
    """Tissue mask and vessel-wall map for vessels of radius rc at `centers` (x, y in um) crossing the plane.
    Lumen voxels are removed; each vessel's wall area 2*pi*rc is shared by the tissue voxels touching its lumen."""
    ny, nx = shape; X, Y = np.meshgrid((np.arange(nx)+0.5)*h, (np.arange(ny)+0.5)*h)
    centers = np.atleast_2d(np.asarray(centers, float)); lumen = np.zeros(shape, bool); owner = -np.ones(shape, int)
    for i, (cx, cy) in enumerate(centers):
        dsk = np.hypot(X-cx, Y-cy) < rc
        if not dsk.any(): dsk[min(int(cy//h), ny-1), min(int(cx//h), nx-1)] = True
        owner[dsk & ~lumen] = i; lumen |= dsk
    mask = ~lumen; sv = np.zeros(shape)
    for i in range(len(centers)):
        mine = owner == i; nb = np.zeros(shape, bool)
        nb[1:, :] |= mine[:-1, :]; nb[:-1, :] |= mine[1:, :]; nb[:, 1:] |= mine[:, :-1]; nb[:, :-1] |= mine[:, 1:]
        wall = nb & mask
        if wall.any(): sv[wall] += 2*np.pi*rc/(wall.sum()*h*h)
    return mask, sv

def cells_to_grid(shape, h, xy, max_dist=None):
    """Index of the nearest cell centre for every voxel (-1 where none lies within max_dist)."""
    from scipy.spatial import cKDTree
    ny, nx = shape; X, Y = np.meshgrid((np.arange(nx)+0.5)*h, (np.arange(ny)+0.5)*h)
    dist, j = cKDTree(xy).query(np.c_[X.ravel(), Y.ravel()], k=1)
    j = j.reshape(shape)
    if max_dist is not None: j[dist.reshape(shape) > max_dist] = -1
    return j

def per_cell(field, cell_index, n_cells, how="mean"):
    """Summarise a voxel field over each cell's voxels."""
    ok = (cell_index >= 0) & np.isfinite(field); ci = cell_index[ok]; v = field[ok]
    cnt = np.bincount(ci, minlength=n_cells).astype(float)
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.bincount(ci, weights=v, minlength=n_cells)/cnt
