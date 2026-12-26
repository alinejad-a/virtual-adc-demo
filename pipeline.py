"""Reproduce the tissue results from public data.

    python pipeline.py fetch      # reads only the needed files out of a 2.1 GB archive on Zenodo, by byte range
    python pipeline.py prepare    # cell tables: position, tumour call, vessels, target transcript counts
    python pipeline.py run        # simulate every region of both sections, twice: two payload sets (about 80 s per region on one core)
    python pipeline.py tables     # results/*.csv
    python pipeline.py export     # docs/data.js for the interactive page

Downloads and per-region results go to $VADC_CACHE (default ./cache). A region that is already done is skipped,
so `run` can be stopped and started again, or run in two terminals as `run 0` and `run 1` to use two cores.
"""
import os, sys, io, gzip, time, zipfile, urllib.request, numpy as np, pandas as pd, scipy.sparse as sp
from scipy.spatial import cKDTree
from scipy.sparse.csgraph import connected_components
import tiles, analyse

URL = "https://zenodo.org/records/18149456/files/Xenium_human_breast_samples.zip?download=1"
HERE = os.path.dirname(os.path.abspath(__file__)); SAMPLES = ("sample1", "sample2"); TAG = "5mgkg_1e6_strictves"; TAG_REVIEW = "review2"; DOSE_NM = 5.0*139.0
EPI = ["EPCAM", "KRT8", "KRT7", "CDH1"]
OTHER = ["LUM", "POSTN", "PDGFRB", "PDGFRA", "PTPRC", "CD3E", "CD68", "MS4A1", "PECAM1", "VWF", "KRT5", "KRT14", "MYH11", "ACTA2"]
ENDO = ["PECAM1", "VWF", "CLEC14A", "EGFL7", "KDR", "MMRN2", "CD93", "SOX17", "SOX18", "ESM1", "ANGPT2"]
IMMUNE = ["PTPRC", "CD3E", "CD68", "MS4A1", "CD4", "CD8A", "CD14", "CD163", "ITGAX", "CD79A"]
FIBRO = ["LUM", "POSTN", "PDGFRA", "DCN", "COL1A1", "FBLN1"]

class RangeFile(io.RawIOBase):
    """A remote file read by HTTP byte range, so zipfile can pull single members out of a large archive."""
    def __init__(self, url, block=8 << 20):
        self.url, self.block, self.pos, self.cache = url, block, 0, {}
        r = urllib.request.urlopen(urllib.request.Request(url, headers={"Range": "bytes=0-0", "User-Agent": "python-urllib"}), timeout=60)
        self.size = int(r.headers.get("Content-Range").split("/")[1]); r.read()
    def seekable(self): return True
    def readable(self): return True
    def tell(self): return self.pos
    def seek(self, off, whence=0):
        self.pos = off if whence == 0 else (self.pos + off if whence == 1 else self.size + off); return self.pos
    def _blk(self, i):
        if i not in self.cache:
            if len(self.cache) > 3: self.cache.pop(next(iter(self.cache)))
            a = i*self.block; b = min(self.size, a + self.block) - 1
            for attempt in range(3):
                try:
                    self.cache[i] = urllib.request.urlopen(urllib.request.Request(self.url, headers={"Range": f"bytes={a}-{b}", "User-Agent": "python-urllib"}), timeout=180).read(); break
                except Exception:
                    if attempt == 2: raise
                    time.sleep(3)
        return self.cache[i]
    def read(self, n=-1):
        if n < 0: n = self.size - self.pos
        out = bytearray(); end = min(self.size, self.pos + n)
        while self.pos < end:
            i = self.pos // self.block; blk = self._blk(i); o = self.pos - i*self.block
            take = min(len(blk) - o, end - self.pos); out += blk[o:o+take]; self.pos += take
        return bytes(out)

def source_dir():
    p = os.path.join(tiles.cache_dir(), "zenodo_18149456"); os.makedirs(p, exist_ok=True); return p

def fetch():
    z = zipfile.ZipFile(RangeFile(URL))
    for i in z.infolist():
        fn = i.filename
        if i.is_dir() or not (fn.endswith("cells.csv.gz") or "/cell_feature_matrix/" in fn): continue
        out = os.path.join(source_dir(), ("sample1" if "sample1" in fn else "sample2") + "__" + os.path.basename(fn))
        if not (os.path.exists(out) and os.path.getsize(out) == i.file_size):
            with z.open(i) as src, open(out + ".part", "wb") as f:
                while True:
                    b = src.read(1 << 20)
                    if not b: break
                    f.write(b)
            os.replace(out + ".part", out)
        print(f"{os.path.basename(out)}  {os.path.getsize(out)/1e6:.1f} MB", flush=True)

def build_cells(smp):
    """Per-cell table of one section. Tumour: at least 3 epithelial transcripts and at least 3 times the other-lineage sum.
    Endothelial (strict rule): at least 5 endothelial transcripts, more than twice the epithelial sum, more than the immune
    sum and more than the fibroblast sum. Called endothelial cells within 15 um of each other are merged into one vessel."""
    src = source_dir(); cells = pd.read_csv(os.path.join(src, f"{smp}__cells.csv.gz")); gn = list(pd.read_csv(os.path.join(src, f"{smp}__features.tsv.gz"), sep="\t", header=None)[1].astype(str))
    bars = pd.read_csv(os.path.join(src, f"{smp}__barcodes.tsv.gz"), header=None)[0].astype(str).values
    with gzip.open(os.path.join(src, f"{smp}__matrix.mtx.gz"), "rt") as f:
        line = f.readline()
        while line.startswith("%"): line = f.readline()
        nr, nc, nnz = map(int, line.split()); tri = pd.read_csv(f, sep=" ", header=None, names=["r", "c", "v"])
    M = sp.csr_matrix((tri.v.values, (tri.r.values-1, tri.c.values-1)), shape=(nr, nc))
    assert nc == len(cells) and (cells.cell_id.astype(str).values == bars).all(), "cell order differs between the cell table and the count matrix"
    row = lambda L: np.asarray(M[[gn.index(g) for g in L if g in gn]].sum(0)).ravel(); one = lambda g: np.asarray(M[gn.index(g)].todense()).ravel()
    epi, oth, endo, imm, fib = row(EPI), row(OTHER), row(ENDO), row(IMMUNE), row(FIBRO)
    tumour = (epi >= 3) & (epi >= 3*oth); is_endo = (endo >= 5) & (endo > 2*epi) & (endo > imm) & (endo > fib)
    xy = cells[["x_centroid", "y_centroid"]].values.astype(float); xy -= xy.min(0); exy = xy[is_endo]
    pairs = cKDTree(exy).query_pairs(15.0, output_type="ndarray")
    A = sp.coo_matrix((np.ones(len(pairs)), (pairs[:, 0], pairs[:, 1])), shape=(len(exy), len(exy))); ncomp, lab = connected_components(A, directed=False)
    ves = np.column_stack([np.bincount(lab, weights=exy[:, k])/np.bincount(lab) for k in (0, 1)])
    return dict(xy=xy, tumour=tumour, is_endo=is_endo, ves=ves, erbb2=one("ERBB2"), tacstd2=one("TACSTD2"), dves=cKDTree(ves).query(xy)[0])

def prepare():
    for smp in SAMPLES:
        d = build_cells(smp); np.savez(os.path.join(tiles.cache_dir(), f"{smp}strict_cells.npz"), **d)
        print(f"{smp}: cells {len(d['xy'])}, tumour {int(d['tumour'].sum())}, endothelial {int(d['is_endo'].sum())}, vessels {len(d['ves'])}", flush=True)

def regions(d, gene="erbb2", min_tumour=50, tile=500.0):
    """500 um regions with at least min_tumour tumour cells, and the antigen scale: target-positive tumour cells average 1e6 receptors (1e-3 nM per receptor)."""
    t = d["tumour"]; key = pd.Series(1, index=pd.MultiIndex.from_arrays([(d["xy"][t, 0]//tile).astype(int), (d["xy"][t, 1]//tile).astype(int)])).groupby(level=[0, 1]).sum()
    c = d[gene].astype(float); return [(int(i), int(j)) for (i, j), n in key.items() if n >= min_tumour], 1e6*1e-3/c[t & (c >= 1)].mean()

def run(half=None):
    for smp in SAMPLES:
        d = dict(np.load(os.path.join(tiles.cache_dir(), f"{smp}strict_cells.npz"), allow_pickle=True)); todo, scale = regions(d)
        part = todo if half is None else todo[int(half)::2]; out = os.path.join(tiles.cache_dir(), "tiles")
        tiles.run_many(f"{smp}strict", "erbb2", part, scale, DOSE_NM, out, TAG)                                  # bystander payloads at three diffusivities
        tiles.run_many(f"{smp}strict", "erbb2", part, scale, DOSE_NM, out, TAG_REVIEW, payloads=tiles.PAY_REVIEW)   # non-bystander payloads at four loss rates

def tables():
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    for smp in SAMPLES:
        T = analyse.collate(f"{smp}strict", "erbb2", TAG); T.to_csv(os.path.join(HERE, "results", f"{smp}_erbb2_regions.csv"), index=False); analyse.summary(T, smp)
        analyse.collate(f"{smp}strict", "erbb2", TAG_REVIEW).to_csv(os.path.join(HERE, "results", f"{smp}_erbb2_review_regions.csv"), index=False)

if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else ""
    if cmd == "fetch": fetch()
    elif cmd == "prepare": prepare()
    elif cmd == "run": run(sys.argv[2] if len(sys.argv) > 2 else None)
    elif cmd == "tables": tables()
    elif cmd == "export":
        import export_demo; export_demo.main(os.path.join(HERE, "docs", "data.js"))
    else: print(__doc__)
