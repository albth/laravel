"""H01 pass 1 (corrected): soma-surface-to-vessel gap for every typed soma.

Vessel definition
-----------------
`masking` class 4 is the blood-vessel class (endothelium + wall) but it also
fires on ~22,000 sub-micron specks per 300 um block, which put a spurious
"vessel" voxel beside every soma.  Keeping only connected components of at
least MIN_COMP_UM3 removes 99.5% of the components while retaining 91% of the
class-4 volume and 100% of the lumen.  The lumen segmentation
(`blood_vessels_segmented`) is unioned in because it covers ~16% of lumen
voxels that class 4 misses.

  vessel_wall = (class-4 components >= 100 um^3)  U  lumen
  lumen       = blood_vessels_segmented > 0

Both gaps are recorded: wall (the surface an astrocyte actually apposes) and
lumen (comparable to the MICrONS measurement, which used lumen only).

Somata: cell_bodies at 256 x 256 x 2112 nm, keyed by soma_id from somas.csv.
NB the 512 nm scale of cell_bodies is EMPTY in the release.
"""
import os, sys, glob, time
import numpy as np, pandas as pd
from scipy import ndimage as ndi
from scipy.spatial import cKDTree
from cloudvolume import CloudVolume

B = 'gs://h01-release/data/20210601'
# optional "worker total" args split the tiles across processes; each worker
# writes its own CSV and skips tiles any other file already recorded.
WIDX = int(sys.argv[1]) if len(sys.argv) > 2 else 0
NW = int(sys.argv[2]) if len(sys.argv) > 2 else 1
BASE = 'pass1b_gaps.csv'
OUT = BASE if NW == 1 else f'pass1b_gaps_w{WIDX}.csv'
TILE_UM, HALO_UM = 320.0, 28.0
MIN_COMP_UM3 = 100.0
ANN = np.array([8, 8, 33])

cv = lambda p: CloudVolume(f'{B}/{p}', progress=False, use_https=True,
                           fill_missing=True, parallel=False)
mk_v, cb_v, ve_v = cv('masking'), cv('cell_bodies'), cv('blood_vessels_segmented')
mip = lambda v, res: next(i for i, s in enumerate(v.info['scales'])
                          if tuple(s['resolution'])[:2] == (res, res))
MK, CB, VE = mip(mk_v, 512), mip(cb_v, 256), mip(ve_v, 512)
RMK = np.array(mk_v.info['scales'][MK]['resolution'])
RCB = np.array(cb_v.info['scales'][CB]['resolution'])
RVE = np.array(ve_v.info['scales'][VE]['resolution'])
SMK = np.array(mk_v.info['scales'][MK]['size'])
SCB = np.array(cb_v.info['scales'][CB]['size'])
SVE = np.array(ve_v.info['scales'][VE]['size'])
VOX = np.prod(RMK) / 1e9
print(f'masking     {tuple(RMK)} size {tuple(SMK)}', flush=True)
print(f'cell_bodies {tuple(RCB)} size {tuple(SCB)}', flush=True)
print(f'lumen       {tuple(RVE)} size {tuple(SVE)}', flush=True)
assert RVE[0] == RMK[0] and RVE[1] == RMK[1], 'lumen/masking XY grids must match'

df = pd.read_csv('somas.csv', na_values=['NULL'])
n0 = len(df)
df = df[(df.x > 0) | (df.y > 0)].copy()
df['xnm'], df['ynm'], df['znm'] = df.x * ANN[0], df.y * ANN[1], df.z * ANN[2]
print(f'{len(df)} somata ({n0 - len(df)} dropped for (0,0) coords)', flush=True)

EXT = SMK * RMK
T, HA = TILE_UM * 1000, HALO_UM * 1000
nx, ny = int(np.ceil(EXT[0] / T)), int(np.ceil(EXT[1] / T))
print(f'extent {tuple((EXT / 1000).round(1))} um -> {nx} x {ny} = {nx * ny} tiles', flush=True)

st6 = ndi.generate_binary_structure(3, 1)
st26 = np.ones((3, 3, 3), bool)


def surface_nm(mask, origin_vox, res):
    if not mask.any():
        return np.empty((0, 3))
    idx = np.argwhere(mask & ~ndi.binary_erosion(mask, st6, border_value=0))
    return (idx + origin_vox) * res + res / 2.0


def grab(v, m, R, S, lo, hi):
    a = np.maximum((lo // R).astype(int), 0)
    b = np.minimum(np.ceil(hi / R).astype(int), S)
    return np.asarray(v.download(tuple(slice(int(x), int(y))
                                       for x, y in zip(a, b)), mip=m)[..., 0]), a


COLS = ('tile,soma_id,celltype,layer,xnm,ynm,znm,soma_vox,n_surface,'
        'gap_wall_nm,wx,wy,wz,gap_lumen_nm,lx,ly,lz\n')
done = set()
for f in glob.glob('pass1b_gaps*.csv'):
    try:
        done |= set(pd.read_csv(f).tile.dropna().astype(int))
    except Exception:
        pass
if not os.path.exists(OUT):
    open(OUT, 'w').write(COLS)
print(f'worker {WIDX}/{NW} -> {OUT}; {len(done)} tiles already recorded', flush=True)

t_all = time.time()
for ti in range(nx * ny):
    if ti in done or ti % NW != WIDX:
        continue
    iy, ix = divmod(ti, nx)
    x0, x1 = ix * T, min((ix + 1) * T, EXT[0])
    y0, y1 = iy * T, min((iy + 1) * T, EXT[1])
    core = df[(df.xnm >= x0) & (df.xnm < x1) & (df.ynm >= y0) & (df.ynm < y1)]
    if len(core) == 0:
        open(OUT, 'a').write(f'{ti},,,,,,,,,,,,,,,,\n')
        continue
    lo = np.array([max(x0 - HA, 0), max(y0 - HA, 0), 0])
    hi = np.array([min(x1 + HA, EXT[0]), min(y1 + HA, EXT[1]), EXT[2]])

    t0 = time.time()
    mk, amk = grab(mk_v, MK, RMK, SMK, lo, hi)
    v4 = mk == 4
    del mk
    lab, _ = ndi.label(v4, structure=st26)
    sz = np.bincount(lab.ravel())
    sz[0] = 0
    keep = np.flatnonzero(sz * VOX >= MIN_COMP_UM3)
    v4 = np.isin(lab, keep)
    del lab, sz

    ve, ave = grab(ve_v, VE, RVE, SVE, lo, hi)
    lum = ve > 0
    del ve
    # the lumen layer is 1056 nm in z, the masking layer 528 nm: expand the
    # lumen onto the masking grid. Cropping instead would silently delete the
    # upper half of the slab's vessels.
    zf = int(round(RVE[2] / RMK[2]))
    if zf > 1:
        lum = np.repeat(lum, zf, axis=2)
    if lum.shape != v4.shape:
        pad = np.zeros(v4.shape, bool)
        n = [min(a, b) for a, b in zip(lum.shape, v4.shape)]
        pad[:n[0], :n[1], :n[2]] = lum[:n[0], :n[1], :n[2]]
        lum = pad
    wall = v4 | lum
    del v4

    cb, acb = grab(cb_v, CB, RCB, SCB, lo, hi)
    cb = cb.astype(np.int32)
    t_dl = time.time() - t0
    if not (cb > 0).any():
        open(OUT, 'a').write(f'{ti},,,,,,,,,,,,,,,,\n')
        del cb, wall, lum
        continue

    wpts = surface_nm(wall, amk, RMK)
    lpts = surface_nm(lum, amk, RMK)
    wtree = cKDTree(wpts) if len(wpts) else None
    ltree = cKDTree(lpts) if len(lpts) else None
    del wall, lum

    objs = ndi.find_objects(cb)
    rows = []
    for _, s in core.iterrows():
        sid = int(s.soma_id)
        sl = objs[sid - 1] if 0 < sid <= len(objs) else None
        base = [ti, sid, s.celltype, s.layer, s.xnm, s.ynm, s.znm]
        if sl is None:
            rows.append(base + [0, 0] + [''] * 8)
            continue
        sub = cb[sl] == sid
        nv = int(sub.sum())
        pts = surface_nm(sub, acb + np.array([x.start for x in sl]), RCB)
        r = base + [nv, len(pts)]
        for tree, tp in ((wtree, wpts), (ltree, lpts)):
            if tree is None or len(pts) == 0:
                r += [''] * 4
                continue
            d, j = tree.query(pts, k=1)
            k = int(np.argmin(d))
            p = tp[j[k]]
            r += [round(float(d[k]), 1), round(float(p[0]), 1),
                  round(float(p[1]), 1), round(float(p[2]), 1)]
        rows.append(r)
    del cb, objs
    with open(OUT, 'a') as f:
        for r in rows:
            f.write(','.join(str(x) for x in r) + '\n')
    print(f'tile {ti + 1}/{nx * ny} somata={len(core)} wall_pts={len(wpts)} '
          f'lum_pts={len(lpts)} dl={t_dl:.0f}s elapsed={(time.time() - t_all) / 60:.1f}min',
          flush=True)

print(f'DONE in {(time.time() - t_all) / 60:.1f} min', flush=True)
