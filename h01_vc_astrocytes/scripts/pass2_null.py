"""H01 pass 2: shape-preserving null for soma-to-vessel contact.

For each sampled soma, take its real voxel shape and drop it at random valid
positions in the same tile -- inside tissue, not overlapping a vessel -- then
measure the same soma-surface-to-lumen gap.  Observed / chance is the
enrichment, which is what is comparable to the 2.5x measured in mouse.

Vessel = blood_vessels_segmented (lumen).  NOT masking class 4: at astrocyte
contact sites 61% of class-4 voxels are themselves labelled astrocyte by the
subcompartment model, so class 4 absorbs the perivascular endfoot sheath and
scoring contact against it is circular.

Observed and null are both computed here on one 512 x 512 x 528 nm grid, by
KD-tree to the lumen surface, so the two are measured identically.
"""
import os, sys, glob, time
import numpy as np, pandas as pd
from scipy import ndimage as ndi
from scipy.spatial import cKDTree
from cloudvolume import CloudVolume

B = 'gs://h01-release/data/20210601'
WIDX = int(sys.argv[1]) if len(sys.argv) > 2 else 0
NW = int(sys.argv[2]) if len(sys.argv) > 2 else 1
OUT = 'pass2_null.csv' if NW == 1 else f'pass2_null_w{WIDX}.csv'
TILE_UM, HALO_UM = 320.0, 28.0
NPLACE = 50
SURF_STRIDE = 3     # subsample surface points; preserves relative area
MAX_PER_TYPE = 500
EDGE_UM = 12.0
SHIFT_MIN_NM, SHIFT_MAX_NM = 10_000.0, 40_000.0   # as in the MICrONS null
rng = np.random.default_rng(11 + WIDX)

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
st6 = ndi.generate_binary_structure(3, 1)

g = pd.concat([pd.read_csv(f) for f in sorted(glob.glob('pass1b_gaps*.csv'))])
g = g.dropna(subset=['soma_id'])
g = g[g.gap_lumen_nm.notna() & (g.soma_vox > 50)].copy()
print(f'{len(g)} measured somata available', flush=True)
# Concentrate the sample into whole tiles: each tile costs ~40 s of download
# regardless of how many cells are taken from it, so taking 7 cells from 74
# tiles costs 3x more than taking all cells from 24 tiles for the same power.
# y is the cortical depth axis, so stratify the chosen tiles across y to
# cover layer 1 through white matter rather than clustering in mid-cortex.
tstat = g.groupby('tile').agg(n=('soma_id', 'size'), y=('ynm', 'median'))
tstat = tstat[tstat.n >= 150].sort_values('y')
NBAND, PER_BAND = 6, 2
pick = []
if len(tstat):
    bands = np.array_split(tstat.index.to_numpy(), min(NBAND, len(tstat)))
    for b in bands:
        pick += list(tstat.loc[b].nlargest(PER_BAND, 'n').index)
g = g[g.tile.isin(pick)]
print(f'{len(pick)} tiles chosen (stratified by depth), spanning x '
      f'{g.xnm.min()/1000:.0f}-{g.xnm.max()/1000:.0f} um, '
      f'y {g.ynm.min()/1000:.0f}-{g.ynm.max()/1000:.0f} um', flush=True)
KEEP = ('ASTROCYTE', 'MG_OPC', 'OLIGO', 'PYRAMIDAL', 'INTERNEURON')
g = g[g.celltype.isin(KEEP)]
sel = pd.concat([sub if len(sub) <= MAX_PER_TYPE
                 else sub.sample(MAX_PER_TYPE, random_state=5)
                 for _, sub in g.groupby('celltype')])
print(f'sampled {len(sel)}: {sel.celltype.value_counts().to_dict()}', flush=True)

EXT = SMK * RMK
T, HA = TILE_UM * 1000, HALO_UM * 1000
nx = int(np.ceil(EXT[0] / T))

COLS = ('soma_id,celltype,layer,tile,soma_vox512,surf_vox512,'
        'obs_gap_nm,null_lt1,null_lt2,null_lt3,null_med_nm,n_valid\n')
done = set()
for f in glob.glob('pass2_null*.csv'):
    try:
        done |= set(pd.read_csv(f).tile.dropna().astype(int))
    except Exception:
        pass
if not os.path.exists(OUT):
    open(OUT, 'w').write(COLS)
print(f'worker {WIDX}/{NW} -> {OUT}; {len(done)} tiles recorded', flush=True)


def grab(v, m, R, S, lo, hi):
    a = np.maximum((lo // R).astype(int), 0)
    b = np.minimum(np.ceil(hi / R).astype(int), S)
    return np.asarray(v.download(tuple(slice(int(x), int(y))
                                       for x, y in zip(a, b)), mip=m)[..., 0]), a


t0 = time.time()
for ti in sorted(sel.tile.unique()):
    ti = int(ti)
    if ti in done or ti % NW != WIDX:
        continue
    core = sel[sel.tile == ti]
    iy, ix = divmod(ti, nx)
    x0, x1 = ix * T, min((ix + 1) * T, EXT[0])
    y0, y1 = iy * T, min((iy + 1) * T, EXT[1])
    lo = np.array([max(x0 - HA, 0), max(y0 - HA, 0), 0])
    hi = np.array([min(x1 + HA, EXT[0]), min(y1 + HA, EXT[1]), EXT[2]])

    mk, amk = grab(mk_v, MK, RMK, SMK, lo, hi)
    tissue = mk != 0
    del mk
    ve, _ = grab(ve_v, VE, RVE, SVE, lo, hi)
    lum = ve > 0
    del ve
    zf = int(round(RVE[2] / RMK[2]))
    if zf > 1:
        lum = np.repeat(lum, zf, axis=2)
    if lum.shape != tissue.shape:
        pad = np.zeros(tissue.shape, bool)
        n = [min(a, b) for a, b in zip(lum.shape, tissue.shape)]
        pad[:n[0], :n[1], :n[2]] = lum[:n[0], :n[1], :n[2]]
        lum = pad
    shape = np.array(tissue.shape)

    if not lum.any():
        print(f'tile {ti}: no lumen, skipping', flush=True)
        del tissue, lum
        continue
    lsurf = np.argwhere(lum & ~ndi.binary_erosion(lum, st6, border_value=0))
    ltree = cKDTree((lsurf + amk) * RMK + RMK / 2.0)
    del lsurf

    ok = tissue & ~lum
    pad_v = np.ceil(EDGE_UM * 1000 / RMK).astype(int)
    ok[:pad_v[0]] = ok[-pad_v[0]:] = False
    ok[:, :pad_v[1]] = ok[:, -pad_v[1]:] = False
    n_ok = int(ok.sum())
    if n_ok < 1000:
        print(f'tile {ti}: only {n_ok} valid positions, skipping', flush=True)
        del tissue, lum, ok
        continue

    def draw(k, centre):
        """Random rigid displacement of 10-40 um from the cell's own position.

        This matches the MICrONS null (20 shifts of 10-40 um per nucleus). A
        uniform-over-the-tile null is not equivalent: real somata sit in
        cell-body-friendly gaps that are systematically nearer vessels than an
        arbitrary tissue position, which makes every cell type look enriched.
        """
        out, got = [], 0
        for _ in range(16):
            n = k * 3
            v = rng.normal(size=(n, 3))
            v /= np.linalg.norm(v, axis=1, keepdims=True)
            mag = rng.uniform(SHIFT_MIN_NM, SHIFT_MAX_NM, n)[:, None]
            p = np.round(centre + v * mag / RMK).astype(int)
            p = p[np.all((p >= 0) & (p < shape), axis=1)]
            if len(p):
                p = p[ok[p[:, 0], p[:, 1], p[:, 2]]]
            if len(p):
                out.append(p)
                got += len(p)
            if got >= k:
                break
        return np.concatenate(out)[:k] if out else np.empty((0, 3), int)

    cb, acb = grab(cb_v, CB, RCB, SCB, lo, hi)
    cb = cb.astype(np.int32)
    objs = ndi.find_objects(cb)

    rows = []
    for _, s in core.iterrows():
        sid = int(s.soma_id)
        sl = objs[sid - 1] if 0 < sid <= len(objs) else None
        if sl is None:
            continue
        sub = cb[sl] == sid
        if sub.sum() < 20:
            continue
        idx = np.argwhere(sub) + np.array([x.start for x in sl]) + acb
        v512 = np.unique(np.floor((idx * RCB + RCB / 2.0) / RMK).astype(int) - amk, axis=0)
        v512 = v512[np.all((v512 >= 0) & (v512 < shape), axis=1)]
        if len(v512) < 8:
            continue
        mn = v512.min(0)
        loc = np.zeros(v512.max(0) - mn + 3, bool)
        loc[tuple((v512 - mn + 1).T)] = True
        soff = np.argwhere(loc & ~ndi.binary_erosion(loc, st6, border_value=0)) - 1 + mn
        n_surf_full = len(soff)
        if len(soff) >= 300:
            # Subsample by a fixed STRIDE, not to a fixed count. A fixed count
            # equalises effective surface area across cell types, which flattens
            # the chance rate and inflates the enrichment of large somata.
            soff = soff[::3]
        cen = np.round(v512.mean(0)).astype(int)
        soff_r, ioff_r = soff - cen, v512 - cen

        obs = float(ltree.query((soff + amk) * RMK + RMK / 2.0, k=1)[0].min())

        hits = lt2 = lt3 = nval = ntry = 0
        meds = []
        while nval < NPLACE and ntry < NPLACE * 20:
            k = min(NPLACE, NPLACE * 20 - ntry)
            ntry += k
            c = draw(k, cen)
            if not len(c):
                continue
            ip = c[:, None, :] + ioff_r[None, :, :]
            good = np.all((ip >= 0) & (ip < shape), axis=(1, 2))
            if not good.any():
                continue
            c, ip = c[good], ip[good]
            flat = np.ravel_multi_index(ip.reshape(-1, 3).T, tuple(shape))
            free = (~lum.ravel()[flat] & tissue.ravel()[flat]).reshape(len(c), -1).all(1)
            c = c[free][:max(NPLACE - nval, 0)]
            if not len(c):
                continue
            sp = np.clip(c[:, None, :] + soff_r[None, :, :], 0, shape - 1)
            q = ltree.query((sp.reshape(-1, 3) + amk) * RMK + RMK / 2.0, k=1)[0]
            dmin = q.reshape(len(c), -1).min(1)
            hits += int((dmin < 1000).sum())
            lt2 += int((dmin < 2000).sum())
            lt3 += int((dmin < 3000).sum())
            meds.append(dmin)
            nval += len(dmin)
        if nval < 10:
            continue
        rows.append((sid, s.celltype, s.layer, ti, len(v512), n_surf_full,
                     round(obs, 1), round(hits / nval, 4), round(lt2 / nval, 4),
                     round(lt3 / nval, 4),
                     round(float(np.median(np.concatenate(meds))), 1), nval))
    del cb, objs, tissue, lum, ok
    with open(OUT, 'a') as f:
        for r in rows:
            f.write(','.join(str(x) for x in r) + '\n')
    print(f'tile {ti}: {len(rows)} somata, {(time.time() - t0) / 60:.1f} min', flush=True)

print(f'DONE in {(time.time() - t0) / 60:.1f} min', flush=True)
