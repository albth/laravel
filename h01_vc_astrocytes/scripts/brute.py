"""Brute-force the gap for a few somata, independently of pass1's tiling."""
import numpy as np, pandas as pd
from scipy import ndimage as ndi
from scipy.spatial import cKDTree
from cloudvolume import CloudVolume

B = 'gs://h01-release/data/20210601'
cv = lambda p: CloudVolume(f'{B}/{p}', progress=False, use_https=True,
                           fill_missing=True, parallel=False)
mk_v, cb_v = cv('masking'), cv('cell_bodies')
mip = lambda v, res: next(i for i, s in enumerate(v.info['scales'])
                          if tuple(s['resolution'])[:2] == (res, res))
st6 = ndi.generate_binary_structure(3, 1)

g = pd.read_csv('pass1_gaps.csv').dropna(subset=['soma_id'])
g = g[g.gap_nm.notna()]
ids = [46638, 44879, 27297, 27701]

for sid in ids:
    row = g[g.soma_id == sid].iloc[0]
    c = np.array([row.xnm, row.ynm, row.znm])
    H = np.array([30_000, 30_000, 30_000])
    lo, hi = np.maximum(c - H, 0), c + H

    def get(v, res, zres):
        m = mip(v, res); r = np.array(v.info['scales'][m]['resolution'])
        sz = np.array(v.info['scales'][m]['size'])
        p = np.maximum((lo // r).astype(int), 0)
        q = np.minimum(np.ceil(hi / r).astype(int), sz)
        return np.asarray(v.download(tuple(slice(int(a), int(b))
                                           for a, b in zip(p, q)), mip=m)[..., 0]), r, p

    for mkres in (512, 256, 128):
        mk, rmk, pmk = get(mk_v, mkres, None)
        cb, rcb, pcb = get(cb_v, 256, None)
        soma = cb == sid
        if not soma.any():
            print(f'  soma {sid}: not in box at cb 256'); break
        inner = ndi.binary_erosion(soma, st6, border_value=0)
        spts = (np.argwhere(soma & ~inner) + pcb) * rcb + rcb / 2.0
        ves = mk == 4
        vi = ndi.binary_erosion(ves, st6, border_value=0)
        vpts = (np.argwhere(ves & ~vi) + pmk) * rmk + rmk / 2.0
        if len(vpts) == 0:
            print(f'  soma {sid} mk{mkres}: no class-4 voxels in box'); continue
        d, _ = cKDTree(vpts).query(spts, k=1)
        # also: distance from soma CENTROID to nearest vessel
        cen = (np.argwhere(soma).mean(0) + pcb) * rcb
        dc, _ = cKDTree(vpts).query(cen[None], k=1)
        print(f'  soma {sid:6d} ({row.celltype:11s}) mask@{mkres}nm: '
              f'class4 vol frac {ves.mean():.4f}  surface pts {len(vpts):8d}  '
              f'min gap {d.min():8.0f} nm  centroid->vessel {dc[0]:8.0f} nm  '
              f'(pass1 said {row.gap_nm:.0f})')
