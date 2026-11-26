"""Probe H01 layer geometry, label vocabularies and read throughput."""
import time
import numpy as np
from cloudvolume import CloudVolume

B = 'gs://h01-release/data/20210601'
LAYERS = {
    'cell_bodies': f'{B}/cell_bodies',
    'vessels_seg': f'{B}/blood_vessels_segmented',
    'vessel_nuc': f'{B}/blood_vessels',
    'subcomp': f'{B}/c3/subcompartments',
    'masking': f'{B}/masking',
}

vols = {}
for k, p in LAYERS.items():
    v = CloudVolume(p, progress=False, use_https=True, fill_missing=True)
    vols[k] = v
    print(f'{k:12s} mip0 res={tuple(v.resolution)} size={tuple(v.shape[:3])} '
          f'offset={tuple(v.voxel_offset)} dtype={v.dtype}')
    print(f'{"":12s} available mips: {[tuple(s["resolution"]) for s in v.info["scales"]]}')
    print(f'{"":12s} extent_um = '
          f'{tuple(round(s * r / 1000, 1) for s, r in zip(v.shape[:3], v.resolution))}')
    print()

# A mid-volume box, in nm, ~80 x 80 x 40 um
cx, cy, cz = 2_000_000, 1_400_000, 90_000
half = (40_000, 40_000, 20_000)
box_nm = [(c - h, c + h) for c, h in zip((cx, cy, cz), half)]
print('probe box (nm):', box_nm)

for k in ('cell_bodies', 'vessels_seg', 'subcomp', 'masking'):
    v = vols[k]
    # pick the finest mip whose read stays under ~40 M voxels
    chosen = None
    for i, s in enumerate(v.info['scales']):
        r = s['resolution']
        n = np.prod([(hi - lo) / ri for (lo, hi), ri in zip(box_nm, r)])
        if n < 40e6:
            chosen = (i, r, n)
            break
    i, r, n = chosen
    sl = tuple(slice(int(lo // ri), int(hi // ri)) for (lo, hi), ri in zip(box_nm, r))
    t = time.time()
    a = v.download(sl, mip=i)[..., 0]
    dt = time.time() - t
    ids, cnt = np.unique(np.asarray(a), return_counts=True)
    o = np.argsort(-cnt)[:12]
    mv = a.size * a.dtype.itemsize / 1e6
    print(f'\n{k}: mip{i} res={tuple(r)} shape={a.shape} '
          f'({mv:.0f} MB) in {dt:.1f}s = {mv / dt:.1f} MB/s')
    print(f'  {len(ids)} distinct ids; top:',
          [(int(ids[j]), int(cnt[j])) for j in o])
