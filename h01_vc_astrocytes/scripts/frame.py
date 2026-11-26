"""Establish the coordinate frame of somas.csv and confirm soma_id == cell_bodies id."""
import numpy as np, pandas as pd
from cloudvolume import CloudVolume

df = pd.read_csv('somas.csv', na_values=['NULL'])
for c in 'xyz':
    v = df[c].to_numpy()
    print(f'{c}: min {v.min()} max {v.max()} n_distinct {len(np.unique(v))}')

EXT_NM = (4127.1e3, 2851.2e3, 175.3e3)
print('\ncandidate voxel sizes implied by max coordinate:')
for c, e in zip('xyz', EXT_NM):
    v = df[c].to_numpy().max()
    print(f'  {c}: extent {e/1000:8.1f} um / max {v:7d} = {e/v:8.2f} nm per unit')

# the H01 annotation frame is 8 x 8 x 33 nm
SC = np.array([8, 8, 33])
print('\nassuming 8 x 8 x 33 nm:')
for c, s, e in zip('xyz', SC, EXT_NM):
    v = df[c].to_numpy()
    print(f'  {c}: {v.min()*s/1000:8.1f} .. {v.max()*s/1000:8.1f} um   (volume extent {e/1000:.1f} um)')

cb = CloudVolume('gs://h01-release/data/20210601/cell_bodies', progress=False,
                 use_https=True, fill_missing=True)
r = np.array(cb.info['scales'][0]['resolution'])
print(f'\ncell_bodies mip0 resolution {tuple(r)}  size {tuple(cb.shape[:3])}')

rng = np.random.default_rng(0)
sub = df[df.celltype.isin(['ASTROCYTE', 'PYRAMIDAL', 'OLIGO'])].sample(24, random_state=1)
hit = 0
print(f'\n{"soma_id":>8s} {"celltype":>12s} {"voxel xyz":>26s}  {"cell_bodies value":>18s}')
for _, row in sub.iterrows():
    nm = np.array([row.x, row.y, row.z]) * SC
    vx = (nm / r).astype(int)
    vx = np.clip(vx, 0, np.array(cb.shape[:3]) - 1)
    val = int(np.asarray(cb.download(
        tuple(slice(v, v + 1) for v in vx), mip=0)).ravel()[0])
    ok = val == row.soma_id
    hit += ok
    print(f'{row.soma_id:8d} {row.celltype:>12s} {str(tuple(vx)):>26s}  '
          f'{val:>18d} {"MATCH" if ok else ""}')
print(f'\nexact matches at the annotated point: {hit}/{len(sub)}')
