"""Is the astrocyte-vessel contact real, or is masking class 4 eating the
perivascular endfoot sheath (which would make the contact circular)?

At each reported contact point, read what the 6-class subcompartment model
calls the class-4 voxels. If they are mostly 102 (astrocyte), class 4 includes
glial sheath and the result is an artefact. If they are unlabelled / soma /
non-astrocyte, class 4 is really vessel wall.
"""
import glob
import numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from cloudvolume import CloudVolume

B = 'gs://h01-release/data/20210601'
cv = lambda p: CloudVolume(f'{B}/{p}', progress=False, use_https=True,
                           fill_missing=True, parallel=False)
em_v, mk_v, cb_v, ve_v, sc_v = (cv('8nm_raw'), cv('masking'), cv('cell_bodies'),
                                cv('blood_vessels_segmented'), cv('c3/subcompartments'))
mip = lambda v, res: next(i for i, s in enumerate(v.info['scales'])
                          if tuple(s['resolution'])[:2] == (res, res))
CLS = {100: 'axon', 101: 'dend', 102: 'ASTRO', 103: 'soma', 104: 'cilium',
       105: 'AIS', 1100: 'myelin', 1101: 'myelin', 1102: 'frag', 1103: 'frag'}

d = pd.concat([pd.read_csv(f) for f in glob.glob('pass1b_gaps*.csv')]).dropna(subset=['soma_id'])
d = d[d.gap_wall_nm.notna()]
ast = d[(d.celltype == 'ASTROCYTE') & (d.gap_wall_nm < 1000)]
pyr = d[(d.celltype == 'PYRAMIDAL') & (d.gap_wall_nm < 1000)]
print(f'{len(ast)} astrocyte and {len(pyr)} pyramidal contacts available')

# ---- statistical part: what are the class-4 voxels at the contact? ----
def composition(rows, n=60, R=2500):
    tot = {}
    nlum = 0
    rows = rows.sample(min(n, len(rows)), random_state=2)
    for _, s in rows.iterrows():
        c = np.array([s.wx, s.wy, s.wz])         # the contact point on the wall
        lo, hi = c - R, c + R
        out = {}
        for v, res, key in ((mk_v, 256, 'mk'), (sc_v, 256, 'sc'), (ve_v, 256, 've')):
            m = mip(v, res); r = np.array(v.info['scales'][m]['resolution'])
            sz = np.array(v.info['scales'][m]['size'])
            a = np.maximum((lo // r).astype(int), 0)
            b = np.minimum(np.ceil(hi / r).astype(int), sz)
            out[key] = (np.asarray(v.download(tuple(slice(int(x), int(y))
                        for x, y in zip(a, b)), mip=m)[..., 0]), r)
        mk, rmk = out['mk']; sc, rsc = out['sc']; ve, rve = out['ve']
        n3 = [min(x.shape[i] for x in (mk, sc)) for i in range(3)]
        mk, sc = mk[:n3[0], :n3[1], :n3[2]], sc[:n3[0], :n3[1], :n3[2]]
        sel = mk == 4
        if sel.sum() == 0:
            continue
        lab, cnt = np.unique(sc[sel], return_counts=True)
        for k, c2 in zip(lab, cnt):
            tot[int(k)] = tot.get(int(k), 0) + int(c2)
        if (ve > 0).any():
            nlum += 1
    s = sum(tot.values())
    return {CLS.get(k, f'unlab({k})'): round(v / s, 3)
            for k, v in sorted(tot.items(), key=lambda t: -t[1])[:6]}, s, nlum, len(rows)

for name, rows in (('astrocyte', ast), ('pyramidal', pyr)):
    comp, n, nlum, ns = composition(rows)
    print(f'\n{name} contacts (n={ns} sites): subcompartment identity of the '
          f'class-4 voxels within 2.5 um of the contact point')
    print(f'   {comp}')
    print(f'   sites with any segmented lumen within 2.5 um: {nlum}/{ns}')
