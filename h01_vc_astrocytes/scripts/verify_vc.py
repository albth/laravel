"""Eyeball the vessel-coupled astrocyte calls: EM with the soma and the
segmented lumen overlaid, at the plane of the reported contact."""
import numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from cloudvolume import CloudVolume

B = 'gs://h01-release/data/20210601'
cv = lambda p: CloudVolume(f'{B}/{p}', progress=False, use_https=True,
                           fill_missing=True, parallel=False)
em_v, cb_v, ve_v = cv('8nm_raw'), cv('cell_bodies'), cv('blood_vessels_segmented')
mip = lambda v, res: next(i for i, s in enumerate(v.info['scales'])
                          if tuple(s['resolution'])[:2] == (res, res))

c = pd.read_csv('exemplar_candidates.csv')
vc = c[c.group == 'vc'].head(6)
FIELD = 34_000.0            # nm across

fig, axes = plt.subplots(2, len(vc), figsize=(4.6 * len(vc), 9.6))
for i, (_, s) in enumerate(vc.iterrows()):
    ctr = np.array([s.xnm, s.ynm, s.znm])
    lo, hi = ctr - FIELD / 2, ctr + FIELD / 2

    def get(v, res):
        m = mip(v, res); r = np.array(v.info['scales'][m]['resolution'])
        sz = np.array(v.info['scales'][m]['size'])
        p = np.maximum((lo // r).astype(int), 0)
        q = np.minimum(np.ceil(hi / r).astype(int), sz)
        p[2] = int(min(ctr[2] // r[2], sz[2] - 1)); q[2] = p[2] + 1
        a = np.asarray(v.download(tuple(slice(int(x), int(y))
                                        for x, y in zip(p, q)), mip=m)[..., 0])
        return a[:, :, 0], r

    em, rem = get(em_v, 32)
    cb, rcb = get(cb_v, 128)
    ve, rve = get(ve_v, 128)
    up = lambda a, r: np.repeat(np.repeat(a, r[0] // rem[0], 0), r[1] // rem[1], 1)
    cb, ve = up(cb, rcb), up(ve, rve)
    n = [min(x.shape[k] for x in (em, cb, ve)) for k in (0, 1)]
    em, cb, ve = em[:n[0], :n[1]], cb[:n[0], :n[1]], ve[:n[0], :n[1]]
    p1, p99 = np.percentile(em, [1, 99])
    emn = np.clip((em.astype(float) - p1) / max(p99 - p1, 1), 0, 1)
    soma = cb == int(s.soma_id)
    lum = ve > 0
    print(f'  astrocyte {int(s.soma_id)} {s.layer}: this plane has soma '
          f'{soma.mean():.4f}, lumen {lum.mean():.4f} of the field', flush=True)

    for row in (0, 1):
        ax = axes[row, i]
        ax.imshow(emn.T, cmap='gray', vmin=0, vmax=1, interpolation='nearest')
        ax.set_xticks([]); ax.set_yticks([])
        if row == 1:
            o = np.zeros(em.shape[::-1] + (4,))
            o[lum.T] = (.15, .55, 1, .42)
            o[soma.T] = (.25, .9, .35, .42)
            ax.imshow(o, interpolation='nearest')
    axes[0, i].set_title(f'astrocyte {int(s.soma_id)} · {s.layer}\n'
                         f'soma {s.vol:.0f} um$^3$ · gap to lumen {s.L:.1f} um',
                         fontsize=10.5)
    axes[1, i].set_title('green = astrocyte soma, blue = vessel lumen', fontsize=9)
fig.suptitle(f'Vessel-coupled human astrocytes in H01 — {FIELD/1000:.0f} um field at 32 nm',
             fontsize=13, y=0.995)
fig.tight_layout(rect=[0, 0, 1, 0.975])
fig.savefig('verify_vc.png', dpi=62)
print('wrote verify_vc.png')
