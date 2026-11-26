"""Why does almost every soma read as touching a vessel?

Take somata that pass1 called 'touching' and render EM + soma + class-4 around them.
"""
import numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from cloudvolume import CloudVolume

B = 'gs://h01-release/data/20210601'
cv = lambda p: CloudVolume(f'{B}/{p}', progress=False, use_https=True,
                           fill_missing=True, parallel=False)
em_v, mk_v, cb_v, ve_v = cv('8nm_raw'), cv('masking'), cv('cell_bodies'), \
                         cv('blood_vessels_segmented')
mip = lambda v, res: next(i for i, s in enumerate(v.info['scales'])
                          if tuple(s['resolution'])[:2] == (res, res))

g = pd.read_csv('pass1_gaps.csv').dropna(subset=['soma_id'])
g = g[g.gap_nm.notna()]
pick = g[(g.gap_nm < 400) & (g.celltype.isin(['PYRAMIDAL', 'OLIGO', 'ASTROCYTE']))]
pick = pick.sample(min(4, len(pick)), random_state=3)
print(f'{len(g)} measured, {(g.gap_nm < 1000).mean():.3f} called touching; '
      f'showing {len(pick)}')

fig, axes = plt.subplots(2, len(pick), figsize=(5.2 * len(pick), 10.6))
for c, (_, s) in enumerate(pick.iterrows()):
    cnm = np.array([s.xnm, s.ynm, s.znm])
    half = np.array([18_000, 18_000, 0])
    lo, hi = cnm - half, cnm + half

    def get(v, res):
        m = mip(v, res); r = np.array(v.info['scales'][m]['resolution'])
        p = (lo // r).astype(int); q = (hi // r).astype(int)
        p[2] = int(cnm[2] // r[2]); q[2] = p[2] + 1
        p = np.maximum(p, 0)
        return np.asarray(v.download(tuple(slice(int(a), int(b))
                                           for a, b in zip(p, q)), mip=m)[..., 0])[:, :, 0], r

    em, rem = get(em_v, 32)
    mk, rmk = get(mk_v, 64)
    cb, rcb = get(cb_v, 128)
    ve, rve = get(ve_v, 128)
    up = lambda a, r: np.repeat(np.repeat(a, r[0] // rem[0], 0), r[1] // rem[1], 1)
    mk, cb, ve = up(mk, rmk), up(cb, rcb), up(ve, rve)
    ny, nx = (min(x.shape[0] for x in (em, mk, cb, ve)),
              min(x.shape[1] for x in (em, mk, cb, ve)))
    em, mk, cb, ve = em[:ny, :nx], mk[:ny, :nx], cb[:ny, :nx], ve[:ny, :nx]
    p1, p99 = np.percentile(em, [1, 99])
    emn = np.clip((em.astype(float) - p1) / max(p99 - p1, 1), 0, 1)

    soma = cb == int(s.soma_id)
    v4 = mk == 4
    print(f'  soma {int(s.soma_id):6d} {s.celltype:12s} gap={s.gap_nm:7.0f} nm | '
          f'this slice: class4 area {v4.mean():.3f}, soma area {soma.mean():.4f}, '
          f'lumen area {(ve > 0).mean():.4f}')

    for row in (0, 1):
        ax = axes[row, c] if len(pick) > 1 else axes[row]
        ax.imshow(emn.T, cmap='gray', vmin=0, vmax=1, interpolation='nearest')
        ax.set_xticks([]); ax.set_yticks([])
        if row == 1:
            o = np.zeros(em.shape[::-1] + (4,))
            o[v4.T] = (1, .35, .1, .40)
            o[(ve > 0).T] = (.1, .5, 1, .45)
            o[soma.T] = (.2, .9, .3, .40)
            ax.imshow(o, interpolation='nearest')
    ttl = axes[0, c] if len(pick) > 1 else axes[0]
    ttl.set_title(f'{s.celltype} {int(s.soma_id)}  pass1 gap {s.gap_nm:.0f} nm\n'
                  f'36 um field at 32 nm', fontsize=11)
    sub = axes[1, c] if len(pick) > 1 else axes[1]
    sub.set_title('green = this soma, orange = masking class 4, blue = lumen', fontsize=9)
fig.tight_layout()
fig.savefig('debug_gap.png', dpi=64)
print('wrote debug_gap.png')
