"""Zoom on individual class-4 blobs at 16 nm with contrast stretch, to see
whether masking class 4 marks real vessels and what the segmentation misses."""
import numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy import ndimage as ndi
from cloudvolume import CloudVolume

B = 'gs://h01-release/data/20210601'
cv = lambda p: CloudVolume(f'{B}/{p}', progress=False, use_https=True,
                           fill_missing=True, parallel=False)
em_v, mk_v, ve_v = cv('8nm_raw'), cv('masking'), cv('blood_vessels_segmented')
mip = lambda v, res: next(i for i, s in enumerate(v.info['scales'])
                          if tuple(s['resolution'])[:2] == (res, res))

# find class-4 blobs in a wide window at 256 nm
C = np.array([2_000_000, 1_400_000, 90_000]); H = np.array([80_000, 80_000, 0])
r = np.array([256, 256, 264])
a = ((C - H) // r).astype(int); b = ((C + H) // r).astype(int); b[2] = a[2] + 1
mk = np.asarray(mk_v.download(tuple(slice(int(x), int(y)) for x, y in zip(a, b)),
                              mip=mip(mk_v, 256))[..., 0])[:, :, 0]
lab, n = ndi.label(mk == 4)
sizes = ndi.sum(np.ones_like(lab), lab, range(1, n + 1))
order = np.argsort(-sizes)[:3]
print(f'{n} class-4 components; three largest = '
      f'{[int(sizes[i]) for i in order]} voxels at 256 nm')

fig, axes = plt.subplots(2, 3, figsize=(16.5, 11.6))
for col, ci in enumerate(order):
    cy, cx = ndi.center_of_mass(lab == ci + 1)
    cnm = np.array([(a[0] + cy) * r[0], (a[1] + cx) * r[1], C[2]])
    half = np.array([14_000, 14_000, 0])
    lo, hi = cnm - half, cnm + half

    def get(v, res, zres):
        m = mip(v, res); rr = np.array(v.info['scales'][m]['resolution'])
        p = (lo // rr).astype(int); q = (hi // rr).astype(int); q[2] = p[2] + 1
        return np.asarray(v.download(tuple(slice(int(x), int(y))
                                           for x, y in zip(p, q)), mip=m)[..., 0])[:, :, 0], rr

    em, rem = get(em_v, 16, 33)
    m4, rm4 = get(mk_v, 64, 66)
    vs, rvs = get(ve_v, 128, 1056)
    f4 = rm4[0] // rem[0]; fv = rvs[0] // rem[0]
    m4 = np.repeat(np.repeat(m4, f4, 0), f4, 1)[:em.shape[0], :em.shape[1]]
    vs = np.repeat(np.repeat(vs, fv, 0), fv, 1)[:em.shape[0], :em.shape[1]]
    ny, nx = min(em.shape[0], m4.shape[0], vs.shape[0]), min(em.shape[1], m4.shape[1], vs.shape[1])
    em, m4, vs = em[:ny, :nx], m4[:ny, :nx], vs[:ny, :nx]
    lo_p, hi_p = np.percentile(em, [1, 99])
    emn = np.clip((em.astype(float) - lo_p) / max(hi_p - lo_p, 1), 0, 1)

    for row in (0, 1):
        ax = axes[row, col]
        ax.imshow(emn.T, cmap='gray', vmin=0, vmax=1, interpolation='nearest')
        ax.set_xticks([]); ax.set_yticks([])
        if row == 1:
            o = np.zeros(em.shape[::-1] + (4,))
            o[(m4 == 4).T] = (1, .3, .1, .35)
            o[(vs > 0).T] = (.15, .55, 1, .45)
            ax.imshow(o, interpolation='nearest')
    axes[0, col].set_title(f'blob {col + 1}: 28 um at 16 nm   '
                           f'({int(sizes[ci]) * np.prod(r) / 1e9:.0f} um$^3$)', fontsize=11)
    axes[1, col].set_title('orange = masking class 4,  blue = vessel segmentation',
                           fontsize=10)
fig.tight_layout()
fig.savefig('vesselzoom.png', dpi=66)
print('wrote vesselzoom.png')
