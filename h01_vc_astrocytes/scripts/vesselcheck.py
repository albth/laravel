"""Which vessel source is right: masking class 4, or blood_vessels_segmented?

Render an EM slice with each overlaid so the answer is visual, not just numeric.
"""
import numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from cloudvolume import CloudVolume

B = 'gs://h01-release/data/20210601'
cv = lambda p: CloudVolume(f'{B}/{p}', progress=False, use_https=True,
                           fill_missing=True, parallel=False)
em_v, mk_v, ve_v = cv('8nm_raw'), cv('masking'), cv('blood_vessels_segmented')
print('em mips  ', [tuple(s['resolution']) for s in em_v.info['scales']][:4])

# 160 x 160 um window, one z plane, at 64 nm
R = np.array([64, 64, 66])
C_nm = np.array([2_000_000, 1_400_000, 90_000])
HALF_NM = np.array([80_000, 80_000, 0])
lo, hi = C_nm - HALF_NM, C_nm + HALF_NM

def sl_for(v, mip, zthick_nm):
    r = np.array(v.info['scales'][mip]['resolution'])
    a = (lo // r).astype(int); b = (hi // r).astype(int)
    b[2] = a[2] + max(1, int(zthick_nm // r[2]))
    return tuple(slice(int(x), int(y)) for x, y in zip(a, b)), r

def mip_for(v, res):
    for i, s in enumerate(v.info['scales']):
        if tuple(s['resolution'])[:2] == (res, res):
            return i
    raise SystemExit(f'no mip at {res}')

s, r = sl_for(em_v, mip_for(em_v, 64), 66)
em = np.asarray(em_v.download(s, mip=mip_for(em_v, 64))[..., 0])[:, :, 0]
s, _ = sl_for(mk_v, mip_for(mk_v, 64), 66)
mk = np.asarray(mk_v.download(s, mip=mip_for(mk_v, 64))[..., 0])[:, :, 0]
# vessel segmentation has no 64 nm mip; take 128 nm and upsample 2x
mv = mip_for(ve_v, 128)
s, rv = sl_for(ve_v, mv, 1056)
ve = np.asarray(ve_v.download(s, mip=mv)[..., 0])[:, :, 0]
ve = np.repeat(np.repeat(ve, 2, 0), 2, 1)
n = min(em.shape[0], mk.shape[0], ve.shape[0]), min(em.shape[1], mk.shape[1], ve.shape[1])
em, mk, ve = em[:n[0], :n[1]], mk[:n[0], :n[1]], ve[:n[0], :n[1]]
print('slice shapes', em.shape, mk.shape, ve.shape)

v4, vs = mk == 4, ve > 0
print(f'area fraction: masking class 4 = {v4.mean():.4f}   vessel-seg = {vs.mean():.4f}')
print(f'of class-4 area, inside a vessel segment: {(v4 & vs).sum() / max(v4.sum(), 1):.3f}')
print(f'of vessel-seg area, inside class 4:       {(v4 & vs).sum() / max(vs.sum(), 1):.3f}')

fig, ax = plt.subplots(1, 3, figsize=(21, 7.4))
for a in ax:
    a.imshow(em.T, cmap='gray', interpolation='nearest')
    a.set_xticks([]); a.set_yticks([])
ax[0].set_title('EM (8 nm raw at 64 nm), 160 x 160 um', fontsize=12)
o = np.zeros(em.shape[::-1] + (4,)); o[v4.T] = (1, .25, .1, .45)
ax[1].imshow(o, interpolation='nearest')
ax[1].set_title(f'masking class 4  ({100 * v4.mean():.2f}% of area)', fontsize=12)
o = np.zeros(em.shape[::-1] + (4,)); o[vs.T] = (.15, .5, 1, .45)
ax[2].imshow(o, interpolation='nearest')
ax[2].set_title(f'blood_vessels_segmented  ({100 * vs.mean():.2f}% of area)', fontsize=12)
fig.tight_layout()
fig.savefig('vesselcheck.png', dpi=72)
print('wrote vesselcheck.png')
