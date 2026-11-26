"""Refined typing: erode the soma before reading subcompartment labels, and
settle the masking-layer class vocabulary."""
import numpy as np
from scipy import ndimage as ndi
from cloudvolume import CloudVolume

B = 'gs://h01-release/data/20210601'
cv = lambda p: CloudVolume(f'{B}/{p}', progress=False, use_https=True,
                           fill_missing=True, parallel=False)
cb_v, sc_v, mk_v, ve_v = cv('cell_bodies'), cv('c3/subcompartments'), \
                         cv('masking'), cv('blood_vessels_segmented')

C = (2_000_000, 1_400_000, 90_000)
H = (60_000, 60_000, 30_000)
box = [(c - h, c + h) for c, h in zip(C, H)]

def grab(v, mip):
    r = v.info['scales'][mip]['resolution']
    sl = tuple(slice(int(lo // ri), int(hi // ri)) for (lo, hi), ri in zip(box, r))
    return np.asarray(v.download(sl, mip=mip)[..., 0]), list(r)

# everything onto a common 256 x 256 x 264 nm grid
cb, rcb = grab(cb_v, 1)    # 256,256,2112
sc, rsc = grab(sc_v, 2)    # 256,256,264
mk, _ = grab(mk_v, 2)
ve, rve = grab(ve_v, 1)    # 256,256,1056
nz = min(sc.shape[2], mk.shape[2],
         cb.shape[2] * (rcb[2] // rsc[2]), ve.shape[2] * (rve[2] // rsc[2]))
sc, mk = sc[..., :nz], mk[..., :nz]
up = lambda a, r: np.repeat(a, r[2] // rsc[2], axis=2)[:sc.shape[0], :sc.shape[1], :nz]
cbU, veU = up(cb, rcb), up(ve, rve)

# ---- masking vocabulary -------------------------------------------------
print('masking class vocabulary (shares of each class):')
print(f'{"cls":>4s} {"n":>9s} {"%vol":>6s} | {"in vessel-seg":>13s} {"in cell_body":>12s} '
      f'{"subcomp myelin":>14s} {"subcomp soma":>12s} {"subcomp axon":>12s}')
for c in np.unique(mk):
    m = mk == c
    n = m.sum()
    print(f'{int(c):4d} {n:9d} {100 * n / mk.size:5.1f}% | {(m & (veU > 0)).sum() / n:13.3f} '
          f'{(m & (cbU > 0)).sum() / n:12.3f} '
          f'{np.isin(sc[m], [1100, 1101]).sum() / n:14.3f} '
          f'{(sc[m] == 103).sum() / n:12.3f} {(sc[m] == 100).sum() / n:12.3f}')

vox = np.prod(rsc) / 1e9
print(f'\nvessel coverage in this box: masking class 4 = {(mk == 4).sum() * vox:.0f} um^3, '
      f'blood_vessels_segmented = {(veU > 0).sum() * vox:.0f} um^3')
print('vessel-seg ids present:', [int(i) for i in np.unique(ve) if i])

# ---- typing with erosion ------------------------------------------------
CLS = [100, 101, 102, 103, 1100, 1101]
st = ndi.generate_binary_structure(3, 1)
ids, cnt = np.unique(cbU, return_counts=True)
keep = sorted([(int(i), int(n)) for i, n in zip(ids, cnt) if i and n > 4000],
              key=lambda t: -t[1])

def hist(mask):
    lab = sc[mask]
    tot = np.isin(lab, CLS).sum()
    return ((lab == 102).sum() / max(tot, 1), (lab == 103).sum() / max(tot, 1),
            (lab == 101).sum() / max(tot, 1), int(tot))

print(f'\n{"id":>7s} {"um^3":>7s} | {"raw":>5s} {"ero2":>5s} {"ero4":>5s}  '
      f'{"soma_e":>6s} {"dend_e":>6s} | {"shellA":>6s} | call')
print('-' * 76)
rows = []
for i, n in keep:
    m = cbU == i
    e2 = ndi.binary_erosion(m, st, iterations=2)
    e4 = ndi.binary_erosion(m, st, iterations=4)
    core = e4 if e4.sum() > 300 else (e2 if e2.sum() > 300 else m)
    a_raw, _, _, _ = hist(m)
    a_e2, _, _, _ = hist(e2) if e2.sum() > 300 else (np.nan,) * 4
    a_e4, s_e4, d_e4, tot = hist(core)
    shell = ndi.binary_dilation(m, st, iterations=8) & ~ndi.binary_dilation(m, st, iterations=2)
    a_sh, _, _, _ = hist(shell)
    call = 'ASTRO' if (a_e4 > 0.6 and a_sh > 0.3) else ('neuron/other' if a_e4 < 0.2 else '?')
    rows.append((i, n * vox, a_raw, a_e2, a_e4, s_e4, d_e4, a_sh, call))
    print(f'{i:7d} {n * vox:7.0f} | {a_raw:5.2f} {a_e2:5.2f} {a_e4:5.2f}  '
          f'{s_e4:6.2f} {d_e4:6.2f} | {a_sh:6.2f} | {call}')

import collections
print('\ncalls:', collections.Counter(r[-1] for r in rows))
np.save('probe_sc.npy', sc); np.save('probe_mk.npy', mk)
np.save('probe_cb.npy', cbU); np.save('probe_ve.npy', veU)
