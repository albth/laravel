"""H01 pass 3: per-astrocyte contact areas and synaptic coverage.

Two analyses in one sweep, because both need the same c3 mesh and the same
local boxes:

  A. soma-vessel contact area vs endfoot-vessel contact area, vc vs canonical
  B. fraction of local synaptic clefts the astrocyte touches, and how that
     scales with the astrocyte's volume in the block

Vessel distances use the released lumen layer on its native grid -- NOT
masking class 4, which absorbs the perivascular endfoot sheath and would make
astrocyte contact circular. Class 4 is used only for display meshes.

Usage: python pass3_contacts.py [worker n_workers]
"""
import os, sys, glob, time
import numpy as np, pandas as pd
from scipy import ndimage as ndi
from scipy.spatial import cKDTree
import trimesh, fast_simplification
from cloudvolume import CloudVolume

WIDX = int(sys.argv[1]) if len(sys.argv) > 2 else 0
NW = int(sys.argv[2]) if len(sys.argv) > 2 else 1
OUT = 'pass3_contacts.csv' if NW == 1 else f'pass3_contacts_w{WIDX}.csv'

R_CELL = 40.0          # um, crop radius for the arbor
CONTACT_UM = 1.5       # soma/endfoot within this of lumen = contact (wall thickness)
SYN_BOX_UM = 12.0      # "local" neighbourhood; 22 um at 64 nm is 2.5 GB/cell
SYN_CONTACT_UM = 0.5   # cleft counted as contacted within this of the membrane
SYN_MIN_VOX = 6        # drop specks from the cleft volume
N_VC, N_CANON = 120, 180

B = 'gs://h01-release/data/20210601'
cv = lambda p: CloudVolume(f'{B}/{p}', progress=False, use_https=True,
                           fill_missing=True, parallel=False)
c3_v, cb_v, ve_v, sy_v = cv('c3'), cv('cell_bodies'), \
                         cv('blood_vessels_segmented'), cv('c3/synapses/whole_ei_onlyvol')
mip = lambda v, r: next(i for i, s in enumerate(v.info['scales'])
                        if tuple(s['resolution'])[:2] == (r, r))
st26 = np.ones((3, 3, 3), bool)


def grab(v, res, cen_um, half_um):
    m = mip(v, res)
    R = np.array(v.info['scales'][m]['resolution'], float)
    SZ = np.array(v.info['scales'][m]['size'])
    lo = np.maximum(((cen_um * 1000 - half_um * 1000) / R).astype(int), 0)
    hi = np.minimum(np.ceil((cen_um * 1000 + half_um * 1000) / R).astype(int), SZ)
    a = np.asarray(v.download(tuple(slice(int(x), int(y)) for x, y in zip(lo, hi)),
                              mip=m)[..., 0])
    return a, R / 1000.0, lo        # array, um/voxel, origin voxel


# ---- pick the cells ------------------------------------------------------
g = pd.concat([pd.read_csv(f) for f in sorted(glob.glob('pass1b_gaps*.csv'))])
g = g.dropna(subset=['soma_id'])
g = g[g.gap_lumen_nm.notna() & (g.celltype == 'ASTROCYTE')].copy()
g['soma_id'] = g.soma_id.astype(int)
g['L'] = g.gap_lumen_nm / 1000.0
som = pd.read_csv('somas.csv', na_values=['NULL'])
som['soma_id'] = som.soma_id.astype(int)
g = g.merge(som[['soma_id', 'c3_rep_strict']], on='soma_id', how='left')
g = g[g.c3_rep_strict.notna()]
EXT = np.array([4127.2, 2851.3, 174.8])
m_ = 46.0
g = g[(g.xnm / 1000 > m_) & (g.xnm / 1000 < EXT[0] - m_) &
      (g.ynm / 1000 > m_) & (g.ynm / 1000 < EXT[1] - m_) &
      (g.znm / 1000 > 40) & (g.znm / 1000 < 140)]
vc = g[g.L < 2.0]
# canonical = a vessel IS in the territory, the cell body just is not on it.
# An unbounded "far" group pulls in cells with no vessel within reach, whose
# zero endfoot area says nothing about endfeet.
canon = g[(g.L > 5.0) & (g.L < 20.0)]
vc = vc if len(vc) <= N_VC else vc.sample(N_VC, random_state=3)
canon = canon if len(canon) <= N_CANON else canon.sample(N_CANON, random_state=3)
sel = pd.concat([vc.assign(grp='vc'), canon.assign(grp='canonical')])
sel = sel.sort_values('soma_id').reset_index(drop=True)
print(f'{len(sel)} astrocytes: {sel.grp.value_counts().to_dict()}', flush=True)

COLS = ('soma_id,grp,layer,gap_um,soma_vol_um3,astro_vol_block_um3,'
        'area_total_um2,soma_contact_um2,endfoot_contact_um2,n_endfeet,'
        'n_syn,n_syn_contacted,frac_syn\n')
done = set()
for f in glob.glob('pass3_contacts*.csv'):
    try:
        done |= set(pd.read_csv(f).soma_id.dropna().astype(int))
    except Exception:
        pass
if not os.path.exists(OUT):
    open(OUT, 'w').write(COLS)
print(f'worker {WIDX}/{NW} -> {OUT}; {len(done)} cells already done', flush=True)

t0 = time.time()
nok = 0
for i, s in sel.iterrows():
    sid = int(s.soma_id)
    if sid in done or i % NW != WIDX:
        continue
    try:
        cen = np.array([s.xnm, s.ynm, s.znm]) / 1000.0
        seg = int(s.c3_rep_strict)

        # soma mask -> centre and radius
        cb, rcb, ocb = grab(cb_v, 128, cen, 17.0)
        sm = cb == sid
        if sm.sum() < 30:
            continue
        spts = (np.argwhere(sm) + ocb) * rcb + rcb / 2.0
        soma_cen = spts.mean(0)
        soma_vol = float(sm.sum() * np.prod(rcb))
        r_soma = (3 * soma_vol / (4 * np.pi)) ** (1 / 3)
        del cb, sm

        # arbor mesh
        mm = c3_v.mesh.get([seg], lod=2)[seg]
        V = np.asarray(mm.vertices) / 1000.0
        F = np.asarray(mm.faces)
        keep = np.linalg.norm(V - cen, axis=1) < R_CELL
        F = F[keep[F].all(1)]
        if len(F) < 500:
            continue
        tm = trimesh.Trimesh(V, F, process=False)
        tm.remove_unreferenced_vertices()
        if len(tm.faces) > 260_000:
            a, b = fast_simplification.simplify(
                tm.vertices.astype(np.float32), tm.faces.astype(np.int32),
                target_reduction=1 - 260_000 / len(tm.faces))
            tm = trimesh.Trimesh(a, b, process=True)
        comps = tm.split(only_watertight=False)
        kc = [c for c in comps
              if np.linalg.norm(c.vertices - soma_cen, axis=1).min() < R_CELL
              and len(c.faces) > 120]
        if kc:
            tm = trimesh.util.concatenate(kc)
        V, F = np.asarray(tm.vertices), np.asarray(tm.faces)

        # vessel distance, from the LUMEN layer on its native grid
        lum, rl, ol = grab(ve_v, 256, cen, R_CELL + 4)
        dout = ndi.distance_transform_edt(~(lum > 0), sampling=rl)
        del lum
        fc = V[F].mean(1)
        ij = np.clip(np.floor(fc / rl).astype(int) - ol, 0, np.array(dout.shape) - 1)
        fd = dout[ij[:, 0], ij[:, 1], ij[:, 2]]
        del dout
        area = np.linalg.norm(np.cross(V[F[:, 1]] - V[F[:, 0]],
                                       V[F[:, 2]] - V[F[:, 0]]), axis=1) / 2
        is_soma = np.linalg.norm(fc - soma_cen, axis=1) < r_soma + 2.0
        peri = fd <= CONTACT_UM
        soma_area = float(area[is_soma & peri].sum())
        foot_area = float(area[(~is_soma) & peri].sum())

        # endfoot clusters among the non-soma contacts
        n_end = 0
        pf = np.where(peri & ~is_soma)[0]
        if len(pf):
            q = np.floor((fc[pf] - cen + R_CELL + 2) / 1.0).astype(int)
            q = np.clip(q, 0, None)
            grid = np.zeros(q.max(0) + 2, bool)
            grid[q[:, 0], q[:, 1], q[:, 2]] = True
            gl, nc = ndi.label(ndi.binary_dilation(grid, structure=st26),
                               structure=st26)
            fl = gl[q[:, 0], q[:, 1], q[:, 2]]
            for k in range(1, nc + 1):
                if float(area[pf[fl == k]].sum()) >= 3.0:
                    n_end += 1

        # astrocyte volume inside the synapse block
        c3b, rc3, oc3 = grab(c3_v, 256, cen, SYN_BOX_UM)
        astro_vol = float((c3b == seg).sum() * np.prod(rc3))
        del c3b

        # synaptic clefts in the same block
        syn, rsy, osy = grab(sy_v, 64, cen, SYN_BOX_UM)
        syn = syn > 0
        lab, n = ndi.label(syn, structure=st26)
        del syn
        if n:
            cnt = np.bincount(lab.ravel())
            cnt[0] = 0
            good = np.flatnonzero(cnt >= SYN_MIN_VOX)
            cents = np.array(ndi.center_of_mass(lab > 0, lab, good)) if len(good) else \
                np.empty((0, 3))
        else:
            cents = np.empty((0, 3))
        del lab
        if len(cents):
            cents = (cents + osy) * rsy + rsy / 2.0
            d, _ = cKDTree(V).query(cents, k=1)
            n_syn = int(len(cents))
            n_hit = int((d <= SYN_CONTACT_UM).sum())
            frac = n_hit / n_syn
        else:
            n_syn = n_hit = 0
            frac = np.nan

        with open(OUT, 'a') as f:
            f.write(f'{sid},{s.grp},{s.layer},{s.L:.2f},{soma_vol:.0f},'
                    f'{astro_vol:.0f},{area.sum():.0f},{soma_area:.2f},'
                    f'{foot_area:.2f},{n_end},{n_syn},{n_hit},'
                    f'{frac if np.isfinite(frac) else ""}\n')
        nok += 1
        if nok % 10 == 0:
            print(f'  {nok} cells, {(time.time() - t0) / 60:.1f} min', flush=True)
    except Exception as e:
        print(f'  FAIL {sid}: {type(e).__name__} {str(e)[:90]}', flush=True)

print(f'DONE {nok} cells in {(time.time() - t0) / 60:.1f} min', flush=True)
