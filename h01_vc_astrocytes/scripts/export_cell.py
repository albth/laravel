"""Export one human astrocyte + its local vasculature for the three.js renderer.

Usage: python export_cell.py <soma_id> <c3_seg> <outname>

Faces are classified so the renderer can colour them:
  0 process, 1 soma, 2 distal endfoot, 3 somatic vessel contact + its sheath
"""
import json, sys
import numpy as np, pandas as pd
from scipy import ndimage as ndi
from skimage import measure
import trimesh, fast_simplification
from cloudvolume import CloudVolume
from vesselmesh import vessel_surface, vessel_mask_fine

sid, seg, name = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
R = 55.0                       # um; human astrocytes are ~2x mouse
B = 'gs://h01-release/data/20210601'
cv = lambda p: CloudVolume(f'{B}/{p}', progress=False, use_https=True,
                           fill_missing=True, parallel=False)
c3_v, cb_v, ve_v = cv('c3'), cv('cell_bodies'), cv('blood_vessels_segmented')
mk_v = cv('masking')
mip = lambda v, res: next(i for i, s in enumerate(v.info['scales'])
                          if tuple(s['resolution'])[:2] == (res, res))

som = pd.read_csv('somas.csv', na_values=['NULL'])
row = som[som.soma_id == sid].iloc[0]
cen = np.array([row.x * 8, row.y * 8, row.z * 33]) / 1000.0     # um
print(f'{name}: soma {sid} c3 {seg} {row.celltype} {row.layer} at {cen.round(1)} um',
      flush=True)

# ---- soma mask, to find the soma radius and classify soma faces ------------
CB = mip(cb_v, 128)
RCB = np.array(cb_v.info['scales'][CB]['resolution']) / 1000.0
SCB = np.array(cb_v.info['scales'][CB]['size'])
lo_cb = np.maximum(((cen - 18) / RCB).astype(int), 0)
hi_cb = np.minimum(np.ceil((cen + 18) / RCB).astype(int), SCB)
cbv = np.asarray(cb_v.download(tuple(slice(int(a), int(b))
                                     for a, b in zip(lo_cb, hi_cb)), mip=CB)[..., 0])
sm = cbv == sid
if not sm.any():
    raise SystemExit(f'soma {sid} not found in cell_bodies box')
spts = (np.argwhere(sm) + lo_cb) * RCB + RCB / 2.0
soma_cen = spts.mean(0)
soma_vol = sm.sum() * np.prod(RCB)
r_soma = (3 * soma_vol / (4 * np.pi)) ** (1 / 3)
print(f'  soma {soma_vol:.0f} um^3, equivalent radius {r_soma:.1f} um', flush=True)
del cbv

# ---- lumen box ------------------------------------------------------------
VE = mip(ve_v, 256)
RVE = np.array(ve_v.info['scales'][VE]['resolution']) / 1000.0
SVE = np.array(ve_v.info['scales'][VE]['size'])
lo_v = np.maximum(((cen - (R + 6)) / RVE).astype(int), 0)
hi_v = np.minimum(np.ceil((cen + (R + 6)) / RVE).astype(int), SVE)
L = np.asarray(ve_v.download(tuple(slice(int(a), int(b))
                                   for a, b in zip(lo_v, hi_v)), mip=VE)[..., 0]) > 0
print(f'  lumen box {L.shape} at {tuple(RVE)} um, {L.sum()} lumen voxels', flush=True)
dout = ndi.distance_transform_edt(~L, sampling=RVE)

# ---- astrocyte mesh -------------------------------------------------------
m = c3_v.mesh.get([seg], lod=2)[seg]
V = np.asarray(m.vertices) / 1000.0
F = np.asarray(m.faces)
print(f'  c3 mesh lod2: {len(V)} verts', flush=True)
keep = np.linalg.norm(V - cen, axis=1) < R
F = F[keep[F].all(1)]
tm = trimesh.Trimesh(V, F, process=False)
tm.remove_unreferenced_vertices()
if len(tm.faces) > 420_000:
    a, b = fast_simplification.simplify(
        tm.vertices.astype(np.float32), tm.faces.astype(np.int32),
        target_reduction=1 - 420_000 / len(tm.faces))
    tm = trimesh.Trimesh(a, b, process=True)
comps = tm.split(only_watertight=False)
keepc = [c for c in comps
         if np.linalg.norm(c.vertices - soma_cen, axis=1).min() < R and len(c.faces) > 150]
if keepc:
    tm = trimesh.util.concatenate(keepc)
V, F = np.asarray(tm.vertices), np.asarray(tm.faces)
print(f'  cropped mesh: {len(V)} verts, {len(F)} faces', flush=True)

fc = V[F].mean(1)
ij = np.clip(np.floor(fc / RVE).astype(int) - lo_v, 0, np.array(L.shape) - 1)
fd = dout[ij[:, 0], ij[:, 1], ij[:, 2]]
dsoma = np.linalg.norm(fc - soma_cen, axis=1)
area = np.linalg.norm(np.cross(V[F[:, 1]] - V[F[:, 0]], V[F[:, 2]] - V[F[:, 0]]), axis=1) / 2

soma_f = dsoma < r_soma + 2.0
peri = fd <= 1.2                      # within 1.2 um of lumen = vessel-apposed
cls = np.zeros(len(F), np.uint8)
cls[soma_f] = 1

clusters = []
pf = np.where(peri)[0]
if len(pf):
    g = np.floor((fc[pf] - cen + R + 2) / 1.0).astype(int)
    grid = np.zeros(g.max(0) + 2, bool)
    grid[g[:, 0], g[:, 1], g[:, 2]] = True
    gl, nc = ndi.label(ndi.binary_dilation(grid, structure=np.ones((3, 3, 3))),
                       structure=np.ones((3, 3, 3)))
    fl = gl[g[:, 0], g[:, 1], g[:, 2]]
    for k in range(1, nc + 1):
        s_ = pf[fl == k]
        ar = float(area[s_].sum())
        if ar < 3:
            continue
        touches = bool(soma_f[s_].any() and area[s_][soma_f[s_]].sum() >= 2.0)
        cls[s_] = 3 if touches else 2
        pos = fc[s_].mean(0) - cen
        clusters.append(dict(area=round(ar, 1), soma=touches,
                             pos=[round(float(x), 2) for x in pos],
                             dist=round(float(dsoma[s_].min()), 2)))
n_end = sum(1 for c in clusters if not c['soma'])
print(f'  {len(clusters)} vessel contacts: {n_end} distal endfeet, '
      f'{len(clusters) - n_end} somatic', flush=True)

# ---- vessel surface ------------------------------------------------------
# The lumen layer is 1056 nm in z -- it stores a 3 um capillary as ~3 voxels,
# so meshing it gives 1 um stair steps. masking class 4 carries the same vessel
# at 132 nm, so the DISPLAY surface is built from that, anchored to the lumen.
# Every number in this project still comes from the lumen layer.
VBOX = min(R + 4.0, 40.0)          # 128 nm over the full cell box OOMs a 15 GB host
fine, Rf, lof = vessel_mask_fine(mk_v, ve_v, cen * 1000.0,
                                 np.array([VBOX * 1000.0] * 3), res=256)
vm = vessel_surface(fine, Rf, lof, level_um=0.0001, iso_nm=264.0,
                    smooth_nm=(300, 300, 300), taubin=18,
                    centre_um=cen, radius_um=VBOX - 1, max_faces=200_000)
print(f'  vessel mesh: {len(vm.vertices)} verts, {len(vm.faces)} faces '
      f'(from class 4 at {tuple(Rf)} nm)', flush=True)

# ---- write ----------------------------------------------------------------
def dump(path, verts, faces, extra=None):
    d = dict(verts=(verts - cen).astype(np.float32).ravel().tolist(),
             faces=np.asarray(faces, np.int32).ravel().tolist())
    if extra is not None:
        d.update(extra)
    json.dump(d, open(path, 'w'))

dump(f'{name}_cell.json', V, F, dict(cls=cls.tolist()))
dump(f'{name}_vessel.json', np.asarray(vm.vertices), np.asarray(vm.faces))
meta = dict(name=name, soma_id=sid, c3=seg, celltype=row.celltype,
            layer=str(row.layer), center_um=[round(float(x), 1) for x in cen],
            soma_center=[round(float(x), 2) for x in (soma_cen - cen)],
            soma_r=round(float(r_soma), 2), soma_vol=round(float(soma_vol)),
            gap_to_lumen_um=round(float(dout[tuple(np.clip(
                np.floor(soma_cen / RVE).astype(int) - lo_v, 0,
                np.array(L.shape) - 1))]), 2),
            n_endfeet=n_end, clusters=clusters,
            area_total=round(float(area.sum())),
            area_peri=round(float(area[peri].sum())), radius_um=R)
json.dump(meta, open(f'{name}_meta.json', 'w'), indent=1)
print(f'  wrote {name}_cell.json / _vessel.json / _meta.json', flush=True)
