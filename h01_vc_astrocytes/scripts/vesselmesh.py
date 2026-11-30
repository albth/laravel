"""Build a smooth vessel surface from H01's lumen segmentation.

H01's `blood_vessels_segmented` is 1056 nm in z at EVERY scale against 128 nm
in XY -- a 16:1 anisotropy. A vessel running obliquely through the slab is
therefore stored as a staircase of 1 um slabs, which is why a naive iso-surface
looks blocky here but did not in MICrONS, whose lumen was 256 x 256 x 320 nm.

Three steps fix it:
  1. resample the distance field to an isotropic grid;
  2. blur it by about the slab thickness in z, which recovers the surface that
     continuous sampling would have produced -- Taubin smoothing alone cannot
     remove a 1 um step;
  3. mesh the CONTINUOUS field, not the binary mask, then Taubin-smooth.

Step 2 is a reconstruction, not a measurement. Nothing quantitative in this
project uses these meshes; they are for display only. All contact statistics
are computed on the native voxel grids.
"""
import numpy as np
from scipy import ndimage as ndi
from skimage import measure
import trimesh, fast_simplification


def vessel_surface(lum, res_nm, origin_vox, level_um=0.30, iso_nm=256.0,
                   smooth_nm=(380.0, 380.0, 950.0), taubin=24,
                   max_faces=240_000, centre_um=None, radius_um=None):
    """lum: bool lumen mask. res_nm: (x,y,z) nm of that mask.
    origin_vox: box origin in those voxels. Returns a trimesh in um."""
    res = np.asarray(res_nm, float)
    d = ndi.distance_transform_edt(~lum, sampling=res).astype(np.float32) / 1000.0

    zoom = res / iso_nm
    if np.any(np.abs(zoom - 1) > 0.05):
        d = ndi.zoom(d, zoom, order=1, prefilter=False)
    step = np.full(3, iso_nm) / 1000.0

    if smooth_nm is not None:
        d = ndi.gaussian_filter(d, sigma=np.asarray(smooth_nm, float) / iso_nm,
                                mode='nearest')

    v, f, _, _ = measure.marching_cubes(np.pad(d, 2, constant_values=float(d.max())),
                                        level_um, spacing=tuple(step))
    v = v - 2 * step + (origin_vox * res) / 1000.0
    m = trimesh.Trimesh(v, f, process=True)
    m.update_faces(m.nondegenerate_faces())
    m.remove_unreferenced_vertices()
    if taubin:
        trimesh.smoothing.filter_taubin(m, iterations=taubin)

    if centre_um is not None and radius_um is not None:
        keep = np.linalg.norm(m.vertices - np.asarray(centre_um), axis=1) < radius_um
        fk = keep[m.faces].all(1)
        if fk.any():
            m = trimesh.Trimesh(m.vertices, m.faces[fk], process=True)

    comps = m.split(only_watertight=False)
    if len(comps) > 1:
        big = [c for c in comps if len(c.faces) > 150]
        if big:
            m = trimesh.util.concatenate(big)

    if len(m.faces) > max_faces:
        a, b = fast_simplification.simplify(
            m.vertices.astype(np.float32), m.faces.astype(np.int32),
            target_reduction=1 - max_faces / len(m.faces))
        m = trimesh.Trimesh(a, b, process=True)
        trimesh.smoothing.filter_taubin(m, iterations=6)
    return m


def vessel_mask_fine(mk_v, ve_v, cen_nm, half_nm, res=128, near_nm=4500.0):
    """Display-quality vessel mask at 128 x 128 x 132 nm.

    The released lumen layer is 1056 nm in z, which stores a 3 um capillary as
    ~3 voxels -- too coarse to mesh. `masking` class 4 carries the same vessel
    at 132 nm, 8x finer in z, so it is the only source with real z resolution.
    Class 4 also fires on ~22k sub-micron specks and absorbs the perivascular
    endfoot sheath, so keep only the connected component(s) that actually
    contain released lumen, and erode by the sheath thickness.

    This is for display. Contact statistics use the lumen layer on its native
    grid, never this.
    """
    import numpy as np
    from scipy import ndimage as ndi
    mip = lambda v, r: next(i for i, s in enumerate(v.info['scales'])
                            if tuple(s['resolution'])[:2] == (r, r))
    def grab(v, r):
        m = mip(v, r); R = np.array(v.info['scales'][m]['resolution'], float)
        SZ = np.array(v.info['scales'][m]['size'])
        lo = np.maximum(((cen_nm - half_nm) / R).astype(int), 0)
        hi = np.minimum(np.ceil((cen_nm + half_nm) / R).astype(int), SZ)
        a = np.asarray(v.download(tuple(slice(int(x), int(y))
                                        for x, y in zip(lo, hi)), mip=m)[..., 0])
        return a, R, lo
    msk, Rm, lom = grab(mk_v, res)
    lum, Rl, lol = grab(ve_v, res)
    v4 = msk == 4
    lab, n = ndi.label(v4, structure=np.ones((3, 3, 3)))
    # map lumen voxels onto the fine grid
    zf = int(round(Rl[2] / Rm[2]))
    lumU = np.repeat(lum > 0, zf, axis=2)
    sh = [min(a, b) for a, b in zip(lumU.shape, lab.shape)]
    hit = np.unique(lab[:sh[0], :sh[1], :sh[2]][lumU[:sh[0], :sh[1], :sh[2]]])
    hit = hit[hit > 0]
    keep = np.isin(lab, hit) if len(hit) else (lab == np.argmax(np.bincount(
        lab.ravel())[1:]) + 1)
    # Stay near the released lumen: class 4 also picks up flat section-wide
    # artefacts and distant debris that share a component with the vessel.
    lu = np.zeros(lab.shape, bool)
    sl = tuple(slice(0, x) for x in sh)
    lu[sl] = lumU[sl]
    near = ndi.distance_transform_edt(~lu, sampling=Rm) <= near_nm
    keep &= near
    # class 4 is the WALL, a hollow shell, so meshing it alone leaves the
    # lumen as a void and any thin patch as a hole. Union in the lumen and
    # close, to get one solid tube.
    keep = keep | (lu & near)
    keep = ndi.binary_closing(keep, np.ones((3, 3, 3)), iterations=3)
    keep = ndi.binary_fill_holes(keep)
    # pull the surface in by roughly the perivascular sheath thickness
    keep = ndi.binary_erosion(keep, np.ones((3, 3, 3)), iterations=1)
    lab2, n2 = ndi.label(keep, structure=np.ones((3, 3, 3)))
    if n2 > 1:
        cnt = np.bincount(lab2.ravel())
        cnt[0] = 0
        keep = np.isin(lab2, np.flatnonzero(cnt >= max(cnt.max() * 0.02, 400)))
    return keep, Rm, lom
