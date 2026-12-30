"""Build data/chest/ (the real chest CT of the atlas) from public data.

Inputs
  case dir   TotalSegmentator dataset v3.0.0, case s0913 (CC BY 4.0, doi 10.5281/zenodo.22688904):
             ct.nii.gz plus segmentations/*.nii.gz (or all masks next to ct.nii.gz)
  vessel dir output of: TotalSegmentator -i ct.nii.gz -o vessels -ta lung_vessels
  heart dir  the same case in v1.0 of the dataset (CC BY 4.0, doi 10.5281/zenodo.6802614), for its heart_*.nii.gz masks
Usage: python build_chest.py CASE_DIR VESSEL_DIR HEART_DIR OUT_DIR
Needs: numpy scipy scikit-image nibabel pillow
"""
import json, sys
from pathlib import Path
import nibabel as nib
import numpy as np
from PIL import Image
from scipy import ndimage as ndi
from skimage.graph import MCP_Geometric

from aortic_arch import split_arch
from azygos import azygos
from heart_chambers import MASKS as CHAMBERS, split_heart
from chest_text import STRUCTURES, SYSTEMS

case, vessels, chambers, out = map(Path, sys.argv[1:5])
GRID = (4, 4)          # slices per PNG: rows, cols
MARGIN_LOW, MARGIN_HIGH = 20, 12   # slices kept below / above the lungs
ORIGIN_SHIFT = 4.5    # mm; start both pulmonary arteries this much closer to the trunk (set on review of the images)
LUNG = ['lung_upper_lobe_left', 'lung_lower_lobe_left', 'lung_upper_lobe_right', 'lung_middle_lobe_right', 'lung_lower_lobe_right']


def ras(path):
    return nib.as_closest_canonical(nib.load(path))


img = ras(case / 'ct.nii.gz')
hu = np.asarray(img.dataobj).astype(np.int16)
zoom = [round(float(z), 3) for z in img.header.get_zooms()[:3]]


def mask(name, folder=case):
    for p in (folder / f'{name}.nii.gz', folder / 'segmentations' / f'{name}.nii.gz'):
        if p.exists():
            m = np.asarray(ras(p).dataobj) > 0
            assert m.shape == hu.shape, name
            return m
    raise FileNotFoundError(name)


lungs = np.any([mask(n) for n in LUNG], axis=0)
z = np.where(lungs.any((0, 1)))[0]
z0, z1 = max(z[0] - MARGIN_LOW, 0), min(z[-1] + MARGIN_HIGH + 1, hu.shape[2])


def split_aorta():
    """Ascending / arch / descending / abdominal, from the 2D shape of one aorta mask.

    Going down from the top, the arch is one region per slice until it separates into an
    anterior (ascending) and a posterior (descending) part. Abdominal starts below T12.
    Both ends of the arch are only rough here; split_arch moves them to the branches.
    """
    a = mask('aorta')
    part = {k: np.zeros_like(a) for k in ('asc', 'arch', 'desc', 'abd')}
    t12 = np.where(mask('vertebrae_T12').any((0, 1)))[0].min()
    seen, desc_c = False, None
    for k in np.where(a.any((0, 1)))[0][::-1]:
        lab, n = ndi.label(a[:, :, k])
        comps = [i for i in range(1, n + 1) if (lab == i).sum() >= 20]
        cen = {i: ndi.center_of_mass(lab == i) for i in comps}
        if not seen and len(comps) < 2:
            part['arch'][:, :, k] = a[:, :, k]
            continue
        seen = True
        if desc_c is None:
            back = min(comps, key=lambda i: cen[i][1])      # y grows towards anterior
        else:
            back = min(comps, key=lambda i: np.hypot(*np.subtract(cen[i], desc_c)))
        desc_c = cen[back]
        for i in range(1, n + 1):
            near = i == back
            part[('desc' if k >= t12 else 'abd') if near else 'asc'][:, :, k] |= lab == i
    return part


aorta = split_aorta()
ART, VEIN, AIR = (mask(n, vessels) for n in ('lung_arteries', 'lung_veins', 'lung_airways'))
# The model continues the veins into the left atrium: give that rim to the heart, and drop vein
# voxels that are neither in the lungs, nor in the dataset's own vein mask, nor next to the heart.
heart = mask('heart')
VEIN &= ~heart
outside = VEIN & ~mask('pulmonary_vein') & ~ndi.binary_dilation(lungs, iterations=3)
RIM = VEIN & ~mask('pulmonary_vein') & ~lungs & ndi.binary_dilation(heart, iterations=3)
VEIN &= ~(outside | RIM)
for m in (ART, VEIN):
    m &= ~(lungs & (hu < -500))  # drop mostly-air voxels at the edge of small vessels


# Left and right: every voxel takes the side of the nearer lung.
right = np.any([mask(n) for n in LUNG if n.endswith('right')], axis=0)
left = np.any([mask(n) for n in LUNG if n.endswith('left')], axis=0)
is_right = ndi.distance_transform_edt(~right) < ndi.distance_transform_edt(~left)     # nearer to the right lung


def split_arteries():
    """Trunk / right / left pulmonary artery, divided where each branch leaves the trunk.

    Centerlines run from the root of the trunk to both hila, each point with the radius of the largest
    sphere that fits in the vessel there. A branch begins where its centerline leaves the spheres of the
    other one, that is, at the wall of the trunk. Every voxel then takes the part of its nearest sphere,
    so the borders lie across the vessel. Smaller branches in the lungs take the side of the nearer lung.
    """
    lab, _ = ndi.label(ART)
    size = np.bincount(lab.ravel())
    size[0] = 0
    tree = lab == size.argmax()
    radius = ndi.distance_transform_edt(tree)
    wide = np.argwhere(tree & (radius >= 3))
    front = wide[wide[:, 1] > np.percentile(wide[:, 1], 70)]        # y grows towards anterior
    root = front[front[:, 2] == front[:, 2].min()]
    root = tuple(root[radius[tuple(root.T)].argmax()])
    dist, _ = MCP_Geometric(np.where(tree, 1.0, -1)).find_costs([root])
    centered = MCP_Geometric(np.where(tree, 1 / np.maximum(radius, 0.5) ** 2, -1))
    centered.find_costs([root])
    lines, radii = [], []
    for side in (is_right, ~is_right):
        q = np.argwhere(tree & side & (radius >= 4) & np.isfinite(dist))
        line = np.array(centered.traceback(tuple(q[dist[tuple(q.T)].argmax()])))
        radii.append(radius[tuple(line.T)])
        lines.append(ndi.gaussian_filter1d(line.astype(float), 2, axis=0, mode='nearest'))
    parts = []
    for i in (0, 1):
        gap = np.linalg.norm(lines[i][:, None] - lines[1 - i][None], axis=2) - radii[1 - i]
        origin = np.where((gap < 0).any(1))[0].max() + 1
        parts.append(np.where(np.arange(len(lines[i])) < origin, 0, i + 1))
    points, r, part = np.concatenate(lines), np.concatenate(radii), np.concatenate(parts)
    v = np.argwhere(tree)
    d2 = ((v[:, None] - points[None]) ** 2).sum(2)
    j = (d2 - r ** 2).argmin(1)
    reach = np.where(part[j] == 0, 3, 1.6) * r[j] + 2               # the trunk has no small branches
    v, j = (x[np.sqrt(d2[np.arange(len(v)), j]) < reach] for x in (v, j))
    side = np.where(is_right, 1, 2)
    out = side.copy()
    out[tuple(v.T)] = part[j]
    trunk = tree & (out == 0)
    away, at = ndi.distance_transform_edt(~(tree & (out > 0)), sampling=zoom, return_indices=True)
    moved = trunk & (away <= ORIGIN_SHIFT)                          # move both borders into the trunk
    out[moved] = out[tuple(a[moved] for a in at)]
    lab, _ = ndi.label(ART & (out == 0))
    loose = (lab > 0) & (lab != np.bincount(lab[lab > 0]).argmax())  # lung vessels within reach of the trunk
    out[loose] = side[loose]
    return tuple(ART & (out == i) for i in (0, 1, 2))


TRUNK, ART_R, ART_L = split_arteries()
VEINS = VEIN | mask('pulmonary_vein')
# The airway model also covers the neck. Outside the lungs and well above the carina it is trachea;
# above the top of the dataset's own trachea mask it is larynx, which stays unlabeled.
TRACHEA = mask('trachea')
tz = np.where(TRACHEA.any((0, 1)))[0]
neck = AIR & ~lungs
neck[:, :, :tz.min() + round(40 / zoom[2])] = False
BRONCHI = AIR & ~TRACHEA & ~neck
neck[:, :, tz.max() + 1:] = False
TRACHEA = TRACHEA | neck


def split_trachea(m):
    """Cut the trachea mask at the carina -> trachea, start of the right and of the left main bronchus.

    The dataset's trachea mask runs on into both main bronchi. Going down, the carina is the first slice
    where the air in the mask is in two parts side by side. Below it each voxel takes the side of the nearer part.
    """
    out = [m.copy(), np.zeros_like(m), np.zeros_like(m)]
    centers = None                                                  # x of the right and left lumen
    for k in np.where(m.any((0, 1)))[0][::-1]:
        lab, n = ndi.label(m[:, :, k] & (hu[:, :, k] < -800))
        lumen = [lab == i for i in range(1, n + 1) if (lab == i).sum() >= 20]
        if centers is None and len(lumen) < 2:
            continue
        x = [np.where(p)[0].mean() for p in lumen]
        if centers is None:
            lumen = [lumen[i] for i in np.argsort(x)[::-1]]         # order by x, then put the right one first
            if np.where(right)[0].mean() < np.where(left)[0].mean():
                lumen.reverse()
            centers = [np.where(p)[0].mean() for p in lumen]
        elif lumen:
            near = [int(np.argmin(np.abs(np.subtract(centers, c)))) for c in x]
            lumen = [np.any([p for p, j in zip(lumen, near) if j == i] or [np.zeros_like(lab, bool)], axis=0) for i in (0, 1)]
            centers = [np.where(p)[0].mean() if p.any() else c for p, c in zip(lumen, centers)]
        else:
            lumen = [np.zeros_like(lab, bool)] * 2
        if any(p.any() for p in lumen):
            far = [ndi.distance_transform_edt(~p) if p.any() else np.full(p.shape, np.inf) for p in lumen]
        else:                                                       # only a sliver is left: use the last positions
            far = [np.abs(np.arange(m.shape[0])[:, None] - c) for c in centers]
        first = np.broadcast_to(far[0] <= far[1], lab.shape)
        out[0][:, :, k] = False
        out[1][:, :, k], out[2][:, :, k] = m[:, :, k] & first, m[:, :, k] & ~first
    return out


TRACHEA, MAIN_R, MAIN_L = split_trachea(TRACHEA)
SPECIAL = {
    **split_heart(hu, heart | RIM, {k: mask(n, chambers) for k, n in CHAMBERS.items()}),
    'aorta_asc': aorta['asc'], 'aorta_arch': aorta['arch'], 'aorta_desc': aorta['desc'], 'aorta_abd': aorta['abd'],
    'pulmonary_trunk': TRUNK, 'pulmonary_artery_right': ART_R, 'pulmonary_artery_left': ART_L,
    'pulmonary_vein_right': VEINS & is_right, 'pulmonary_vein_left': VEINS & ~is_right,
    'trachea_all': TRACHEA,
    'bronchi_right': BRONCHI & is_right | MAIN_R, 'bronchi_left': BRONCHI & ~is_right | MAIN_L,
}

label = np.zeros(hu.shape, np.uint8)
kept = []
for s in STRUCTURES:                    # painted in list order: later entries win
    if s['k'] == 'azy':                 # drawn below, in the cropped volume
        kept.append(s)
        continue
    m = np.any([SPECIAL[n] if n in SPECIAL else mask(n) for n in s['masks']], axis=0)
    if m[:, :, z0:z1].sum() < 30:
        print('skipped (not in range):', s['k'])
        continue
    kept.append(s)
    label[m] = len(kept)

body = ndi.binary_opening(hu[:, :, z0:z1] > -300, iterations=2)
cc, _ = ndi.label(body)
body = cc == np.bincount(cc.ravel())[1:].argmax() + 1
for i in range(body.shape[2]):
    body[:, :, i] = ndi.binary_fill_holes(body[:, :, i])
label[:, :, z0:z1][~ndi.binary_dilation(body, iterations=2)] = 0      # stray labels in the air around the patient
xs, ys = np.where(body.any((1, 2)))[0], np.where(body.any((0, 2)))[0]
box = (slice(max(xs[0] - 4, 0), xs[-1] + 5), slice(max(ys[0] - 4, 0), ys[-1] + 5), slice(z0, z1))


def view(v):
    """-> [slice head to foot][row anterior to posterior][column patient right to left]"""
    return np.transpose(v[box], (2, 1, 0))[::-1, ::-1, ::-1]


H, L = view(hu), view(label).copy()
number = {s['k']: i + 1 for i, s in enumerate(kept)}
L[azygos(H, L == 0)] = number['azy']
ARCH = ('aao', 'arch', 'dao')
for k, m in zip(ARCH, split_arch(*(L == number[k] for k in ARCH + ('bct', 'sca_left')))):
    L[m] = number[k]
n, rows, cols = H.shape
out.mkdir(parents=True, exist_ok=True)
for old in out.glob('*.png'):
    old.unlink()
per = GRID[0] * GRID[1]
stored = np.clip(H.astype(np.int32) + 1024, 0, 4095).astype(np.uint16)
for f, start in enumerate(range(0, n, per)):
    ct = np.zeros((GRID[0] * rows, GRID[1] * cols, 3), np.uint8)
    lb = np.zeros(ct.shape[:2], np.uint8)
    for i in range(start, min(start + per, n)):
        r, c = divmod(i - start, GRID[1])
        at = (slice(r * rows, (r + 1) * rows), slice(c * cols, (c + 1) * cols))
        ct[at + (0,)], ct[at + (1,)] = stored[i] >> 4, stored[i] & 15
        lb[at] = L[i]
    Image.fromarray(ct).save(out / f'ct-{f:02d}.png', optimize=True)
    Image.fromarray(lb).save(out / f'label-{f:02d}.png', optimize=True)

first = {s['k']: np.where((L == i + 1).any((1, 2)))[0] for i, s in enumerate(kept)}
regions = [['Thoracic inlet', 0], ['Arch to carina', int(first['arch'][0])], ['Hila & heart', int(first['trach'][-1]) + 1], ['Diaphragm & upper abdomen', int(first['myo'][-1]) + 1]]
meta = {'cols': cols, 'rows': rows, 'n': n, 'grid': GRID, 'files': f + 1, 'pixel': zoom[:2], 'thick': zoom[2], 'offset': -1024, 'start': int(first['trach'][-1]), 'regions': regions, 'systems': SYSTEMS,
        'structures': [{k: v for k, v in s.items() if k != 'masks'} for s in kept]}
(out / 'atlas.json').write_text(json.dumps(meta, ensure_ascii=False, indent=1) + '\n', encoding='utf-8')
print(n, rows, cols, 'structures', len(kept))
