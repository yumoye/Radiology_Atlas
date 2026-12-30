"""Azygos vein of case s0913, grown from points placed by hand on the CT.

No public mask of this vein exists for the case. The points below follow its middle from the front of the spine,
over the right main bronchus (the arch) to the SVC. Voxels join when they are as bright as enhanced blood, connected
to the line, close to it, and not part of another structure. Below the last point the vein is thinner than the voxels
can show, so it stays unlabeled there, as do the hemiazygos and intercostal veins.
"""
import numpy as np
from scipy import ndimage as ndi

# slice, column, row in the atlas volume (head to foot, patient right to left, front to back), and reach in voxels
ASCENDING = [(66, 140, 106, 5), (70, 140, 107, 5), (74, 140, 107.5, 5), (78, 140.5, 108.5, 4), (90, 142, 109, 4), (100, 142.5, 110, 4), (110, 143.5, 110, 4), (122, 143, 109.4, 3.5),
             (128, 143.3, 110.2, 3.5), (134, 142.2, 111, 3), (140, 140.2, 112, 3), (146, 139, 112.8, 3), (150, 137.4, 113.2, 3), (154, 137.6, 113, 3), (158, 137, 113, 3), (162, 136.8, 113, 2.5), (166, 138.2, 111.8, 2.5)]
ARCH = [(68, 140, 106, 5), (68, 135, 102, 4.5), (68, 131, 98, 4.5), (69, 129, 93, 4.5), (69.5, 128.5, 88, 3.5)]
TOP = 64              # first slice; above it only an intercostal vein continues
LOW, HIGH = 65, 190   # HU, on the slightly smoothed CT; bone is brighter


def path(points):
    p = np.array(points, float)
    n = int(4 * np.abs(np.diff(p, axis=0)).max(1).sum())
    at = np.linspace(0, len(p) - 1, n)
    return np.stack([np.interp(at, range(len(p)), p[:, i]) for i in range(4)], 1)


def azygos(hu, free):
    """hu: atlas CT; free: voxels without another label -> mask of the vein."""
    line = np.concatenate([path(ASCENDING), path(ARCH)])
    z, y, x = np.indices(hu.shape, sparse=True)
    near, core = np.zeros(hu.shape, bool), np.zeros(hu.shape, bool)
    for a, c, r, reach in line:
        s = tuple(slice(max(int(v - reach) - 1, 0), int(v + reach) + 2) for v in (a, r, c))
        d2 = (z[s[0]] - a) ** 2 + (y[:, s[1]] - r) ** 2 + (x[:, :, s[2]] - c) ** 2
        near[s] |= d2 <= reach ** 2
        core[s] |= d2 <= 1.6 ** 2
    near[:TOP] = False
    box = ndi.find_objects(near.astype(np.uint8))[0]
    box = tuple(slice(max(s.start - 3, 0), s.stop + 3) for s in box)
    soft = ndi.gaussian_filter(np.clip(hu[box], -200, 300).astype(np.float32), 0.6)
    rim = ndi.binary_dilation(soft >= HIGH, np.ones((3, 3, 3)))      # blurred edge of the spine: as bright as blood, but not vein
    ok = near[box] & free[box] & (soft > LOW) & (soft < HIGH) & (core[box] | ~rim)
    cc, _ = ndi.label(ok)
    out = np.zeros(hu.shape, bool)
    m = cc == np.bincount(cc[ok]).argmax()
    out[box] = ndi.binary_fill_holes(m)
    return out
