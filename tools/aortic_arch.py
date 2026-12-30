"""Place the two ends of the aortic arch across the vessel, at the branches that define them.

build_chest.py first splits the aorta with one level cut, where the arch separates into two limbs. The vessel runs
obliquely there, so that cut is slanted and lies well past the branches. Here the arch runs from just before the
brachiocephalic trunk to just after the left subclavian artery. Each border is the plane at right angles to the
centerline that touches the near or far edge of that branch's origin.
"""
import numpy as np
from scipy import ndimage as ndi
from scipy.spatial import cKDTree
from skimage.graph import MCP_Geometric


def centerline(vessel, start, end):
    radius = ndi.distance_transform_edt(vessel)
    cost = MCP_Geometric(np.where(vessel, 1 / np.maximum(radius, 0.5) ** 3, -1))
    cost.find_costs([start])
    line = np.array(cost.traceback(end), float)
    line = ndi.gaussian_filter1d(line, 5, axis=0, mode='nearest')
    step = np.r_[0, np.cumsum(np.linalg.norm(np.diff(line, axis=0), axis=1))]
    at = np.arange(0, step[-1], 0.5)                                # a point every half voxel
    return np.stack([np.interp(at, step, line[:, i]) for i in range(3)], 1)


def split_arch(asc, arch, desc, first, last):
    """Masks as [slice from head to foot][row][column]; first, last: brachiocephalic trunk, left subclavian artery."""
    whole = asc | arch | desc
    deep = ndi.distance_transform_edt(whole)
    ends = []
    for m, z in ((asc, np.where(asc.any((1, 2)))[0][-1] - 6), (desc, np.where(desc.any((1, 2)))[0][0] + 45)):
        d = np.where(m[z], deep[z], 0)
        ends.append((int(z), *map(int, np.unravel_index(d.argmax(), d.shape))))
    line = centerline(whole, *ends)
    tangent = ndi.gaussian_filter1d(np.gradient(line, axis=0), 6, axis=0, mode='nearest')
    tangent /= np.linalg.norm(tangent, axis=1, keepdims=True)

    def place(branch, side):
        """Index on the centerline whose plane touches the origin of the branch on that side."""
        o = np.argwhere(ndi.binary_dilation(branch, np.ones((3, 3, 3))) & whole).astype(float)
        # position of each origin voxel along the vessel: the nearby plane it lies in
        s = []
        for p in o:
            off = np.abs(((p - line) * tangent).sum(1)) + 0.05 * np.linalg.norm(p - line, axis=1)
            off[np.linalg.norm(p - line, axis=1) > 20] = np.inf
            s.append(off.argmin())
        return int(np.percentile(s, 2 if side < 0 else 98)) + 2 * side

    a, b = place(first, -1), place(last, 1)
    v = np.argwhere(whole)
    near = cKDTree(line).query(v)[1]
    before = np.where(np.abs(near - a) < 40, ((v - line[a]) * tangent[a]).sum(1) < 0, near < a)
    after = np.where(np.abs(near - b) < 40, ((v - line[b]) * tangent[b]).sum(1) > 0, near > b)
    out = [np.zeros_like(whole) for _ in range(3)]
    for m, w in zip(out, (before, ~before & ~after, after & ~before)):
        m[tuple(v[w].T)] = True
    print('arch from', line[a].round(), 'to', line[b].round(), 'length mm', round((b - a) * 0.5 * 1.5), 'tangents', tangent[a].round(2), tangent[b].round(2))
    return out
