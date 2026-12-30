"""Borders of the neck labels that no automatic model draws: they follow the CT, or cut an organ at right angles to its own course.

build_neck.py calls redraw() after it has placed bones, vessels, glands and muscles.
All points are (column, row, slice) of the full scan, as in build_neck.py.
"""
import numpy as np
from scipy import ndimage as ndi
from scipy.spatial import cKDTree
from skimage.graph import route_through_array
from skimage.morphology import convex_hull_image

THICK, PIXEL = 0.5, 0.6796875
SPACING = (THICK, PIXEL, PIXEL)
MID = 247
SIDES = ('right', 'left')


def distance(m, limit=None):
    """Distance in mm to the nearest voxel of m; with a limit, only the box around m is computed."""
    if not m.any():
        return np.full(m.shape, 999, np.float32)
    if limit is None:
        return ndi.distance_transform_edt(~m, sampling=SPACING).astype(np.float32)
    b = ndi.find_objects(m.astype(np.uint8))[0]
    b = tuple(slice(max(s.start - int(limit / p) - 2, 0), s.stop + int(limit / p) + 2) for s, p in zip(b, SPACING))
    d = np.full(m.shape, 999, np.float32)
    d[b] = ndi.distance_transform_edt(~m[b], sampling=SPACING)
    return d


def soften(m, mm):
    """Round the corners of a mask."""
    b = ndi.find_objects(m.astype(np.uint8))
    out = np.zeros(m.shape, bool)
    if b and b[0]:
        b = tuple(slice(max(s.start - 12, 0), s.stop + 12) for s in b[0])
        out[b] = ndi.gaussian_filter(m[b].astype(np.float32), [mm / p for p in SPACING]) > 0.5
    return out


def drop_specks(m, size):
    lab, _ = ndi.label(m)
    n = np.bincount(lab.ravel())
    n[0] = 0
    return n[lab] >= size


def course(m, smooth=9):
    """Centre line of a tube that runs head to foot: one smoothed point per slice."""
    z = np.nonzero(m.any((1, 2)))[0]
    c = np.array([ndi.center_of_mass(m[i]) for i in z])
    c = ndi.gaussian_filter1d(c, smooth, axis=0, mode='nearest')
    return np.c_[z, c]


def along(line, where):
    """For each voxel of where, the slice in which the nearest point of the centre line lies: equal values form cuts at right angles to the line."""
    # carry both ends on in a straight line, so that voxels beyond them get a value too
    a, b = line[0] - line[12], line[-1] - line[-13]
    step = np.arange(1, 90)[:, None] / 12
    line = np.r_[(line[0] + a * step)[::-1], line, line[-1] + b * step]
    fine = np.arange(0, len(line) - 1, 0.25)
    line = np.stack([np.interp(fine, np.arange(len(line)), line[:, i]) for i in range(3)], 1)
    p = np.argwhere(where)
    _, i = cKDTree(line * SPACING).query(p * SPACING, workers=-1)
    t = np.full(where.shape, -1, np.float32)
    t[tuple(p.T)] = line[i, 0]
    return t


def walk(image, markers, beta, box, rounds=500):
    """Random walker on every second voxel of a box, solved by repeated averaging; -1 in markers is outside."""
    v = ndi.zoom(image[box].astype(np.float32), 0.5, order=1)
    m = markers[box][::2, ::2, ::2]
    m = m[:v.shape[0], :v.shape[1], :v.shape[2]].astype(np.int32)
    v = np.pad(v[:m.shape[0], :m.shape[1], :m.shape[2]], 1)
    m = np.pad(m, 1, constant_values=-1)
    n = m.max()
    weights = []
    for axis in range(3):
        for step in (1, -1):
            w = np.exp(-(v - np.roll(v, step, axis)) ** 2 / beta) + 0.01
            w[(m < 0) | (np.roll(m, step, axis) < 0)] = 0
            weights.append((axis, step, w.astype(np.float32)))
    total = np.maximum(sum(w for _, _, w in weights), 1e-6)
    near = ndi.distance_transform_edt(m <= 0, return_distances=False, return_indices=True)
    start = m[tuple(near)]                                       # first guess: the nearest marker
    p = np.stack([(start == i + 1).astype(np.float32) for i in range(n)])
    known = m > 0
    for q in p:
        first = q[known]
        for _ in range(rounds):
            q[:] = sum(w * np.roll(q, step, axis) for axis, step, w in weights) / total
            q[known] = first
    p = p[:, 1:-1, 1:-1, 1:-1]
    size = markers[box].shape
    up = [ndi.zoom(q, [a / b for a, b in zip(size, q.shape)], order=1, grid_mode=True, mode='nearest') for q in p]
    return np.argmax(up, 0) + 1


def redraw(label, number, S, A, bones, vessels, body, depth, auto, grids, planes):
    """auto: masks of the automatic models by name. planes: the named slices that divide airway and node levels."""
    Z, Y, X = grids
    Z0, Y0, X0 = int(Z.flat[0]), int(Y.flat[0]), int(X.flat[0])
    lat = np.abs(X - MID)

    def is_(*keys):
        return np.isin(label, [number[k] for k in number if k in keys or k.rsplit('_', 1)[0] in keys and k.rsplit('_', 1)[0] not in number])

    def paint(k, m, over=False):
        label[m if over else m & (label == 0)] = number[k]

    def side(s):
        return X < MID if s == 'right' else X >= MID

    def ball(c, r):
        return ((X - c[0]) / r[0]) ** 2 + ((Y - c[1]) / r[1]) ** 2 + ((Z - c[2]) / r[2]) ** 2 <= 1

    fixed = (bones > 0) | (vessels > 0)

    # ---- thin neck muscles: only next to what the model found
    keep = distance(auto['strap'], 5)
    lost = is_('strap') & (keep > 2.5)
    label[lost] = 0

    # ---- airway: cut at right angles to its own course
    airway = is_('naso', 'oro', 'supra', 'glot', 'subg', 'trach')
    t = along(course(is_('naso', 'oro', 'supra', 'hypo', 'glot', 'subg', 'trach', 'vallec') & (A < -350), 10), airway) + Z0
    t = Z + 0.4 * (t - Z)                                        # the cartilages lean less than the windpipe
    for k, lo, hi in (('glot', planes['glottis'], planes['subglottis']), ('subg', planes['subglottis'], planes['cricoid']), ('trach', planes['cricoid'], 999)):
        label[airway & (Z > 310) & (t >= lo) & (t < hi)] = number[k]
    label[airway & (Z > 310) & (t < planes['glottis'])] = number['supra']
    upper = airway & (Z < 262) & is_('naso', 'oro')
    # the free edge of the soft palate divides nasopharynx and oropharynx: a slope from the palate up to the back wall
    slope = Z + 0.55 * (Y - 205)
    label[upper & (slope < planes['palate'] + 14)] = number['naso']
    label[upper & (slope >= planes['palate'] + 14)] = number['oro']

    lower = is_('oro', 'supra') & (Z > 255) & (Z < 296)
    dip = Z + 0.45 * (Y - 200) + 0.15 * lat                      # from the free edge of the epiglottis down to the side walls
    label[lower & (dip < 272)] = number['oro']
    label[lower & (dip >= 272)] = number['supra']

    # ---- the common carotid artery ends at right angles to its course; the isthmus of the thyroid lies in front of the windpipe
    for s in SIDES:
        q = is_(f'cca_{s}', f'ica_{s}')
        t = along(course(q, 6), q) + Z0
        label[q & (t >= planes['split'][s])] = number[f'cca_{s}']
        label[q & (t >= 0) & (t < planes['split'][s])] = number[f'ica_{s}']
    pipe = course(is_('trach', 'subg'), 8)
    yc, xc = (np.interp(np.arange(len(label)), pipe[:, 0], pipe[:, i])[:, None, None] for i in (1, 2))
    q = is_('isth', 'thy_right', 'thy_left')
    front = q & (Y - Y0 < yc) & (np.abs(X - X0 - xc) < 0.62 * (yc - (Y - Y0))) & (Z > 380)
    label[q & (X - X0 < xc)] = number['thy_right']
    label[q & (X - X0 >= xc)] = number['thy_left']
    label[front] = number['isth']
    for s, c, size in (('right', (194, 190, 284), (20, 20, 27)), ('left', (293, 187, 281), (20, 19, 26))):
        first = auto[f'smg_{s}']
        q = label == number[f'smg_{s}']
        label[q] = 0
        q = (q | (label == 0)) & ~fixed & (S > 12) & (S < 175) & ((distance(first, 5) < 2.0) & (S > 40) | ball(c, size))
        q = soften(q | first & (label == 0) & ~fixed, 1.0)
        lab, _ = ndi.label(q)
        paint(f'smg_{s}', lab == np.bincount(lab.ravel())[1:].argmax() + 1)

    # ---- mouth: tongue, floor muscles, sublingual glands and tonsils by random walker on the CT
    box = (slice(140 - Z0, 296 - Z0), slice(90 - Y0, 222 - Y0), slice(188 - X0, 306 - X0))
    label[is_('tongue', 'mylo', 'sling', 'tonsil')] = 0
    flesh = (label == 0) & ~fixed & body & (S > -15) & (S < 135) & (A > -250)
    jaw = np.stack([convex_hull_image(b) if b.sum() > 60 else np.zeros(b.shape, bool) for b in bones == number['mand']])
    low = np.nonzero(jaw.any((1, 2)))[0].max()
    jaw[low - 12:] = jaw[low - 30:low - 12].any(0)               # carried down to the hyoid
    mouth = flesh & (Z < 291) & ((depth > 6) | (Z < 212)) & (soften(jaw, 2) | auto['tongue']) & (lat < 48) & (distance(is_('smg'), 3) > 1.0)
    below = drop_specks(ndi.binary_opening(body & (S < -25) & (A > -200), iterations=1), 60000) & (Z > 200)
    out = distance(below, 30)
    v = ndi.gaussian_filter(np.where(flesh, np.clip(S, 0, 130), 50), (1.6, 1.2, 1.2))
    m = np.zeros(label.shape, np.int8)
    m[mouth & (Z > 214) & (Y < 188) & ((out < 2.6) | (lat < 14) & (out < 8) & (v > 52))] = 2
    m[mouth & (out > 6.5) & (v < 44) & (lat < 28)] = 1
    m[mouth & auto['tongue'] & (Z < 208) & (Y < 192)] = 1
    m[mouth & auto['tongue'] & (lat < 20) & (out > 17) & (Y < 192)] = 1
    for i, (s, x, y) in enumerate((('right', 217, 143), ('left', 271, 141))):
        m[mouth & ball((x, y, 224), (4, 15, 9))] = 3 + i
    for i, (s, x) in enumerate((('right', 222), ('left', 271))):
        m[mouth & ball((x, 206, 216), (5.5, 6.5, 15))] = 5 + i
    # the wall of the pharynx: behind and beside the tonsils, along the muscles that the model found
    wall = distance(is_('scon', 'mcon', 'softp', 'prev', 'mpt', 'dig', 'smg'), 4)
    m[mouth & (Y > 184) & (wall < 1.2) & (m == 0)] = 7
    m[mouth & (Y > 200) & (Z < 262) & (lat > 9) & ~ball((222, 206, 216), (12, 12, 26)) & ~ball((271, 206, 216), (12, 12, 26))] = 7
    m[mouth & (Y > 193) & (Z < 192)] = 7
    m[mouth & (Y > 180) & (Z > 272)] = 7
    m[~mouth] = -1
    who = walk(v, m, 40, box)
    part = np.zeros(label.shape, np.uint8)
    part[box] = who
    part[~mouth] = 0
    # fibres and fat inside the tongue belong to it
    for i, k in enumerate(('tongue', 'mylo', 'sling_right', 'sling_left', 'tonsil_right', 'tonsil_left')):
        q = part == i + 1
        if k == 'tongue':
            q = ndi.binary_closing(q, iterations=3) & ((part == 1) | (label == 0) & ~fixed & (A > -200))
        q = soften(q, 1.0) & (label == 0) & ~fixed
        lab, n = ndi.label(q)
        if n:
            q = lab == np.bincount(lab.ravel())[1:].argmax() + 1
        paint(k, q)

    # ---- larynx: the fold and cord of each side meet at the darkest line between them; behind them the collapsed pharynx curves round
    inner = is_('aef', 'cord_right', 'cord_left', 'hypo', 'paragl', 'pre') & ~(A < -350)
    label[inner] = 0
    frame = np.stack([convex_hull_image(q) if q.sum() > 20 else np.zeros(q.shape, bool) for q in is_('thyc', 'cric', 'hyoid') | (bones == number['hyoid'])])
    free = (inner | frame & (label == 0)) & ~fixed & ~(A < -350)
    fat = ndi.gaussian_filter(S, (1.5, 0.9, 0.9)) < 22
    line = np.full(label.shape[0], float(MID - X0))
    air_mid = is_('supra', 'glot', 'subg')
    for i in range(296 - Z0, 345 - Z0):
        if air_mid[i].sum() > 4:
            line[i] = ndi.center_of_mass(air_mid[i])[1]
    line = ndi.gaussian_filter1d(line, 4)[:, None, None] + X0
    dx = X - line
    # surface of the collapsed pharynx: near the midline behind the arytenoids, further forward at the sides (piriform sinuses)
    back = 201 + 3.0 * np.clip((Z - 300) / 30, 0, 1) - 11 * (np.abs(dx) / 24.0) ** 2.4
    axis = along(course(air_mid, 6), free & (Z > 285) & (Z < 372)) + Z0
    glottic = Z + 0.4 * (axis - Z) + 0.10 * (Y - 190) + 0.2 * np.abs(dx)
    for s in SIDES:
        half = dx < 0 if s == 'right' else dx >= 0
        paint(f'paragl_{s}', drop_specks(free & half & fat & (np.abs(dx) > 6) & (Y < back + 2) & (glottic > 295) & (glottic < 346), 60))
        paint(f'cord_{s}', free & half & (Y < back) & (glottic >= planes['glottis'] - 1) & (glottic < 339))
        paint(f'aef_{s}', free & half & (Y < back) & (glottic < planes['glottis'] - 1) & (glottic >= 294 + 0.35 * np.abs(dx)))
    paint('pre', soften(free & fat & (Z >= 258) & (Z < 314) & (Y < 197) & (np.abs(dx) < 28), 0.8) & free)
    pharynx = free & (S > 5) & (S < 170) & (Y >= back) & (axis >= 297) & (axis < planes['cricoid'])
    paint('hypo', soften(pharynx, 0.8) & free)

    # ---- muscles of the back of the neck and the shoulder: each voxel goes to the nearer group, up to the fat planes
    lost = is_('deep', 'pec')
    label[lost] = 0
    rest = (lost | (label == 0) & (S > 10) & (S < 150)) & body & (depth > 3.5) & ~fixed
    rest = ndi.binary_opening(rest, iterations=1)
    smooth = np.clip(ndi.gaussian_filter(S, 0.8), -60, 120)
    middle = np.nonzero(is_('canal', 'cord'))
    canal_y = np.full(len(label), np.nan)
    for i in np.unique(middle[0]):
        canal_y[i] = middle[1][middle[0] == i].mean() + Y0
    canal_y = np.interp(np.arange(len(label)), np.nonzero(np.isfinite(canal_y))[0], canal_y[np.isfinite(canal_y)])[:, None, None]
    arches = is_('c1', 'c2', 'c3', 'c4', 'c5', 'c6', 'c7') & (Y > canal_y - 4) | is_('skull') & (Y > 262) & (lat < 60)
    spine = np.minimum(distance(auto['deep'], 45), np.maximum(distance(arches) - 34, 0) + 60 * (Z > 345))      # the model leaves out the upper neck
    shoulder = np.minimum(distance(is_('scap', 'clav')), distance(is_('rib2', 'rib3'), 40) + 8)
    prev = distance(is_('scm', 'strap', 'thy', 'smg', 'par', 'mass', 'eso', 'icon', 'prev', 'asc'), 12)
    deep = rest & (spine < 14) & (Y > canal_y - 14 + 0.25 * lat) & (Z > 172) & (depth > 7) & ((Z > 215) | (lat > 18) | (Y > 292)) & (spine < shoulder * 1.4) & (spine < prev * 2)
    pec = rest & ~deep & (shoulder < 45) & (shoulder < prev * 4) & (Z > 366 + 0.25 * np.abs(Y - 285))
    for q, k in ((deep, 'deep'), (pec, 'pec')):
        q = drop_specks(soften(q, 0.9) & (rest | (label == 0) & (S > 0)), 900)
        for s in SIDES:
            # right and left meet at the spinous processes and the ligament between them
            paint(f'{k}_{s}', q & side(s) & ~fixed)
    for k, reach in (('deep', 14), ('aef', 6), ('cord', 6)):
        seam(label, number[f'{k}_right'], number[f'{k}_left'], S, MID - X0, reach)

    # lungs: all the air next to the automatic outline
    wind = is_('naso', 'oro', 'supra', 'piri', 'glot', 'subg', 'trach', 'vallec')
    for s in SIDES:
        q = label == number[f'lung_{s}']
        grown = (A < -350) & (depth > 6) & ~wind & ~fixed & ((label == 0) | q) & (distance(q, 9) < 6)
        lab, _ = ndi.label(ndi.binary_opening(grown | q))
        q = ndi.binary_closing(lab == np.bincount(lab.ravel())[1:].argmax() + 1, iterations=2)
        paint(f'lung_{s}', q & ~fixed & ~wind)

    fat_spaces(label, number, S, A, body, depth, fixed, is_, paint, side, ball, (Z, Y, X), planes, course, auto)
    return label


def seam(label, r, l_, S, c, reach):
    """Move the border between a right and a left part from a straight line to the darkest line between them."""
    v = ndi.gaussian_filter(S, (3, 0.8, 0.8))
    path = np.full(label.shape[:2], np.nan)
    for i in range(label.shape[0]):
        rows = np.nonzero(((label[i, :, c - 3:c + 3] == r) | (label[i, :, c - 3:c + 3] == l_)).any(1))[0]
        if len(rows) < 6:
            continue
        a, b = rows[0], rows[-1]
        w = np.clip(v[i, a:b + 1, c - reach:c + reach + 1] + 100, 5, 400) / 60 + (np.arange(-reach, reach + 1) / (0.8 * reach)) ** 2
        route, _ = route_through_array(w, (0, reach), (b - a, reach), fully_connected=True)
        for y, x in route:
            path[i, a + y] = c - reach + x
    ok = np.isfinite(path).astype(np.float32)
    # smooth over slices and rows, counting only rows that have a border
    p = ndi.gaussian_filter(np.where(ok, path, 0), (3, 1.5)) / np.maximum(ndi.gaussian_filter(ok, (3, 1.5)), 1e-3)
    p = np.where(ok, p, c)
    col = np.arange(label.shape[2])[None, None]
    both = ((label == r) | (label == l_)) & (np.abs(col - c) < reach + 4)
    label[both & (col < p[:, :, None])] = r
    label[both & (col >= p[:, :, None])] = l_


def fat_spaces(label, number, S, A, body, depth, fixed, is_, paint, side, ball, grids, planes, course, auto):
    """Deep neck spaces and node levels."""
    Z, Y, X = grids
    Z0, Y0, X0 = int(Z.flat[0]), int(Y.flat[0]), int(X.flat[0])
    lat = np.abs(X - MID)
    thick = ndi.binary_opening((label == 0) & (S > 25), iterations=2)
    fat = body & (label == 0) & ~fixed & (A > -170) & (depth > 4) & ~(ndi.binary_dilation(thick, iterations=2) & (S > 0))
    clean = fat & (S < 5)
    spinal = is_('deep', 'prev', 'canal', 'cord', 'disc', 'c1', 'c2', 'c3', 'c4', 'c5', 'c6', 'c7', 't1', 't2', 't3', 't4')
    for i in range(len(fat)):
        if spinal[i].any():
            fat[i] &= ~convex_hull_image(spinal[i])

    # spaces: fat nearer to the pharynx is parapharyngeal, fat nearer to the masseter is buccal; both taper off at their ends
    phar = distance(is_('scon', 'mcon', 'tonsil', 'softp', 'naso', 'oro', 'tongue'), 40)
    for s in SIDES:
        jaw = distance(is_('mass', 'tem') & side(s), 40)
        c = 214 if s == 'right' else 280
        cone = ball((c, 212, 188), (23, 26, 50))
        paint(f'pps_{s}', drop_specks(soften(clean & side(s) & cone & (phar < jaw * 1.2) & (phar < 20), 0.7) & fat, 150))
        c = 194 if s == 'right' else 300
        paint(f'buc_{s}', drop_specks(soften(clean & side(s) & ball((c, 176, 172), (34, 32, 52)) & (jaw < 13) & ((depth > 7) | (Y < 168) & (lat < 68)), 0.7) & fat, 400))

    # node levels: cut at right angles to the internal jugular vein, and along lines between the muscles
    n = len(label)
    z = np.arange(n)
    line = {}
    for s in SIDES:
        line[s] = course(is_(f'ijv_{s}'), 12)
    region = np.zeros(label.shape, bool)
    beside = np.zeros(label.shape, bool)
    organs = ('scm', 'trap', 'lev', 'smg', 'ijv', 'cca', 'ica', 'eca', 'asc', 'msc', 'psc', 'prev', 'dig', 'par', 'mass', 'mpt', 'strap', 'thy', 'node', 'mylo')
    for s in SIDES:
        sd = np.broadcast_to(side(s), label.shape)
        ring = is_(*[f'{k}_{s}' for k in organs], 'mylo', 'mand') & sd
        for i in range(n):
            if ring[i].sum() > 40 and i + Z0 > 172:
                region[i] |= convex_hull_image(ring[i]) & sd[i]
    region = soften(region, 2.0) & fat & (depth > 5)
    lungs = distance(is_('lung', 'rib1'), 8)
    region &= lungs > 5
    del ring, lungs
    for s in SIDES:
        sign = -1 if s == 'right' else 1
        t = along(line[s], region & side(s)) + Z0 - Z
        row = np.interp(z, line[s][:, 0], line[s][:, 1])[:, None, None] + Y0
        t = Z + np.where(Y > row, 0.85, 0.45) * t                 # in front of the vein, nearer to the plane of the scan
        chain = distance(is_(f'ijv_{s}'), 60)
        away = sign * (X - MID)

        def rail(m, pick, fill=None):
            """One point per slice (row, columns from the midline), smoothed along the neck."""
            out = np.full((n, 2), np.nan)
            for i in range(n):
                yy, xx = np.nonzero(m[i])
                if len(yy) > 12:
                    a = sign * (xx + X0 - MID)
                    j = pick(yy, a)
                    out[i] = yy[j] + Y0, a[j]
            ok = np.isfinite(out[:, 0])
            for c in range(2):
                out[:, c] = np.interp(z, z[ok], out[ok, c])
            return ndi.gaussian_filter1d(out, 7, axis=0, mode='nearest')

        scm = rail(is_(f'scm_{s}'), lambda y, a: np.argmax(y + 0.3 * a))          # back edge of the sternocleidomastoid
        scalene = rail(is_(f'asc_{s}', f'msc_{s}', f'lev_{s}', f'prev_{s}'), lambda y, a: np.argmax(a - 0.8 * y))
        vein_back = rail(is_(f'ijv_{s}'), lambda y, a: np.argmax(y))
        artery = rail(is_(f'cca_{s}', f'ica_{s}'), lambda y, a: np.argmin(a))
        gland = rail(is_(f'smg_{s}'), lambda y, a: np.argmax(y + 0.2 * a))

        def behind(p, q):
            """True behind the line through two rails."""
            (y1, a1), (y2, a2) = p.T, q.T
            gap = np.where(np.abs(a1 - a2) < 6, 6 * np.where(a1 >= a2, 1, -1), a1 - a2)
            k = np.clip((y1 - y2) / gap, -1.6, 1.6)
            k = ndi.gaussian_filter1d(k, 6, mode='nearest')
            return Y > y1[:, None, None] + k[:, None, None] * (away - a1[:, None, None])

        post = behind(scm, scalene)
        slant = np.c_[vein_back[:, 0] + 9, vein_back[:, 1] + 20]
        deepback = behind(vein_back, slant)
        front = ~behind(gland, np.c_[gland[:, 0] + 8, gland[:, 1] + 14])
        lev = rail(is_(f'lev_{s}'), lambda y, a: np.argmin(np.hypot(y - y.mean(), a - a.mean())))
        post &= Y < (lev[:, 0] + 12)[:, None, None] + 0.35 * np.maximum(away - lev[:, 1][:, None, None], 0)
        post &= away > (vein_back[:, 1] + 10)[:, None, None] - 0.6 * (Y - vein_back[:, 0][:, None, None])
        r = region & side(s) & (away > artery[:, 1][:, None, None] - 2)
        hy, cr = planes['hyoid'], planes['cricoid']
        inc = {}
        q = r
        r = r & (chain < 34)
        inc[f'n2a_{s}'] = r & ~post & ~deepback & ~front & (t >= 182) & (t < hy)
        inc[f'n2b_{s}'] = r & ~post & deepback & (t >= 182) & (t < hy) & (away > 34)
        inc[f'n3_{s}'] = r & ~post & (t >= hy) & (t < cr)
        inc[f'n4_{s}'] = r & ~post & (t >= cr) & (t < 446)
        inc[f'n5a_{s}'] = q & post & (t >= 236) & (t < cr) & (away > 34)
        inc[f'n5b_{s}'] = q & post & (t >= cr) & (t < 428)
        # level I: fat near the submandibular gland; the part between the front digastric bellies is level IA
        near = distance(is_(f'smg_{s}'), 50)
        middle = lat * PIXEL + 4
        beside[side(s) & np.ones(label.shape, bool)] = (near < middle * 1.25)[side(s) & np.ones(label.shape, bool)]
        inc[f'n1b_{s}'] = region & side(s) & front & (near < 26) & (near < middle * 1.25) & (t < hy) & (Z > 214 + 0.25 * np.clip(Y - 150, 0, 60))
        for k, m in inc.items():
            m = m & (label == 0)
            m = drop_specks(soften(ndi.binary_closing(m, iterations=1), 2.0) & fat & (label == 0), 700)
            paint(k, m)
    chin = fat & ~beside & (Y < 192) & (depth > 6) & (distance(is_('mylo', 'hyoid', 'dig'), 16) < 12) & (Z > 214)
    chin &= Z + 0.35 * (Y - 172) < planes['hyoid'] - 2
    paint('n1a', drop_specks(soften(chin, 3.0) & fat & (label == 0), 500))

    # central compartment: fat inside the outline of strap muscles, thyroid, windpipe and gullet
    core = is_('strap', 'thyc', 'cric', 'isth', 'thy', 'trach', 'subg', 'eso', 'cca', 'icon')
    great = is_('bct', 'arch', 'bcv', 'cca', 'trach', 'eso', 'sca')
    central, chest = np.zeros(label.shape, bool), np.zeros(label.shape, bool)
    for i in range(planes['hyoid'] - Z0 - 4, n):
        q = core[i] & (np.abs(X[0, 0] - MID) < 46)[None]
        if q.sum() > 40:
            central[i] = convex_hull_image(q)
        q = great[i] & (np.abs(X[0, 0] - MID) < 62)[None]
        if i + Z0 > 425 and q.sum() > 40:
            chest[i] = convex_hull_image(q)
    windpipe = along(course(is_('subg', 'trach'), 12), (central | chest) & fat) + Z0
    # the notch of the sternum: the cut rises towards the back, at right angles to the windpipe
    a = soften(central, 1.5) & fat & (windpipe < planes['notch']) & (Z + 0.3 * (Y - 180) > planes['hyoid'] + 3)
    b = soften(chest, 2.0) & fat & (windpipe >= planes['notch'])
    paint('n6', drop_specks(soften(a, 1.1) & fat, 700))
    paint('n7', drop_specks(soften(b, 1.1) & fat, 700))

    # retropharyngeal space: the thin layer between the pharynx and the muscles in front of the spine
    f = np.maximum.accumulate(is_('scon', 'mcon', 'icon', 'eso'), 1)
    b = np.maximum.accumulate(is_('prev', 'disc', 'c1', 'c2', 'c3', 'c4', 'c5', 'c6', 'c7')[:, ::-1], 1)[:, ::-1]
    width = np.where(is_('scon', 'mcon', 'icon', 'eso').any(1), 1, 0)[:, None, :]
    taper = 27 * np.sqrt(np.clip(1 - ((Z - 295) / 125.0) ** 2, 0, 1))
    paint('rps', soften(f & b & (width > 0) & (label == 0) & (lat < taper) & (S < 110), 0.5) & ~fixed)
