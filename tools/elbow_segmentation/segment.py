"""Label the structures of the elbow MRI prepared by prepare_elbow.py.

Usage: python segment.py WORK_DIR
Needs: numpy scipy pillow scikit-image SimpleITK

outlines.txt holds outlines drawn by hand on 16 key slices of this one scan. Between key slices they are carried along by deformable
registration of neighboring slices. edits.txt holds corrections for single slices. On each slice a watershed then moves every border to the
nearest edge of the image, borders between muscles follow the visible fascia or fat, bright pixels inside muscle outlines become fat, and dark cortex beside a bone joins the bone.
Tissue whose identity or border is not visible stays without a label. Writes labels.npy, with numbers from elbow_text.NUMBER.

Format of the text files: "@z" starts a slice; "key x,y x,y ..." is a polygon, "key c x,y r" a circle, "key s2 x,y x,y ..." a line of width 2,
"drop key key" removes structures. Later lines lie on top. "none" removes a label.
In edits.txt a "=" before the key draws the line after everything else, exactly as given.
"""
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import SimpleITK as sitk
from PIL import Image, ImageDraw
from scipy import ndimage as ndi
from scipy import sparse
from scipy.signal import fftconvolve
from scipy.sparse.linalg import splu
from skimage.segmentation import watershed

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from elbow_text import KEYS, NUMBER  # noqa: E402

ID = {**NUMBER, 'none': 255, 'rcl': NUMBER['lcl']}
FAT, SKIN = ID['fat'], ID['skin']
BRIGHT = [ID[k] for k in 'fat fpa fpp hum ulna rad ceph bas mcv svein radv rada div bv'.split()]      # may hold bright pixels
THIN = {ID[k] for k in 'lac lcl annl radn rads pin med uln ulnv cft cet ucl cart'.split()}
BONE = [ID[k] for k in ('hum', 'ulna', 'rad')]
MUSCLE = [ID[k] for k in 'sup fdp anc brach tri ecr fcu'.split()]
ALL_MUSCLES = [ID[k] for k in 'brach br ecr ed ecu sup anc tri bic pt fcr fds fcu fdp'.split()]
NO_FAT = [ID[k] for k in 'lac radn rads pin med uln bict brat cet cft'.split()]          # thin dark structures in fat
NOT_USED = {('rcl', 16), ('fdp', 14), ('cart', 17)}          # outlines given up after review


def parse(name):
    slices, z = {}, None
    for line in open(HERE / name):
        line = line.split('#')[0].split()
        if not line:
            continue
        if line[0][0] == '@':
            z = int(line[0][1:])
            slices[z] = []
        else:
            k = 'fds' if line[0] == 'fcr' and z < 20 else line[0]              # no border between the two muscles near the joint
            if k != 'pta' and (k, z) not in NOT_USED:                          # pta: deep muscle of uncertain identity
                slices[z].append((k, line[1:]))
    return slices


def draw(items, label, up=4, gone=255):
    label = label.copy()
    h, w = label.shape
    for k, a in items:
        if k == 'drop':
            label[np.isin(label, [ID[q] for q in a])] = gone
            continue
        page = Image.new('L', (w * up, h * up))
        pen = ImageDraw.Draw(page)

        def points(words):
            return [tuple((float(v) + 0.5) * up for v in p.split(',')) for p in words]
        if a[0] == 'c':
            (x, y), r = points([a[1]])[0], float(a[2]) * up
            pen.ellipse((x - r, y - r, x + r, y + r), fill=255)
        elif a[0][0] == 's':
            pen.line(points(a[1:]), fill=255, width=int(float(a[0][1:]) * up), joint='curve')
        else:
            pen.polygon(points(a), fill=255)
        label[np.asarray(page.resize((w, h), Image.BOX)) > 127] = ID[k]
    return label


def flow(fixed, moving):
    """Displacement (rows, cols, xy) that maps pixels of fixed to moving."""
    f, m = [sitk.GetImageFromArray(np.clip(ndi.gaussian_filter(i, 1) / 1000, 0, 1.1).astype(np.float32)) for i in (fixed, moving)]
    demons = sitk.FastSymmetricForcesDemonsRegistrationFilter()
    demons.SetStandardDeviations(3.0)
    demons.SetNumberOfIterations(60)
    field = None
    for s in (4, 2, 1):
        pair = [sitk.Shrink(sitk.DiscreteGaussian(i, (s / 2) ** 2) if s > 1 else i, [s, s]) for i in (f, m)]
        if field is None:
            field = demons.Execute(*pair)
        else:
            field = demons.Execute(*pair, sitk.Resample(field, pair[0], sitk.Transform(), sitk.sitkLinear, 0.0, sitk.sitkVectorFloat64))
    return sitk.GetArrayFromImage(field)


def warp(a, field, t=1.0, order=0):
    y, x = np.mgrid[:a.shape[0], :a.shape[1]]
    return ndi.map_coordinates(a, [y + t * field[..., 1], x + t * field[..., 0]], order=order, mode='nearest')


def soft(label, sigma=0.7):
    return {i: ndi.gaussian_filter((label == i).astype(np.float32), sigma) for i in np.unique(label)}


def fit(image, body, label):
    """Move the borders of one slice to the edges of the image."""
    edge = ndi.gaussian_gradient_magnitude(image, 0.8)
    seed = np.zeros(label.shape, np.int32)
    for i in np.unique(label):
        part, n = ndi.label(label == i)
        if not n:
            continue
        depth = ndi.distance_transform_edt(np.pad(label == i, 1))[1:-1, 1:-1]
        limit = np.r_[0, np.minimum(1.4 if i in THIN else 3.0, 0.55 * ndi.maximum(depth, part, np.arange(1, n + 1)))]
        seed[(part > 0) & (depth >= limit[part])] = i
    out = watershed(edge, seed, mask=body).astype(np.uint8)
    out[out == 255] = 0

    out = between_muscles(image, out)
    s = ndi.gaussian_filter(image, 0.5)
    out[np.isin(out, NO_FAT) & (s > 520)] = FAT
    part, n = ndi.label((s > 520) & (out > 0) & ~np.isin(out, BRIGHT))                    # fat inside muscle outlines
    if n:
        near = ndi.binary_dilation(np.isin(out, [FAT, ID['fpa'], ID['fpp']]))
        size, touch = np.bincount(part.ravel()), np.zeros(n + 1, bool)
        touch[np.unique(part[near])] = True
        out[(part > 0) & ((touch[part] & (size[part] >= 4)) | (size[part] >= 25))] = FAT

    depth = ndi.distance_transform_edt(np.pad(body, 1))[1:-1, 1:-1]                       # skin: the gray rim outside the fat
    part, n = ndi.label(((out == FAT) & (s < 620) & (depth < 13)) | ((depth <= 2) & body))
    k = np.unique(part[(depth <= 1.5) & body])
    rim = ndi.binary_opening(np.isin(part, k[k > 0]), np.ones((2, 2))) | ((depth <= 2) & body)
    out[rim & (out == FAT)] = SKIN

    bone = np.isin(out, BONE)                                                             # dark cortex outside the bone outline
    grow = ndi.binary_dilation(bone, iterations=6, mask=bone | ((out == FAT) & (s < 330)) | (np.isin(out, MUSCLE) & (s < 190))) & ~bone
    at = ndi.distance_transform_edt(~bone, return_distances=False, return_indices=True)
    out[grow] = out[tuple(at)][grow]
    out[~body] = 0

    vote = soft(out)
    names = list(vote)
    out = np.array(names, np.uint8)[np.argmax(np.stack([vote[i] * (1.25 if i in THIN else 1) for i in names]), 0)]
    out[~body] = 0
    for i in np.unique(out):
        if i > FAT:
            part, n = ndi.label(out == i)
            size = np.bincount(part.ravel())
            size[0] = 0
            out[(part > 0) & (size[part] < max(10, (0.1 if i == ID['bas'] else 0.02) * size.max()))] = FAT
    out[(out == FAT) & (s < 560)] = 0                                                     # fascia, small vessels: no label
    return out


def seams(image):
    """Thin dark (fascia) or bright (fat) lines in muscle, in units of the noise of muscle: the best answer of 16 long narrow filters."""
    flat = ndi.gaussian_filter(np.clip(image, 100, 700), 0.4)
    y, x = np.mgrid[-10:11, -10:11]
    out = np.zeros(image.shape, np.float32)
    for angle in np.arange(16) * np.pi / 16:
        along, across = x * np.cos(angle) + y * np.sin(angle), y * np.cos(angle) - x * np.sin(angle)
        kernel = (1 - across ** 2 / 1.44) * np.exp(-across ** 2 / 2.88 - along ** 2 / 24.5)
        kernel -= kernel.mean()
        out = np.maximum(out, np.abs(fftconvolve(np.pad(flat, 10, mode='edge'), kernel, mode='same')[10:-10, 10:-10]))
    inner = ndi.binary_erosion(np.abs(ndi.gaussian_filter(image, 2) - np.median(image[(image > 200) & (image < 600)])) < 60, iterations=2)
    return (out / np.quantile(out[inner], 0.3)).astype(np.float32)


def between_muscles(image, label, reach=8):
    """Draw the borders between muscles again: a random walk from the inside of each muscle that hardly crosses fascia or fat.
    Where nothing is visible the border is short and smooth."""
    group = [i for i in np.unique(label) if i in ALL_MUSCLES]
    area = np.isin(label, group)
    band = np.zeros_like(area)
    for i in group:
        away = ndi.distance_transform_edt(~(area & (label != i)))
        mine = label == i
        band |= mine & (away < min(reach, 0.6 * away[mine].max()))
    if not band.any():
        return label
    line = seams(image)
    index = np.full(label.shape, -1)
    index[area] = np.arange(area.sum())
    rows, cols, weights = [], [], []
    for a, b in ((np.s_[1:, :], np.s_[:-1, :]), (np.s_[:, 1:], np.s_[:, :-1])):
        both = area[a] & area[b]
        rows.append(index[a][both])
        cols.append(index[b][both])
        weights.append(1 / (1 + (np.maximum(np.maximum(line[a], line[b])[both] - 1.2, 0)) ** 2) + 1e-4)
    r, c, w = map(np.concatenate, (rows, cols, weights))
    w = w.astype(np.float64)
    n = area.sum()
    graph = sparse.coo_matrix((np.r_[w, w], (np.r_[r, c], np.r_[c, r])), (n, n)).tocsr()
    lap = sparse.diags(np.asarray(graph.sum(1)).ravel() + 1e-9) - graph
    free, known = band[area], label[area]
    solve = splu(lap[free][:, free].tocsc())
    vote = np.stack([solve.solve(graph[free][:, ~free] @ (known[~free] == i).astype(float)) for i in group])
    out = label.copy()
    out[band] = np.array(group, np.uint8)[vote.argmax(0)]
    return out


def arm(mask, image):
    """The arm without noise beside it."""
    part, n = ndi.label(ndi.binary_opening(mask & (ndi.gaussian_filter(image, 1.5) > 110), np.ones((9, 9))))
    mask = part == 1 + np.bincount(part.ravel())[1:].argmax()
    return ndi.binary_fill_holes(ndi.binary_dilation(mask, np.ones((3, 3))))


def one(z):
    """Labels of slice z. Edits that start with "=" are drawn last, exactly as given: thin or faint structures that would not survive the fit."""
    edit = parse('edits.txt').get(z, [])
    out = draw([(k[1:], a) for k, a in edit if k[0] == '='], fitted(z, [e for e in edit if e[0][0] != '=']), gone=0)
    out[(out == 255) | ~body[z]] = 0
    out[(out == 0) & body[z] & (ndi.gaussian_filter(image[z], 0.5) > 660)] = FAT
    return out


def fitted(z, edit):
    key = parse('outlines.txt')
    blank = np.ones(image.shape[1:], np.uint8)
    if z in key:
        return fit(image[z], body[z], draw(key[z] + edit, blank))
    a, b = max(k for k in key if k < z), min(k for k in key if k > z)
    side = []
    for start, step in ((a, 1), (b, -1)):
        label = fit(image[start], body[start], draw(key[start], blank))
        label[label == 0] = FAT
        for k in range(start + step, z + step, step):
            label = warp(label, flow(image[k], image[k - step]))
        side.append(soft(label))
    t = (z - a) / (b - a)
    names, zero = sorted(set(side[0]) | set(side[1])), np.zeros(image.shape[1:], np.float32)
    vote = np.stack([(1 - t) * side[0].get(k, zero) + t * side[1].get(k, zero) + (0.02 if k != FAT else 0) for k in names])
    label = np.array(names, np.uint8)[vote.argmax(0)]
    if z < 20:
        label[label == ID['fcr']] = ID['fds']
    return fit(image[z], body[z], draw(edit, label))


if __name__ == '__main__':
    work = Path(sys.argv[1])
    image = np.load(work / 'A.npy')
    body = np.stack([arm(m, i) for m, i in zip(np.load(work / 'body.npy'), image)])
    with ProcessPoolExecutor(4) as pool:                      # fork: the workers share image and body
        label = np.stack(list(pool.map(one, range(len(image)))))
    np.save(work / 'labels.npy', label)
    print({KEYS[i - 1]: int((label == i).any((1, 2)).sum()) for i in np.unique(label) if i})
