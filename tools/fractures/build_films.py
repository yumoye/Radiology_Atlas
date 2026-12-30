"""Cut the films of the fracture cases out of FracAtlas and store them as WebP in data/fractures.

Usage: python3 tools/fractures/build_films.py FRACATLAS_DIR      (the unpacked FracAtlas.zip, https://doi.org/10.6084/m9.figshare.22363012, CC BY 4.0)
Needs: numpy pillow opencv-python
"""
import sys
from pathlib import Path

import cv2
import numpy as np
from PIL import Image

from films import CASES, NORMALS

OUT = Path(__file__).resolve().parents[2] / 'data/fractures'


def film(src, number, box, mirror=False, clear=(), gain=1):
    name = f'IMG{number:07d}.jpg'
    path = next(p for p in (src / 'images' / d / name for d in ('Fractured', 'Non_fractured')) if p.exists())
    im = np.asarray(Image.open(path).convert('L')).copy()
    if clear:
        mask = np.zeros_like(im)
        for x0, y0, x1, y1 in clear:
            mask[y0:y1, x0:x1] = 255
        im = cv2.inpaint(im, mask, 5, cv2.INPAINT_TELEA)
    x0, y0, x1, y1 = box
    im = im[y0:y1, x0:x1]
    if gain != 1:
        im = np.clip(im * gain, 0, 255).astype(np.uint8)
    return im[:, ::-1] if mirror else im


def main():
    src = Path(sys.argv[1])
    OUT.mkdir(parents=True, exist_ok=True)
    for key, (number, box, opt) in {**CASES, **NORMALS}.items():
        Image.fromarray(film(src, number, box, **opt)).save(OUT / f'{key}.webp', quality=94, method=6)


if __name__ == '__main__':
    main()
