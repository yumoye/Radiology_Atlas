"""Shared by the steps: the image and the points placed by hand. Run every step as: python stepN.py WORK_DIR"""
import sys
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi

from seeds import *

work = Path(sys.argv[1])
A = np.load(work / 'A.npy')
G = ndi.gaussian_filter(A, .7)


def interp(p):
    """One point for every slice of a line."""
    p = np.array(line(p))
    p = p[np.argsort(p[:, 0])]
    z = np.arange(int(p[0, 0]), int(p[-1, 0]) + 1)
    return np.stack([z, np.interp(z, p[:, 0], p[:, 1]), np.interp(z, p[:, 0], p[:, 2])], 1)
