"""Liver case: the back touches the table, so cut the thin table away before packing. usage: IN.npz OUT.npz"""
import sys
import numpy as np
from scipy import ndimage as N
q = np.load(sys.argv[1])
v = q['v'].copy()
for s in v:
    f = N.binary_fill_holes(s > -350)
    o = N.binary_opening(f, np.ones((19, 19)))
    l, n = N.label(o)
    if not n:
        continue
    t = np.bincount(l.ravel()); t[0] = 0
    keep = N.binary_dilation(l == t.argmax(), iterations=4)
    keep[:120] = True
    s[~keep] = -1024
np.savez(sys.argv[2], v=v, sp=q['sp'])
