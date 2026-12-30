import sys; sys.path.insert(0,'s'); from res import *
for n in sys.argv[1:]: res(f'fast/s/mri/{n}.mgz','f_'+n,I.Transform())
