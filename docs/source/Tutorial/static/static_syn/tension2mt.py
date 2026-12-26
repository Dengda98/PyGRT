"""
    Zhu Dengda
    
    Express a tensile source as a moment tensor.
"""
from math import *
import numpy as np
from scipy.io import netcdf_file
import sys

strike = radians(float(sys.argv[1]))
dip = radians(float(sys.argv[2]))
ncfile = sys.argv[3]

nvec = np.array([
    - sin(dip) * sin(strike),
      sin(dip) * cos(strike),
      cos(dip),
])

vvec = nvec.copy()

# For a single source depth, use src_va and src_vb from the source layer directly
with netcdf_file(ncfile, mmap=False) as f:
    src_va = float(f.variables["src_va"][0])
    src_vb = float(f.variables["src_vb"][0])

M = ((src_va/src_vb)**2 - 2) * np.eye(3) * np.sum(nvec * vvec) + (np.einsum('i,j', nvec, vvec) + np.einsum('i,j', vvec, nvec))

# Output order: mrr   mtt   mff   mrt   mrf   mtf
Mrtf = [
    M[2,2], M[0,0], M[1,1], M[0,2], -M[1,2], -M[0,1]
]
print(*Mrtf, sep=' ', end='')
