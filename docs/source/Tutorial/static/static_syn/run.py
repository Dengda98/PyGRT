# BEGIN GRN
import numpy as np
import pygrt

pymod = pygrt.PyModel1D(stgrn="stgrn.nc", modelpath="milrow")

pymod.static_greenfn(depsrc=2.0, deprcv=0.0, dists=np.arange(0.0, 10.0 + 1e-8, 0.1))
# END GRN

# BEGIN REUSE STGRN
# To synthesize from existing static Green's functions, pass only stgrn to the constructor and omit modelpath
pymod = pygrt.PyModel1D(stgrn="stgrn.nc")
# END REUSE STGRN

# BEGIN SYN GRID
norths = [-3.0, 3.0, 0.15]
easts = [-2.5, 2.5, 0.15]

# Explosion source
pymod.static_syn(
    norths=norths, easts=easts,
    scale=1e24, output_path="stsyn_ex.nc", zne=True
)

# Single-force source
pymod.static_syn(
    norths=norths, easts=easts,
    scale=1e16, force=(1, -0.5, 2), output_path="stsyn_sf.nc", zne=True
)

# Shear source
pymod.static_syn(
    norths=norths, easts=easts,
    scale=1e24, strike=33, dip=50, rake=120, output_path="stsyn_dc.nc", zne=True
)

# Shear source
pymod.static_syn(
    norths=norths, easts=easts,
    scale=1e24, strike=33, dip=90, rake=0, output_path="stsyn_dc2.nc", zne=True
)

# Tensile source
pymod.static_syn(
    norths=norths, easts=easts,
    scale=1e24, strike=33, dip=50, output_path="stsyn_ts.nc", zne=True
)

# Tensile source
pymod.static_syn(
    norths=norths, easts=easts,
    scale=1e24, strike=33, dip=90, output_path="stsyn_ts2.nc", zne=True
)

# Moment tensor source
pymod.static_syn(
    norths=norths, easts=easts,
    scale=1e24, moment_tensor=(0.1, -0.2, 1.0, 0.3, -0.5, -2.0), output_path="stsyn_mt.nc", zne=True,
)

# Moment tensor source
pymod.static_syn(
    norths=norths, easts=easts,
    scale=1e24, moment_tensor=(0, -0.2, 0, 0, 0, 0), output_path="stsyn_mt2.nc", zne=True,
)
# END SYN GRID

# BEGIN SYN POINTS
# Set rcv_points to the file containing arbitrary receiver coordinates
pymod.static_syn(
    rcv_points="rcv_pts.txt",
    scale=1e24, strike=33, dip=90, rake=0, output_path="stsyn_points.nc", zne=True,
)
# END SYN POINTS
