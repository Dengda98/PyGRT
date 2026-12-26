import numpy as np
import pygrt

# BEGIN
# Recompute Green's functions to include the spatial derivatives of displacement needed below
pymod = pygrt.PyModel1D(stgrn="stgrn.nc", modelpath="milrow")

# Compute Green's functions
# Set calc_upar=True to compute spatial derivatives of displacement
pymod.static_greenfn(depsrc=2.0, deprcv=0.0, dists=np.arange(0.0, 10.0 + 1e-8, 0.15), calc_upar=True)

norths = [-3.0, 3.0, 0.15]
easts = [-2.5, 2.5, 0.15]

# Set calc_upar=True to synthesize spatial derivatives of displacement
# Set zne=True to return ZNE components
pymod.static_syn(
    norths=norths, easts=easts,
    scale=1e24, strike=33, dip=50, rake=120, output_path="stsyn_dc_zne.nc",
    zne=True, calc_upar=True
)

# Compute strain, dilatation, rotation, and stress and write them back to the same NetCDF file
pygrt.tensor.static_strain("stsyn_dc_zne.nc")
pygrt.tensor.static_dilatation("stsyn_dc_zne.nc")
pygrt.tensor.static_rotation("stsyn_dc_zne.nc")
pygrt.tensor.static_stress("stsyn_dc_zne.nc")
# END

# BEGIN SPROJ
# Specify the receiver fault geometry independently of the focal mechanism
pygrt.tensor.static_sproj("stsyn_dc_zne.nc", strike=90, dip=60, rake=0)
# END SPROJ

# BEGIN COULOMB
pygrt.tensor.static_coulomb("stsyn_dc_zne.nc", friction=0.4)
# END COULOMB
