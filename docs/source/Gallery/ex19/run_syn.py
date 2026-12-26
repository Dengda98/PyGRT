import numpy as np
import pygrt

pymod = pygrt.PyModel1D(stgrn="stgrn.nc")

# Latitude and longitude of the reference point
lat0 = -8.3101000
lon0 = 121.3517000

# Synthesize the displacements
synout = "stsyn_ff.nc"
pymod.static_syn(
    norths=(-200, 200, 10), easts=(-210, 210, 10),
    src_fault="coulomb-fault.inp", deprcv=0.0,
    output_path=synout, calc_upar=True, zne=True
)
pygrt.tensor.static_stress(synout)
pygrt.tensor.static_sproj(synout, strike=90, dip=32, rake=90)
pygrt.tensor.static_coulomb(synout, friction=0.4)
# Convert coordinates
pygrt.coord.xy2geo(ingrid=synout, lat0=lat0, lon0=lon0, outgrid=f"{synout}.geo")

# Use Okada's analytical solution for comparison
synout = "okada_ff.nc"
pygrt.analytic.okada(
    modelparams=(6, 3.464, 2.7),
    norths=(-200, 200, 10), easts=(-210, 210, 10),
    src_fault="coulomb-fault.inp", deprcv=0.0,
    output_path=synout, calc_upar=True, zne=True
)
pygrt.tensor.static_stress(synout)
pygrt.tensor.static_sproj(synout, strike=90, dip=32, rake=90)
pygrt.tensor.static_coulomb(synout, friction=0.4)
# Convert coordinates
pygrt.coord.xy2geo(ingrid=synout, lat0=lat0, lon0=lon0, outgrid=f"{synout}.geo")
