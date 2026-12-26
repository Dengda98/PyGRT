import numpy as np
import pygrt

# Build a static Green's function library using the six-layer model from the USGS FSP file
pymod = pygrt.PyModel1D(modelpath="usgs.model", stgrn="stgrn.nc")
pymod.static_greenfn(
    depsrc=np.arange(1.0, 35.0 + 1e-8, 2.0),
    deprcv=0.0,
    dists=np.arange(0.0, 500.0 + 1e-8, 2.0),
    calc_upar=True
)
