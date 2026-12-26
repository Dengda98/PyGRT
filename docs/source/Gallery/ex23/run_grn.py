import numpy as np
import pygrt

# Limit depths and epicentral distances to the ranges needed here
pymod = pygrt.PyModel1D(modelpath="usgs.model", grn="GRN")
pymod.greenfn(
    depsrc=np.arange(2.0, 35.0 + 1e-8, 3.0),
    deprcv=0.0,
    dists=np.arange(180.0, 300.0 + 1e-8, 10.0),
    nt=500, dt=1.0, upsampling_n=10,
    gf_source=["DC"], calc_upar=True
)
