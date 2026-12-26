# run.sh creates the finite-fault input file
import numpy as np
import pygrt

# BEGIN GRN
pymod = pygrt.PyModel1D(grn="GRN", modelpath="mod3")
pymod.greenfn(
    depsrc=np.arange(2, 6+1e-8, 1), deprcv=0.0, dists=np.arange(2, 36+1e-8, 2),
    nt=512, dt=0.1, calc_upar=True
)
# END GRN

# BEGIN SRC SYN
# Keep one source per subfault row and use the time function at the end of each row
pymod.syn(src_fault="fault_rupture.inp", src_fault_size=(0, 0), dist=20.0, azimuth=30.0, deprcv=0.0,
          output_path="syn_ff", calc_upar=True, integrate_order=1)
pygrt.tensor.stress("syn_ff")
pygrt.tensor.sproj("syn_ff", strike=90, dip=60, rake=0)
pygrt.tensor.coulomb("syn_ff", friction=0.4)
# END SRC SYN
