# BEGIN GRN
import numpy as np
import pygrt
from obspy import read

pymod = pygrt.PyModel1D(grn="GRN", modelpath="milrow")

# Set calc_upar=True to compute spatial derivatives
pymod.greenfn(depsrc=2.0, deprcv=0.0, dists=[30], nt=1500, dt=0.02, calc_upar=True)
stgrn = read("GRN/*/*.sac")
print(stgrn.__str__(extended=True))
# 45 Trace(s) in Stream:
# .SYN..EXZ  | 1970-01-01T00:00:00.000000Z - 1970-01-01T00:00:29.980000Z | 50.0 Hz, 1500 samples
# ...
# .SYN..zEXZ | ...
# .SYN..rEXZ | ...
# END GRN

# BEGIN SYN DC
# Set calc_upar=True for spatial derivatives and integrate_order=1 for the step response
# Use time_function to convolve with an asymmetric cosine pulse (0.5 s rise, 1.5 s fall)
# ?.sac matches displacements and [zrt]?.sac matches spatial derivatives
pymod.syn(dist=30.0, azimuth=30.0, scale=1e24, output_path="syn_dc",
          strike=33, dip=50, rake=120, calc_upar=True, integrate_order=1, time_function="c/0.5/1.5")
stsyn = read("syn_dc/?.sac") + read("syn_dc/[zrt]?.sac")
print(stsyn)
# 12 Trace(s) in Stream:
# .SYN..Z  | ...
# .SYN..zZ | ...
# .SYN..rZ | ...
# .SYN..tZ | ...
# END SYN DC

# BEGIN ZNE
# Set zne=True for ZNE components and integrate_order=1 for the step response
# ?.sac matches displacements and [zne]?.sac matches spatial derivatives
pymod.syn(dist=30.0, azimuth=30.0, scale=1e24, output_path="syn_dc_zne",
          strike=33, dip=50, rake=120, calc_upar=True, zne=True, integrate_order=1, time_function="c/0.5/1.5")
stsyn = read("syn_dc_zne/?.sac") + read("syn_dc_zne/[zne]?.sac")
print(stsyn)
# 12 Trace(s) in Stream:
# .SYN..Z  | ...
# .SYN..zZ | ...
# .SYN..nZ | ...
# .SYN..eZ | ...
# END ZNE

# BEGIN STRAIN
pygrt.tensor.strain("syn_dc_zne")
st_strain = read("syn_dc_zne/strain_*.sac")
print(st_strain)
# 6 Trace(s) in Stream:
# .SYN..ZZ | ...
# .SYN..ZN | ...
# .SYN..ZE | ...
# .SYN..NN | ...
# .SYN..NE | ...
# .SYN..EE | ...
# END STRAIN

# BEGIN DILATATION
pygrt.tensor.dilatation("syn_dc_zne")
st_dilatation = read("syn_dc_zne/dilatation.sac")
# END DILATATION

# BEGIN ROTATION
pygrt.tensor.rotation("syn_dc_zne")
st_rotation = read("syn_dc_zne/rotation_*.sac")
print(st_rotation)
# 3 Trace(s) in Stream:
# .SYN..ZN | ...
# .SYN..ZE | ...
# .SYN..NE | ...
# END ROTATION

# BEGIN STRESS
pygrt.tensor.stress("syn_dc_zne")
st_stress = read("syn_dc_zne/stress_*.sac")
print(st_stress)
# 6 Trace(s) in Stream:
# .SYN..ZZ | ...
# .SYN..ZN | ...
# .SYN..ZE | ...
# .SYN..NN | ...
# .SYN..NE | ...
# .SYN..EE | ...
# END STRESS

# BEGIN SPROJ
# Specify the receiver fault geometry independently of the focal mechanism
pygrt.tensor.sproj("syn_dc_zne", strike=90, dip=60, rake=0)
# END SPROJ

# BEGIN COULOMB
pygrt.tensor.coulomb("syn_dc_zne", friction=0.4)
# END COULOMB
