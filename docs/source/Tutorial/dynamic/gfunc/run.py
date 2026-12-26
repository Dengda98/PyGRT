# -----------------------------------------------------------------------------------
# START BUILD MODEL
import pygrt

# Pass the model file path directly
pymod = pygrt.PyModel1D(modelpath="milrow")

# END BUILD MODEL
# -----------------------------------------------------------------------------------


# -----------------------------------------------------------------------------------
# BEGIN GRN
from obspy import read

pymod = pygrt.PyModel1D(grn="GRN", modelpath="milrow")

# Results are written to GRN/milrow_{depsrc}_{deprcv}_{dist}/
pymod.greenfn(depsrc=2.0, deprcv=0.0, dists=[5, 8, 10], nt=500, dt=0.02)
# END GRN
# -----------------------------------------------------------------------------------

# ----------------------------------------------------------------------
# BEGIN READ GRN
# Read a specific subdirectory for multiple distances or use GRN/*/*.sac for one distance
stgrn = read("GRN/milrow_2_0_5/*.sac")

print(stgrn)
# 15 Trace(s) in Stream:
# .SYN..EXZ | 1970-01-01T00:00:00.000000Z - 1970-01-01T00:00:09.980000Z | 50.0 Hz, 500 samples
# .SYN..VFZ | 1970-01-01T00:00:00.000000Z - 1970-01-01T00:00:09.980000Z | 50.0 Hz, 500 samples
# ...
# END READ GRN
# ----------------------------------------------------------------------
