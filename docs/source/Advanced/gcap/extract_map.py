"""Extract the station locations and full moment tensor for GMT."""
import numpy as np
from obspy import read_events, read_inventory


inv = read_inventory("raw/stations.xml")
with open("stations.dat", "w") as f:
    for sta in inv[0]:
        print(sta.longitude, sta.latitude, sta.code, file=f)

event = read_events("raw/event.xml")[0]
origin = event.preferred_origin()
mt = event.preferred_focal_mechanism().moment_tensor
t = mt.tensor

# GMT meca -Sm uses a shared exponent in dyne cm (1 N m = 10^7 dyne cm)
components = np.array([t.m_rr, t.m_tt, t.m_pp, t.m_rt, t.m_rp, t.m_tp])
exponent = int(np.floor(np.log10(mt.scalar_moment)))
with open("tensor.dat", "w") as f:
    print(origin.longitude, origin.latitude, origin.depth / 1000, *(components / 10**exponent), exponent + 7, file=f)
