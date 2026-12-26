import numpy as np
import pygrt
import matplotlib.pyplot as plt
import sys
from pathlib import Path
from obspy import read

modname = sys.argv[1]

deprcv = 0.0
depsrc = 5.0
dists = np.arange(0.1, 50, 1)

pymod = pygrt.PyModel1D(grn="GRN", stgrn="stgrn.nc", modelpath=modname)

# With nt=1, compute only the frequency sample whose real part is zero
# The C inverse transform applies df=1/(nt*dt). Multiply the first SAC sample by dt to recover the spectral amplitude
dt = 100.0
pymod.greenfn(depsrc=depsrc, deprcv=deprcv, dists=dists.tolist(), nt=1, dt=dt, zeta=1.0)
# Read dist from each directory suffix and load traces in the order of dists
dist2st = {
    float(p.name.rsplit("_", 1)[-1]): read(str(p / "*.sac"))
    for p in Path("GRN").iterdir() if p.is_dir()
}
stgrnLst = [dist2st[float(d)] for d in dists]

# Static solution
pymod.static_greenfn(depsrc=depsrc, deprcv=deprcv, dists=dists.tolist())
static_grn = pygrt.io.read_nc_variables("stgrn.nc")

# Plot the results
coef = 1e-20 * 1e25  # The seismic moment is 1e25

# Plot the zero-frequency results
fig, ax = plt.subplots(figsize=(6,6))
dynamic_Z = np.zeros_like(dists)
dynamic_R = np.zeros_like(dists)
for i, st in enumerate(stgrnLst):
    # SAC already uses positive Z upward, so no sign change is needed
    dynamic_Z[i] = st.select(channel='EXZ')[0].data[0] * dt * coef
    dynamic_R[i] = st.select(channel='EXR')[0].data[0] * dt * coef

ax.plot(dists, dynamic_Z, 'k', label='Dynamic Z')
ax.plot(dists, dynamic_R, 'k', label='Dynamic R')

ax.plot(dists, static_grn['EXZ'][0, 0, 0] * coef, 'ro', ms=4, label='Static Z')
ax.plot(dists, static_grn['EXR'][0, 0, 0] * coef, 'bo', ms=4, label='Static R')

ax.set_xlim(0, 50)
ax.set_xlabel('Distance (km)')
ax.set_ylim(ymin=0)
ax.set_ylabel('Displacement (cm)')

ax.legend(loc='upper right')
ax.grid()

fig.savefig(f'{modname}.svg', bbox_inches='tight')

# Remove intermediate files and keep only the figures
import shutil
for name in ["GRN", "stgrn.nc"]:
    p = Path(name)
    if p.is_dir():
        shutil.rmtree(p, ignore_errors=True)
    elif p.is_file():
        p.unlink(missing_ok=True)
