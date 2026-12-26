import numpy as np
import pygrt
import matplotlib.pyplot as plt
import sys
from pathlib import Path
from obspy import read

modname = sys.argv[1]

deprcv = 0.0
depsrc = 5.0
dists = np.arange(0.1, 50, 0.5)

pymod = pygrt.PyModel1D(grn="GRN", stgrn="stgrn.nc", modelpath=modname)

# With nt=1, compute only the frequency sample whose real part is zero
# The C inverse transform applies df=1/(nt*dt). Multiply the first SAC sample by dt to recover the spectral amplitude
dt = 500.0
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

# Plot the zero-frequency results
fig, axs = plt.subplots(2, 3, figsize=(12, 8), gridspec_kw=dict(hspace=0.3, wspace=0.3)) # 
axs = axs.ravel()

srctypes = ['EX', 'VF', 'HF', 'DD', 'DS', 'SS']
for isrc, (src, src2) in enumerate(zip(srctypes,
                    ['Explosion', 'Vertical Force', 'Horizontal Force', '45°-Dip Slip', '90°-Dip Slip', 'Strike Slip'])):
    ax = axs[isrc]

    if src in ['VF', 'HF']:
        coef = 1e-15 * 1e20  # 1e20 dyne
    else:
        coef = 1e-20 * 1e25  # 1e25 dyne·cm

    dynamic_Z = np.zeros_like(dists)
    dynamic_R = np.zeros_like(dists)
    dynamic_T = np.zeros_like(dists)
    for i, st in enumerate(stgrnLst):
        # SAC already uses positive Z upward, so no sign change is needed
        dynamic_Z[i] = st.select(channel=f'{src}Z')[0].data[0] * dt * coef
        dynamic_R[i] = st.select(channel=f'{src}R')[0].data[0] * dt * coef
        if src not in ['EX', 'VF', 'DD']:
            dynamic_T[i] = st.select(channel=f'{src}T')[0].data[0] * dt * coef

    ms = 2
    lw = 0.8
    ax.plot(dists, dynamic_Z, 'k', lw=lw, label='Dynamic Z')
    ax.plot(dists, static_grn[f'{src}Z'][0, 0, 0] * coef, 'ro', ms=ms, label='Static Z')
    ax.plot(dists, dynamic_R, 'k', lw=lw, label='Dynamic R')
    ax.plot(dists, static_grn[f'{src}R'][0, 0, 0] * coef, 'bo', ms=ms, label='Static R')
    if src not in ['EX', 'VF', 'DD']:
        ax.plot(dists, dynamic_T, 'k', lw=lw, label='Dynamic T')
        ax.plot(dists, static_grn[f'{src}T'][0, 0, 0] * coef, 'go', ms=ms, label='Static T')

    ax.set_xlim(0, 50)
    ax.set_xlabel('Distance (km)')
    ax.set_ylabel('Displacement (cm)')
    ax.set_title(src2)
    ax.grid()

ax = axs[2]
ax.legend(loc='lower center', bbox_to_anchor=(0.5, 0.92), 
          ncols=3, fontsize='large', columnspacing=4.0,
          bbox_transform=fig.transFigure)


fig.savefig(f'{modname}_all.svg', bbox_inches='tight')

# Remove intermediate files and keep only the figures
import shutil
for name in ["GRN", "stgrn.nc"]:
    p = Path(name)
    if p.is_dir():
        shutil.rmtree(p, ignore_errors=True)
    elif p.is_file():
        p.unlink(missing_ok=True)
