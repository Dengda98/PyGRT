import pygrt
import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path
from obspy import read

plt.rcParams.update({
    "font.sans-serif": "Times New Roman",
    "mathtext.fontset": "cm"
})

# Define the half-space model
Vp = 8     # km/s
Vs = 4.62  # km/s
Rho = 3.3  # g/cm^3

# Poisson's ratio
nu = 0.5 * (1 - 2*(Vs/Vp)**2) / (1 - (Vs/Vp)**2)

# Model array for the half-space
modarr = np.array([
    [0.,  Vp, Vs, Rho],
])

# Shear modulus
mu = Vs**2 * Rho

depsrc = 0.0  # Source depth (km)
deprcv = 0.0  # Station depth (km)

rs = np.array([10]) # Epicentral distances (km)

nt = 1000     # Number of samples (need not be a power of two)
dt = 0.005    # Sampling interval (s)

idx = 0      # Epicentral distance index
r = rs[idx]

# Convert physical time in the frequency-domain solution to dimensionless time
tbar = np.arange(0, nt)*dt * Vs/r

modfile = "_halfspace_mod"
np.savetxt(modfile, modarr)
pymod = pygrt.PyModel1D(grn="GRN", modelpath=modfile)
# Compute Green's functions at a single distance so the files can be read with a wildcard
pymod.greenfn(depsrc=depsrc, deprcv=deprcv, dists=rs, nt=nt, dt=dt)
st = read("GRN/*/*.sac")

# Convolve with a step function
st.integrate()


# Time-domain solution
u = pygrt.analytic.lamb1(nu=nu, tbar=tbar, azimuth=0).reshape(-1, 9)
u = u[:, [0,2,4,6,8]]
u.shape

# Frequency-domain solution
v = np.zeros_like(u)
coef = np.pi * np.pi * mu * r 
v[:,0] = st.select(channel='HFR')[0].data * coef
v[:,1] = st.select(channel='VFR')[0].data * coef
v[:,2] = st.select(channel='HFT')[0].data * coef
v[:,3] = st.select(channel='HFZ')[0].data * coef * (-1)
v[:,4] = st.select(channel='VFZ')[0].data * coef * (-1)

fig, axs = plt.subplots(5, 2, figsize=(10, 10), sharex=True)
labels = [r"$\bar{{G}}^H_{11}$", r"$\bar{{G}}^H_{13}$", r"$\bar{{G}}^H_{22}$", r"$\bar{{G}}^H_{31}$", r"$\bar{{G}}^H_{33}$"]
for i in range(5):
    ax = axs[i, 0]
    ax.plot(tbar, u[:,i], c='0.5', lw=1.5)
    ax.set_ylim(-2, 2)
    ax.set_xlim(0, 2)
    ax.grid(lw=0.4)
    ax.text(0.05, 0.92, labels[i], transform=ax.transAxes, ha='left', va='top', fontsize=12)

    ax = axs[i, 1]
    ax.plot(tbar, u[:,i], c='0.5', lw=1.5)
    ax.plot(tbar, v[:,i], c='b', lw=0.7)
    ax.set_ylim(-2, 2)
    ax.set_xlim(0, 2)
    ax.grid(lw=0.4)
    ax.text(0.05, 0.92, labels[i], transform=ax.transAxes, ha='left', va='top', fontsize=12)

axs[0,0].set_title("From Time-Domain")
axs[0,1].set_title("From Frequency-Domain")

fig.savefig("lamb1_compare_freq_time.svg", bbox_inches='tight')

# Remove intermediate files and keep only the figures
import shutil
for name in ["GRN", "_halfspace_mod"]:
    p = Path(name)
    if p.is_dir():
        shutil.rmtree(p, ignore_errors=True)
    elif p.is_file():
        p.unlink(missing_ok=True)
