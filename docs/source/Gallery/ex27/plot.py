import matplotlib.pyplot as plt
import numpy as np

from pygrt.io import read_dispersion, read_eigenfunction


plt.rcParams.update({"font.family": "STIXGeneral", "font.size": 11, "mathtext.fontset": "stix", "axes.linewidth": 0.7})
waves = (("R", "Rayleigh"), ("L", "Love"))

# Phase velocity dispersion
fig, axes = plt.subplots(1, 2, figsize=(7.4, 3.2), sharey=True, layout="constrained")
for ax, (wave, title) in zip(axes, waves):
    dispersion = read_dispersion(f"phase_{wave}.nc")
    for mode, phase in dispersion["c"].items():
        ax.plot(dispersion["freq"][mode], phase, color="black", linewidth=0.55)
    ax.set(title=title, xlabel="Frequency (Hz)", xlim=(0, 5.2), ylim=(1.18, 4.6))
axes[0].set_ylabel("Phase velocity (km/s)")
fig.savefig("dispersion.svg")
plt.close(fig)

# Displacement eigenfunctions
model = np.loadtxt("ocean")
interfaces = np.cumsum(model[:-1, 0])
fig, axes = plt.subplots(1, 2, figsize=(9, 3.6), width_ratios=(2, 1), sharey=True, layout="constrained")
for ax, (wave, title) in zip(axes, waves):
    result = read_eigenfunction(f"eigenfn_{wave}.nc")
    modes = sorted(result["eigfn"])
    depth = result["z"]
    layers = interfaces[interfaces < depth[-1]]

    # Plot real displacements with their original amplitudes, adjusting only the spacing between modal baselines
    ncols = 4 if wave == "R" else 2
    displacement = np.stack([result["eigfn"][mode][0, :, :ncols:2] for mode in modes])
    span = 0.93
    gaps = displacement[:-1].max(axis=(1, 2)) - displacement[1:].min(axis=(1, 2)) + 0.16*span
    centers = np.r_[0, np.cumsum(np.maximum(span, gaps))]

    for z in layers:
        ax.axhline(z, color="0.7", linewidth=0.55, zorder=0)
    for center, trace in zip(centers, displacement):
        ax.axvline(center, color="0.82", linewidth=0.5, zorder=0)
        if wave == "R":
            ax.plot(center + trace[:, 1], depth, color="black", linewidth=0.65)
        ax.plot(center + trace[:, 0], depth, color="black", linewidth=0.65, linestyle="--" if wave == "R" else "-")
    ax.set(title=title, xlabel="Mode index", ylim=(depth[-1], 0), yticks=[0, *layers, depth[-1]])
    ax.set_xticks(centers, modes)
    ax.yaxis.set_major_formatter("{x:g}")
    ax.margins(x=0.04)

axes[0].set_ylabel("Depth (km)")
fig.savefig("eigenfunctions.svg")
plt.close(fig)
