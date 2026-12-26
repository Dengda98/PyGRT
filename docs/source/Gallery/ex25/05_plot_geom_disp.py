"""Plot source and station locations and phase velocity dispersion using only synnoise output."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

import pygrt


# Input, output, and figure settings
INPUT              = Path("ambient_run")
OUTPUT             = Path("ambient_figures")
GEOMETRY_FIGSIZE   = (9, 8)                 # Width and height of the geometry plot (inches)
DISPERSION_FIGSIZE = (12, 5)                # Width and height of the phase velocity plot (inches)
STATION_SIZE       = 30                     # Station marker size


OUTPUT.mkdir(exist_ok=True)

# Read the actual coordinates from the output without assuming a source geometry or array orientation
sources = np.loadtxt(INPUT / "sources.info", skiprows=1, usecols=(1, 2), ndmin=2)

# The station file starts with sampling parameters. Pass only the coordinates to loadtxt
# loadtxt skips blank lines and comments
rows = []
with (INPUT / "receivers.info").open() as stream:
    for line in stream:
        fields = line.split()
        if fields and fields[0] in ("DT", "LENGTH"):
            continue

        rows.append(line)

stations = np.loadtxt(rows, usecols=(1, 2), ndmin=2)


# Plot source and station locations without station labels or connecting lines
fig, ax = plt.subplots(figsize=GEOMETRY_FIGSIZE)

ax.scatter(sources[:, 1], sources[:, 0], s=2, alpha=0.4, color="#165a96", label="Sources")
ax.scatter(stations[:, 1], stations[:, 0], marker="^", s=STATION_SIZE, color="black", label="Stations")

ax.set(xlabel="East (km)", ylabel="North (km)", title="Source and station distribution")
ax.set_aspect("equal")
ax.legend()

fig.tight_layout()
fig.savefig(OUTPUT / "geometry.png", dpi=180)
plt.close(fig)


# Use the phase velocity dispersion file from synnoise directly
fig, axes = plt.subplots(1, 2, figsize=DISPERSION_FIGSIZE, sharey=True)

for ax, wave, title in zip(axes, "RL", ("Rayleigh waves", "Love waves")):
    dispersion = pygrt.io.read_dispersion(INPUT / f"phase{wave}.nc")

    # Plot all modes in the file
    for mode, velocity in dispersion["c"].items():
        ax.plot(dispersion["freq"][mode], velocity, color="black", linewidth=1.2)

    ax.set(xlabel="Frequency (Hz)", title=title)
    ax.grid(alpha=0.2)
    ax.set_xmargin(0)

axes[0].set_ylabel("Phase velocity (km/s)")

fig.tight_layout()
fig.savefig(OUTPUT / "dispersion.png", dpi=180)
plt.close(fig)
