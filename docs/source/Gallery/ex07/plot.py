from obspy import read
import matplotlib.pyplot as plt
import numpy as np

st = read("GRN/*/VFZ.sac")
st_rayleigh = read("GRN_Rayleigh/*/VFZ.sac")

scale = 0.05
fig, axes = plt.subplots(1, 2, figsize=(11, 8), layout='constrained', gridspec_kw={'wspace': 0.2})
for ax, stream, title in zip(axes, (st, st_rayleigh), ("Full wave", "Rayleigh wave")):
    for tr in stream:
        dist = tr.stats.sac.dist
        data = tr.data / np.max(np.abs(tr.data))  # Normalize each trace by its peak amplitude
        ax.plot(data * scale + dist, tr.times(), 'k', lw=0.2)

    ax.set_title(title)
    ax.set_xlabel("Distance (km)")
    ax.set_ylabel("Time (s)")
    ax.set_xlim(0.5, 1.5)
    ax.set_ylim(15, 0)

fig.savefig("multi_traces.svg", bbox_inches='tight')
