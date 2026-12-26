# BEGIN KERNEL
import pygrt

model = pygrt.PyModel1D(modelpath="milrow", grn="GRN")
model.greenfn(depsrc=2, deprcv=0, dists=[10, 100], nt=500, dt=0.02, freqband=[0.5, 0.5], atol=1e-3, statsidxs=[])
# END KERNEL

import matplotlib.pyplot as plt
import numpy as np

data = pygrt.io.read_statsfile("GRN_grtstats/milrow_2_0/K_0005_*")
k = data["k"]

fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(9, 3.6), sharex=True, height_ratios=[2, 1], gridspec_kw={"hspace": 0.07})
pygrt.plot.plot_statsdata(data, "EX_q", part="both", ax=ax1)
ax1.set_xlabel("")
ax1.legend(loc="lower right", ncol=2)

# Plot each sampling interval at its right endpoint k_i
ax2.scatter(k[1:], np.diff(k), s=9, color="#007c72")
ax2.set_xlim(0, 3)
ax2.set_yscale("log")
ax2.set_ylim(0.0024, 0.09)
ax2.set_yticks([0.003, 0.01, 0.03], ["0.003", "0.01", "0.03"])
ax2.set_xlabel(r"$k$ (rad/km)")
ax2.set_ylabel(r"$\Delta k$ (rad/km)")
for ax in (ax1, ax2):
    ax.set_axisbelow(True)
    ax.grid(alpha=0.25)

fig.savefig("sampling.svg", bbox_inches="tight")
