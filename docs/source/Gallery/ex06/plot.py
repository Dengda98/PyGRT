import matplotlib.pyplot as plt
from obspy import read

st = read("GRN/milrow_2_0_1800/*.sac").sort(keys=["channel"])

fig, axes = plt.subplots(len(st), 1, figsize=(10, 0.85 * len(st)), sharex=True, gridspec_kw=dict(hspace=0))
for ax, tr in zip(axes, st):
    ax.plot(tr.times() + tr.stats.sac.b, tr.data, color="k", lw=0.4)
    ax.set_ylabel(tr.stats.channel, rotation=0, ha="right", va="center")
    ax.margins(x=0)
    ax.set_yticks([])
    ax.grid(axis="x", alpha=0.25)

axes[-1].set_xlabel("Time since origin (s)")
fig.savefig("far_field.svg", bbox_inches="tight")
