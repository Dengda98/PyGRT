import matplotlib.pyplot as plt
from obspy import read

elastic = read("syn_model/?.sac")
attenuated = read("syn_model_Q/?.sac")

fig, axes = plt.subplots(3, 1, figsize=(10, 6), sharex=True, layout="constrained")
for ax, channel in zip(axes, "ZRT"):
    for stream, label, color in [(elastic, "Elastic", "#116985"), (attenuated, r"$Q_P=100,\ Q_S=50$", "#c4541c")]:
        tr = stream.select(channel=channel)[0]
        ax.plot(tr.times(), tr.data, color=color, lw=1.3, label=label)
    ax.set_ylabel(f"{channel} velocity (cm/s)")
    ax.margins(x=0)
    ax.grid(alpha=0.25)

axes[0].legend(loc="upper right", ncol=2)
axes[-1].set_xlabel("Time (s)")
fig.savefig("compare.svg", bbox_inches="tight")
