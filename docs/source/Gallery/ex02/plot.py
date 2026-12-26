from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from obspy import read

diff = 0.001
depsrc = 2
deprcv = 3.2
dist = 10

base = Path(f"GRN/model_{depsrc}_{deprcv}_{dist}")
traces = read(str(base / "???.sac")).sort()


def plot_comparison(prefix, neighbor, step):
    fig, ax = plt.subplots(figsize=(10, 10))
    rows = np.arange(len(traces))[::-1]
    for row, tr in zip(rows, traces):
        name = tr.stats.channel + ".sac"
        nearby = read(str(neighbor / name))[0].data
        theory = read(str(base / (prefix + name)))[0].data
        finite_diff = (nearby - tr.data) / step
        error = np.linalg.norm(finite_diff - theory) / np.linalg.norm(theory)

        # Normalize each pair of waveforms by the peak amplitude of the theoretical waveform
        scale = 0.40 / np.max(np.abs(theory))
        t = tr.times()
        line, = ax.plot(t, row + scale * theory, color="#116985", lw=1.6)
        dash, = ax.plot(t, row + scale * finite_diff, color="#df6326", lw=1.2, ls=(0, (4, 4)))
        ax.text(1.065, row, f"{error:.2%}", transform=ax.get_yaxis_transform(), ha="center", va="center")

    ax.set_title(rf"$\partial \mathbf{{u}}/\partial {prefix}$", loc="left", pad=12, fontsize=15)
    ax.legend([line, dash], ["PyGRT", "Finite difference"], loc="lower center", bbox_to_anchor=(0.5, 1), ncol=2, frameon=False)
    ax.text(1.065, 1.02, r"Rel. $L_2$ error", transform=ax.transAxes, ha="center")
    ax.set_yticks(rows, [tr.stats.channel for tr in traces])
    ax.set_ylim(-0.5, len(traces) - 0.5)
    ax.set_xlabel("Time (s)")
    ax.set_xlim(0, 10)
    ax.grid(axis="x", alpha=0.3, lw=0.6)
    ax.tick_params(axis="y", length=0, pad=8)
    ax.spines[["top", "right", "left"]].set_visible(False)
    fig.savefig(f"compare_{prefix}.svg", bbox_inches="tight")
    plt.close(fig)


# Receiver depth increases downward, but the output z axis points upward
plot_comparison("z", Path(f"GRN/model_{depsrc}_{deprcv+diff:.3f}_{dist}"), -diff)
plot_comparison("r", Path(f"GRN/model_{depsrc}_{deprcv}_{dist+diff:.3f}"),  diff)
