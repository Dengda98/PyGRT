"""绘制不同边界条件下的频散和固定频率的前四阶位移本征函数"""

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D

from pygrt.io import read_dispersion, read_eigenfunction


plt.rcParams.update({"font.size": 10, "svg.fonttype": "none"})
colors = ("#0072b2", "#d55e00", "#009e73", "#cc79a7")
experiments = (
    ("multilayer", ("fH", "rH", "hH"), ("free / Halfspace", "rigid / Halfspace", "halfspace / Halfspace")),
    ("single_layer", ("fF", "fR", "rF", "rR"), ("free / Free", "free / Rigid", "rigid / Free", "rigid / Rigid")),
)

for name, boundaries, labels in experiments:
    model = np.loadtxt(name)
    interfaces = np.cumsum(model[:-1, 0])
    single_layer = name == "single_layer"
    fig, axes = plt.subplots(2, len(boundaries), figsize=(3.6*len(boundaries), 6.7),
                             sharex=True, sharey=True, layout="constrained")
    fig.get_layout_engine().set(hspace=.10)
    for column, (boundary, label) in enumerate(zip(boundaries, labels)):
        color = colors[column]
        for row, wave in enumerate(("R", "L")):
            ax = axes[row, column]
            dispersion = read_dispersion(f"results/{name}_{boundary}_{wave}.nc")
            for mode in range(4):
                if mode not in dispersion["c"]:
                    continue
                freq = dispersion["freq"][mode]
                phase = dispersion["c"][mode]
                ax.plot(freq, phase, color=color, linewidth=1.5)
            if single_layer:
                ax.axhline(model[0, 2], color="0.55", linewidth=0.8, linestyle=":")
                ax.axhline(model[0, 1], color="0.55", linewidth=0.8, linestyle="--")
                if row == 0 and column == 0:
                    ax.text(.16, model[0, 2] + .1, "Vs", color="0.4", fontsize=9)
                    ax.text(.16, model[0, 1] + .1, "Vp", color="0.4", fontsize=9)
            else:
                ceiling = model[-1, 2] if boundary != "hH" else min(model[0, 2], model[-1, 2])
                ax.axhline(ceiling, color="0.45", linewidth=0.9, linestyle="--")
                if row == 0:
                    ax.text(.18, ceiling + .07, f"Halfspace Vs limit: {ceiling:g}", fontsize=8, color="0.4")
            if row == 0:
                ax.set_title(label, color=color, fontsize=11)
            ax.set_xlim(0, 4)
            ax.set_ylim(0, 8 if single_layer else 4.1)
            ax.grid(alpha=.18)
            ax.spines[["top", "right"]].set_visible(False)
            if column == 0:
                ax.set_ylabel("Phase velocity (km/s)")
                ax.text(-.25, .5, "Rayleigh" if wave == "R" else "Love", transform=ax.transAxes,
                        rotation=90, ha="center", va="center", fontsize=15, fontweight="semibold")
            if row == 1:
                ax.set_xlabel("Frequency (Hz)")
    fig.savefig(f"{name}_dispersion.svg")
    plt.close(fig)

    eigenfunctions = {(wave, boundary): read_eigenfunction(f"results/{name}_fn_{boundary}_{wave}.nc")
                      for wave in ("R", "L") for boundary in boundaries}
    depth_limits = (max(result["z"][-1] for result in eigenfunctions.values()),
                    min(result["z"][0] for result in eigenfunctions.values()))
    fig, axes = plt.subplots(2, len(boundaries), figsize=(3.8*len(boundaries), 8.5),
                             sharex=True, sharey=True, layout="constrained")
    fig.get_layout_engine().set(hspace=.10)
    for row, wave in enumerate(("R", "L")):
        for column, (boundary, label) in enumerate(zip(boundaries, labels)):
            ax = axes[row, column]
            color = colors[column]
            eigenfunction = eigenfunctions[wave, boundary]
            depth = eigenfunction["z"]
            for mode in range(4):
                raw = eigenfunction["eigfn"][mode][0]
                field = raw[:, ::2] + 1j*raw[:, 1::2]
                displacement = field[:, :2 if wave == "R" else 1]
                # 每阶最大位移幅值统一归一为 1，Rayleigh 的两个分量保留相对幅度和符号
                anchor = displacement.flat[np.argmax(np.abs(displacement))]
                displacement = (displacement*np.exp(-1j*np.angle(anchor))).real
                displacement /= np.max(np.abs(displacement))
                # 以阶次为中心展开振幅，各阶使用同一横向缩放比例，避免相邻振型重叠
                ax.plot(mode + .35*displacement[:, 0], depth, color=color, linewidth=1.6)
                if wave == "R":
                    ax.plot(mode + .35*displacement[:, 1], depth, color=color, linewidth=1.4, linestyle="--")
                ax.axvline(mode, color="0.75", linewidth=.7, zorder=0)
            for interface in interfaces:
                ax.axhline(interface, color="0.72", linewidth=.7, linestyle=":", zorder=0)
            ax.axhline(0, color=plt.rcParams["axes.edgecolor"] if single_layer else "0.45",
                       linewidth=plt.rcParams["axes.linewidth"] if single_layer else .9,
                       linestyle="--" if boundary == "hH" else "-", zorder=0, clip_on=not single_layer)
            ax.set_xlim(-.5, 3.5)
            ax.set_ylim(*depth_limits)
            ax.set_xticks(range(4))
            ax.spines[["top", "right"]].set_visible(False)
            if row == 0:
                ax.set_title(label, color=color, fontsize=11)
            else:
                ax.set_xlabel("Mode")
            if column == 0:
                ax.set_ylabel("Depth (km)")
                ax.text(-.25, .5, "Rayleigh" if wave == "R" else "Love", transform=ax.transAxes,
                        rotation=90, ha="center", va="center", fontsize=15, fontweight="semibold")
        axes[row, -1].tick_params(axis="y", right=True, labelright=True)
        axes[row, -1].set_ylabel("Depth (km)")
        axes[row, -1].yaxis.set_label_position("right")
        axes[row, -1].spines["right"].set_visible(True)
    components = [Line2D([], [], color="0.25", linewidth=1.6, label="Horizontal (Rayleigh) / Transverse (Love)"),
                  Line2D([], [], color="0.25", linewidth=1.4, linestyle="--", label="Vertical (Rayleigh)")]
    fig.legend(handles=components, loc="outside lower center", ncol=2, frameon=False, fontsize=9)
    fig.savefig(f"{name}_eigenfunctions.svg")
    plt.close(fig)
