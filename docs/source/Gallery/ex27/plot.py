import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D

from pygrt.io import read_dispersion, read_eigenfunction


plt.rcParams.update({"font.family": "STIXGeneral", "font.size": 11, "mathtext.fontset": "stix", "axes.linewidth": 0.7})
plt.rcParams["figure.constrained_layout.wspace"] = 0.10
waves = (("R", "Rayleigh"), ("L", "Love"))

# 相速度频散
fig, axes = plt.subplots(1, 2, figsize=(7.4, 3.2), layout="constrained")
for ax, (wave, title) in zip(axes, waves):
    dispersion = read_dispersion(f"phase_{wave}.nc")
    for mode, phase in dispersion["c"].items():
        ax.plot(dispersion["freq"][mode], phase, color="black", linewidth=0.55)
    ax.set(title=title, xlabel="Frequency (Hz)", ylabel="Phase velocity (km/s)", xlim=(0, 6), ylim=(1.4, 4.75))
fig.savefig("dispersion.svg")
plt.close(fig)

# 位移本征函数
model = np.loadtxt("ocean")
interfaces = np.cumsum(model[:-1, 0])
fig, axes = plt.subplots(1, 2, figsize=(7.4, 3.6), layout="constrained")
for ax, (wave, title), max_depth in zip(axes, waves, (8, 30)):
    result = read_eigenfunction(f"eigenfn_{wave}.nc")
    modes = sorted(result["eigfn"])
    depth = result["z"]
    count = 2 if wave == "R" else 1

    raw = np.stack([result["eigfn"][mode][0] for mode in modes])
    displacement = raw[:, :, :2*count:2] + 1j*raw[:, :, 1:2*count:2]
    # 逐阶消去整体复相位，同一波型的各阶位移共用一个归一化因子
    for trace in displacement:
        peak = trace.flat[np.argmax(np.abs(trace))]
        trace *= np.exp(-1j*np.angle(peak))
    displacement = displacement.real / np.max(np.abs(displacement))

    # 横轴刻度标出各阶的零位移位置，振幅较大时加宽相邻阶的间距
    left = displacement.min(axis=(1, 2))
    right = displacement.max(axis=(1, 2))
    spacing = 4*np.median(np.max(np.abs(displacement), axis=(1, 2)))
    gaps = np.maximum(spacing, right[:-1] - left[1:] + 0.25*spacing)
    centers = np.r_[0.0, np.cumsum(gaps)]

    for interface in interfaces:
        ax.axhline(interface, color="0.65", linewidth=0.55, zorder=0)
    for center, trace in zip(centers, displacement):
        if wave == "R":
            ax.plot(center + trace[:, 1], depth, color="black", linewidth=0.65)
        ax.plot(center + trace[:, 0], depth, color="black", linewidth=0.65, linestyle="--" if wave == "R" else "-")
    ax.set(title=title, xlabel="Mode index", ylabel="Depth (km)", ylim=(max_depth, 0))
    ax.set_xticks(centers, modes)
    ax.margins(x=0.04)

axes[0].legend(handles=[Line2D([], [], color="black", linewidth=0.65, label=r"$U_z$"),
                        Line2D([], [], color="black", linewidth=0.65, linestyle="--", label=r"$U_r$")], loc="lower right")
axes[1].legend(handles=[Line2D([], [], color="black", linewidth=0.65, label=r"$U_\theta$")], loc="lower right")
fig.savefig("eigenfunctions.svg")
plt.close(fig)
