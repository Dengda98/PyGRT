from glob import glob
from tempfile import TemporaryDirectory

import matplotlib.pyplot as plt
import numpy as np
from obspy import read

import pygrt
from pygrt.cli import format_float

plt.rcParams.update({"font.sans-serif": "Times New Roman", "mathtext.fontset": "cm"})

depsrc = 10.0
deprcv = 0.0
nt = 500
dt = 10

# 计算格林函数，读取 SSR 波形和前六个频点的核函数
with TemporaryDirectory(dir=".") as tmp:
    grn = f"{tmp}/GRN"
    pymod = pygrt.PyModel1D(grn=grn, modelpath="milrow")
    pymod.greenfn(depsrc=depsrc, deprcv=deprcv, dists=[5000], nt=nt, dt=dt, statsidxs=[0, 1, 2, 3, 4, 5])
    tr = read(f"{grn}/*/SSR.sac")[0]
    wI = tr.stats.sac.user0
    statsdir = f"{grn}_grtstats/milrow_{format_float(depsrc)}_{format_float(deprcv)}"
    kernels = [pygrt.io.read_statsfile(path) for path in sorted(glob(f"{statsdir}/K_000[0-5]_*"))]

# 绘制补偿虚频率后的径向格林函数
fig, ax = plt.subplots(figsize=(8, 1.5))
ax.plot(tr.times(), tr.data, 'k-', lw=0.5)
ax.grid()
ax.text(0.02, 0.9, "SSR", transform=ax.transAxes, fontsize=10, ha='left', va='top', bbox=dict(lw=1, fc='w'))
ax.ticklabel_format(axis='y', style='sci', scilimits=(0, 0))
ax.set_xlim(0, nt*dt)
ax.set_xlabel("Time (s)", fontsize=12)
fig.savefig("grn.svg", bbox_inches='tight')

# MILROW 半空间模型的过渡区起点，按各频点的复角频率换算为波数
vel = np.loadtxt("milrow")[:, 1:3]
p0 = max(5.0 / vel[vel > 0].min(), 60.0 / vel.max())

fig, axs = plt.subplots(3, 2, figsize=(9, 6), sharex=True, layout="constrained")
for i, (ax, D) in enumerate(zip(axs.flat, kernels)):
    freq = i / (nt*dt)
    k1 = p0 * np.hypot(2 * np.pi * freq, wI)
    ax.plot(D['k'], D['SS_q'].real, color='#007c89', lw=1.5, label='Real')
    ax.plot(D['k'], D['SS_q'].imag, color='#8e4a98', lw=1.5, ls='--', label='Imag')
    ax.axvspan(k1, 2 * k1, color='#dce6fa', label='Transition')
    ax.set_title(f"{freq * 1e3:.1f} mHz", loc='right', fontsize=11)
    ax.set_xscale('log')
    ax.set_xlim(D['k'][0], D['k'][-1])
    ax.ticklabel_format(axis='y', style='sci', scilimits=(0, 0))
    ax.grid(alpha=0.35)

fig.legend(*axs[0, 0].get_legend_handles_labels(), loc='lower center', ncols=3, bbox_to_anchor=(0.5, 1), frameon=False)
fig.supxlabel("Wavenumber (rad/km)", fontsize=12)

fig.savefig("kernels.svg", bbox_inches='tight')
