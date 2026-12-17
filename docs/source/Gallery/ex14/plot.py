from tempfile import TemporaryDirectory

import matplotlib.pyplot as plt
from obspy import read
import pygrt

# 震源深度为 1 m，台站位于地表，两组计算使用相同的波数积分参考上限
# 为缩短示例的计算时间，两组计算均采用较低的波数积分参考上限（参数仅作示例，不作为指导）
params = dict(
    depsrc=0.001, deprcv=0, dists=10, nt=1000, dt=0.01, gf_source=["VF", "HF"], calc_upar=True,
    k0=2, ampk=1.2, use_kmax_ref=True, print_log=False,
)
with TemporaryDirectory() as grn:
    model = pygrt.PyModel1D(grn=grn, modelpath="model")
    model.greenfn(**params, converg_method="NONE")
    st_none = read(f"{grn}/*/*.sac")
    model.greenfn(**params)
    st_converg = read(f"{grn}/*/*.sac")

# 位移每行共用振幅刻度，z 偏导的两列分别设置刻度
channels = ["VFZ", "VFR", "HFZ", "HFR", "HFT"]
for prefix, filename in [("", "compare.svg"), ("z", "compare_z.svg")]:
    sharey = "row" if not prefix else False
    fig, axes = plt.subplots(len(channels), 2, figsize=(10, 10), sharex=True, sharey=sharey, layout="constrained", gridspec_kw={"wspace": 0.08})
    for col, (stream, title, color) in enumerate([
        (st_none,    "Without convergence treatment", "#ad4b23"),
        (st_converg, "With convergence treatment",    "#116985"),
    ]):
        axes[0, col].set_title(title)
        axes[-1, col].set_xlabel("Time (s)")
        for row, channel in enumerate(channels):
            tr = stream.select(channel=prefix + channel)[0]
            ax = axes[row, col]
            ax.plot(tr.times(), tr.data, color=color, lw=1.2)
            ax.set_xlim(0, params["nt"] * params["dt"])
            ax.grid(alpha=0.25)
            if col == 0:
                ax.set_ylabel(prefix + channel)
            ax.ticklabel_format(axis="y", style="sci", scilimits=(0, 0), useMathText=True)

    fig.savefig(filename, bbox_inches="tight")
    plt.close(fig)
