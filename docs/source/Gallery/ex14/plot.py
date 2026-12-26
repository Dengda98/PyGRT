from tempfile import TemporaryDirectory

import matplotlib.pyplot as plt
from obspy import read
import pygrt

# The source is 1 m deep and the station is at the surface
with TemporaryDirectory() as grn:
    model = pygrt.PyModel1D(grn=grn, modelpath="model")
    model.greenfn(depsrc=0.001, deprcv=0, dists=10, nt=1000, dt=0.01, gf_source=["VF", "HF"], calc_upar=True, print_log=False)
    st = read(f"{grn}/*/*.sac")

channels = ["VFZ", "VFR", "HFZ", "HFR", "HFT"]
for prefix, filename in [("", "displacement.svg"), ("z", "derivative_z.svg")]:
    fig, axes = plt.subplots(len(channels), 1, figsize=(9, 8), sharex=True, layout="constrained")
    for ax, channel in zip(axes, channels):
        tr = st.select(channel=prefix + channel)[0]
        ax.plot(tr.times(), tr.data, color="k", lw=1.2)
        ax.set_ylabel(prefix + channel)
        ax.margins(x=0)
        ax.grid(alpha=0.25)
        ax.ticklabel_format(axis="y", style="sci", scilimits=(0, 0), useMathText=True)

    axes[-1].set_xlabel("Time (s)")
    fig.savefig(filename, bbox_inches="tight")
    plt.close(fig)
