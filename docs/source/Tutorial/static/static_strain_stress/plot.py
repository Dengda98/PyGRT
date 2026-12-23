import matplotlib.pyplot as plt
import numpy as np
import pygrt


def plot6(data: dict, title: str, out: str | None = None, unit: str = ""):
    norths = data["north"]
    easts = data["east"]
    chs = sorted([k for k in data if k.startswith(title.lower() + "_")], reverse=True)
    nrows = len(chs) // 3
    fig, axs = plt.subplots(nrows, 3, sharex=True, sharey=True, layout="constrained")

    # 限制近零分量的色标范围，避免放大自由表面上的数值残差
    min_limit = 1e-5 * max(np.max(np.abs(data[ch])) for ch in chs)

    for ax, ch in zip(axs.flat, chs):
        arr = data[ch]
        vmin = vmax = None
        if np.max(np.abs(arr)) < min_limit:
            vmin, vmax = -min_limit, min_limit

        pcm = ax.pcolormesh(easts, norths, arr, shading='nearest', vmin=vmin, vmax=vmax, rasterized=True)
        ax.set_aspect('equal')
        ax.set_title(ch)
        # 色标与对应的等比例子图保持等高
        cbar = fig.colorbar(pcm, cax=ax.inset_axes([1.04, 0, 0.055, 1]))
        cbar.formatter.set_powerlimits((0, 0))

    ratio = min(axs.flat[0].get_data_ratio(), 2.0)
    fig.set_size_inches(10, 0.5 + nrows * (0.4 + 2.3 * ratio))
    fig.suptitle(f"{title} ({unit})" if unit else title)

    if out is not None:
        fig.savefig(out, bbox_inches='tight')
    plt.close(fig)


static_tensor = pygrt.io.read_nc_variables("stsyn_dc_zne.nc")
plot6(static_tensor, "Strain", 'static_strain.svg')
plot6(static_tensor, "Rotation", 'static_rotation.svg')
plot6(static_tensor, "Stress", 'static_stress.svg', unit=r'dyne/cm$^2$')

# BEGIN COULOMB PLOT
fig, axes = pygrt.plot.plot_static_coulomb(static_tensor, outpath="static_coulomb.svg")
plt.close(fig)
# END COULOMB PLOT
