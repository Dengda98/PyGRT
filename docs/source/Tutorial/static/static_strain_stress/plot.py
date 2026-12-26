import matplotlib.pyplot as plt
import numpy as np
import pygrt


def plot_static(data: dict, title: str, out: str, unit: str = "", clim_ratio: float = 0.5):
    name = title.lower()
    if name == "dilatation":
        chs = [name]
    else:
        chs = sorted([k for k in data if k.startswith(name + "_")], reverse=True)

    ncols = min(len(chs), 3)
    nrows = len(chs) // ncols
    fig, axs = plt.subplots(nrows, ncols, sharex=True, sharey=True, squeeze=False, layout="constrained")

    # Use one zero-centered color scale per quantity, as in the Coulomb stress plot
    cmap = pygrt.plot.get_anatolia_cmap()
    peak = max(np.max(np.abs(data[ch])) for ch in chs)
    limit = max(peak * clim_ratio, np.finfo(float).eps)
    extend = "both" if peak > limit else "neither"

    for ax, ch in zip(axs.flat, chs):
        pcm = ax.pcolormesh(data["east"], data["north"], data[ch], cmap=cmap, vmin=-limit, vmax=limit, shading="nearest", rasterized=True)
        ax.set_aspect("equal")
        ax.set_title(ch if ncols > 1 else title)
    for ax in axs[-1]:
        ax.set_xlabel("East (km)")
    for ax in axs[:, 0]:
        ax.set_ylabel("North (km)")

    # Leave room for the horizontal color bar at the bottom
    ratio = min(axs.flat[0].get_data_ratio(), 2.0)
    if ncols > 1:
        fig.suptitle(title)
        fig.set_size_inches(11, 1.6 + nrows * (0.4 + 3.4 * ratio))
    else:
        fig.set_size_inches(4.5, 1.6 + 3.4 * ratio)
    cbar = fig.colorbar(pcm, ax=axs, orientation="horizontal", label=unit, shrink=0.5 if ncols > 1 else 1.0, pad=0.025, aspect=25, extend=extend)
    cbar.formatter.set_powerlimits((0, 0))
    fig.savefig(out, bbox_inches="tight")
    plt.close(fig)


static_tensor = pygrt.io.read_nc_variables("stsyn_dc_zne.nc")
plot_static(static_tensor, "Strain", "static_strain.svg")
plot_static(static_tensor, "Dilatation", "static_dilatation.svg")
plot_static(static_tensor, "Rotation", "static_rotation.svg")
plot_static(static_tensor, "Stress", "static_stress.svg", unit=r"dyne/cm$^2$")

# BEGIN COULOMB PLOT
fig, axes = pygrt.plot.plot_static_coulomb(static_tensor, outpath="static_coulomb.svg")
plt.close(fig)
# END COULOMB PLOT
