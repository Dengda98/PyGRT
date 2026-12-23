import matplotlib.pyplot as plt
import numpy as np
import pygrt

def plot6(data: dict, title: str, out: str | None = None):
    norths = data["north"]
    easts = data["east"]
    chs = sorted([k for k in data if k.startswith(title.lower() + "_")], reverse=True)
    fig, axs = plt.subplots(len(chs)//3, 3, figsize=(10, len(chs)))
    axs = axs.ravel()

    # 六个应力分量共用以零为中心的色标，避免放大自由表面上的数值残差
    is_stress = title == "Stress"
    maximum = max(np.max(np.abs(data[ch])) for ch in chs)
    cmap = pygrt.plot.get_anatolia_cmap() if is_stress else None

    for ax, ch in zip(axs, chs):
        arr = data[ch]
        vmin = vmax = None
        if is_stress:
            vmin, vmax = -maximum, maximum
        elif np.max(np.abs(arr)) < 1e-5 * maximum:
            vmin, vmax = -1, 1

        pcm = ax.pcolormesh(easts, norths, arr, shading='nearest', cmap=cmap, vmin=vmin, vmax=vmax, rasterized=True)
        ax.set_aspect('equal')
        ax.set_title(ch)
        if not is_stress:
            cbar = fig.colorbar(pcm, ax=ax)
            cbar.formatter.set_powerlimits((0, 0))
            cbar.update_normal(pcm)

    if is_stress:
        fig.colorbar(pcm, ax=axs, label=r'dyne/cm$^2$', pad=0.03, aspect=30)

    fig.suptitle(title)

    if out is not None:
        fig.savefig(out, bbox_inches='tight')
    plt.close(fig)


static_tensor = pygrt.io.read_nc_variables("stsyn_dc_zne.nc")
plot6(static_tensor, "Strain", 'static_strain.svg')
plot6(static_tensor, "Rotation", 'static_rotation.svg')
plot6(static_tensor, "Stress", 'static_stress.svg')

# BEGIN COULOMB PLOT
fig, axes = pygrt.plot.plot_static_coulomb(static_tensor, outpath="static_coulomb.svg")
plt.close(fig)
# END COULOMB PLOT
