"""
    :file:     plot.py
    :author:   Zhu Dengda (zhudengda@mail.iggcas.ac.cn)
    :date:     2024-07-24

    计算结果与断层几何的辅助绘图及配色

"""

from __future__ import annotations

import math
import os
from pathlib import Path
from typing import Optional, Sequence, Union

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.axes import Axes
from matplotlib.figure import Figure
from matplotlib.lines import Line2D

from .io import _read_gcap_bands, _read_gcap_table, read_sCoulomb_faults


PathLike = Union[str, os.PathLike]


def plot_statsdata(statsdata: np.ndarray, kernel: str, *, part: str = "real", ax: Optional[Axes] = None):
    """
    Plot a kernel as discrete points at all recorded wavenumbers or phase velocities.

    :param    statsdata:          Structured array from :func:`pygrt.io.read_statsfile`.
    :param    kernel:             Kernel field name, e.g. ``EX_q`` or ``VF_w``.
    :param    part:               Component to plot, ``real`` (default), ``imag`` or ``both``.
    :param    ax:                 Existing matplotlib Axes. If omitted, create a new figure.

    :return:                      Figure and Axes.
    """
    if part not in ("real", "imag", "both"):
        raise ValueError("part must be 'real', 'imag' or 'both'.")

    coord = statsdata.dtype.names[0]
    x = statsdata[coord]
    values = statsdata[kernel]
    if ax is None:
        _, ax = plt.subplots(figsize=(8, 3), layout="constrained")

    if part in ("real", "both"):
        ax.scatter(x, values.real, s=9, label="Real")
    if part in ("imag", "both"):
        ax.scatter(x, values.imag, s=9, label="Imag")

    ax.set_xlabel("$k$ (rad/km)" if coord == "k" else "$c$ (km/s)")
    ax.set_ylabel(kernel)
    ax.legend()
    return ax.figure, ax


def _is_rayl(data: dict) -> bool:
    """从 attributes 或本征函数列数判断是否为 Rayleigh 波"""
    val = data.get("attributes", {}).get("isRayl")
    if val is not None:
        return bool(np.asarray(val).reshape(-1)[0])
    eigfn = data.get("eigfn")
    if eigfn is None:
        return True
    if isinstance(eigfn, dict):
        if not eigfn:
            return True
        eigfn = next(iter(eigfn.values()))
    return int(np.asarray(eigfn).shape[-1]) >= 8


def _as_modal_panels(data: dict, title: Optional[str] = None, required: Sequence[str] = ("freq",)) -> list[tuple[str, dict]]:
    """将单个结果或 {标题: 结果} 统一成 [(title, data), ...]"""
    def wave_title(data: dict) -> str:
        attrs = data.get("attributes", {})
        if "isRayl" in attrs:
            return "Rayleigh" if _is_rayl(data) else "Love"
        return ""

    if not isinstance(data, dict) or not data:
        raise TypeError("data must be a non-empty dict.")
    if all(key in data for key in required):
        if not title:
            title = wave_title(data)
        return [(title, data)]

    panels = []
    for key, val in data.items():
        if not isinstance(val, dict) or not all(name in val for name in required):
            raise ValueError("Mapping values must be dictionaries returned by the corresponding read function.")
        panels.append((str(key), val))
    return panels


def _prepare_modal_axes(panels: list[tuple[str, dict]], ax: Optional[Axes], figsize: tuple[float, float]):
    """创建或复用坐标轴，返回 (fig, axes_tuple)"""
    n = len(panels)
    if ax is not None:
        if n != 1:
            raise ValueError("ax can only be used with a single dataset.")
        return ax.figure, (ax,)

    fig, axs = plt.subplots(1, n, figsize=figsize, layout="constrained")
    if n == 1:
        axs = (axs,)
    else:
        axs = tuple(axs)
    return fig, axs


def _maybe_savefig(fig: Figure, outpath: Optional[PathLike]):
    """若给定路径则保存图片"""
    if outpath is not None:
        fig.savefig(outpath)


def plot_dispersion(
    data: dict,
    *,
    varname: Optional[str] = None,
    title: Optional[str] = None,
    ax: Optional[Axes] = None,
    outpath: Optional[PathLike] = None,
):
    """
    Plot phase- or group-velocity dispersion curves.

    :param    data:               Dictionary from :func:`read_dispersion <pygrt.io.read_dispersion>`,
                                  or a mapping from panel title to such dictionaries
                                  (drawn side by side).
    :param    varname:            Variable to plot, ``c`` for phase velocity or ``u`` for group
                                  velocity. Default is ``u`` when present, otherwise ``c``.
    :param    title:              Panel title when ``data`` is a single dictionary.
    :param    ax:                 Existing matplotlib Axes. Only valid for a single dataset.
    :param    outpath:            If given, save the figure to this path.

    :return:
            - **fig** -                        matplotlib.Figure object
            - **axs** -                        tuple of matplotlib.Axes
    """
    def resolve_varname(data: dict, varname: Optional[str]) -> str:
        if varname is None:
            varname = "u" if "u" in data else "c"
        if varname not in ("c", "u"):
            raise ValueError("varname must be 'c' or 'u'.")
        if varname not in data:
            raise KeyError(f"variable {varname!r} is not in the dispersion dictionary.")
        return varname

    def plot_on_ax(data: dict, ax: Axes, varname: str, title: str):
        for im in sorted(data[varname]):
            ax.plot(data["freq"][im], data[varname][im], lw=0.6, marker="o", ms=0, c="b")
        ax.set_xlabel("Frequency (Hz)")
        ax.set_ylabel("Group velocity (km/s)" if varname == "u" else "Phase velocity (km/s)")
        if title:
            ax.set_title(title)
        ax.set_xmargin(0)
        ax.set_xlim(xmin=0)

    panels = _as_modal_panels(data, title)
    varname = resolve_varname(panels[0][1], varname)
    fig, axs = _prepare_modal_axes(panels, ax, figsize=(5.0 * max(len(panels), 1), 4.0))
    for (panel_title, panel_data), axi in zip(panels, axs):
        plot_on_ax(panel_data, axi, varname, panel_title)
    _maybe_savefig(fig, outpath)
    return fig, axs


def plot_eigenfunction(
    data: dict,
    *,
    scale: float = 2.0,
    ifreq: int = 0,
    title: Optional[str] = None,
    ax: Optional[Axes] = None,
    outpath: Optional[PathLike] = None,
):
    """
    Plot eigenfunctions of different modes at one frequency.

    Rayleigh-wave panels show the vertical component as a solid line and the
    radial component as a dashed line. Love-wave panels show the transverse
    component. Each mode is offset horizontally by its mode number.

    :param    data:               Dictionary from
                                  :func:`read_eigenfunction <pygrt.io.read_eigenfunction>`,
                                  or a mapping from panel title to such dictionaries
                                  (drawn side by side).
    :param    scale:              Positive multiplier applied to the real displacement
                                  of all modes and components across all panels.
    :param    ifreq:              Index among frequencies that have at least one mode.
                                  Default is the first frequency.
    :param    title:              Panel title when ``data`` is a single dictionary.
    :param    ax:                 Existing matplotlib Axes. Only valid for a single dataset.
    :param    outpath:            If given, save the figure to this path.

    :return:
            - **fig** -                        matplotlib.Figure object
            - **axs** -                        tuple of matplotlib.Axes
    """
    def plot_on_ax(data: dict, ax: Axes, title: str):
        zarr = np.asarray(data["z"])
        eigfn = data["eigfn"]
        freq = data["freq"]
        all_f = np.unique(np.concatenate([np.asarray(v, dtype=float) for v in freq.values()]))
        ifreq_i = ifreq + all_f.size if ifreq < 0 else ifreq
        if ifreq_i < 0 or ifreq_i >= all_f.size:
            raise IndexError(f"ifreq={ifreq} is out of range for nf={all_f.size}.")
        target = float(all_f[ifreq_i])

        is_rayl = _is_rayl(data)
        solidkwargs = dict(c="k", ls="-", lw=0.5)
        dashkwargs = dict(c="k", ls="--", lw=0.5)

        for im in sorted(eigfn):
            loc = np.flatnonzero(np.isclose(np.asarray(freq[im], dtype=float), target))
            if loc.size == 0:
                continue
            # 取位移实部，以阶次为零位移位置
            fn = np.asarray(eigfn[im][loc[0]])
            if is_rayl:
                ax.plot(im + scale*fn[:, 2], zarr, **solidkwargs)
                ax.plot(im + scale*fn[:, 0], zarr, **dashkwargs)
            else:
                ax.plot(im + scale*fn[:, 0], zarr, **solidkwargs)

        ax.yaxis.set_inverted(True)
        ax.grid()
        ax.set_ymargin(0)
        ax.set_ylabel("Depth (km)")
        ax.set_xlabel("Order of modes")
        if title:
            ax.set_title(title)

        if is_rayl:
            ax.legend(
                [Line2D([], [], **solidkwargs), Line2D([], [], **dashkwargs)],
                ["Vertical", "Radial"],
                loc="lower right", ncol=1,
            )
        else:
            ax.legend([Line2D([], [], **solidkwargs)], ["Transverse"], loc="lower right", ncol=1)

    if scale <= 0.0:
        raise ValueError("scale must be positive.")
    panels = _as_modal_panels(data, title, required=("freq", "eigfn"))
    fig, axs = _prepare_modal_axes(panels, ax, figsize=(5.0 * max(len(panels), 1), 4.0))
    for (panel_title, panel_data), axi in zip(panels, axs):
        plot_on_ax(panel_data, axi, panel_title)
    _maybe_savefig(fig, outpath)
    return fig, axs


def plot_sensitivity(
    data: dict,
    *,
    modes: Union[int, Sequence[int], None] = 0,
    title: Optional[str] = None,
    outpath: Optional[PathLike] = None,
):
    r"""
    Plot dimensionless phase- or group-velocity sensitivity kernels.

    Three panels correspond to :math:`\alpha`, :math:`\beta` and :math:`\rho`.
    By default only the fundamental mode (``modes=0``) is drawn; pass ``None``
    to draw all modes.

    :param    data:               Dictionary from
                                  :func:`read_sensitivity <pygrt.io.read_sensitivity>`.
    :param    modes:              Mode number, a sequence of mode numbers, or ``None``
                                  for all modes. Default is the fundamental mode.
    :param    title:              Figure suptitle.
    :param    outpath:            If given, save the figure to this path.

    :return:
            - **fig** -                        matplotlib.Figure object
            - **axs** -                        tuple of matplotlib.Axes
    """
    def normalize_modes(modes) -> Optional[set[int]]:
        if modes is None:
            return None
        if isinstance(modes, (int, np.integer)):
            return {int(modes)}
        return {int(m) for m in modes}

    def plot_component(idx: int, ax: Axes):
        zs = np.asarray(data["z"])
        hLst = []
        for im in sorted(sens):
            if mode_set is not None and im not in mode_set:
                continue
            arr = np.asarray(sens[im])
            farr = np.asarray(data["freq"][im])
            for i in range(arr.shape[0]):
                freq = float(farr[i])
                if multi_mode:
                    label = rf"$n={im},\ f={freq:.1f}\ \mathrm{{Hz}}$"
                else:
                    label = f"$f={freq:.1f} Hz$"
                h, = ax.plot(arr[i, :, idx], zs, lw=0.3, marker="o", ms=2, label=label)
                hLst.append(h)
        ax.set_ymargin(0)
        ax.yaxis.set_inverted(True)
        return hLst

    if not isinstance(data, dict) or "freq" not in data:
        raise TypeError("data must be a dictionary returned by read_sensitivity().")
    if "csens" in data:
        char, sname = "c", "csens"
    elif "usens" in data:
        char, sname = "U", "usens"
    else:
        raise KeyError("dictionary has neither csens nor usens.")

    sens = data[sname]
    mode_set = normalize_modes(modes)
    multi_mode = mode_set is None or len(mode_set) != 1
    symbols = [r"\alpha", r"\beta", r"\rho"]

    with plt.rc_context({"mathtext.fontset": "cm"}):
        fig, axs = plt.subplots(1, 3, figsize=(5, 6), layout="constrained", sharey=True)
        hLst = []
        for i, axi in enumerate(axs):
            handles = plot_component(i, axi)
            axi.set_xlabel(rf"$\dfrac{{{symbols[i]}}}{{{char}}} \dfrac{{\partial {char}}}{{\partial {symbols[i]}}}$", fontsize=14)
            if i == 1:
                hLst = handles
            if i == 0:
                axi.set_ylabel("Depth (km)")
        if hLst:
            axs[1].legend(handles=hLst, loc="lower right", ncol=1)
        if title:
            fig.suptitle(title)
        _maybe_savefig(fig, outpath)

    return fig, axs


def plot_secfunc(
    data: dict,
    *,
    title: Optional[str] = None,
    ax: Optional[Axes] = None,
    outpath: Optional[PathLike] = None,
):
    """
    Plot the real and imaginary columns of secular function samples.

    :param    data:               One dictionary from the list returned by
                                  :func:`read_secfunc <pygrt.io.read_secfunc>`
                                  (index the list before passing), or a mapping
                                  from panel title to such dictionaries
                                  (drawn side by side).
    :param    title:              Panel title when ``data`` is a single dictionary.
    :param    ax:                 Existing matplotlib Axes. Only valid for a single dataset.
    :param    outpath:            If given, save the figure to this path.

    :return:
            - **fig** -                        matplotlib.Figure object
            - **axs** -                        tuple of matplotlib.Axes
    """
    def plot_on_ax(data: dict, ax: Axes, title: str):
        carr = np.asarray(data["c"])
        ax.plot(carr, np.asarray(data["real"]), "k-", lw=1, marker="o", ms=0, label="Real")
        ax.plot(carr, np.asarray(data["imag"]), "k--", lw=1, marker="o", ms=0, label="Imaginary")
        ax.set_xmargin(0)
        ax.set_xlabel("Phase velocity (km/s)")
        ax.set_ylabel("Secular function")
        if title:
            ax.set_title(title)
        ax.legend(loc="upper right", handletextpad=0.3, borderaxespad=0.3, labelspacing=0.2)

    if isinstance(data, (list, tuple)):
        raise TypeError("plot_secfunc() expects a dictionary; index the list returned by read_secfunc().")

    panels = _as_modal_panels(data, title, required=("c", "real", "imag"))
    fig, axs = _prepare_modal_axes(panels, ax, figsize=(5.0 * max(len(panels), 1), 3.0))
    for (panel_title, panel_data), axi in zip(panels, axs):
        plot_on_ax(panel_data, axi, panel_title)
    _maybe_savefig(fig, outpath)
    return fig, axs


def plot_sCoulomb_faults_geometry(input_path: PathLike, *, outpath: Optional[PathLike] = None):
    """
    Plot horizontal projection and 3D geometry of sCoulomb-format faults.

    Coordinates follow sCoulomb conventions: X east, Y north and depth downward, in km.
    Fault records are read using :func:`~pygrt.io.read_sCoulomb_faults`;
    row-end text is ignored when plotting.

    :param    input_path:  sCoulomb-format fault file with two header lines
    :param    outpath:     If given, save the figure to this path
    :return:              Figure and a tuple of horizontal and 3D Axes
    """
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection
    from matplotlib.ticker import MaxNLocator

    def fault_geometry(fault: dict) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """计算断层顶边、底边及其三维顶点"""

        east_begin, north_begin = fault["east_begin"], fault["north_begin"]
        east_end, north_end = fault["east_end"], fault["north_end"]
        dip, top, bot = fault["dip"], fault["top"], fault["bot"]
        if dip <= 0.0 or dip > 90.0:
            raise ValueError("fault dip must be in (0, 90]")
        if bot <= top:
            raise ValueError("fault bot must be greater than top")
        delta_east = east_end - east_begin
        delta_north = north_end - north_begin
        length = np.hypot(delta_east, delta_north)
        if length <= 0.0:
            raise ValueError("fault along-strike length must be positive")

        dip_rad = np.deg2rad(dip)
        horizontal_width = (bot - top) * np.cos(dip_rad) / np.sin(dip_rad)
        down_dip_shift = np.array([
            horizontal_width * delta_north / length,
            -horizontal_width * delta_east / length,
        ])

        top_edge = np.array([
            [east_begin, north_begin],
            [east_end, north_end],
        ])
        bottom_edge = top_edge + down_dip_shift
        projected = np.array([
            top_edge[0], top_edge[1], bottom_edge[1], bottom_edge[0],
        ])
        depths = np.array([top, top, bot, bot])
        vertices_3d = np.column_stack((projected, depths))
        return top_edge, bottom_edge, vertices_3d

    faults = read_sCoulomb_faults(input_path)
    geometries = [fault_geometry(fault) for fault in faults]
    projected = np.vstack([vertices[:, :2] for _, _, vertices in geometries])

    top_color = "#0072B2"
    bottom_color = "#D55E00"
    face_color = "#56B4E9"

    # 两幅图使用相同的水平范围，按投影的宽高比为左图分配宽度
    minimum, maximum = projected.min(axis=0), projected.max(axis=0)
    padding = 0.12 * max((maximum - minimum).max(), 1.0)
    xmin, ymin = minimum - padding
    xmax, ymax = maximum + padding
    map_width = np.clip(4.4 * (xmax - xmin) / (ymax - ymin), 3.0, 5.5)
    fig = plt.figure(figsize=(map_width + 6.1, 5.2), constrained_layout=True)
    grid = fig.add_gridspec(1, 2, width_ratios=(map_width, 5.3))
    ax_map = fig.add_subplot(grid[0])
    ax_3d = fig.add_subplot(grid[1], projection="3d")

    top_handles = []
    bottom_handles = []
    for index, (fault, geometry) in enumerate(zip(faults, geometries), start=1):
        top_edge, bottom_edge, vertices_3d = geometry
        top, bot = fault["top"], fault["bot"]
        polygon = vertices_3d[:, :2]

        ax_map.fill(
            polygon[:, 0], polygon[:, 1], color=face_color, alpha=0.18,
            zorder=1,
        )
        for top_point, bottom_point in zip(top_edge, bottom_edge):
            ax_map.plot(
                [top_point[0], bottom_point[0]],
                [top_point[1], bottom_point[1]],
                color="0.45", linestyle="--", linewidth=0.9, zorder=2,
            )
        top_handle, = ax_map.plot(
            top_edge[:, 0], top_edge[:, 1], "o-", color=top_color,
            linewidth=2.0, markersize=5.5,
            label=f"Fault {index} top ({top:g} km)", zorder=3,
        )
        bottom_handle, = ax_map.plot(
            bottom_edge[:, 0], bottom_edge[:, 1], "s--", color=bottom_color,
            linewidth=1.8, markersize=5.0,
            label=f"Fault {index} bottom ({bot:g} km)", zorder=4,
        )
        top_handles.append(top_handle)
        bottom_handles.append(bottom_handle)

        ax_3d.add_collection3d(Poly3DCollection(
            [vertices_3d], facecolors=face_color, edgecolors="0.25",
            linewidths=1.0, alpha=0.55,
        ))
        top_vertices = vertices_3d[:2]
        bottom_vertices = vertices_3d[2:][::-1]
        ax_3d.plot(
            top_vertices[:, 0], top_vertices[:, 1], top_vertices[:, 2],
            "o-", color=top_color, linewidth=2.0, markersize=4.5,
            label=f"Fault {index} top ({top:g} km)",
        )
        ax_3d.plot(
            bottom_vertices[:, 0], bottom_vertices[:, 1], bottom_vertices[:, 2],
            "s--", color=bottom_color, linewidth=1.8, markersize=4.0,
            label=f"Fault {index} bottom ({bot:g} km)",
        )
        for top_point, bottom_point in zip(top_vertices, bottom_vertices):
            ax_3d.plot(
                [top_point[0], bottom_point[0]],
                [top_point[1], bottom_point[1]],
                [top_point[2], bottom_point[2]],
                color="0.35", linestyle="--", linewidth=0.8,
            )

    ax_map.set_title("Horizontal projection")
    ax_map.set_xlabel("East (km)")
    ax_map.set_ylabel("North (km)")
    ax_map.set_aspect("equal")
    ax_map.grid(linewidth=0.4, alpha=0.6)
    ax_map.set_xlim(xmin, xmax)
    ax_map.set_ylim(ymin, ymax)
    ax_map.legend(handles=top_handles + bottom_handles, loc="best", fontsize=8)

    depth_max = max(fault["bot"] for fault in faults)
    ax_3d.set_title("3D finite-fault geometry")
    ax_3d.set_xlabel("East (km)", labelpad=8)
    ax_3d.set_ylabel("North (km)", labelpad=8)
    ax_3d.set_zlabel("Depth (km)", labelpad=8)
    ax_3d.set_xlim(xmin, xmax)
    ax_3d.set_ylim(ymin, ymax)
    ax_3d.set_zlim(0.0, max(depth_max * 1.12, 1.0))
    ax_3d.invert_zaxis()
    ax_3d.yaxis.set_major_locator(MaxNLocator(nbins=3))
    # 三维图靠左放置，为右侧的深度轴标签留出空间
    ax_3d.set_aspect("equal", anchor="W")
    ax_3d.set_box_aspect(ax_3d.get_box_aspect(), zoom=0.86)
    ax_3d.view_init(elev=24.0, azim=-58.0)
    ax_3d.legend(loc="upper left", fontsize=8)

    _maybe_savefig(fig, outpath)
    return fig, (ax_map, ax_3d)


def get_anatolia_cmap():
    """
    Return the Coulomb Anatolia colormap, from blue through white to red.

    Colors follow the Coulomb_anatolia.cpt palette used in the gallery.
    The midpoint is white, suitable for symmetric ranges around zero.

    :return:  A Matplotlib LinearSegmentedColormap
    """
    from matplotlib.colors import LinearSegmentedColormap

    # 内嵌 CPT 的 RGB 节点，使色标不依赖外部文件
    colors = np.array([
        (54, 39, 253), (55, 48, 253), (55, 57, 253),
        (56, 66, 253), (56, 74, 253), (57, 83, 253),
        (57, 92, 253), (58, 101, 253), (59, 110, 253),
        (59, 119, 253), (60, 128, 253), (60, 137, 253),
        (61, 145, 254), (61, 154, 254), (62, 163, 254),
        (62, 172, 254), (63, 181, 254), (64, 190, 254),
        (64, 199, 254), (65, 208, 254), (65, 216, 254),
        (66, 225, 254), (66, 234, 254), (67, 243, 254),
        (91, 245, 254), (114, 246, 254), (137, 247, 254),
        (161, 249, 255), (184, 251, 255), (208, 252, 255),
        (231, 253, 255), (255, 255, 255), (255, 253, 233),
        (255, 251, 211), (254, 249, 189), (254, 247, 167),
        (254, 245, 145), (253, 243, 123), (253, 241, 101),
        (253, 239, 79), (252, 229, 76), (252, 218, 74),
        (251, 208, 71), (250, 197, 69), (250, 187, 66),
        (249, 177, 64), (248, 166, 61), (248, 156, 59),
        (247, 145, 56), (246, 135, 54), (246, 125, 51),
        (245, 114, 49), (245, 104, 46), (244, 94, 44),
        (243, 83, 41), (243, 73, 39), (242, 62, 36),
        (241, 52, 34), (241, 42, 31), (240, 31, 29),
        (239, 21, 26), (239, 10, 24), (238, 0, 21),
    ], dtype=float) / 255.0
    return LinearSegmentedColormap.from_list("anatolia", colors, N=257)


def plot_static_displacement(
    data: dict, *, src_fault: Optional[PathLike] = None, title: Optional[str] = None,
    clim_ratio: float = 0.5, outpath: Optional[PathLike] = None,
):
    """
    Quickly inspect static ZNE displacement on a horizontal grid or at arbitrary points.

    Color shows vertical displacement and arrows show horizontal displacement.
    This is a quick auxiliary plot using the Anatolia colormap.
    Color limits are ±clim_ratio times the maximum absolute vertical displacement.
    Values outside this symmetric range saturate at the endpoint colors.
    For nonzero horizontal displacement, a reference arrow above the axes uses
    Matplotlib's automatic quiver scale, with a length of 1 cm or a multiple of 10 cm.

    :param    data:       Variable dictionary from :func:`~pygrt.io.read_nc_variables`, with ZNE components
    :param    src_fault:  Optional sCoulomb fault file whose top edges are drawn in black
    :param    title:      Optional plot title
    :param    clim_ratio: Color-range fraction of the maximum absolute vertical displacement, in (0, 1]
    :param    outpath:    If given, save the figure to this path
    :return:             Figure and Axes
    """
    north, east = data["north"], data["east"]
    z, n, e = data["Z"], data["N"], data["E"]
    if not np.isfinite(clim_ratio) or not 0 < clim_ratio <= 1:
        raise ValueError("clim_ratio must be finite and in (0, 1].")
    maximum = max(float(np.max(np.abs(z))) * clim_ratio, np.finfo(float).eps)
    vmin, vmax = -maximum, maximum
    cmap = get_anatolia_cmap()
    below, above = np.min(z) < vmin, np.max(z) > vmax
    extend = ("both" if below else "max") if above else ("min" if below else "neither")
    fig, ax = plt.subplots(constrained_layout=True)

    # 网格与任意点共用坐标约定，超出色标范围的值饱和显示
    if np.ndim(z) == 2:
        mesh = ax.pcolormesh(east, north, z, cmap=cmap, vmin=vmin, vmax=vmax, shading="auto")
    elif np.ndim(z) == 1:
        mesh = ax.scatter(east, north, c=z, s=180, cmap=cmap, vmin=vmin, vmax=vmax, linewidths=0.0)
    else:
        raise ValueError("Displacement must be a horizontal grid or a one-dimensional point array.")
    quiver = None
    if np.any(np.hypot(e, n) > 0):
        quiver = ax.quiver(east, north, e, n, color="black", angles="xy", scale_units="xy", scale=None, width=0.003)
    if src_fault is not None:
        edges = np.loadtxt(src_fault, skiprows=2, usecols=(1, 2, 3, 4), ndmin=2)
        for x0, y0, x1, y1 in edges:
            ax.plot([x0, x1], [y0, y1], color="black", lw=3)
    ax.set_xlabel("East (km)")
    ax.set_ylabel("North (km)")
    ax.set_aspect("equal")
    ax.grid(lw=0.4)
    if title:
        ax.set_title(title, pad=38)

    # 按地图比例调整画布，为右侧色标和上方参考箭头留出空间
    ratio = np.clip(ax.get_data_ratio(), 0.5, 2.0)
    fig.set_size_inches(1.5 + 5.5 / max(ratio, 1.0), 1.0 + 5.5 * min(ratio, 1.0))
    fig.colorbar(mesh, ax=ax, label="Vertical displacement Z (cm)", shrink=0.8, pad=0.025, aspect=25, extend=extend)

    if quiver is not None:
        # 首次绘制后才能取得自动 scale，参考箭头以约 15% 的图幅宽度为目标
        fig.canvas.draw()
        target = 0.15 * abs(np.diff(ax.get_xlim())[0]) * quiver.scale
        reference = max(1.0, 10.0 * np.floor(target / 10.0 + 0.5))
        ax.quiverkey(quiver, 0.78, 1.04, reference, "", coordinates="axes", labelpos="E")
        # 单独的文字参与布局与裁切，避免图外的参考标注被 tight 保存方式截掉
        ax.text(0.80, 1.04, f"{reference:g} cm", transform=ax.transAxes, va="center")

    _maybe_savefig(fig, outpath)
    return fig, ax


def plot_static_coulomb(
    data: dict, *, src_fault: Optional[PathLike] = None, clim_ratio: float = 0.5, outpath: Optional[PathLike] = None,
):
    """
    Quickly inspect shear, normal and Coulomb stress changes on a horizontal grid, in MPa.

    This is a quick auxiliary plot using a shared Anatolia color scale.
    Color limits are ±clim_ratio times the maximum absolute stress across all three components.
    Values outside this symmetric range saturate at the endpoint colors.
    The colorbar shows arrows at both ends if any value exceeds the range.

    :param    data:       Variable dictionary from :func:`~pygrt.io.read_nc_variables` after static Coulomb calculation
    :param    src_fault:  Optional sCoulomb fault file whose top edges are drawn in black
    :param    clim_ratio: Shared color-range fraction of the maximum absolute stress, in (0, 1]
    :param    outpath:    If given, save the figure to this path
    :return:             Figure and a tuple of three Axes
    """
    names = ("tau_s", "sigma_n", "coulomb")
    titles = ("Shear Stress Change", "Normal Stress Change", "Coulomb Stress Change")
    values = [np.asarray(data[name]) * 1e-7 for name in names]
    if not np.isfinite(clim_ratio) or not 0 < clim_ratio <= 1:
        raise ValueError("clim_ratio must be finite and in (0, 1].")
    peak = max(float(np.max(np.abs(value))) for value in values)
    maximum = max(peak * clim_ratio, np.finfo(float).eps)
    vmin, vmax = -maximum, maximum
    cmap = get_anatolia_cmap()
    extend = "both" if peak > maximum else "neither"
    fig, axes = plt.subplots(1, 3, sharey=True, constrained_layout=True)
    edges = None if src_fault is None else np.loadtxt(src_fault, skiprows=2, usecols=(1, 2, 3, 4), ndmin=2)

    # 将 dyn/cm² 转为 MPa，三个分量使用共同的色标范围
    for ax, value, title in zip(axes, values, titles):
        mesh = ax.pcolormesh(data["east"], data["north"], value, cmap=cmap, vmin=vmin, vmax=vmax, shading="auto")
        if edges is not None:
            for x0, y0, x1, y1 in edges:
                ax.plot([x0, x1], [y0, y1], color="black", lw=3)
        ax.set_title(title)
        ax.set_xlabel("East (km)")
        ax.set_aspect("equal")
    axes[0].set_ylabel("North (km)")

    # 按等比例地图的宽高调整画布，给标题、坐标轴和底部色标留出空间
    fig.set_size_inches(11, 1.6 + 3.4 * min(axes[0].get_data_ratio(), 2.0))
    fig.colorbar(mesh, ax=axes, orientation="horizontal", label="MPa", shrink=0.5, pad=0.025, aspect=25, extend=extend)
    _maybe_savefig(fig, outpath)
    return fig, tuple(axes)


def _gcap_beachball(ax: Axes, solution: dict, xy: tuple[float, float], size: float, color: str, rays=()):
    """以点为单位绘制沙滩球，避免不同坐标轴比例和导出分辨率改变球形"""
    from matplotlib.offsetbox import AnnotationBbox, DrawingArea
    from obspy.imaging.mopad_wrapper import beach

    angles = [float(solution[key]) for key in ("strike", "dip", "rake")]
    box = DrawingArea(size, size)
    radius = size / 2
    box.add_artist(beach(angles, xy=(radius, radius), width=size, facecolor=color, linewidth=0.6))

    # 与 MoPaD 一致的下半球等角投影，上行射线取对跖点，方位角从北顺时针量起
    for azimuth, takeoff in rays:
        if not 0 <= takeoff <= 180:
            continue
        if takeoff > 90:
            azimuth += 180
            takeoff = 180 - takeoff
        r = radius * math.tan(math.radians(takeoff) / 2)
        az = math.radians(azimuth)
        x = radius + r * math.sin(az)
        y = radius + r * math.cos(az)
        box.add_artist(Line2D([x], [y], marker="x", color="red", markersize=3.2, markeredgewidth=0.5))
    ax.add_artist(AnnotationBbox(box, xy, frameon=False, pad=0))
    return angles


def plot_gcap_depth(input_path: PathLike, *, ax: Optional[Axes] = None, outpath: Optional[PathLike] = None):
    """
    Plot the gcap depth-error curve and double-couple solutions using ObsPy.

    Values below each mechanism give the normalized residual energy and moment magnitude.
    Depths without a valid solution are skipped.

    :param    input_path:    gcap output directory containing ``depths.dat``.
    :param    ax:            Existing matplotlib Axes. If omitted, create a new figure.
    :param    outpath:       If given, save the figure to this file path.

    :return:                 Figure and Axes.
    """
    solutions = [row for row in _read_gcap_table(Path(input_path) / "depths.dat") if np.isfinite(float(row["error"]))]
    if not solutions:
        raise ValueError(f"No valid gcap solution in {input_path}")

    if ax is None:
        _, ax = plt.subplots(layout="constrained")
    depths = [float(row["depth_km"]) for row in solutions]
    errors = [float(row["error"]) for row in solutions]
    ax.plot(depths, errors, color="0.55", lw=1)
    ax.set_xlabel("Depth (km)")
    ax.set_ylabel("Error")

    # 自动缩放时为沙滩球和两行标注留出空白
    ax.margins(x=0.08, y=0.2)
    for row, depth, error in zip(solutions, depths, errors):
        _gcap_beachball(ax, row, (depth, error), 21, "#193a54")
        ax.annotate(f"{error:.3g}\n{row['Mw']}", (depth, error), xytext=(0, -14), textcoords="offset points", ha="center", va="top", fontsize=9)

    _maybe_savefig(ax.figure, outpath)
    return ax.figure, ax


def plot_gcap_fit(
    input_path: PathLike,
    depth: Optional[float] = None,
    *,
    outpath: Optional[PathLike] = None,
):
    """
    Plot the observed (black) and aligned synthetic (red) gcap waveforms using ObsPy.

    The header reports the selected solution, its normalized residual energy
    (Error), variance reduction (VR) and the Pnl and surface-wave passbands recorded
    in ``segments.dat``. If P-wave takeoff angles are available, red crosses show
    the fitted stations on the lower focal hemisphere.

    Each station has separate time scales for Pnl and surface waves. The first column
    shows station name, distance (km), azimuth (degrees) and window lengths (s).
    Each trace pair is labelled with its time shift (s) and correlation coefficient
    scaled by 100 and rounded to the nearest integer.

    :param    input_path:    gcap output directory containing the result tables and SAC files.
    :param    depth:         Source depth in km. If omitted, plot the best solution.
    :param    outpath:       If given, save the figure to this file path.

    :return:                 Figure and a 2D array of Axes including the header row.
    """
    from obspy import read

    root = Path(input_path)
    solutions = list(_read_gcap_table(root / "depths.dat"))
    if depth is None:
        solution = next((row for row in solutions if row["best"] == "1"), None)
    else:
        # 先选最近的离散深度，再按 GRT_ISCLOSE 的容差检查，避免误选相邻深度
        depth = float(depth)
        solution = min(solutions, key=lambda row: abs(float(row["depth_km"]) - depth), default=None)
        if solution is None or not math.isclose(float(solution["depth_km"]), depth, rel_tol=1e-6, abs_tol=1e-5):
            raise ValueError(f"No matching gcap depth for {depth:g} km in {root}")
    if solution is None:
        raise ValueError(f"No best gcap solution in {root}")
    if not np.isfinite(float(solution["error"])):
        raise ValueError(f"No valid gcap solution at {solution['depth_km']} km in {root}")

    # 按深度原文匹配波形段
    label = solution["depth_km"]
    stations = {}
    segment_path = root / "segments.dat"
    for row in _read_gcap_table(segment_path):
        if row["depth_km"] == label and row["status"] == "used":
            stations.setdefault(row["station"], {})[row["segment"]] = row
    if not stations:
        raise ValueError(f"No fitted segments at {label} km in {root}")

    def plot_pair(ax: Axes, row: dict):
        """观测和合成波形共用振幅尺度，按实际起点差和最佳时移对齐"""
        for key, delay, color in (("obs", 0, "black"), ("syn", float(row["delay_s"]), "red")):
            trace = read(str(root / row[key]), format="SAC")[0]
            ax.plot(trace.times() + delay, trace.data, color=color, lw=0.8)
        text = f"{float(row['shift_s']):+.1f} / {float(row['cc']):.0f}"
        ax.text(0.5, -0.09, text, transform=ax.transAxes, ha="center", va="top", fontsize=9)

    # 固定列序和每行高度，未参与拟合的分量保留空位
    components = ("Pnl.Z", "Pnl.R", "Surf.Z", "Surf.R", "Surf.T")
    fig, axes = plt.subplots(len(stations) + 1, 6, figsize=(8.6, 1.35 + 0.84 * len(stations)), layout="constrained")
    for ax in axes.flat:
        ax.set_axis_off()

    # 每个参与拟合的台站仅投影一次，旧结果缺少出射角时只绘制震源机制
    station_info = (next(iter(segments.values())) for segments in stations.values())
    rays = [(float(row["az_deg"]), float(row.get("p_takeoff_deg", "nan"))) for row in station_info]
    header = axes[0, 0]
    center = (0.5, 0.5)
    angles = _gcap_beachball(header, solution, center, 54, "black", rays)
    sdr = "    ".join(f"{name} {value:g}\N{DEGREE SIGN}" for name, value in zip(("Strike", "Dip", "Rake"), angles))
    summary = (
        f"{sdr}     Depth {label} km     $M_w$ {solution['Mw']}     $M_0$ {float(solution['M0_dyne_cm']):.3g} dyn cm\n"
        f"Error {float(solution['error']):.3g}     VR {solution['VR_percent']}%"
    )
    bands = _read_gcap_bands(segment_path)
    if bands:
        summary += f"     Pnl: {bands[0]}     Surf: {bands[1]}"
    text = header.annotate(summary, center, xytext=(36, 0), textcoords="offset points", va="center", linespacing=1.4, fontsize=9)
    text.set_in_layout(False)

    for ax, name in zip(axes[1, 1:], components):
        ax.set_title(name.replace(".", "-"), fontsize=10.5, pad=4)

    for panels, (station, segments) in zip(axes[1:], stations.items()):
        # 每行的 Pnl 和面波分别共享时间轴，范围由观测和对齐后的合成波形共同决定
        panels[2].sharex(panels[1])
        panels[4].sharex(panels[3])
        panels[5].sharex(panels[3])
        for ax, name in zip(panels[1:], components):
            if name in segments:
                plot_pair(ax, segments[name])

        lengths = {}
        for wave in ("Pnl", "Surf"):
            durations = [float(row["duration_s"]) for name, row in segments.items() if name.startswith(wave)]
            lengths[wave] = f"{max(durations):g}" if durations else "-"
        info = next(iter(segments.values()))
        panels[0].text(0.5, 0.74, station, ha="center", va="center", fontsize=10.5)
        text = f"{info['dist_km']} km / {info['az_deg']}\N{DEGREE SIGN}\nPnl {lengths['Pnl']}   Surf {lengths['Surf']}"
        panels[0].text(0.5, 0.22, text, ha="center", va="center", linespacing=1.5, fontsize=9)

    _maybe_savefig(fig, outpath)
    return fig, axes
