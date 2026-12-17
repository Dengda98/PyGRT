"""
    :file:     pymod.py  
    :author:   Zhu Dengda (zhudengda@mail.iggcas.ac.cn)  
    :date:     2024-07-24  

    该文件包括 Python 端使用的基于文件的模型 :class:`PyModel1D`

"""

from __future__ import annotations

import os
import warnings
from ctypes import c_size_t, cast, c_void_p
from pathlib import Path
from typing import Any, Dict, Iterable, Optional, Sequence, Union

import numpy as np
import numpy.ctypeslib as npct
from numpy.typing import NDArray

from .cli import _dynamic_geometry_options, _format_reference_point, _resolve_rcv_points, _temporary_array_option, format_float, format_range, run_grt


PathLike = Union[str, os.PathLike]
FloatOrSequence = Union[float, Sequence[float], NDArray[np.floating[Any]]]
IntOrSequence = Union[int, Sequence[int], NDArray[np.integer[Any]]]

def _normalize_float_array(
    values: FloatOrSequence,
    name: str,
) -> np.ndarray:
    """
    将标量或一维浮点序列规范为 float64 数组

    标量输入保持为 0 维数组，序列输入保持为 1 维数组
    """
    if isinstance(values, (str, bytes)):
        raise TypeError(f"{name} must be a float or a 1-D sequence of floats, not a string.")
    arr = np.asarray(values, dtype=np.float64)
    if arr.ndim == 0:
        arr = np.asarray(arr, dtype=np.float64)
    elif arr.ndim == 1:
        arr = np.ascontiguousarray(arr, dtype=np.float64)
    else:
        raise ValueError(f"{name} must be a scalar or a 1-D sequence of floats.")

    if arr.size == 0:
        raise ValueError(f"{name} must not be empty.")
    if np.any(arr < 0.0):
        raise ValueError(f"{name} must be nonnegative.")
    if arr.size > 1 and not np.all(np.diff(arr) > 0.0):
        raise ValueError(f"{name} must be strictly ascending when multiple values are given.")
    return arr


def _format_slash_option(
    values: FloatOrSequence,
    name: str,
    allowed_sizes: Sequence[int],
    *,
    kind: str,
    period: bool = False,
    signed: bool = False,
) -> str:
    """将标量或起止(/间隔)序列格式化为斜杠分隔的 CLI 值

    ``kind`` 只用于报错信息中的物理量名称，例如 frequency、period、depth
    ``period`` 为真时在末尾附加 ``+p``
    """
    if isinstance(values, (str, bytes)):
        raise TypeError(f"{name} must be a float or a 1-D sequence of floats, not a string.")
    arr = np.asarray(values, dtype=np.float64)
    if arr.ndim > 1:
        raise ValueError(f"{name} must be a scalar or a 1-D sequence of floats.")
    arr = np.atleast_1d(arr)
    if arr.size not in allowed_sizes:
        sizes = ", ".join(str(size) for size in allowed_sizes)
        raise ValueError(f"{name} must contain {sizes} value(s).")

    # 频率和周期单值必须为正，区间起点可为 0；深度的边界限制交由读取模型后的 C 接口检查
    if arr.size == 1:
        if not signed and arr[0] <= 0.0:
            raise ValueError(f"{name} must contain a positive {kind}.")
    else:
        if not signed and (arr[0] < 0.0 or arr[1] <= 0.0):
            raise ValueError(f"{name} must contain a nonnegative start and positive end {kind}.")
        if arr[0] > arr[1]:
            raise ValueError(f"{name} start must not exceed its end.")
        if arr.size == 3 and arr[2] <= 0.0:
            raise ValueError(f"{name} interval must be positive.")

    option = "/".join(format_float(float(value)) for value in arr)
    if period:
        option += "+p"
    return option


def _format_freqs_or_periods_option(
    freqs: Optional[FloatOrSequence],
    periods: Optional[FloatOrSequence],
    allowed_sizes: Sequence[int] = (1, 3),
    required: bool = False,
) -> Optional[str]:
    """将互斥的 freqs / periods 格式化为 ``-F`` 的值"""
    if freqs is not None and periods is not None:
        raise ValueError("freqs and periods are mutually exclusive.")
    if freqs is not None:
        return _format_slash_option(freqs, "freqs", allowed_sizes, kind="frequency")
    if periods is not None:
        return _format_slash_option(periods, "periods", allowed_sizes, kind="period", period=True)
    if required:
        raise ValueError("Either freqs or periods is required.")
    return None


def _format_mode_option(values: IntOrSequence, name: str = "modes") -> str:
    """将阶数选择格式化为 ``-N`` 的值"""
    if isinstance(values, (str, bytes)):
        raise TypeError(f"{name} must be an integer or a 1-D sequence of integers, not a string.")
    try:
        arr = np.asarray(values, dtype=np.float64)
    except (TypeError, ValueError):
        raise TypeError(f"{name} must be an integer or a 1-D sequence of integers.") from None
    if arr.ndim > 1:
        raise ValueError(f"{name} must be an integer or a 1-D sequence of integers.")
    arr = np.atleast_1d(arr)
    if arr.size not in {1, 2, 3}:
        raise ValueError(f"{name} must contain one, two or three values.")
    if not np.all(arr == np.floor(arr)):
        raise ValueError(f"{name} must contain integers.")

    modes = [int(value) for value in arr]
    if modes[0] < 0 or (len(modes) > 1 and modes[1] < 0):
        raise ValueError(f"{name} must be nonnegative.")
    if len(modes) > 1 and modes[0] > modes[1]:
        raise ValueError(f"{name} start must not exceed its end.")
    if len(modes) == 3 and modes[2] <= 0:
        raise ValueError(f"{name} interval must be positive.")
    return "/".join(str(mode) for mode in modes)


def _normalize_integer(value: int, name: str, minimum: int = 0) -> int:
    """规范化一个 CLI 整数参数"""
    if isinstance(value, bool):
        raise TypeError(f"{name} must be an integer.")
    try:
        number = float(value)
    except (TypeError, ValueError):
        raise TypeError(f"{name} must be an integer.") from None
    if number != np.floor(number):
        raise ValueError(f"{name} must be an integer.")
    number = int(number)
    if number < minimum:
        raise ValueError(f"{name} must be at least {minimum}.")
    return number


def _nthreads_option(nthreads: Optional[int]) -> Optional[str]:
    """将线程数格式化为 CLI ``-P`` 选项，``None`` 表示使用全部核心"""
    if nthreads is None:
        return None
    return f"-P{_normalize_integer(nthreads, 'nthreads', minimum=1)}"


def _ensure_parent(path: PathLike) -> None:
    """确保输出文件的父目录存在"""
    Path(path).parent.mkdir(parents=True, exist_ok=True)


class PyModel1D:
    """
    File-based 1D layered model for GRT calculations.

    Typical workflow:

    1. Create :class:`PyModel1D` with the Green's function path(s) actually needed
       (``grn`` and/or ``stgrn``) and optional ``modelpath``.
    2. Compute modal dispersion, receiver functions and Green's functions with
       :meth:`eigenv`, :meth:`eigenfn`, :meth:`modsum`, :meth:`rcvfn`,
       :meth:`greenfn` or :meth:`static_greenfn` (the required paths depend on
       the method).
    3. Synthesize waveforms or static fields with :meth:`syn` or
       :meth:`static_syn` (only the corresponding GF path is required).
    """

    def __init__(
        self,
        *,
        grn: Optional[PathLike] = None,
        stgrn: Optional[PathLike] = None,
        modelpath: Optional[PathLike] = None,
        topbound: str = "free",
        botbound: str = "halfspace",
    ):
        """
        Create a file-based 1D layered model handle.

        The model file is a plain text table. Each row is one layer in the form
        ``thickness(km)  Vp(km/s)  Vs(km/s)  Rho(g/cm^3)  [Qp  Qs]``.
        A zero thickness marks a half-space bottom layer.

        All arguments must be passed by keyword. ``grn`` / ``stgrn`` / ``modelpath``
        are optional at construction; methods that need them raise if missing.

        :param    grn:                Root directory for dynamic Green's functions.
        :param    stgrn:              NetCDF file path for static Green's functions.
        :param    modelpath:          Path to the layered model file. Required by
                                      :meth:`eigenv`, :meth:`greenfn`, :meth:`synnoise`
                                      and :meth:`static_greenfn`. Travel-time
                                      calculations also need it, unless a per-call
                                      ``modelpath`` is passed to :meth:`travt`.
        :param    topbound:           Top boundary condition. One of ``free``, ``rigid`` and ``halfspace``.
        :param    botbound:           Bottom boundary condition. One of ``free``, ``rigid`` and ``halfspace``.
        """
        if topbound not in {"free", "rigid", "halfspace"}:
            raise ValueError(f"Unsupported topbound={topbound}.")
        if botbound not in {"free", "rigid", "halfspace"}:
            raise ValueError(f"Unsupported botbound={botbound}.")

        self.topbound = topbound
        self.botbound = botbound
        self.modelpath: Optional[str] = None
        self.grn: Optional[str] = None
        self.stgrn: Optional[str] = None

        if modelpath is not None:
            self.modelpath = str(Path(modelpath))
            if not Path(self.modelpath).is_file():
                raise FileNotFoundError(f"Model file does not exist: {self.modelpath}")

        if grn is not None:
            target = Path(grn)
            target.mkdir(parents=True, exist_ok=True)
            self.grn = str(target)

        if stgrn is not None:
            target = Path(stgrn)
            target.parent.mkdir(parents=True, exist_ok=True)
            self.stgrn = str(target)

    def travt(
        self,
        *,
        depsrc: float,
        deprcv: float,
        dists: FloatOrSequence,
        modelpath: Optional[PathLike] = None,
    ):
        r"""
        Compute first-arrival P- and S-wave travel times.

        Calls the C routine ``grt_compute_travt1d_from_file``, which reads the
        layered model and evaluates travel times at the given source/receiver
        depths and epicentral distances. All arguments must be passed by keyword.

        :param    depsrc:            Source depth in km.
        :param    deprcv:            Receiver depth in km.
        :param    dists:             Epicentral distance(s) in km. A scalar or a
                                     strictly ascending sequence of distances.
        :param    modelpath:         Model file for this call only. If omitted, uses
                                     ``self.modelpath``. If both are set and differ,
                                     a warning is issued and ``self.modelpath`` is not changed.
                                     Required when ``self.modelpath`` is unset.

        :return: ``(travtP, travtS)`` in s. For a scalar distance both are floats;
                 for multiple distances both are NumPy arrays of shape ``(n,)``.
        """
        from .c_interfaces import C_grt_compute_travt1d_from_file, C_grt_free, PREAL

        if depsrc < 0 or deprcv < 0:
            raise ValueError("Source and receiver depths must be nonnegative.")

        if modelpath is not None:
            use_model = str(Path(modelpath))
            if not Path(use_model).is_file():
                raise FileNotFoundError(f"Model file does not exist: {use_model}")
            if self.modelpath is not None:
                warnings.warn(
                    f"travt uses temporary modelpath={use_model!r}; "
                    f"instance modelpath={self.modelpath!r} is unchanged.",
                    UserWarning,
                    stacklevel=2,
                )
        else:
            if self.modelpath is None:
                raise RuntimeError("Pass modelpath= to travt() or set it in PyModel1D(...).")
            use_model = self.modelpath

        # 标量震中距返回 float，序列返回长度为 n 的数组
        distances = _normalize_float_array(dists, "dists")
        single = (distances.ndim == 0)
        distances = np.atleast_1d(distances)

        carr = C_grt_compute_travt1d_from_file(
            use_model.encode("utf-8"),
            float(depsrc),
            float(deprcv),
            distances.ctypes.data_as(PREAL),
            c_size_t(distances.size),
        )
        if cast(carr, c_void_p).value is None:
            raise RuntimeError(f"Failed to compute travel times for model {use_model}.")

        arr = npct.as_array(carr, shape=(distances.size, 2)).copy()
        C_grt_free(carr)

        if single:
            return float(arr[0, 0]), float(arr[0, 1])
        return arr[:, 0].copy(), arr[:, 1].copy()

    def compute_travt1d(self, *args, **kwargs):
        """Legacy interface renamed to :meth:`travt`; calling it raises an error."""
        raise RuntimeError("compute_travt1d() has been renamed to travt(); use travt() instead.")

    def eigenv(
        self,
        *,
        wtype: str,
        freqs: Optional[FloatOrSequence] = None,
        periods: Optional[FloatOrSequence] = None,
        phase_path: Optional[PathLike] = None,
        max_order: Optional[int] = None,
        all_modes: bool = False,
        use_opt: bool = True,
        build_iref: bool = False,
        secular_freq: Optional[float] = None,
        cmin: Optional[float] = None,
        cmax: Optional[float] = None,
        iref: Optional[int] = None,
        ctrl_kw: Optional[Dict[str, float]] = None,
        nthreads: Optional[int] = None,
        print_log: bool = True,
    ):
        r"""
        Compute surface-wave phase-velocity dispersion with ``grt eigenv``.

        The ordinary workflow requires ``modelpath`` in the constructor and
        writes a NetCDF dispersion file to ``phase_path``. Set ``secular_freq``
        to print secular function samples. Omit ``freqs``, ``periods`` and
        ``phase_path`` in this mode.
        Boundary conditions follow ``topbound`` and ``botbound`` in the constructor.
        A finite bottom lies at the top of the last model row; that row's material is ignored.
        With an upper halfspace, the first row's thickness locates its lower interface.
        Search control ``vgap`` applies only to GRT.
        ``thrd`` also controls reference-layer acceptance with ``build_iref``.
        All arguments must be passed by keyword.

        :param    wtype:           Surface-wave type, ``"R"`` for Rayleigh or
                                   ``"L"`` for Love.
        :param    freqs:           One frequency, or ``(f1, f2, df)`` in Hz.
                                   Mutually exclusive with ``periods``.
        :param    periods:         One period, or ``(T1, T2, dT)`` in s.
                                   Mutually exclusive with ``freqs``.
        :param    phase_path:      Output NetCDF dispersion path for ordinary mode.
        :param    max_order:       Maximum mode order. ``None`` leaves ``-N``
                                   unspecified and computes the fundamental mode.
        :param    all_modes:       If true, pass bare ``-N`` and compute as many
                                   modes as possible. Mutually exclusive with
                                   ``max_order``.
        :param    use_opt:         Use Fast Delta Matrix secular functions for both
                                   Rayleigh and Love waves (default true).
                                   By default, the Love-wave search also uses
                                   Sturm-Liouville node counts to determine how many zeros
                                   lie in each interval, then refines the zeros of the same
                                   secular function.
                                   False selects the GRT secular function.
        :param    build_iref:      Build and save GRT reference-layer indices (CLI ``-I``,
                                   NetCDF ``ciref``) for optimized searches. Default false.
                                   GRT searches always save indices. Enable this for optimized
                                   searches to avoid rebuilding indices in repeated eigenfn/modsum runs.
        :param    secular_freq:    Debug frequency in Hz. When set, pass ``-X``
                                   instead of ``-F`` and ``-C``.
        :param    cmin:            Lower phase-velocity search bound in km/s.
        :param    cmax:            Upper phase-velocity search bound in km/s.
                                   Required with ``cmin`` for two finite ends, except for Love waves in fluid models.
                                   Halfspace boundaries limit the range to trapped modes.
        :param    iref:            Zero-based model layer for GRT secular-function output.
                                   Requires ``secular_freq`` and ``use_opt=False``.
        :param    ctrl_kw:         Optional dict of search-control parameters
                                   for ``-T``. Allowed keys are ``tol``,
                                   ``cgap``, ``thrd``, ``vgap`` and ``dc``.
                                   ``tol``, ``cgap``, ``thrd`` and ``vgap`` are
                                   decimal exponents of the CLI thresholds
                                   (``tol=3`` means :math:`10^{-3}`), while
                                   ``dc`` selects fixed-interval sampling in km/s,
                                   without adaptive refinement or inserted layer velocities.
                                   Fast Delta Matrix searches with ``dc`` use sign changes
                                   on the grid to bracket roots for both wave types.
                                   ``dc`` also controls the sampling in debug output.
                                   ``tol`` defaults to 2 for Fast Delta Matrix and 3 for GRT.
                                   Larger values refine more densely.
                                   ``cgap`` defaults to 9 for Fast Delta Matrix and 7 for GRT.
                                   ``thrd`` defaults to 4 and also sets the reference-layer
                                   acceptance threshold when ``build_iref`` is true.
                                   Fast Delta Matrix root refinement uses an interval
                                   tolerance of :math:`10^{-12}\max(1,c)`.
                                   Adaptive sampling starts from an empirical root-count
                                   estimate. The default Fast Delta Matrix Love-wave
                                   search uses node counts to determine the intervals.
        :param    nthreads:        Number of OpenMP threads. ``None`` uses all
                                   cores (CLI ``-P``).
        :param    print_log:       If false, suppress command output and
                                   capture it on failure. Warnings and
                                   diagnostics from ``grt`` are still printed.

        :return: ``None``. The dispersion file is written to ``phase_path`` in
                 ordinary mode.
        """
        def format_ctrl_option(ctrl_kw: Optional[Dict[str, float]]) -> Optional[str]:
            """将搜根控制参数格式化为 ``-T`` 选项"""
            if ctrl_kw is None:
                return None
            if not isinstance(ctrl_kw, dict):
                raise TypeError("ctrl_kw must be a dict.")

            # CLI -T 中 tol/cgap/thrd/vgap 表示 10^{-x} 的指数
            # dc 表示等间隔搜根的相速度步长 (km/s)
            ctrl_keys = {
                "tol": "t",
                "cgap": "c",
                "thrd": "r",
                "vgap": "v",
                "dc": "u",
            }
            unknown = [key for key in ctrl_kw if key not in ctrl_keys]
            if unknown:
                keys = ", ".join(sorted(str(key) for key in unknown))
                allowed = ", ".join(ctrl_keys)
                raise ValueError(f"Unsupported ctrl_kw keys: {keys}. Allowed: {allowed}.")

            search_options = []
            for name, flag in ctrl_keys.items():
                if name not in ctrl_kw:
                    continue
                value = ctrl_kw[name]
                try:
                    value = float(value)
                except (TypeError, ValueError):
                    raise TypeError(f"ctrl_kw[{name!r}] must be a number.") from None
                if name == "tol" and not value > 0.0:
                    raise ValueError("ctrl_kw['tol'] must be positive.")
                if name == "dc":
                    if value <= 0.0:
                        raise ValueError("ctrl_kw['dc'] must be positive.")
                    value = -np.log10(value)
                search_options.append(f"+{flag}{format_float(value)}")
            if not search_options:
                return None
            return "-T" + "".join(search_options)

        if self.modelpath is None:
            raise RuntimeError("Pass modelpath= to PyModel1D(...) before eigenv().")
        if not isinstance(wtype, str) or wtype.upper() not in {"R", "L"}:
            raise ValueError('wtype must be "R" or "L".')
        if max_order is not None and all_modes:
            raise ValueError("max_order and all_modes are mutually exclusive.")

        if (cmin is None) != (cmax is None):
            raise ValueError("cmin and cmax must be supplied together.")
        if cmin is not None:
            cmin = float(cmin)
            cmax = float(cmax)
            if cmin < 0.0 or cmax <= cmin:
                raise ValueError("cmin and cmax must satisfy 0 <= cmin < cmax.")

        is_secular = secular_freq is not None
        if is_secular:
            if freqs is not None or periods is not None or phase_path is not None:
                raise ValueError("freqs, periods and phase_path cannot be set with secular_freq.")
            try:
                secular_freq = float(secular_freq)
            except (TypeError, ValueError):
                raise TypeError("secular_freq must be a positive number.") from None
            if secular_freq <= 0.0:
                raise ValueError("secular_freq must be positive.")
            if iref is not None:
                if use_opt:
                    raise ValueError("iref requires use_opt=False.")
                iref = _normalize_integer(iref, "iref")
        else:
            if phase_path is None:
                raise ValueError("phase_path is required unless secular_freq is set.")
            if iref is not None:
                raise ValueError("iref requires secular_freq.")

        command = {
            "subcommand": "eigenv",
            "M": f"-M{self.modelpath}",
            "S": f"-S{wtype.upper()}",
        }
        if self.topbound != "free" or self.botbound != "halfspace":
            command["B"] = f"-B{self._boundary_option()}"
        if cmin is not None:
            command["V"] = f"-V{format_float(cmin)}/{format_float(cmax)}"
        if not use_opt:
            command["G"] = "-G"
        if build_iref:
            command["I"] = "-I"
        if is_secular:
            option = format_float(secular_freq)
            if iref is not None:
                option += f"+i{iref}"
            command["X"] = f"-X{option}"
        else:
            command["F"] = f"-F{_format_freqs_or_periods_option(freqs, periods, required=True)}"
            _ensure_parent(phase_path)
            command["C"] = f"-C{Path(phase_path)}"

        if max_order is not None:
            command["N"] = f"-N{_normalize_integer(max_order, 'max_order')}"
        elif all_modes:
            command["N"] = "-N"

        ctrl_option = format_ctrl_option(ctrl_kw)
        if ctrl_option is not None:
            command["T"] = ctrl_option

        nthreads_option = _nthreads_option(nthreads)
        if nthreads_option is not None:
            command["P"] = nthreads_option

        run_grt(list(command.values()), print_log=print_log)

    def eigenfn(
        self,
        *,
        phase_path: PathLike,
        freqs: Optional[FloatOrSequence] = None,
        periods: Optional[FloatOrSequence] = None,
        modes: Optional[IntOrSequence] = None,
        all_modes: bool = False,
        eigenfn_path: Optional[PathLike] = None,
        depths: Optional[FloatOrSequence] = None,
        group_path: Optional[PathLike] = None,
        csens_path: Optional[PathLike] = None,
        usens_path: Optional[PathLike] = None,
        egy_path: Optional[PathLike] = None,
        sensitivity_dz: Optional[float] = None,
        usens_shift: Optional[float] = None,
        print_log: bool = True,
    ):
        r"""
        Compute modal eigenfunctions and derived quantities with ``grt eigenfn``.

        The model and boundary conditions are read from the NetCDF dispersion file generated by
        :meth:`eigenv`. Set one or more output paths to request eigenfunctions,
        group velocity, energy integrals, or phase/group-velocity sensitivity
        kernels. All arguments must be passed by keyword.

        :param    phase_path:      Input NetCDF phase-velocity dispersion path.
        :param    freqs:           Optional one-, two- or three-value frequency
                                   selection in Hz. Mutually exclusive with
                                   ``periods``.
        :param    periods:         Optional one-, two- or three-value period
                                   selection in s. Mutually exclusive with
                                   ``freqs``.
        :param    modes:           Optional one-, two- or three-value mode
                                   selection ``(n1[, n2[, dn]])``.
        :param    all_modes:       If true, pass bare ``-N``. Mutually exclusive
                                   with ``modes``.
        :param    eigenfn_path:    Output NetCDF eigenfunction path.
        :param    depths:          Optional one- or three-value depth selection
                                   for ``eigenfn_path`` in km. Negative depths require an upper halfspace.
        :param    group_path:      Output NetCDF group-velocity dispersion path.
        :param    csens_path:      Output phase-velocity sensitivity path.
        :param    usens_path:      Output group-velocity sensitivity path.
        :param    egy_path:        Output energy-integral path.
        :param    sensitivity_dz:  Depth interval in km for sensitivity and
                                   energy-integral calculations.
        :param    usens_shift:     Positive frequency shift in Hz for group kernels.
                                   Recompute at shifted frequencies for finite differences.
                                   If omitted, use existing frequencies for finite differences.
                                   Requires ``usens_path``.
        :param    print_log:       If false, suppress command output and
                                   capture it on failure.

        :return: ``None``. Requested NetCDF files are written to their output paths.
        """
        if modes is not None and all_modes:
            raise ValueError("modes and all_modes are mutually exclusive.")
        if depths is not None and eigenfn_path is None:
            raise ValueError("depths requires eigenfn_path.")
        if usens_shift is not None:
            usens_shift = float(usens_shift)
            if not usens_shift > 0.0:
                raise ValueError("usens_shift must be positive.")
            if usens_path is None:
                raise ValueError("usens_shift requires usens_path.")

        command = {
            "subcommand": "eigenfn",
            "C": f"-C{Path(phase_path)}",
        }
        freq_option = _format_freqs_or_periods_option(freqs, periods, allowed_sizes=(1, 2, 3))
        if freq_option is not None:
            command["F"] = f"-F{freq_option}"
        if modes is not None:
            command["N"] = f"-N{_format_mode_option(modes)}"
        elif all_modes:
            command["N"] = "-N"

        if eigenfn_path is not None:
            _ensure_parent(eigenfn_path)
            option = str(Path(eigenfn_path))
            if depths is not None:
                depth_option = _format_slash_option(depths, "depths", (1, 3), kind="depth", signed=True)
                option += f"+z{depth_option}"
            command["W"] = f"-W{option}"
        if group_path is not None:
            _ensure_parent(group_path)
            command["U"] = f"-U{Path(group_path)}"

        sensitivity_options = []
        for key, path in (
            ("c", csens_path),
            ("u", usens_path),
            ("x", egy_path),
        ):
            if path is not None:
                _ensure_parent(path)
                sensitivity_options.append(f"+{key}{Path(path)}")
        if sensitivity_dz is not None:
            sensitivity_dz = float(sensitivity_dz)
            if sensitivity_dz <= 0.0:
                raise ValueError("sensitivity_dz must be positive.")
            sensitivity_options.append(f"+z{format_float(sensitivity_dz)}")
        if usens_shift is not None:
            sensitivity_options.append(f"+s{format_float(usens_shift)}")
        if sensitivity_options:
            command["K"] = "-K" + "".join(sensitivity_options)
        run_grt(list(command.values()), print_log=print_log)

    def modsum(
        self,
        *,
        phase_path: PathLike,
        depsrc: FloatOrSequence,
        deprcv: FloatOrSequence,
        dists: FloatOrSequence,
        output_path: Optional[PathLike] = None,
        freqband: Optional[Sequence[float]] = None,
        taper_low: float = 0.0,
        taper_high: float = 0.05,
        modes: Optional[IntOrSequence] = None,
        all_modes: bool = False,
        upsampling_n: int = 1,
        delayT0: Optional[float] = None,
        delayV0: Optional[float] = None,
        ref_first_p: bool = False,
        gf_source: Optional[Iterable[str]] = None,
        calc_upar: bool = False,
        nthreads: Optional[int] = None,
        print_log: bool = True,
    ):
        r"""
        Compute surface-wave Green's functions with ``grt modsum``.

        ``phase_path`` must be a dispersion file generated by :meth:`eigenv`
        with an equally spaced frequency grid. Source and receiver depths may
        be scalars or strictly ascending sequences; all depth combinations are
        computed when sequences are supplied. Results are written to
        ``output_path`` or, when it is omitted, to the ``grn`` root configured
        in the constructor. All arguments must be passed by keyword.

        :param    phase_path:      Input NetCDF phase-velocity dispersion path.
        :param    depsrc:          Source depth or strictly ascending source-depth
                                   sequence in km.
        :param    deprcv:          Receiver depth or strictly ascending
                                   receiver-depth sequence in km.
        :param    dists:           Epicentral distance or strictly ascending
                                   distance sequence in km.
        :param    output_path:     Output Green's-function root. If omitted,
                                   use ``self.grn``.
        :param    freqband:        Frequency range ``(f1, f2)`` in Hz, from zero to the highest
                                   input frequency by default. Negative bounds select the
                                   corresponding defaults. The taper includes zero frequency
                                   when selected. Modal summation uses positive frequencies only.
                                   A single selected frequency is left untapered.
        :param    taper_low:       Low-end zero-phase half-cosine taper width as a fraction
                                   of the selected bandwidth (0 to 1, default 0).
        :param    taper_high:      High-end zero-phase half-cosine taper width as a fraction
                                   of the selected bandwidth (0 to 1, default 0.05).
        :param    modes:           Optional one-, two- or three-value mode
                                   selection ``(n1[, n2[, dn]])``.
        :param    all_modes:       If true, pass bare ``-N``. Mutually exclusive
                                   with ``modes``.
        :param    upsampling_n:    Frequency-domain zero-padding factor.
        :param    delayT0:         Time delay at zero distance in s. Supplying this,
                                   ``delayV0`` or ``ref_first_p`` enables ``-E``.
        :param    delayV0:         Reference velocity for the time delay in km/s.
                                   Used only when ``ref_first_p`` is false.
        :param    ref_first_p:     Whether to use the first P-wave arrival as the
                                   reference for the time delay (CLI ``-Ep``).
        :param    gf_source:       Source types to calculate from ``EX``, ``VF``,
                                   ``HF`` and ``DC``. ``None`` means all types.
        :param    calc_upar:       If true, also compute spatial displacement
                                   derivatives.
        :param    nthreads:        Number of OpenMP threads. ``None`` uses all
                                   cores (CLI ``-P``).
        :param    print_log:       If false, suppress command output and capture it
                                   on failure. Warnings and diagnostics from
                                   ``grt`` are still printed.

        :return: ``None``. Green's-function SAC files are written below the output root.
        """
        if modes is not None and all_modes:
            raise ValueError("modes and all_modes are mutually exclusive.")
        if upsampling_n <= 0:
            raise ValueError("upsampling_n must be positive.")

        depsrcs = np.atleast_1d(_normalize_float_array(depsrc, "depsrc"))
        deprcvs = np.atleast_1d(_normalize_float_array(deprcv, "deprcv"))
        distances = np.atleast_1d(_normalize_float_array(dists, "dists"))
        if output_path is None:
            if self.grn is None:
                raise RuntimeError("Pass output_path= or grn= to PyModel1D(...) before modsum().")
            output = Path(self.grn)
        else:
            output = Path(output_path)
            output.mkdir(parents=True, exist_ok=True)

        multi_depth = depsrcs.size > 1 or deprcvs.size > 1
        command = {
            "subcommand": "modsum",
            "C": f"-C{Path(phase_path)}",
        }
        if multi_depth:
            command["Ds"] = ""
            command["Dr"] = ""
        else:
            command["D"] = f"-D{format_float(float(depsrcs[0]))}/{format_float(float(deprcvs[0]))}"
        command["R"] = ""
        command["O"] = f"-O{output}"

        if not 0.0 <= taper_low <= 1.0 or not 0.0 <= taper_high <= 1.0:
            raise ValueError("taper_low and taper_high must each be in [0, 1].")
        try:
            freq1, freq2 = (-1.0, -1.0) if freqband is None else freqband
        except (TypeError, ValueError):
            raise ValueError("freqband must contain exactly two values (f1, f2).") from None
        command["F"] = f"-F{format_float(freq1)}/{format_float(freq2)}+l{format_float(taper_low)}+h{format_float(taper_high)}"
        if modes is not None:
            command["N"] = f"-N{_format_mode_option(modes)}"
        elif all_modes:
            command["N"] = "-N"

        # -E 的拼法和 greenfn 一致：ref_first_p 时忽略 delayV0
        if ref_first_p:
            delayT0 = 0.0 if delayT0 is None else float(delayT0)
            command["E"] = f"-Ep{format_float(delayT0)}"
        elif delayT0 is not None or delayV0 is not None:
            delayT0 = 0.0 if delayT0 is None else float(delayT0)
            delayV0 = 0.0 if delayV0 is None else float(delayV0)
            if delayV0 < 0.0:
                raise ValueError("delayV0 must be nonnegative.")
            command["E"] = f"-E{format_float(delayT0)}/{format_float(delayV0)}"

        if gf_source is not None:
            source_codes = {"EX": "e", "VF": "v", "HF": "h", "DC": "s"}
            codes = []
            for name in gf_source:
                key = str(name).upper()
                if key not in source_codes:
                    raise ValueError(f"Unsupported gf_source={name!r}. Choose from EX, VF, HF and DC.")
                codes.append(source_codes[key])
            if not codes:
                raise ValueError("gf_source must contain at least one source type.")
            command["G"] = "-G" + "".join(codes)

        if upsampling_n != 1:
            command["W"] = f"-W{_normalize_integer(upsampling_n, 'upsampling_n', minimum=1)}"
        if calc_upar:
            command["e"] = "-e"
        nthreads_option = _nthreads_option(nthreads)
        if nthreads_option is not None:
            command["P"] = nthreads_option
        # 多值深度和震中距通过临时文件传递，执行结束或失败后自动清理
        with _temporary_array_option(depsrcs if multi_depth else None, "Ds") as src_option, \
             _temporary_array_option(deprcvs if multi_depth else None, "Dr") as rcv_option, \
             _temporary_array_option(distances, "R") as option:
            if multi_depth:
                command["Ds"] = src_option
                command["Dr"] = rcv_option
            command["R"] = option
            run_grt(list(command.values()), print_log=print_log)

    def synnoise(
        self,
        *,
        source_file: PathLike,
        receiver_file: PathLike,
        output_path: PathLike,
        lat0: Optional[float] = None,
        lon0: Optional[float] = None,
        modes: Optional[IntOrSequence] = 0,
        nthreads: Optional[int] = None,
        print_log: bool = True,
    ) -> None:
        """Simulate ZNE ambient-noise velocity records (cm/s) with ``grt synnoise``.

        Requires ``modelpath`` with a free surface and half-space bottom.
        See :doc:`/Module/synnoise` for the source and receiver file formats.
        Saves Rayleigh and Love phase/group dispersion as ``phaseR.nc``,
        ``phaseL.nc``, ``groupR.nc`` and ``groupL.nc`` in ``output_path``.

        Providing both ``lat0`` and ``lon0`` writes station latitude and longitude to SAC
        headers ``stla`` and ``stlo``. To match those coordinates to observed stations,
        you can prepare the receiver file using north/east coordinates (km) from
        :func:`pygrt.coord.geo2xy` with the same reference point.

        :param    source_file:   Source coordinates and random sampling parameters.
        :param    receiver_file: Sampling interval, record length and receiver coordinates.
        :param    output_path:   New or empty output directory.
        :param    lat0:          Reference latitude in degrees, in (-90, 90).
        :param    lon0:          Reference longitude in degrees, in [-180, 180].
        :param    modes:         Mode index or ``(n1, n2[, dn])``; ``None`` selects all modes.
        :param    nthreads:      Positive parallel worker count; ``None`` uses all available cores.
        :param    print_log:     Whether to print regular progress messages.
        """
        if self.modelpath is None:
            raise RuntimeError("Pass modelpath= to PyModel1D(...) before synnoise().")
        if self.topbound != "free" or self.botbound != "halfspace":
            raise ValueError("synnoise requires a free surface and half-space bottom.")

        # 复用命令参数格式化，输入文件和采样约束由 C 模块检查
        command = ["synnoise", f"-M{self.modelpath}", f"-C{Path(source_file)}", f"-U{Path(receiver_file)}", f"-O{Path(output_path)}",
                   "-N" if modes is None else f"-N{_format_mode_option(modes)}"]
        if lat0 is not None or lon0 is not None:
            command.append(f"-R{_format_reference_point(lat0, lon0)}")
        threads = _nthreads_option(nthreads)
        if threads is not None:
            command.append(threads)
        if not print_log:
            command.append("-s")
        run_grt(command, print_log=print_log)

    def greenfn(
        self,
        *,
        depsrc: FloatOrSequence,
        deprcv: FloatOrSequence,
        dists: FloatOrSequence,
        nt: int,
        dt: float,
        upsampling_n: int = 1,
        freqband: Sequence[float] = (-1.0, -1.0),
        taper_low: float = 0.0,
        taper_high: float = 0.05,
        zeta: float = 0.8,
        vmin_ref: float = 0.0,
        ampk: float = 2.0,
        k0: float = 50.0,
        use_kmax_ref: bool = False,
        Length: float = 0.0,
        filonLength: float = 0.0,
        safilonTol: float = 0.0,
        filonCut: float = 10.0,
        converg_method: Optional[str] = None,
        delayT0: float = 0.0,
        delayV0: float = 0.0,
        ref_first_p: bool = False,
        skipImagComps: bool = False,
        calc_upar: bool = False,
        gf_source: Optional[Iterable[str]] = None,
        statsidxs: Optional[Sequence[int]] = None,
        nthreads: Optional[int] = None,
        print_log: bool = True,
    ):
        r"""
        Compute dynamic Green's functions with the ``grt greenfn`` command.

        Requires ``grn`` and ``modelpath`` in the constructor. Results are written
        as SAC files under ``{grn}/{model}_{depsrc}_{deprcv}_{distance}``. The
        model file is also copied into the ``grn`` root directory by the C module.
        All arguments must be passed by keyword.

        :param    depsrc:            Source depth or strictly ascending source-depth
                                     sequence in km.
        :param    deprcv:            Receiver depth or strictly ascending
                                     receiver-depth sequence in km.
        :param    dists:             Array of strictly ascending epicentral distances
                                     in km, or a single distance.
        :param    nt:                Number of time points; it need not be a power of 2.
        :param    dt:                Time interval in s.
        :param    upsampling_n:      Frequency-domain zero-padding factor.
        :param    freqband:          Frequency range ``(f1, f2)`` in Hz. Negative values mean
                                     that the corresponding bound is determined automatically.
                                     A single selected frequency is left untapered.
        :param    taper_low:         Low-end zero-phase half-cosine taper width as a fraction
                                     of the selected bandwidth (0 to 1, default 0).
        :param    taper_high:        High-end zero-phase half-cosine taper width as a fraction
                                     of the selected bandwidth (0 to 1, default 0.05).
        :param    zeta:              Coefficient defining the imaginary angular frequency,
                                     :math:`\tilde{\omega} = \omega - j w_I`,
                                     where :math:`w_I = \zeta\pi/T` and :math:`T=nt\,dt`.
        :param    vmin_ref:          Minimum reference velocity in km/s. ``0.0`` means the
                                     minimum model velocity, limited to 0.1 km/s.
        :param    ampk:              Amplification factor in the reference maximum wavenumber.
        :param    k0:                Coefficient in the reference maximum wavenumber,
                                     :math:`k_{\mathrm{max,ref}} =
                                     \sqrt{(k_0\pi/h_s)^2 + (ampk\,\omega/v_{\mathrm{min,ref}})^2}`.
                                     Here :math:`h_s=\max(|depsrc-deprcv|,0.1)`.
        :param    use_kmax_ref:      Use the reference upper bound directly, skipping the search.
        :param    Length:            Integration step :math:`dk=2\pi/(Lr_{\max})`.
                                     ``0.0`` means the value is selected automatically.
        :param    filonLength:       Integration step of fixed-interval Filon integration at
                                     large distances, but not at zero distance. ``0.0`` disables
                                     this method. Near-field terms are included.
                                     Do not set together with ``safilonTol``.
        :param    safilonTol:        Precision of self-adaptive Filon integration at large
                                     distances, but not at zero distance. ``0.0`` disables this
                                     method. Near-field terms are included.
                                     Do not set together with ``filonLength``.
        :param    filonCut:          Switch from DWM to Filon at :math:`\mathrm{filonCut}/r_{\max}`.
                                     The default is 10.
        :param    converg_method:    Convergence methods. The default is ``S1+DCM``.

                                     * **Semi-analytical methods** currently include ``S1``
                                       (local paths based on static solutions).
                                     * **Numerical methods** include ``DCM`` (direct convergence)
                                       and ``PTAM`` (peak-trough averaging).

                                     DCM and PTAM are mutually exclusive. Use any method alone or
                                     join one from each group with ``+`` in either order, e.g.
                                     ``S1+PTAM``. Use ``NONE`` alone to disable all methods.
        :param    delayT0:           Time delay at zero distance in s.
        :param    delayV0:           Reference velocity for the time delay in km/s.
                                     Used only when ``ref_first_p`` is false.
        :param    ref_first_p:       Whether to use the first P-wave arrival as the reference
                                     for the time delay (CLI ``-Ep``).
        :param    skipImagComps:     Whether to skip the amplitude compensation from the
                                     imaginary frequency.
        :param    calc_upar:         Whether to calculate spatial derivatives of displacement.
                                     Required later if strain, stress or rotation will be computed.
        :param    gf_source:         Source types to calculate. Choose from ``EX``, ``VF``,
                                     ``HF`` and ``DC``. ``None`` means all available source types.
        :param    statsidxs:         Frequency indices for kernel output. An empty list selects
                                     all frequencies (CLI ``-S``). ``None`` disables output.
                                     Original and modified kernels share the same directory
                                     and use the prefixes ``K_`` and ``mK_``, respectively.
        :param    nthreads:          Number of OpenMP threads. ``None`` uses all cores
                                     (CLI ``-P``).
        :param    print_log:         Whether to print calculation logs. Warnings
                                     and diagnostics from ``grt`` are always printed.

        :return: ``None``. Results are written to disk.
        """
        if self.grn is None:
            raise RuntimeError("Pass grn= to PyModel1D(...) before greenfn().")
        if self.modelpath is None:
            raise RuntimeError("Pass modelpath= to PyModel1D(...) before greenfn().")
        if nt <= 0 or dt <= 0:
            raise ValueError("nt and dt must be positive.")
        depsrcs = np.atleast_1d(_normalize_float_array(depsrc, "depsrc"))
        deprcvs = np.atleast_1d(_normalize_float_array(deprcv, "deprcv"))
        distances = np.atleast_1d(_normalize_float_array(dists, "dists"))

        try:
            freq1, freq2 = freqband
        except (TypeError, ValueError):
            raise ValueError("freqband must contain exactly two values (f1, f2).") from None

        multi_depth = (depsrcs.size > 1) or (deprcvs.size > 1)
        command = {
            "subcommand": "greenfn",
            "M": f"-M{self.modelpath}",
        }
        if multi_depth:
            command["Ds"] = ""
            command["Dr"] = ""
        else:
            command["D"] = f"-D{format_float(float(depsrcs[0]))}/{format_float(float(deprcvs[0]))}"
        command.update({
            "N": f"-N{nt}/{format_float(dt)}+w{format_float(zeta)}+n{upsampling_n}",
            "R": "",
            "O": f"-O{self.grn}",
            "B": f"-B{self._boundary_option()}",
        })

        # Build the -N option.
        if skipImagComps:
            command["N"] += "+f"

        # 计算频带及两端的半余弦窗
        if not 0.0 <= taper_low <= 1.0 or not 0.0 <= taper_high <= 1.0:
            raise ValueError("taper_low and taper_high must each be in [0, 1].")
        command["H"] = f"-H{format_float(freq1)}/{format_float(freq2)}+l{format_float(taper_low)}+h{format_float(taper_high)}"

        # Build the -L option.
        option = format_float(Length)
        if filonLength:
            option += f"+l{format_float(filonLength)}"
        if safilonTol:
            option += f"+a{format_float(safilonTol)}"
        if filonLength or safilonTol:
            option += f"+o{format_float(filonCut)}"
        command["L"] = f"-L{option}"

        if converg_method is not None:
            command["C"] = f"-C{self._convergence_option(converg_method)}"

        # Build the -K option.
        options = [f"+k{format_float(k0)}"]
        if use_kmax_ref:
            options.append("+f")
        options.append(f"+s{format_float(ampk)}")
        if vmin_ref:
            options.append(f"+v{format_float(vmin_ref)}")
        command["K"] = "-K" + "".join(options)

        # Build the -E option.
        if ref_first_p:
            command["E"] = f"-Ep{format_float(delayT0)}"
        else:
            command["E"] = f"-E{format_float(delayT0)}/{format_float(delayV0)}"

        # Build the -G option.
        if gf_source is not None:
            source_codes = {"EX": "e", "VF": "v", "HF": "h", "DC": "s"}
            codes = []
            for name in gf_source:
                key = str(name).upper()
                if key not in source_codes:
                    raise ValueError(f"Unsupported gf_source={name!r}. Choose from EX, VF, HF and DC.")
                codes.append(source_codes[key])
            command["G"] = "-G" + "".join(codes)

        # Build the -S option.
        if statsidxs is not None:
            command["S"] = "-S" + ",".join(str(index) for index in statsidxs)

        # Build the derivative and thread-count options.
        if calc_upar:
            command["e"] = "-e"
        nthreads_option = _nthreads_option(nthreads)
        if nthreads_option is not None:
            command["P"] = nthreads_option

        # 多值深度和震中距通过临时文件传递，执行结束或失败后自动清理
        with _temporary_array_option(depsrcs if multi_depth else None, "Ds") as src_option, \
             _temporary_array_option(deprcvs if multi_depth else None, "Dr") as rcv_option, \
             _temporary_array_option(distances, "R") as option:
            if multi_depth:
                command["Ds"] = src_option
                command["Dr"] = rcv_option
            command["R"] = option
            run_grt(list(command.values()), print_log=print_log)

    def compute_grn(self, *args, **kwargs):
        """Legacy interface renamed to :meth:`greenfn`; calling it raises an error."""
        raise RuntimeError("compute_grn() has been renamed to greenfn(); use greenfn() instead.")

    def rcvfn(
        self,
        *,
        wtype: str,
        nt: int,
        dt: float,
        output_path: PathLike,
        rayp: Optional[float] = None,
        inca: Optional[float] = None,
        idx: Optional[int] = None,
        zeta: float = 0.8,
        upsampling_n: int = 1,
        skipImagComps: bool = False,
        alp: float = 1.0,
        delay: float = 0.0,
        write_components: bool = False,
        print_log: bool = True,
    ):
        r"""
        Compute receiver functions for a plane incident P or SV wave.

        This method wraps the ``grt rcvfn`` command. The incident wave is
        specified by either a horizontal ray parameter ``rayp`` or an upward
        incidence angle ``inca`` at the selected reverse-indexed model layer.
        Results are written as ``P_rcvfn.sac`` or ``S_rcvfn.sac`` below
        ``output_path``; ``write_components=True`` also writes the corresponding
        ``Z`` and ``R`` response files. All arguments must be passed by keyword.

        :param    wtype:             Incident wave type, ``"P"`` or ``"S"``.
        :param    nt:                Number of time samples.
        :param    dt:                Time-sample interval in s.
        :param    output_path:       Output directory for SAC files.
        :param    rayp:              Horizontal ray parameter in s/km. Mutually
                                     exclusive with ``inca``.
        :param    inca:              Upgoing incidence angle in degrees in the
                                     selected reverse-indexed layer. Mutually
                                     exclusive with ``rayp``.
        :param    idx:               Optional nonnegative reverse layer index
                                     used with ``inca``; zero denotes the
                                     halfspace.
        :param    zeta:              Virtual-frequency coefficient in ``-N``.
        :param    upsampling_n:      Time-domain upsampling factor in ``-N``.
        :param    skipImagComps:     If true, append ``+f`` to ``-N`` and skip
                                     virtual-frequency compensation.
        :param    alp:               Gaussian low-pass filter parameter.
        :param    delay:             Additional delay before the P arrival in s.
                                     The program already applies an internal delay;
                                     set this only when more delay is needed.
        :param    write_components:  If true, also write absolute Z and R
                                     response time series.
        :param    print_log:         If false, suppress regular ``grt`` output
                                     while preserving warnings and diagnostics.

        :return: ``None``. SAC files are written below ``output_path``.
        """
        if self.modelpath is None:
            raise RuntimeError("Pass modelpath= to PyModel1D(...) before rcvfn().")
        if not isinstance(wtype, str) or wtype.upper() not in {"P", "S"}:
            raise ValueError('wtype must be "P" or "S".')
        if (rayp is None) == (inca is None):
            raise ValueError("Set exactly one of rayp and inca.")
        if idx is not None and inca is None:
            raise ValueError("idx requires inca.")

        nt = _normalize_integer(nt, "nt", minimum=1)
        upsampling_n = _normalize_integer(upsampling_n, "upsampling_n", minimum=1)

        def positive_number(value: float, name: str) -> float:
            try:
                value = float(value)
            except (TypeError, ValueError):
                raise TypeError(f"{name} must be a positive number.") from None
            if value <= 0.0:
                raise ValueError(f"{name} must be positive.")
            return value

        dt = positive_number(dt, "dt")
        zeta = positive_number(zeta, "zeta")
        alp = positive_number(alp, "alp")

        try:
            delay = float(delay)
        except (TypeError, ValueError):
            raise TypeError("delay must be a number.") from None

        command = {
            "subcommand": "rcvfn",
            "M": f"-M{self.modelpath}",
        }
        if rayp is not None:
            try:
                rayp = float(rayp)
            except (TypeError, ValueError):
                raise TypeError("rayp must be a number.") from None
            if rayp < 0.0:
                raise ValueError("rayp must be nonnegative.")
            command["P"] = f"-P{format_float(rayp)}"
        else:
            try:
                inca = float(inca)
            except (TypeError, ValueError):
                raise TypeError("inca must be a number.") from None
            if inca < 0.0 or inca >= 90.0:
                raise ValueError("inca must satisfy 0 <= inca < 90.")
            if idx is not None:
                idx = _normalize_integer(idx, "idx", minimum=0)
                inca_option = f"{format_float(inca)}/{idx}"
            else:
                inca_option = format_float(inca)
            command["I"] = f"-I{inca_option}"

        n_option = f"-N{nt}/{format_float(dt)}+w{format_float(zeta)}+n{upsampling_n}"
        if skipImagComps:
            n_option += "+f"

        command.update({
            "T": f"-T{wtype.upper()}",
            "N": n_option,
            "A": f"-A{format_float(alp)}",
            "E": f"-E{format_float(delay)}",
        })
        if write_components:
            command["W"] = "-W"

        output = Path(output_path)
        output.mkdir(parents=True, exist_ok=True)
        command["O"] = f"-O{output}"
        run_grt(list(command.values()), print_log=print_log)

    def static_greenfn(
        self,
        *,
        depsrc: FloatOrSequence,
        deprcv: FloatOrSequence,
        dists: Optional[FloatOrSequence] = None,
        norths: Optional[Sequence[float]] = None,
        easts: Optional[Sequence[float]] = None,
        k0: float = 50.0,
        use_kmax_ref: bool = False,
        Length: float = 15.0,
        filonLength: float = 0.0,
        safilonTol: float = 0.0,
        filonCut: float = 10.0,
        converg_method: Optional[str] = None,
        calc_upar: bool = False,
        stats: bool = False,
    ):
        r"""
        Compute static Green's functions with the ``grt static_greenfn`` command.

        Requires ``stgrn`` and ``modelpath`` in the constructor. Results are written
        to the configured NetCDF file (4D STGRNLIB layout
        ``[depsrc][deprcv][north][east]``) and currently overwrite any existing
        content. All arguments must be passed by keyword.

        ``depsrc`` / ``deprcv`` may be a scalar or a 1-D sequence:

        * Single depth pair: CLI ``-Ddepsrc/deprcv``.
        * Multiple depths: CLI ``-Ds...`` / ``-Dr...`` (automatic temporary files).

        For an ordinary Green's-function library, ``dists`` is the usual
        choice: it computes a one-dimensional distance list and stores it as
        ``north=0`` and ``east=dists``. This is also the most convenient
        format for :meth:`static_syn`, which synthesizes results at
        surrounding distance samples and combines those results with
        distance-based weights.
        Receiver locations can be specified in either of two ways:

        1. ``dists``, a scalar or sequence of epicentral distances in km.
           This is equivalent to placing receivers along the east axis with
           north = 0 and is the recommended way to build a reusable library.
        2. ``norths`` and ``easts``, each a three-value sequence
           ``(start, stop, step)`` in km, mapped to CLI ``-X`` / ``-Y``. This
           form is mainly useful for accuracy tests or when a later synthesis
           should reuse the same grid without distance-based combination of
           multiple synthesized results.

        :param    depsrc:            Source depth(s) in km. Multiple values must be
                                     strictly ascending.
        :param    deprcv:            Receiver depth(s) in km. Multiple values must be
                                     strictly ascending.
        :param    dists:             Epicentral distance(s) in km. A scalar or
                                     strictly ascending sequence, equivalent to
                                     receivers with north = 0 and east = ``dists``.
                                     Mutually exclusive with ``norths`` / ``easts``.
        :param    norths:            Three values defining the north-coordinate
                                     option ``-Xstart/stop/step`` in km.
        :param    easts:             Three values defining the east-coordinate
                                     option ``-Ystart/stop/step`` in km.
        :param    k0:                Positive coefficient in :math:`k_{\mathrm{max,ref}}=k_0\pi/h_s`,
                                     where :math:`h_s=\max(|depsrc-deprcv|,0.1)`.
        :param    use_kmax_ref:      Use the reference upper bound directly, skipping the search.
        :param    Length:            Integration step :math:`dk=2\pi/(Lr_{\max})`.
                                     The default is 15.
        :param    filonLength:       Step parameter for fixed-interval Filon
                                     integration at large distances. ``0.0`` disables
                                     this method. Near-field terms are included.
                                     Do not set together with ``safilonTol``.
        :param    safilonTol:        Tolerance for self-adaptive Filon integration
                                     at large distances. ``0.0`` disables this method.
                                     Near-field terms are included.
                                     Do not set together with ``filonLength``.
        :param    filonCut:          Switch from DWM to Filon at :math:`\mathrm{filonCut}/r_{\max}`.
                                     The default is 10.
        :param    converg_method:    Convergence methods. The default is ``S1+DCM``.

                                     * **Semi-analytical methods** currently include ``S1``
                                       (local paths based on static solutions).
                                     * **Numerical methods** include ``DCM`` (direct convergence)
                                       and ``PTAM`` (peak-trough averaging).

                                     DCM and PTAM are mutually exclusive. Use any method alone or
                                     join one from each group with ``+`` in either order, e.g.
                                     ``S1+PTAM``. Use ``NONE`` alone to disable all methods.
        :param    calc_upar:         Whether to calculate spatial derivatives of
                                     displacement. Required later if strain,
                                     stress or rotation will be computed.
        :param    stats:             Save original kernels in ``K`` and modified kernels in ``mK``.
                                     Unavailable for multiple depths or analytical solutions.

        :return: ``None``. Results are written to the configured NetCDF file.
        """
        if self.stgrn is None:
            raise RuntimeError("Pass stgrn= to PyModel1D(...) before static_greenfn().")
        if self.modelpath is None:
            raise RuntimeError("Pass modelpath= to PyModel1D(...) before static_greenfn().")

        depsrcs = np.atleast_1d(_normalize_float_array(depsrc, "depsrc"))
        deprcvs = np.atleast_1d(_normalize_float_array(deprcv, "deprcv"))
        multi_depth = (depsrcs.size > 1) or (deprcvs.size > 1)

        if dists is not None:
            if norths is not None or easts is not None:
                raise ValueError("Use either dists or norths/easts.")
            distances = np.atleast_1d(_normalize_float_array(dists, "dists"))
            command_grid = {"R": ""}
        else:
            distances = None
            if norths is None or easts is None:
                raise ValueError("Set norths and easts, or set dists.")
            command_grid = {
                "X": f"-X{format_range(norths, 'norths')}",
                "Y": f"-Y{format_range(easts, 'easts')}",
            }

        command = {
            "module": "static_greenfn",
            "M": f"-M{self.modelpath}",
        }
        if multi_depth:
            command["Ds"] = ""
            command["Dr"] = ""
        else:
            command["D"] = f"-D{format_float(float(depsrcs[0]))}/{format_float(float(deprcvs[0]))}"
        command["O"] = f"-O{self.stgrn}"
        command["B"] = f"-B{self._boundary_option()}"
        command.update(command_grid)

        # Build the -L option.
        option = format_float(Length)
        if filonLength:
            option += f"+l{format_float(filonLength)}"
        if safilonTol:
            option += f"+a{format_float(safilonTol)}"
        if filonLength or safilonTol:
            option += f"+o{format_float(filonCut)}"
        command["L"] = f"-L{option}"

        if converg_method is not None:
            command["C"] = f"-C{self._convergence_option(converg_method)}"

        # Build the -K option.
        options = [f"+k{format_float(k0)}"]
        if use_kmax_ref:
            options.append("+f")
        command["K"] = "-K" + "".join(options)

        # Build the statistics and derivative options.
        if stats:
            if multi_depth:
                warnings.warn(
                    "stats is ignored for multi-depth STGRNLIB computation.",
                    stacklevel=2,
                )
            else:
                command["S"] = "-S"
        if calc_upar:
            command["e"] = "-e"

        # 多值深度和震中距通过临时文件传递，执行结束或失败后自动清理
        with _temporary_array_option(depsrcs if multi_depth else None, "Ds") as src_option, \
             _temporary_array_option(deprcvs if multi_depth else None, "Dr") as rcv_option, \
             _temporary_array_option(distances, "R") as option:
            if multi_depth:
                command["Ds"] = src_option
                command["Dr"] = rcv_option
            if option is not None:
                command["R"] = option
            run_grt(list(command.values()))

    def compute_static_grn(self, *args, **kwargs):
        """Legacy interface renamed to :meth:`static_greenfn`; calling it raises an error."""
        raise RuntimeError("compute_static_grn() has been renamed to static_greenfn(); use static_greenfn() instead.")

    def syn(
        self,
        *,
        depsrc: Optional[float] = None,
        deprcv: Optional[float] = None,
        dist: Optional[float] = None,
        azimuth: Optional[float] = None,
        output_path: PathLike,
        scale: Optional[float] = None,
        scale_with_mu: bool = False,
        strike: Optional[float] = None,
        dip: Optional[float] = None,
        rake: Optional[float] = None,
        force: Optional[Sequence[float]] = None,
        moment_tensor: Optional[Sequence[float]] = None,
        src_fault: Optional[PathLike] = None,
        src_fault_size: Optional[Sequence[float]] = None,
        rcv_fault: Optional[PathLike] = None,
        rcv_fault_size: Optional[Sequence[float]] = None,
        rcv_points: Optional[PathLike] = None,
        interpolate: bool = True,
        nthreads: Optional[int] = None,
        time_function: Optional[str] = None,
        integrate_order: Optional[int] = None,
        differentiate_order: Optional[int] = None,
        zne: Optional[bool] = None,
        calc_upar: bool = False,
    ) -> None:
        r"""
        Synthesize dynamic three-component displacement with ``grt syn``.

        A call defines five groups of information:

        * Green functions: configure ``grn`` on :class:`PyModel1D` and compute
          them with :meth:`greenfn`, or use an existing library.
        * Source location: a point source is at the horizontal origin, with
          depth ``depsrc``. ``src_fault`` supplies the locations of finite sources.
        * Receiver locations: choose polar coordinates (``dist``, ``azimuth``,
          ``deprcv``), a point file (``rcv_points``), or receiver faults
          (``rcv_fault``). Use one receiver mode per call; files supply their own depths.
        * Source mechanism and strength: a point source requires ``scale``.
          Choose ``strike``/``dip``/``rake`` for a double-couple, omit ``rake`` for
          a tensile crack, or use ``force`` or ``moment_tensor`` instead.
          Leaving all mechanism parameters unset selects an explosion.
          ``src_fault`` supplies both location and mechanism/strength;
          omit ``depsrc``, ``scale`` and all point-source mechanism parameters in this mode.
        * Output: ``output_path`` sets the SAC directory; ``zne`` selects ZNE
          and ``calc_upar`` adds spatial derivatives. Finite sources always output ZNE.

        With a library root, point-source ``depsrc`` and polar-receiver ``dist``/``deprcv``
        can be inferred when the corresponding library dimension has one value;
        ``azimuth`` is still required for polar receivers. With a single GF node directory,
        omit ``depsrc``, ``deprcv`` and ``dist`` and supply ``azimuth`` and the source mechanism.
        Finite sources and receiver files require a library root.
        Finite sources additionally require at least two GF nodes, including source files
        containing only point-source Kode records; explicit subdivision sizes do not waive this rule.
        With a node directory, ``interpolate`` is ignored and the node is used directly.
        A library root must contain every combination of source depth, receiver depth
        and distance. Each axis may be nonuniform; incomplete or duplicate geometry
        raises an error before synthesis.
        All coordinates share one horizontal origin; for finite sources, ``dist``/``azimuth``
        locate the receiver relative to that origin. ``src_fault_size`` and ``rcv_fault_size``
        control fault subdivision.

        Optional ``time_function``, ``integrate_order`` and ``differentiate_order``
        control the time dependence. ``interpolate`` controls library interpolation
        and ``nthreads`` sets the source thread count. All arguments are keyword-only.
        The output sample count is the maximum of the Green-function length and
        the longest source time function including rupture delay, shared by all receivers.
        Convolution is circular in the time domain with shorter inputs zero-padded
        to the output length; imaginary-frequency compensation is applied per GF node.
        Results are displacements in cm with Z upward, R radial outward and T clockwise
        from R by default. Polar receivers write directly under the output path;
        receiver files always use indexed subdirectories, even for one point;
        finite-source ``sig.sac`` stores the total scalar moment rate
        only when a row or global time function is explicitly specified.
        A global ``time_function`` ignores all row-end contents in the source fault file.
        Results are written to files; read SAC waveforms explicitly with :func:`obspy.read`.

        :param    depsrc:              Point-source depth in km (CLI -Ds). Required for multiple
                                       library source depths; inferred for one. Omit for source
                                       faults or a GF subdirectory.
        :param    deprcv:              Polar receiver depth in km (CLI -Dr). Required for multiple
                                       library receiver depths; inferred for one. Omit for receiver
                                       files or a GF subdirectory.
        :param    dist:                Polar receiver distance from the horizontal origin in km (CLI
                                       -R). Required for multiple library distances; inferred for
                                       one. Omit for receiver files or a GF subdirectory.
        :param    azimuth:             Polar receiver azimuth in degrees clockwise from north.
                                       Required for the polar receiver mode.
        :param    output_path:         Output directory for SAC files
                                       ``{output_path}/{ch}.sac``.
        :param    scale:               Source scaling factor. For explosion,
                                       double-couple, tensile-crack and moment-tensor
                                       sources, the unit is dyne·cm. It is the scalar moment
                                       for a double-couple; moment-tensor coefficients are
                                       multiplied by it without normalization. For an explosion
                                       it scales each diagonal tensor entry, and for a tensile
                                       crack it represents :math:`\mu\Sigma D`.
                                       For a single force, the unit is dyne.
                                       If ``scale_with_mu`` is true, ``scale`` is
                                       treated as area × slip in cm³ and multiplied by
                                       the source-layer shear modulus :math:`\mu`.
        :param    scale_with_mu:       If true, multiply ``scale`` by the source-layer
                                       shear modulus :math:`\mu` (CLI ``-Su``).
        :param    strike:              Fault strike in deg, in [0, 360]. North is 0°,
                                       clockwise positive. Set together with ``dip``
                                       for ``TS`` or with ``dip`` and ``rake`` for
                                       ``DC``.
        :param    dip:                 Fault dip in deg, in [0, 90]. Required for
                                       ``TS`` and ``DC`` when the corresponding
                                       source geometry is selected.
        :param    rake:                Slip rake in deg, in [-180, 180],
                                       counterclockwise positive on the fault plane.
                                       Supplying it with ``strike`` and ``dip`` selects
                                       ``DC``; omit it for ``TS``.
        :param    force:               Single-force coefficients ``(fN, fE, fZ)`` for
                                       the ``SF`` source. Directions are north, east
                                       and downward. Each coefficient is multiplied by
                                       ``scale``.
        :param    moment_tensor:       Six independent moment-tensor coefficients
                                       ``(Mxx, Mxy, Mxz, Myy, Myz, Mzz)`` for the
                                       ``MT`` source. Subscripts x/y/z denote
                                       north/east/down.
        :param    src_fault:           sCoulomb source file supplying source positions, mechanisms and
                                       slip/potency. Append a complete ``-D`` option to each row
                                       to specify its rupture process.
        :param    src_fault_size:      Along-strike/dip subdivision sizes (dL, dW) in km. Omit to
                                       use the smallest positive library sampling interval.
                                       Both values must be positive or zero; ``(0, 0)`` uses one
                                       center point source weighted by the whole fault area.
                                       Point Kode records remain single points.
        :param    rcv_points:          ASCII receiver file: north east depth in km, optionally
                                       followed by strike dip rake in degrees.
        :param    rcv_fault:           sCoulomb receiver file; only Kode=100 is supported and
                                       slip magnitude is ignored.
                                       An exact ``rake`` header preserves the angle even at zero slip;
                                       otherwise the slip columns define direction.
        :param    rcv_fault_size:      Along-strike/dip receiver subdivision sizes (dL, dW) in km.
                                       Both values must be positive or zero.
                                       Omit or set ``(0, 0)`` to use one center point per fault.
        :param    interpolate:         Library-root query method: True (default, CLI -i1) linearly
                                       combines synthesized corner results after aligning their
                                       P arrivals to the actual P arrival with integer sample shifts;
                                       False (CLI -i0) uses nearest nodes,
                                       for both point sources and source faults.
                                       Ignored when ``grn`` points directly to a node directory.
        :param    nthreads:            Positive OpenMP source-subfault thread count.
        :param    time_function:       Time-function parameters without the ``-D`` prefix.
                                       Supported forms are ``i`` (impulse), ``p/t0`` (parabola),
                                       ``t/t1/t2/t3`` (trapezoid), ``c/t1/t2`` (asymmetric cosine),
                                       and ``0/file`` (custom), with area normalization.
                                       Custom files support one amplitude column or two columns: time (s)
                                       and amplitude. Two-column data are linearly interpolated to the
                                       Green's function ``dt``. Custom time functions are automatically
                                       area-normalized.
                                       For ``t/t1/t2/t3``, the parameters are nonnegative rise, plateau
                                       and fall durations, with a positive total duration.
                                       For ``c/t1/t2``, ``t1`` and ``t2`` are positive rise and fall durations.
                                       Times are in seconds. ``r/f0`` additionally accepts a Ricker
                                       convolution wavelet, with ``f0`` in Hz and analytic peak amplitude 1.
                                       This signed wavelet is not an area-normalized unit-slip source process.
                                       Append ``+d<delay>`` for a delay in seconds, e.g. ``p/1.3+d0.4``.
        :param    integrate_order:     Number of time integrations. For example,
                                       ``1`` yields step-like displacement.
        :param    differentiate_order: Number of time differentiations. For example,
                                       ``1`` yields velocity.
        :param    zne:                 If true, output ZNE instead of ZRT. Finite sources always use ZNE.
        :param    calc_upar:           If true, also synthesize spatial derivatives of
                                       displacement. Derivative channel names are
                                       prefixed with ``z``/``r``/``t`` (ZRT) or
                                       ``z``/``n``/``e`` (ZNE). Set this
                                       when strain, stress or rotation will be computed
                                       later.
        """
        if self.grn is None:
            raise RuntimeError("Pass grn= to PyModel1D(...) before syn().")
        if dist is not None and dist < 0:
            raise ValueError("dist must be nonnegative.")
        output = Path(output_path)

        command = {
            "subcommand": "syn",
            "G": f"-G{self.grn}",
        }
        geometry = _dynamic_geometry_options(
            dist=dist, azimuth=azimuth, deprcv=deprcv, src_fault=src_fault, src_fault_size=src_fault_size,
            rcv_points=rcv_points, rcv_fault=rcv_fault, rcv_fault_size=rcv_fault_size, nthreads=nthreads,
        )
        if src_fault is not None:
            if any(value is not None for value in (depsrc, scale, strike, dip, rake, force, moment_tensor)) or scale_with_mu:
                raise ValueError("src_fault is mutually exclusive with point-source parameters.")
            if zne is False:
                warnings.warn("Finite sources always output ZNE; zne=False is ignored.", stacklevel=2)
            zne = True
        elif scale is None:
            raise ValueError("Point-source synthesis requires scale.")
        if azimuth is not None:
            command["A"] = f"-A{format_float(azimuth)}"
        if scale is not None:
            command["S"] = f"-S{'u' if scale_with_mu else ''}{format_float(scale)}"
        command["O"] = f"-O{output}"
        command["i"] = f"-i{int(interpolate)}"
        if depsrc is not None:
            if depsrc < 0:
                raise ValueError("depsrc must be nonnegative.")
            command["Ds"] = f"-Ds{format_float(depsrc)}"
        if deprcv is not None:
            if deprcv < 0:
                raise ValueError("deprcv must be nonnegative.")
            command["Dr"] = f"-Dr{format_float(deprcv)}"
        if dist is not None:
            command["R"] = f"-R{format_float(dist)}"
        command.update(self._source_options(strike, dip, rake, force, moment_tensor))

        # 设置时间函数以及时间积分、微分次数
        if time_function is not None:
            command["D"] = f"-D{time_function}"
        if integrate_order is not None:
            command["I"] = f"-I{integrate_order}"
        if differentiate_order is not None:
            command["J"] = f"-J{differentiate_order}"

        # 设置输出分量和空间导数
        if zne:
            command["N"] = "-N"
        if calc_upar:
            command["e"] = "-e"

        output.mkdir(parents=True, exist_ok=True)
        run_grt([*command.values(), *geometry])
        return None

    def compute_syn(self, *args, **kwargs):
        """Legacy interface renamed to :meth:`syn`; calling it raises an error."""
        raise RuntimeError("compute_syn() has been renamed to syn(); use syn() instead.")

    def static_syn(
        self,
        *,
        depsrc: Optional[float] = None,
        deprcv: Optional[float] = None,
        norths: Optional[Sequence[float]] = None,
        easts: Optional[Sequence[float]] = None,
        rcv_points: Optional[PathLike] = None,
        rcv_fault: Optional[PathLike] = None,
        rcv_fault_size: Optional[Sequence[float]] = None,
        output_path: PathLike,
        scale: Optional[float] = None,
        scale_with_mu: bool = False,
        strike: Optional[float] = None,
        dip: Optional[float] = None,
        rake: Optional[float] = None,
        force: Optional[Sequence[float]] = None,
        moment_tensor: Optional[Sequence[float]] = None,
        src_fault: Optional[PathLike] = None,
        src_fault_size: Optional[Sequence[float]] = None,
        zne: Optional[bool] = None,
        nthreads: Optional[int] = None,
        calc_upar: bool = False,
        **kwargs,
    ) -> None:
        r"""
        Synthesize static three-component displacement with ``grt static_syn``.

        A call defines five groups of information:

        * Green functions: configure ``stgrn`` on :class:`PyModel1D` and compute
          them with :meth:`static_greenfn`, or use an existing NetCDF library.
        * Source location: a point source is at the horizontal origin, with
          depth ``depsrc``. ``src_fault`` supplies the locations of finite sources.
        * Receiver locations: reuse the library horizontal grid or redefine it
          with ``norths``/``easts`` and a shared ``deprcv``; alternatively use
          ``rcv_points`` or ``rcv_fault``. Receiver files supply their own depths
          and replace the grid parameters.
        * Source mechanism and strength: a point source requires ``scale``.
          Choose ``strike``/``dip``/``rake`` for a double-couple, omit ``rake`` for
          a tensile crack, or use ``force`` or ``moment_tensor`` instead.
          Leaving all mechanism parameters unset selects an explosion.
          ``src_fault`` supplies both location and mechanism/strength;
          omit ``depsrc``, ``scale`` and all point-source mechanism parameters in this mode.
        * Output: ``output_path`` sets the NetCDF file; ``zne`` selects ZNE
          and ``calc_upar`` adds spatial derivatives. Finite sources always output ZNE.

        Point-source ``depsrc`` and grid-receiver ``deprcv`` can be inferred when the
        corresponding library depth dimension has one value. All coordinates share
        one horizontal origin and must lie within the library range.
        Finite sources require at least two library nodes, including source files
        containing only Kode 400/500 point records; ``src_fault_size`` does not
        bypass this restriction.
        
        ``src_fault_size`` and ``rcv_fault_size`` control fault subdivision;
        ``nthreads`` sets the source thread count. All arguments are keyword-only.
        Interpolation combines the results synthesized at surrounding library samples.
        Displacements are in cm with Z upward, R radial outward and T clockwise from R
        by default.

        :param    depsrc:            Point-source depth in km (CLI -Ds). Required for multiple library
                                     source depths; inferred for one. Must lie within the library range.
                                     Omit for source faults.
        :param    deprcv:            Uniform grid receiver depth in km (CLI -Dr). Required for multiple
                                     library receiver depths; inferred for one. Must lie within the
                                     library range. Omit for receiver files.
        :param    norths:            Optional new north grid as three values
                                     ``(start, stop, step)`` in km. Must be set
                                     together with ``easts``. Mutually exclusive
                                     with ``rcv_points``.
        :param    easts:             Optional new east grid as three values
                                     ``(start, stop, step)`` in km. Must be set
                                     together with ``norths``. Mutually exclusive
                                     with ``rcv_points``.
        :param    rcv_points:        ASCII file of arbitrary receivers
                                     (``north east depth`` in km, optionally
                                     followed by ``strike dip rake`` in degrees;
                                     ``#`` comments). All data rows must use the
                                     same 3- or 6-column format. Mutually exclusive
                                     with ``norths``/``easts`` and ``deprcv``.
        :param    rcv_fault:         sCoulomb-format finite receiver-fault file with 11 data
                                     columns and Kode=100; an exact ``rake`` token in the seventh header
                                     column supplies the rake even at zero slip;
                                     otherwise the slip columns define direction.
                                     Slip magnitude is ignored (CLI ``-U``).
                                     Without ``rcv_fault_size``, use one center per fault.
                                     With that argument,
                                     each fault contributes multiple subfault
                                     centers. Mutually exclusive with
                                     ``rcv_points``, ``norths``/``easts`` and
                                     ``deprcv``.
        :param    rcv_fault_size:    Optional ``(dL, dW)`` in km for
                                     receiver-fault subdivision along strike / dip;
                                     both values must be positive or zero.
                                     Omit or set ``(0, 0)`` to use one center point per fault.
        :param    output_path:       Output NetCDF file path.
        :param    scale:             Point-source scaling factor. For explosion,
                                     double-couple, tensile-crack and moment-tensor
                                     sources, the unit is dyne·cm. It is the scalar moment
                                     for a double-couple; moment-tensor coefficients are
                                     multiplied by it without normalization. For an explosion
                                     it scales each diagonal tensor entry, and for a tensile
                                     crack it represents :math:`\mu\Sigma D`.
                                     For a single force, the unit is dyne.
                                     If ``scale_with_mu`` is true, ``scale`` is
                                     treated as area × slip in cm³ and multiplied by
                                     the source-layer shear modulus :math:`\mu`.
                                     Required for point sources; omit with ``src_fault``.
        :param    scale_with_mu:     If true, multiply ``scale`` by the source-layer
                                     shear modulus :math:`\mu` (CLI ``-Su``).
        :param    strike:            Fault strike in deg, in [0, 360]. North is 0°,
                                     clockwise positive. Set together with ``dip``
                                     for ``TS`` or with ``dip`` and ``rake`` for
                                     ``DC``.
        :param    dip:               Fault dip in deg, in [0, 90]. Required for
                                     ``TS`` and ``DC`` when the corresponding
                                     source geometry is selected.
        :param    rake:              Slip rake in deg, in [-180, 180],
                                     counterclockwise positive on the fault plane.
                                     Supplying it with ``strike`` and ``dip`` selects
                                     ``DC``; omit it for ``TS``.
        :param    force:             Single-force coefficients ``(fN, fE, fZ)`` for
                                     the ``SF`` source. Directions are north, east
                                     and downward. Each coefficient is multiplied by
                                     ``scale``.
        :param    moment_tensor:     Six independent moment-tensor coefficients
                                     ``(Mxx, Mxy, Mxz, Myy, Myz, Mzz)`` for the
                                     ``MT`` source. Subscripts x/y/z denote
                                     north/east/down.
        :param    src_fault:         sCoulomb-format finite-fault file with 11 data columns
                                     (Kode 100/200/300/400/500). An exact ``rake`` token in
                                     the seventh header column selects Kode 100 rake/net-slip
                                     interpretation; the filename suffix is not used. Mutually
                                     exclusive with point-source options; point-source arguments
                                     cause ``ValueError``.
        :param    src_fault_size:    Optional ``(dL, dW)`` in km for finite-fault
                                     subdivision along strike / dip. If omitted,
                                     the C code uses the smallest positive interval
                                     among epicentral distance, source depth and
                                     receiver depth in the library.
                                     Both values must be positive or zero; ``(0, 0)`` uses one
                                     center point source weighted by the whole fault area.
        :param    nthreads:          Positive OpenMP source-subfault thread count.
        :param    zne:               If true, output ZNE instead of ZRT. Finite sources always use ZNE.
        :param    calc_upar:         If true, also synthesize spatial derivatives of
                                     displacement. Derivative variable names use
                                     prefixes ``z``/``r``/``t`` (ZRT) or
                                     ``z``/``n``/``e`` (ZNE). Set this when strain,
                                     stress or rotation will be computed later.
        """
        rcv_points = _resolve_rcv_points(rcv_points, kwargs, "PyModel1D.static_syn")
        if self.stgrn is None:
            raise RuntimeError("Pass stgrn= to PyModel1D(...) before static_syn().")
        output = Path(output_path)
        output.parent.mkdir(parents=True, exist_ok=True)

        use_ff = src_fault is not None
        use_q = rcv_points is not None
        use_u = rcv_fault is not None
        use_xy = norths is not None or easts is not None
        has_mechanism = strike is not None or dip is not None or rake is not None
        has_force = force is not None
        has_moment_tensor = moment_tensor is not None
        has_point_source_options = (
            scale is not None
            or scale_with_mu
            or has_mechanism
            or has_force
            or has_moment_tensor
        )
        if use_ff and has_point_source_options:
            raise ValueError("src_fault is mutually exclusive with point-source options.")
        if ((use_q or use_u) and use_xy):
            raise ValueError("rcv_points/rcv_fault is mutually exclusive with norths/easts.")
        if (use_q and use_u):
            raise ValueError("rcv_points and rcv_fault are mutually exclusive.")
        if ((use_q or use_u) and (deprcv is not None)):
            raise ValueError("rcv_points/rcv_fault is mutually exclusive with deprcv.")
        if use_xy and (norths is None or easts is None):
            raise ValueError("norths and easts must be supplied together.")
        if depsrc is not None and depsrc < 0.0:
            raise ValueError("depsrc must be nonnegative.")
        if deprcv is not None and deprcv < 0.0:
            raise ValueError("deprcv must be nonnegative.")
        if use_ff and depsrc is not None:
            raise ValueError("depsrc is forbidden when src_fault is set.")
        if src_fault_size is not None:
            if not use_ff:
                raise ValueError("src_fault_size requires src_fault.")
            if len(src_fault_size) != 2 or not (all(value == 0 for value in src_fault_size) or all(value > 0 for value in src_fault_size)):
                raise ValueError("src_fault_size must contain two zeros or two positive values.")
        if rcv_fault_size is not None:
            if (not use_u):
                raise ValueError("rcv_fault_size requires rcv_fault.")
            if len(rcv_fault_size) != 2 or not (all(value == 0 for value in rcv_fault_size) or all(value > 0 for value in rcv_fault_size)):
                raise ValueError("rcv_fault_size must contain two zeros or two positive values.")

        command = {
            "module": "static_syn",
            "G": f"-G{self.stgrn}",
            "O": f"-O{output}",
        }

        if nthreads is not None:
            if isinstance(nthreads, bool) or int(nthreads) != nthreads or nthreads <= 0:
                raise ValueError("nthreads must be a positive integer.")
            command["P"] = f"-P{int(nthreads)}"
        if use_ff:
            if zne is False:
                warnings.warn("Finite sources always output ZNE; zne=False is ignored.", stacklevel=2)
            zne = True
            c_opt = f"-C{Path(src_fault)}"
            if src_fault_size is not None:
                c_opt += f"+i{format_float(src_fault_size[0])}/{format_float(src_fault_size[1])}"
            command["C"] = c_opt
        else:
            if scale is None:
                raise ValueError("scale is required for point-source synthesis.")
            command["S"] = f"-S{'u' if scale_with_mu else ''}{format_float(scale)}"
            command.update(self._source_options(strike, dip, rake, force, moment_tensor))
            if depsrc is not None:
                command["Ds"] = f"-Ds{format_float(depsrc)}"

        if deprcv is not None:
            command["Dr"] = f"-Dr{format_float(deprcv)}"
        if use_q:
            command["Q"] = f"-Q{Path(rcv_points)}"
        elif use_u:
            u_opt = f"-U{Path(rcv_fault)}"
            if rcv_fault_size is not None:
                u_opt += f"+i{format_float(rcv_fault_size[0])}/{format_float(rcv_fault_size[1])}"
            command["U"] = u_opt
        elif use_xy:
            command["X"] = f"-X{format_range(norths, 'norths')}"
            command["Y"] = f"-Y{format_range(easts, 'easts')}"

        if zne:
            command["N"] = "-N"
        if calc_upar:
            command["e"] = "-e"

        run_grt(list(command.values()))
        return None

    def compute_static_syn(self, *args, **kwargs):
        """Legacy interface renamed to :meth:`static_syn`; calling it raises an error."""
        raise RuntimeError("compute_static_syn() has been renamed to static_syn(); use static_syn() instead.")


    def _boundary_option(self) -> str:
        return {
            "free": "f",
            "rigid": "r",
            "halfspace": "h",
        }[self.topbound] + {
            "free": "F",
            "rigid": "R",
            "halfspace": "H",
        }[self.botbound]

    @staticmethod
    def _convergence_option(value: str) -> str:
        """将收敛方法转换为 -C 参数，保留用户指定的顺序"""
        options = {"S1": "s1", "DCM": "d", "PTAM": "p"}
        if value.strip().upper() == "NONE":
            return "n"

        selected = {}
        for token in value.upper().split("+"):
            name = token.strip()
            if name not in options:
                raise ValueError(f"Unsupported convergence method: {token}")
            selected[name] = options[name]
        if "DCM" in selected and "PTAM" in selected:
            raise ValueError("DCM and PTAM are mutually exclusive.")
        return ",".join(selected.values())

    @staticmethod
    def _source_options(
        strike: Optional[float],
        dip: Optional[float],
        rake: Optional[float],
        force: Optional[Sequence[float]],
        moment_tensor: Optional[Sequence[float]],
    ) -> Dict[str, str]:
        has_strike = strike is not None
        has_dip = dip is not None
        has_rake = rake is not None
        has_mechanism = has_strike or has_dip or has_rake
        has_force = force is not None
        has_moment_tensor = moment_tensor is not None
        if has_force:
            if has_mechanism or has_moment_tensor:
                raise ValueError("force is mutually exclusive with strike/dip/rake and moment_tensor.")
            if len(force) != 3:
                raise ValueError("force must contain exactly three values: (fN, fE, fZ).")
            return {"F": "-F" + "/".join(format_float(value) for value in force)}
        if has_moment_tensor:
            if has_mechanism:
                raise ValueError("moment_tensor is mutually exclusive with strike/dip/rake and force.")
            if len(moment_tensor) != 6:
                raise ValueError(
                    "moment_tensor must contain exactly six values: (Mxx, Mxy, Mxz, Myy, Myz, Mzz)."
                )
            return {"T": "-T" + "/".join(format_float(value) for value in moment_tensor)}
        if not has_mechanism:
            return {}
        if not has_strike or not has_dip:
            raise ValueError("strike and dip must be supplied together.")
        if has_rake:
            return {"M": f"-M{format_float(strike)}/{format_float(dip)}/{format_float(rake)}"}
        return {"M": f"-M{format_float(strike)}/{format_float(dip)}"}
