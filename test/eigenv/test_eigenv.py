from pathlib import Path
from unittest import TestCase

import pygrt

raises = TestCase().assertRaises

model = pygrt.PyModel1D(modelpath="../milrow")
model.eigenv(wtype="R", freqs=(0, 0.5, 0.1), phase_path="phase_R.nc", all_modes=True)
model.eigenv(wtype="L", freqs=(0, 0.5, 0.1), phase_path="phase_L.nc", max_order=2, ctrl_kw={"tol": 3}, nthreads=2)
model.eigenv(wtype="L", freqs=0.5, phase_path="phase_L_first.nc", max_order=0, use_opt=True)
model.eigenv(wtype="L", freqs=0.5, phase_path="phase_L_all.nc", all_modes=True)
model.eigenv(wtype="R", freqs=0.5, phase_path="phase_tol.nc", ctrl_kw={"tol": 2, "cgap": 8})
model.eigenv(wtype="R", freqs=0.5, phase_path="phase_grt.nc", use_opt=False)
model.eigenv(wtype="L", freqs=0.5, phase_path="phase_grt_L.nc", use_opt=False)
pygrt.PyModel1D(modelpath="../seafloor2").eigenv(wtype="R", freqs=0.5, phase_path="phase_fluid.nc", use_opt=True)
model.eigenv(wtype="R", freqs=0.5, phase_path="phase_iref.nc", build_iref=True)
model.eigenv(wtype="L", freqs=0.5, phase_path="phase_iref_tol.nc", build_iref=True, ctrl_kw={"thrd": 8})
model.eigenv(wtype="L", freqs=0.5, phase_path="phase_dc.nc", ctrl_kw={"dc": 0.01})
model.eigenv(wtype="R", freqs=0.5, phase_path="phase_dc_R.nc", ctrl_kw={"dc": 0.001}, all_modes=True)
model.eigenv(wtype="R", periods=(2, 4, 1), phase_path="phase_p.nc")
model.eigenv(wtype="R", secular_freq=1, cmin=3, cmax=5.5, iref=1, use_opt=False)
model.eigenv(wtype="R", secular_freq=1, cmin=3, cmax=4.5, ctrl_kw={"dc": 0.01})
model.eigenv(wtype="L", secular_freq=1, cmin=3, cmax=4.5, ctrl_kw={"dc": 0.01})
pygrt.PyModel1D(modelpath="../milrow", topbound="rigid").eigenv(
    wtype="R", freqs=0.5, phase_path="phase_rigid.nc", all_modes=True)
pygrt.PyModel1D(modelpath="../milrow", botbound="free").eigenv(
    wtype="L", freqs=0.5, cmin=0.5, cmax=8, phase_path="phase_plate.nc", max_order=2)
pygrt.PyModel1D(modelpath="../milrow", topbound="halfspace", botbound="rigid").eigenv(
    wtype="R", secular_freq=0.5, ctrl_kw={"dc": 0.1})
pygrt.PyModel1D(modelpath="../milrow", botbound="rigid").eigenv(
    wtype="R", secular_freq=1, cmin=1, cmax=8, ctrl_kw={"dc": 0.1})
pygrt.PyModel1D(modelpath="../milrow", topbound="rigid").eigenv(
    wtype="R", freqs=0.5, phase_path="phase_rigid_grt.nc", use_opt=False)
pygrt.PyModel1D(modelpath="../milrow", botbound="free").eigenv(
    wtype="L", freqs=0.5, cmin=1, cmax=8, phase_path="phase_plate_grt.nc", max_order=2, use_opt=False)
pygrt.io.read_dispersion("phase_plate.nc")
pygrt.io.read_dispersion("phase_R.nc")
pygrt.io.read_dispersion("phase_L.nc")
pygrt.io.read_dispersion("phase_iref.nc")
pygrt.io.read_dispersion("phase_grt.nc")
pygrt.io.read_dispersion("phase_grt_L.nc")
pygrt.io.read_dispersion("phase_fluid.nc")
pygrt.io.read_secfunc("secular.txt")

# 周期不可为零或负数
with raises(ValueError):
    model.eigenv(wtype="R", periods=0, phase_path="phase_bad.nc")

# 面波类型不可设置为 R、L 之外的值
with raises(ValueError):
    model.eigenv(wtype="X", freqs=0.5, phase_path="phase_bad.nc")
# 不可同时设置频率和周期
with raises(ValueError):
    model.eigenv(wtype="R", freqs=0.5, periods=2, phase_path="phase_bad.nc")
# 不可设置不支持的搜根控制参数
with raises(ValueError):
    model.eigenv(wtype="R", freqs=0.5, phase_path="phase_bad.nc", ctrl_kw={"bad": 1})
# 全固体模型指定参考层时需要使用 GRT
with raises(RuntimeError):
    model.eigenv(wtype="R", secular_freq=1, cmin=3, cmax=5.5, iref=1)

# cmin 和 cmax 需要同时提供
with raises(ValueError):
    model.eigenv(wtype="R", freqs=0.5, cmin=1, phase_path="phase_bad.nc")
# 有限板层需要相速度搜索区间
with raises(RuntimeError):
    pygrt.PyModel1D(modelpath="../milrow", botbound="free").eigenv(wtype="L", freqs=0.5, phase_path="phase_bad.nc")

# 默认边界组合不传 -B，显式写出默认值时同样支持含液体模型
pygrt.PyModel1D(modelpath="../seafloor2", topbound="free", botbound="halfspace").eigenv(
    wtype="R", freqs=0.5, phase_path="phase_fluid_default.nc", use_opt=False)

# 含液体层时不可使用非默认边界条件
with raises(RuntimeError):
    pygrt.PyModel1D(modelpath="../seafloor2", topbound="rigid").eigenv(wtype="R", freqs=0.5, phase_path="phase_bad.nc")
with raises(RuntimeError):
    pygrt.PyModel1D(modelpath="../seafloor2", topbound="rigid").eigenv(
        wtype="R", freqs=0.5, phase_path="phase_bad.nc", use_opt=False)

for path in Path(".").glob("phase_*.nc"):
    path.unlink()
