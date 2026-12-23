import shutil
from pathlib import Path
from unittest import TestCase

import pygrt

raises = TestCase().assertRaises

model = pygrt.PyModel1D(stgrn="stgrn_py.nc", modelpath="../milrow")
model.static_greenfn(depsrc=2, deprcv=0, dists=[0, 2, 4])
pygrt.io.read_nc_variables("stgrn_py.nc")
model.static_greenfn(depsrc=1, deprcv=1, dists=3, atol=1e-3, k0=40, stats=True)
pygrt.io.read_statsfile("stgrtstats/milrow_1_1/K")
model.static_greenfn(depsrc=2, deprcv=0, norths=[-2, 2, 2], easts=[-2, 2, 2])
model.static_greenfn(depsrc=[1, 2], deprcv=[0, 1], dists=[2, 5, 10], calc_upar=True)

# 自适应采样容差必须为正数
with raises(ValueError):
    model.static_greenfn(depsrc=2, deprcv=0, dists=5, atol=0)
# 接收网格不可只设置北向坐标
with raises(ValueError):
    model.static_greenfn(depsrc=2, deprcv=0, norths=[-2, 2, 2])
# 不可同时设置震中距和接收网格
with raises(ValueError):
    model.static_greenfn(depsrc=2, deprcv=0, dists=5, norths=[0, 2, 1], easts=[0, 2, 1])
# 震中距列表必须严格递增
with raises(ValueError):
    model.static_greenfn(depsrc=2, deprcv=0, dists=[5, 2])

Path("stgrn_py.nc").unlink()
shutil.rmtree("stgrtstats")
