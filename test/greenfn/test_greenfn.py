import shutil
from unittest import TestCase

import pygrt

raises = TestCase().assertRaises

model = pygrt.PyModel1D(grn="GRN_py", modelpath="../milrow")
model.greenfn(depsrc=2, deprcv=0, dists=5, nt=32, dt=0.1)
model.greenfn(depsrc=2, deprcv=0, dists=[0, 5], nt=16, dt=0.5, calc_upar=True, upsampling_n=2, zeta=0.6, nthreads=2)
model.greenfn(depsrc=2, deprcv=0, dists=5, nt=32, dt=0.1, freqband=[0.5, 2], taper_low=0.1, taper_high=0.3, skipImagComps=True)
model.greenfn(depsrc=2, deprcv=0, dists=100, nt=16, dt=1, atol=5e-4, k0=40, ampk=1.5, vmin_ref=1.5, delayT0=-2, delayV0=9)
model.greenfn(depsrc=2, deprcv=2, dists=3, nt=8, dt=0.5, gf_source=["EX", "VF"], ref_first_p=True, delayT0=-1, statsidxs=[1, 2])
pygrt.io.read_statsfile("GRN_py_grtstats/milrow_2_2/K_0001_*")

# 零频和多深度格林函数库
model.greenfn(depsrc=5, deprcv=0, dists=[5, 10], nt=1, dt=500, calc_upar=True, statsidxs=[0])
pygrt.io.read_statsfile("GRN_py_grtstats/milrow_5_0/K_0000_*")
model.greenfn(depsrc=[1, 2], deprcv=[0, 1], dists=[2, 5, 10], nt=8, dt=0.5, print_log=False)

# 通配符不可匹配多个核函数文件
with raises(OSError):
    pygrt.io.read_statsfile("GRN_py_grtstats/milrow_2_2/K_*")
# 自适应采样容差必须为正数
with raises(ValueError):
    model.greenfn(depsrc=2, deprcv=0, dists=5, nt=8, dt=0.5, atol=0)
# 震中距列表必须严格递增
with raises(ValueError):
    model.greenfn(depsrc=2, deprcv=0, dists=[5, 2], nt=8, dt=0.5)
# 时间采样间隔必须为正数
with raises(ValueError):
    model.greenfn(depsrc=2, deprcv=0, dists=5, nt=8, dt=0)

shutil.rmtree("GRN_py")
shutil.rmtree("GRN_py_grtstats")
