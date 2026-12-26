import pygrt
import numpy as np 
import matplotlib.pyplot as plt 
from obspy import * 


depsrc = 2.0   
deprcv = 0     
pymod = pygrt.PyModel1D(grn="GRN_pygrt", modelpath="./milrow")

rs = np.array([10]) 

nt = 1024   
dt = 0.01   
zeta = 0.8  

# compute Green's Functions
pymod.greenfn(depsrc=depsrc, deprcv=deprcv, dists=rs, nt=nt, dt=dt, zeta=zeta, taper_high=0)
# With only one epicentral distance, we can read the files with a wildcard
st_grt = read("GRN_pygrt/*/*.sac")


try:
    st_cps = read("milrow_sdep2_rdep0/GRN/*")

    from plot_cps_grt import plot
    plot(st_grt, st_cps, "compare_cps_pygrt.svg")
except Exception as e:
    print(str(e))

# Remove intermediate files and keep only the figures
import shutil
from pathlib import Path
p = Path("GRN_pygrt")
if p.is_dir():
    shutil.rmtree(p, ignore_errors=True)
