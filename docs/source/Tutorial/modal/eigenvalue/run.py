import pygrt

# BEGIN DISPERSION
pymod = pygrt.PyModel1D(modelpath="mod2")
pymod.eigenv(wtype="R", freqs=(0.0, 5.0, 0.01), phase_path="phase_R.nc", all_modes=True)
pymod.eigenv(wtype="L", freqs=(0.0, 5.0, 0.01), phase_path="phase_L.nc", all_modes=True)
# END DISPERSION

# BEGIN SECFUNC GRT
from contextlib import redirect_stdout

# Sample the GRT secular functions of both wave types uniformly for plotting
for wtype in ("R", "L"):
    with open(f"secfunc_GRT_{wtype}", "w") as f, redirect_stdout(f):
        pymod.eigenv(wtype=wtype, secular_freq=1.0, cmin=3.0, cmax=4.7, iref=0, use_opt=False, ctrl_kw={"dc": 1e-4})
# END SECFUNC GRT

# BEGIN SECFUNC FDM
# Sample the FDM secular functions of both wave types uniformly for plotting
for wtype in ("R", "L"):
    with open(f"secfunc_FDM_{wtype}", "w") as f, redirect_stdout(f):
        pymod.eigenv(wtype=wtype, secular_freq=1.0, cmin=3.0, cmax=4.7, ctrl_kw={"dc": 1e-4})
# END SECFUNC FDM
