import pygrt


# BEGIN LIBRARY
pymod = pygrt.PyModel1D(grn="GRN", modelpath="milrow")
# Use evenly spaced frequencies in eigenv for the inverse Fourier transform in modsum
pymod.eigenv(wtype="R", freqs=(0.0, 1.0, 0.02), phase_path="phase_R.nc", all_modes=True)
pymod.eigenv(wtype="L", freqs=(0.0, 1.0, 0.02), phase_path="phase_L.nc", all_modes=True)

# Compute all combinations of source depth, station depth, and epicentral distance
for wave in ("R", "L"):
    pymod.modsum(
        phase_path=f"phase_{wave}.nc",
        depsrc=[2.0, 4.0], deprcv=[0.0, 2.0], dists=[80.0, 100.0, 120.0],
        modes=0, upsampling_n=4,
    )
# END LIBRARY
