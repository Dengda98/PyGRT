import pygrt

# To run this example independently, first compute the same Green's functions as in the previous section
pymod = pygrt.PyModel1D(grn="GRN", modelpath="milrow")
pymod.greenfn(depsrc=2.0, deprcv=0.0, dists=[5, 8, 10], nt=500, dt=0.02)

# BEGIN REUSE GRN
# To synthesize from existing Green's functions, pass only grn to the constructor and omit modelpath
pymod = pygrt.PyModel1D(grn="GRN")
# END REUSE GRN

# BEGIN SYN SOURCES
# Explosion source with a scalar moment of 1e24 dyne cm
pymod.syn(dist=10.0, azimuth=30.0, scale=1e24, output_path="syn_ex", integrate_order=1)

# Single-force source with (fN, fE, fZ) = (1, -0.5, 2) and a scale of 1e16 dyne
pymod.syn(
    dist=10.0, azimuth=30.0, scale=1e16, output_path="syn_sf",
    force=(1, -0.5, 2),
)

# Shear source: strike/dip/rake = 33/50/120 degrees, scalar moment = 1e24 dyne cm
pymod.syn(
    dist=10.0, azimuth=30.0, scale=1e24, output_path="syn_dc",
    strike=33, dip=50, rake=120, integrate_order=1,
)

# Strike-slip source: strike/dip/rake = 33/90/0 degrees, scalar moment = 1e24 dyne cm
pymod.syn(
    dist=10.0, azimuth=30.0, scale=1e24, output_path="syn_dc2",
    strike=33, dip=90, rake=0, integrate_order=1,
)

# Tensile source: strike/dip = 33/50 degrees, scalar moment = 1e24 dyne cm
pymod.syn(
    dist=10.0, azimuth=30.0, scale=1e24, output_path="syn_ts",
    strike=33, dip=50, integrate_order=1,
)

# Moment tensor source with a scalar moment of 1e24 dyne cm
pymod.syn(
    dist=10.0, azimuth=30.0, scale=1e24, output_path="syn_mt",
    moment_tensor=(0.1, -0.2, 1.0, 0.3, -0.5, -2.0), integrate_order=1,
)
# END SYN SOURCES

# BEGIN ZNE
# Continue from the previous example
# Set zne=True to return ZNE components
pymod.syn(dist=10.0, azimuth=30.0, scale=1e24, output_path="syn_dc_zne",
          strike=33, dip=50, rake=120, zne=True, integrate_order=1)
# END ZNE

# BEGIN TIME FUNC
# time_function corresponds to the CLI option -D
# For the shear source above, integrate_order=1 models a step-like change in slip
# All moment-rate functions in this example have unit area
# A trapezoidal pulse with zero plateau duration is triangular
# The time function used for convolution is saved as sig.sac in the output directory
pymod.syn(dist=10.0, azimuth=30.0, scale=1e24, output_path="syn_dc_trig",
          strike=33, dip=50, rake=120, integrate_order=1, time_function="t/0.3/0/0.3")
# Asymmetric cosine pulse: rise time/fall time
pymod.syn(dist=10.0, azimuth=30.0, scale=1e24, output_path="syn_dc_cosine",
          strike=33, dip=50, rake=120, integrate_order=1, time_function="c/0.1/0.5")
# END TIME FUNC
