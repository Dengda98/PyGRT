import pygrt

pymod = pygrt.PyModel1D(grn="GRN")

# Synthesize displacement and its spatial derivatives at the surface receiver without further subdivision
pymod.syn(
    src_fault="fault.inr", src_fault_size=(0.0, 0.0),
    dist=200.0, azimuth=10.0, deprcv=0.0,
    integrate_order=1, zne=True, calc_upar=True, output_path="syn"
)

# Compute stress, resolve it on the receiver fault, and calculate Coulomb stress
pygrt.tensor.stress("syn")
pygrt.tensor.sproj("syn", strike=90, dip=32, rake=90)
pygrt.tensor.coulomb("syn", friction=0.4)
