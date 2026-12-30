"""Plot the depth search and waveform fits for the gcap inversion."""
from pygrt import plot


plot.plot_gcap_depth("result", outpath="depth.svg")
plot.plot_gcap_fit("result", outpath="fit.svg")
