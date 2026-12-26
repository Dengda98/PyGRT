"""Plot cross-correlation record sections for a selected component and one virtual source or all stations."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from obspy import read


# Input, output, and plot settings
INPUT          = Path("ambient_ccf")
OUTPUT         = Path("ambient_figures/profiles")
VIRTUAL_SOURCE = "STA001"                   # Virtual source station name (None for all stations)
COMPONENT      = "ZZ"                       # Cross-correlation component: "ZZ", "RR", or "TT"
PLOT_LAG       = 30.0                       # Maximum absolute lag to plot (s)
FIGSIZE        = (6, 6)                     # Figure width and height (inches)
TRACE_SCALE    = 1.5                        # Normalized trace half-amplitude (km)


# Read station pairs and distances from SAC headers independently of file names and station order
# Sort by distance and keep separate traces for pairs at the same distance
correlations = read(str(INPUT / COMPONENT / "*.sac"))
correlations = sorted(correlations, key=lambda trace: trace.stats.sac.dist)

names = set()
for trace in correlations:
    names.add(trace.stats.sac.kevnm.strip())
    names.add(trace.stats.station)

sources = sorted(names) if VIRTUAL_SOURCE is None else [VIRTUAL_SOURCE]
ymax = max(trace.stats.sac.dist for trace in correlations) + TRACE_SCALE + 0.5

OUTPUT.mkdir(parents=True, exist_ok=True)


for name in sources:
    fig, ax = plt.subplots(figsize=FIGSIZE)

    for trace in correlations:
        first  = trace.stats.sac.kevnm.strip()
        second = trace.stats.station

        # Select only pairs that include the current virtual source
        if name not in (first, second):
            continue

        lags = trace.times() + trace.stats.sac.b
        values = trace.data.astype(float)

        # Reverse only the plotted trace if the selected virtual source is the second station
        if name == second:
            values = values[::-1]

        # Normalize each trace independently and offset it by the station separation in km
        values /= np.max(np.abs(values))
        baseline = trace.stats.sac.dist
        wiggle = baseline + TRACE_SCALE * values

        ax.plot(lags, wiggle, color="black", linewidth=0.6)
        ax.fill_between(lags, baseline, wiggle, where=values > 0, color="black", alpha=0.35, linewidth=0)

    ax.set(title=COMPONENT, xlabel="Lag (s)", ylabel="Epicentral distance (km)", xlim=(-PLOT_LAG, PLOT_LAG), ylim=(0, ymax))

    fig.suptitle(f"Virtual source: {name}")
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    fig.savefig(OUTPUT / f"{name}.png", dpi=180)
    plt.close(fig)

    print(f"Wrote {OUTPUT / f'{name}.png'}")
