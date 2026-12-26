"""Generate the source and station files for this example."""

import numpy as np

from pygrt import noise


# Output files
SOURCE_FILE  = "sources.txt"
STATION_FILE = "stations.txt"

# Source and station geometry and sampling parameters
STATION_COUNT   = 20                        # Number of stations
STATION_SPACING = 2.0                       # Station spacing (km)
DT              = 0.1                       # Sampling interval (s)
LENGTH          = 36000.0                   # Record length (s)
SOURCE_COUNT    = 10000                     # Number of sources, each triggered once
RADIUS_RANGE    = (60.0, 100.0)             # Inner and outer radii of the source annulus (km)

# Random single-force parameters
FORCE_Z         = (-1.0, 1.0)               # Range of the downward component of the unit force vector
FORCE_AZIMUTH   = (0.0, 360.0)              # Force azimuth range, clockwise from north (degrees)
STRENGTH        = (1e15, 2e15)              # Force magnitude range (dyne)
SEED            = 20261031                  # Random seed


# Replace the generated source and station coordinates with your own coordinates or input files as needed
# Coordinate order: north, east, depth positive downward (km)

# Center the east-west station array at the origin
stations = np.zeros((STATION_COUNT, 3))
stations[:, 1] = (np.arange(STATION_COUNT) - (STATION_COUNT - 1) / 2) * STATION_SPACING

# Sample sources uniformly by area in an annulus around the array center. Trigger each once at regular intervals
sources = noise.random_points(SOURCE_COUNT, radius_range=RADIUS_RANGE, seed=SEED)

noise.write_sources(SOURCE_FILE, sources, interval=LENGTH / SOURCE_COUNT, force_z_range=FORCE_Z,
                    force_azimuth_range=FORCE_AZIMUTH, strength_range=STRENGTH, seed=SEED, fmt=".8g")
noise.write_receivers(STATION_FILE, stations, dt=DT, length=LENGTH, fmt=".8g")
