"""Demean, detrend, and bandpass filter ZNE noise before splitting it into fixed-length segments."""

import shutil
from pathlib import Path

from obspy import Stream, Trace, read


# Input, temporary directory, preprocessing, and segmentation parameters
INPUT          = Path("ambient_run")
OUTPUT         = Path("ambient_segments")
FREQMIN        = 0.05                       # Lower bandpass cutoff (Hz)
FREQMAX        = 2.0                        # Upper bandpass cutoff (Hz)
WINDOW_SECONDS = 300.0                      # Length of each nonoverlapping segment (s)


station_files = sorted((INPUT / "noise").glob("*/Z.sac"))


# Recreate the output directory for each run and keep the segments for reuse
if OUTPUT.exists():
    shutil.rmtree(OUTPUT)

OUTPUT.mkdir()


# Read the full three-component record at each station. Segmentation is independent of station geometry
for station_file in station_files:
    station_dir = station_file.parent
    name = station_dir.name

    stream = Stream()
    for component in "ZNE":
        stream += read(str(station_dir / f"{component}.sac"))

    # If needed, downsample before removing the mean and trend
    # stream.decimate(...)

    # Use the processed sampling interval and record length. Discard any incomplete final segment
    dt      = stream[0].stats.delta
    npts    = round(WINDOW_SECONDS / dt)
    nwindow = stream[0].stats.npts // npts

    # Remove the mean and linear trend from the full record
    stream.detrend("demean")
    stream.detrend("linear")

    # Apply a zero-phase bandpass filter before splitting the record to avoid edge effects in each window
    stream.filter("bandpass", freqmin=FREQMIN, freqmax=FREQMAX, corners=4, zerophase=True)

    for index in range(nwindow):
        first  = index * npts
        last   = first + npts
        window = OUTPUT / f"{index + 1:06d}"
        window.mkdir(exist_ok=True)

        for trace in stream:
            segment = Trace(header=trace.stats.copy())
            segment.data = trace.data[first:last].copy()
            segment.stats.starttime = trace.stats.starttime + first * dt

            segment.write(str(window / f"{name}.{trace.stats.channel}.sac"), format="SAC")

    print(f"{name}: wrote {nwindow} ZNE windows to {OUTPUT}")
