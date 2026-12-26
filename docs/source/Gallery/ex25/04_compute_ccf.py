"""Apply one-bit normalization and whitening to each ZNE segment, then stack cross-correlations in the frequency domain."""

import shutil
from pathlib import Path

import numpy as np
from obspy import Trace, read
from scipy.fft import next_fast_len
from scipy.signal.windows import tukey


# Input, output, and cross-correlation parameters
INPUT          = Path("ambient_segments")
OUTPUT         = Path("ambient_ccf")
FREQMIN        = 0.05                       # Lower whitening frequency (Hz)
FREQMAX        = 2.0                        # Upper whitening frequency (Hz)
MAX_LAG        = 50.0                       # Maximum absolute lag to retain (s)
TAPER_FRACTION = 0.05                       # Fraction of the band covered by the cosine taper at each end


def read_segment(directory, name):
    record = {}
    for component in "ZNE":
        trace = read(str(directory / f"{name}.{component}.sac"))[0]
        record[component] = trace.data.astype(float)

    return record


def process(data, nfft, taper):
    values    = np.sign(data)  # one-bit
    
    spectrum  = np.fft.rfft(values, n=nfft)
    amplitude = np.abs(spectrum)

    # Whiten all nonzero amplitudes to unity and leave zeros unchanged
    np.divide(spectrum, amplitude, out=spectrum, where=amplitude > 0)

    # Apply cosine tapers at the band edges. Keep the interior white and zero all frequencies outside
    spectrum *= taper

    return spectrum


def rotate_horizontal(north, east, azimuth):
    cosine, sine = np.cos(azimuth), np.sin(azimuth)

    # The transverse direction is 90 degrees clockwise from the radial direction
    radial     =  north * cosine + east * sine
    transverse = -north * sine   + east * cosine

    return radial, transverse


# Read station coordinates, IDs, and sampling information from the SAC headers of the first window
windows = sorted(path for path in INPUT.glob("*") if path.is_dir())
headers = [read(str(path), headonly=True)[0].stats for path in sorted(windows[0].glob("*.Z.sac"))]

names = [header.station for header in headers]
coordinates = np.array([[header.sac.unused6, header.sac.unused7] for header in headers], dtype=float)

nstation = len(names)
dt       = headers[0].delta
npts     = headers[0].npts
nlag     = round(MAX_LAG / dt)
nwindow  = len(windows)
npair    = nstation * (nstation - 1) // 2

# Pad to at least 2*npts-1 samples. Use one FFT length for whitening and cross-correlation
nfft = next_fast_len(2 * npts - 1, real=True)

# All windows share the same sampling, so compute the whitening taper and lag indices only once
frequencies = np.fft.rfftfreq(nfft, d=dt)
band = (frequencies >= FREQMIN) & (frequencies <= FREQMAX)

taper = np.zeros_like(frequencies)
taper[band] = tukey(np.count_nonzero(band), alpha=2 * TAPER_FRACTION)

# After the inverse transform, negative lags are at the end of the array and nonnegative lags at the start
lag_indices = np.arange(-nlag, nlag + 1) % nfft


# Recreate the cross-correlation directory
if OUTPUT.exists():
    shutil.rmtree(OUTPUT)

OUTPUT.mkdir()
for component in ("ZZ", "RR", "TT"):
    (OUTPUT / component).mkdir()


# Process one station pair at a time, keeping only the current window and three accumulated spectra in memory
# Write each pair's results as soon as all its windows have been processed
pair_index = 0

for source in range(nstation):
    for receiver in range(source + 1, nstation):
        pair_index += 1
        source_name   = names[source]
        receiver_name = names[receiver]

        # Use the azimuth between the stations as the radial direction at both ends of the pair
        north, east = coordinates[receiver] - coordinates[source]
        azimuth  = np.arctan2(east, north)
        distance = np.hypot(north, east)

        stacks = {component: np.zeros_like(taper, dtype=complex) for component in ("ZZ", "RR", "TT")}

        for window_index, window in enumerate(windows, 1):
            source_record   = read_segment(window, source_name)
            receiver_record = read_segment(window, receiver_name)

            # Positive lag means the receiver lags behind the virtual source
            source_white   = process(source_record["Z"], nfft, taper)
            receiver_white = process(receiver_record["Z"], nfft, taper)

            stacks["ZZ"] += receiver_white * np.conj(source_white)

            # Rotate the horizontal components to the pair azimuth, then apply the same preprocessing as for Z
            radial_source, transverse_source = rotate_horizontal(source_record["N"], source_record["E"], azimuth)
            radial_receiver, transverse_receiver = rotate_horizontal(receiver_record["N"], receiver_record["E"], azimuth)

            for component, source_data, receiver_data in (
                    ("RR", radial_source, radial_receiver), ("TT", transverse_source, transverse_receiver)):
                source_white   = process(source_data, nfft, taper)
                receiver_white = process(receiver_data, nfft, taper)

                stacks[component] += receiver_white * np.conj(source_white)

            print(f"[{pair_index}/{npair}] {source_name} - {receiver_name}: window {window_index}/{nwindow}", end="\r", flush=True)

        # Average spectra equally across windows, invert once per component, and extract lags in order
        for component, stack in stacks.items():
            correlation = np.fft.irfft(stack / nwindow, n=nfft)
            result = Trace(correlation[lag_indices].astype(np.float32))
            result.stats.delta   = dt
            result.stats.channel = component
            result.stats.station = receiver_name

            # Store the station pair and horizontal distance in the SAC headers for plotting
            result.stats.sac = {
                "b":      -nlag * dt,
                "kevnm":  source_name,
                "dist":   float(distance),
            }

            result.write(str(OUTPUT / component / f"{source_name}_{receiver_name}.{component}.sac"), format="SAC")

        print(f"[{pair_index}/{npair}] {source_name} - {receiver_name}: saved ZZ, RR, TT ({nwindow} windows)", flush=True)
