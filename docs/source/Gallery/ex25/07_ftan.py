"""Compare FTAN of the ZZ cross-correlation with theoretical fundamental-mode Rayleigh dispersion."""

from pathlib import Path

import matplotlib.patheffects as path_effects
import matplotlib.pyplot as plt
import numpy as np
from obspy import read
from scipy.fft import fft, fftfreq, ifft, next_fast_len
from scipy.signal import find_peaks
from scipy.signal.windows import tukey

import pygrt


# Run from this directory using the existing cross-correlations and theoretical dispersion files from ex25
INPUT           = "ambient_ccf/ZZ/STA001_STA011.ZZ.sac"
PHASE_INPUT     = "ambient_run/phaseR.nc"
GROUP_INPUT     = "ambient_run/groupR.nc"
OUTPUT          = Path("ambient_figures")
FREQMIN         = 0.1                          # Lower prefilter cutoff (Hz)
FREQMAX         = 1.5                          # Upper prefilter cutoff (Hz)
FREQUENCIES     = np.linspace(FREQMIN, FREQMAX, 281)
VELOCITIES      = np.linspace(1.0, 4.5, 401)    # Velocity grid for group and phase velocity plots (km/s)
ALPHA           = 20.0                         # Fixed Gaussian filter parameter for group velocity
GAMMA           = np.sqrt(ALPHA / np.pi)           # Frequency-dependent filter width for phase velocity
GROUP_WINDOW    = (1.4, 3.5)                    # Group velocity search range (km/s)
PHASE_REFERENCE = 3.2                          # Initial reference phase velocity at the lowest frequency (km/s)
PHASE_CYCLE     = 0                            # Cycle count n (0 here). For data, use a reference phase velocity to choose n


def read_correlation(path):
    """Bandpass filter the correlation, reverse the negative lags, and average both branches with equal weights.

    :param path: SAC file containing the two-sided cross-correlation
    """
    trace = read(path)[0]
    trace.data = trace.data.astype(float)
    trace.taper(max_percentage=0.05, type="cosine")
    trace.filter("bandpass", freqmin=FREQMIN, freqmax=FREQMAX, corners=4, zerophase=True)

    middle  = trace.stats.npts // 2
    stacked = (trace.data[middle:] + trace.data[middle::-1]) / 2

    times = np.arange(stacked.size) * trace.stats.delta
    return times, stacked, trace.stats.delta, float(trace.stats.sac.dist)


def compute_ftan(times, data, dt):
    """Apply narrowband Gaussian filters to the one-sided signal and return the envelopes and real waveforms.

    :param times: One-sided lag samples starting at zero (s)
    :param data: One-sided cross-correlation averaged over the folded branches
    :param dt: Sampling interval (s)
    """
    nfft     = next_fast_len(4 * data.size)
    fft_freq = fftfreq(nfft, dt)
    window   = tukey(data.size, alpha=0.1)
    spectrum = 2 * fft(data * window, nfft)
    spectrum[fft_freq <= 0] = 0

    envelopes = np.empty((FREQUENCIES.size, data.size))
    waveforms = np.empty_like(envelopes)

    for index, f0 in enumerate(FREQUENCIES):
        band = spectrum * np.exp(-ALPHA * ((fft_freq - f0) / f0) ** 2)
        envelopes[index] = np.abs(ifft(band)[:data.size])

        alpha = GAMMA ** 2 * 2 * np.pi * f0
        band  = spectrum * np.exp(-alpha * ((fft_freq - f0) / f0) ** 2)
        waveforms[index] = ifft(band)[:data.size].real

    return times, envelopes, waveforms


def find_arrival_peaks(row, times):
    """Find positive local maxima and refine their arrival times by three-point parabolic interpolation.

    :param row: Envelope or real narrowband waveform at one center frequency
    :param times: One-sided lag samples (s)
    """
    peaks = find_peaks(row)[0]
    peaks = peaks[row[peaks] > 0]
    left, center, right = row[peaks - 1], row[peaks], row[peaks + 1]
    offset   = (left - right) / (2 * (left - 2 * center + right))
    arrivals = times[peaks] + offset * (times[1] - times[0])
    return peaks, arrivals


def phase_time_shift(frequency, cycle):
    """Convert the pi/4 cross-correlation phase shift and whole cycles to an arrival time correction in seconds.

    :param frequency: Center frequency (Hz)
    :param cycle: Number of whole phase cycles n
    """
    return (1 / 8 + cycle) / frequency


def track_arrivals(values, times, distance, velocity_window, time_shift=0, start_time=None, reverse=False):
    """Track nearby peaks from low to high frequencies, starting at the strongest peak in the velocity window unless specified.

    :param values: Envelopes or real narrowband waveforms in order of increasing center frequency
    :param times: Positive lag samples (s)
    :param distance: Station separation (km)
    :param velocity_window: Velocity range for picking (km/s)
    :param time_shift: Arrival time correction at each center frequency (s), zero for group velocity
    :param start_time: Reference peak arrival time at the starting frequency (s)
    :param reverse: Track from high to low frequencies instead
    """
    arrivals   = np.full(FREQUENCIES.size, np.nan)
    time_shift = np.broadcast_to(time_shift, FREQUENCIES.shape)
    previous   = start_time
    indices    = range(FREQUENCIES.size)
    if reverse:
        indices = reversed(indices)

    for index in indices:
        row = values[index]
        peaks, refined = find_arrival_peaks(row, times)
        speeds = distance / (refined + time_shift[index])
        keep   = (speeds >= velocity_window[0]) & (speeds <= velocity_window[1])
        peaks, refined = peaks[keep], refined[keep]

        # Skip frequencies with no local peaks
        if peaks.size == 0:
            continue

        selected = np.argmax(row[peaks]) if previous is None else np.argmin(np.abs(refined - previous))
        arrivals[index] = previous = refined[selected]

    return arrivals


def plot_ftan(times, envelopes, waveforms, distance, group_picks, phase_picks, phase_shift):
    """Plot group and phase velocity maps with picks and theoretical fundamental-mode dispersion curves.

    :param times: Positive lag samples (s)
    :param envelopes: Envelopes at each center frequency
    :param waveforms: Real narrowband waveforms at each center frequency
    :param distance: Station separation (km)
    :param group_picks: Group velocity picks (km/s)
    :param phase_picks: Phase velocity picks (km/s)
    :param phase_shift: Phase arrival time correction shared by all frequencies after selecting the initial branch (s)
    """
    normalized_envelopes = envelopes / envelopes.max(axis=1, keepdims=True)
    normalized_waveforms = waveforms / np.max(np.abs(waveforms), axis=1, keepdims=True)
    group_image = np.array([np.interp(distance / VELOCITIES, times, row) for row in normalized_envelopes])
    phase_times = distance / VELOCITIES[None, :] - phase_shift[:, None]
    phase_image = np.array([np.interp(arrivals, times, row, left=np.nan, right=np.nan)
                            for arrivals, row in zip(phase_times, normalized_waveforms)])
    # Renormalize the phase velocity map at each frequency within the displayed velocity window
    phase_image /= np.nanmax(np.abs(phase_image), axis=1, keepdims=True)

    # Use theoretical dispersion only for comparison in the plot, never for picking
    phase_reference = pygrt.io.read_dispersion(PHASE_INPUT)
    group_reference = pygrt.io.read_dispersion(GROUP_INPUT)

    fig, axes = plt.subplots(1, 2, figsize=(13, 5.3), layout="constrained")
    outline = [path_effects.withStroke(linewidth=3.5, foreground="white")]
    panels = (
        ("Group", group_image, group_picks, group_reference, "u", 0),
        ("Phase", phase_image, phase_picks, phase_reference, "c", -1),
    )
    for ax, panel in zip(axes, panels):
        kind, image, picked, reference, key, vmin = panel
        ax.pcolormesh(FREQUENCIES, VELOCITIES, image.T, cmap="jet", vmin=vmin, vmax=1, shading="auto", rasterized=True)
        ax.plot(FREQUENCIES, picked, color="#c93b32", linewidth=1.8, label="FTAN pick", path_effects=outline)
        ax.plot(reference["freq"][0], reference[key][0], color="#174b7a", linestyle="--", linewidth=1.8,
                label="Fundamental Rayleigh", path_effects=outline)
        ax.set(xlabel="Frequency (Hz)", ylabel=f"{kind} velocity (km/s)",
               xlim=(FREQMIN, FREQMAX), ylim=(VELOCITIES[0], VELOCITIES[-1]))
        ax.legend(loc="upper right", fontsize=8)

    fig.savefig(OUTPUT / "ftan.png", dpi=180)
    plt.close(fig)


OUTPUT.mkdir(exist_ok=True)

times, data, dt, distance = read_correlation(INPUT)
times, envelopes, waveforms = compute_ftan(times, data, dt)
group_arrivals = track_arrivals(envelopes, times, distance, GROUP_WINDOW, reverse=True)

# Convert the low-frequency reference phase velocity to an arrival time and track the branch upward in frequency
phase_shift    = phase_time_shift(FREQUENCIES, PHASE_CYCLE)
phase_start    = distance / PHASE_REFERENCE - phase_shift[0]
phase_window   = (VELOCITIES[0], VELOCITIES[-1])
phase_arrivals = track_arrivals(waveforms, times, distance, phase_window, phase_shift, phase_start)

# Use the center frequency for group velocity, or use the instantaneous frequency at the envelope peak
group_picks = distance / group_arrivals
# For phase velocity, add the common phase correction to positive peak times of the real narrowband waveform
phase_picks = distance / (phase_arrivals + phase_shift)
plot_ftan(times, envelopes, waveforms, distance, group_picks, phase_picks, phase_shift)

# DATA = Path("ambient_ftan")
# DATA.mkdir(exist_ok=True)
# np.savetxt(DATA / "ftan_picks.txt",
#            np.column_stack((FREQUENCIES, group_arrivals, group_picks, phase_arrivals, phase_picks)), fmt="%.8g",
#            header="f0_Hz group_arrival_s group_velocity_km_s phase_peak_s phase_velocity_km_s")
