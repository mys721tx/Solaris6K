from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from astropy.timeseries import LombScargle
from scipy.signal import find_peaks

from constants import CELESTIAL_BODIES, START_DATE_LABEL, TOTAL_DAYS
from jobs import run_body_jobs
from trajectories import load_trajectory

MAX_FREQUENCY = 2  # Cycles per day
FREQUENCY_COUNT = 1_000_000

# A peak must rise by this fraction of the highest power.
MIN_RELATIVE_PROMINENCE = 0.03
# Peaks may be this close. A small gate lets find_peaks drop into a valley and
# find a second peak.
MIN_PEAK_DISTANCE_BINS = 15

TABLE_PEAK_COUNT = 20
LABELED_PEAK_COUNT = 5

fft_output_dir = Path("fft_tables")
plot_output_dir = Path("fft_plots")


def frequency_grid(total_days):
    """Return a dense grid that starts at one cycle per data span."""
    return np.linspace(1.0 / total_days, MAX_FREQUENCY, FREQUENCY_COUNT)


def windowed_power(days, signal, frequencies):
    """Return the Lomb-Scargle power of a Hann-windowed signal.

    The window reduces spectral leakage.
    """
    return LombScargle(days, signal * np.hanning(len(days))).power(frequencies)


def find_spectrum_peaks(power):
    """Return the peak indices sorted from the highest power down."""
    peaks, _ = find_peaks(
        power,
        prominence=MIN_RELATIVE_PROMINENCE * np.max(power),
        distance=MIN_PEAK_DISTANCE_BINS,
    )
    return peaks[np.argsort(power[peaks])[::-1]]


def build_peak_table(peaks, frequencies, power_ra, power_dec):
    period_days = 1.0 / frequencies[peaks]
    return pd.DataFrame(
        {
            "cycle_per_day": frequencies[peaks],
            "period_days": period_days,
            "period_hours": period_days * 24.0,
            "power_ra": power_ra[peaks],
            "power_dec": power_dec[peaks],
            "power_combined": (power_ra + power_dec)[peaks],
        }
    )


def format_period(frequency):
    """Return a period label. Periods below one day are given in hours."""
    period_days = 1.0 / frequency
    if period_days >= 1.0:
        return f"{period_days:.2f}d"
    return f"{period_days * 24:.1f}h"


def plot_trajectory(body, trajectory, orbital_period, output_path):
    fig, ax = plt.subplots(figsize=(8, 6))
    ax.scatter(
        trajectory["ra_detrended"],
        trajectory["dec_detrended"],
        s=0.5,
        color="gray",
        alpha=0.05,
    )
    first_orbit = trajectory[trajectory["time_point"] < orbital_period]
    ax.scatter(
        first_orbit["ra_detrended"],
        first_orbit["dec_detrended"],
        s=2,
        color="crimson",
        alpha=0.5,
        label=f"First orbit from {START_DATE_LABEL}",
    )
    ax.set_title(f"2D Celestial Trajectory: {body.upper()}")
    ax.set_xlabel("Relative Right Ascension (Degrees)")
    ax.set_ylabel("Relative Declination (Degrees)")
    ax.grid(True, linestyle="--", alpha=0.5)
    ax.legend(loc="upper right")
    fig.tight_layout()
    fig.savefig(output_path, dpi=300)
    plt.close(fig)


def plot_spectrum(body, frequencies, power, peaks, x_limit, output_path):
    """Plot the spectrum up to x_limit and label its highest peaks."""
    fig, ax = plt.subplots(figsize=(8, 6))
    ax.plot(frequencies, power, color="midnightblue", lw=1.2)
    ax.set_xlim(0.0, x_limit)

    labeled_peaks = peaks[frequencies[peaks] <= x_limit][:LABELED_PEAK_COUNT]
    for rank, frequency in enumerate(frequencies[labeled_peaks]):
        color = "crimson" if rank == 0 else "forestgreen"
        ax.axvline(
            frequency,
            color=color,
            linestyle=":" if rank == 0 else "--",
            alpha=0.6,
        )
        ax.text(
            frequency,
            np.max(power) * (0.85 - rank * 0.08),
            f" {format_period(frequency)}",
            color=color,
            fontsize=9,
            weight="bold",
        )

    ax.set_title(f"Lomb-Scargle Spectrum: {body.upper()}")
    ax.set_xlabel("Cycles / Day")
    ax.set_ylabel("Spectral Power")
    ax.grid(True, linestyle="--", alpha=0.5)
    fig.tight_layout()
    fig.savefig(output_path, dpi=300)
    plt.close(fig)


def process_body(body, x_limit, orbital_period):
    print(f"Analyzing {body.upper()}...")

    trajectory = load_trajectory(body, ["time_point", "ra_detrended", "dec_detrended"])
    days = trajectory["time_point"]
    frequencies = frequency_grid(TOTAL_DAYS)
    power_ra = windowed_power(days, trajectory["ra_detrended"], frequencies)
    power_dec = windowed_power(days, trajectory["dec_detrended"], frequencies)
    combined_power = power_ra + power_dec
    peaks = find_spectrum_peaks(combined_power)

    table_path = fft_output_dir / f"{body}_fft.tsv"
    build_peak_table(peaks[:TABLE_PEAK_COUNT], frequencies, power_ra, power_dec).to_csv(
        table_path, sep="\t", index=False, float_format="%.5f"
    )

    trajectory_plot_path = plot_output_dir / f"{body}_trajectory.png"
    plot_trajectory(body, trajectory, orbital_period, trajectory_plot_path)

    spectrum_plot_path = plot_output_dir / f"{body}_spectrum.png"
    plot_spectrum(body, frequencies, combined_power, peaks, x_limit, spectrum_plot_path)

    return table_path, trajectory_plot_path, spectrum_plot_path


def main():
    fft_output_dir.mkdir(parents=True, exist_ok=True)
    print(f"Writing high-precision FFT tables to: {fft_output_dir}")

    plot_output_dir.mkdir(parents=True, exist_ok=True)
    print(f"Writing plot outputs to: {plot_output_dir}")

    jobs = [(body.name, body.x_limit, body.orbital_period) for body in CELESTIAL_BODIES]
    for paths in run_body_jobs(process_body, jobs):
        print(f"Saved: {', '.join(str(path) for path in paths)}")

    print(f"All subplot files written to: {plot_output_dir}")


if __name__ == "__main__":
    main()
