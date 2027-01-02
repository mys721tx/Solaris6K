import numpy as np
import pandas as pd

from constants import CELESTIAL_BODIES, TOTAL_DAYS, TRAJECTORY_TABLES_DIR
from jobs import run_body_jobs
from observatory import add_pointing_noise, apparent_altitude, apparent_position
from trajectories import save_trajectory

SAMPLES_PER_DAY = 48.0  # Every 30 minutes

# Number of samples transformed at once. This limits the memory of a worker.
CHUNK_SIZE = 250_000


def sample_days(total_days):
    return np.arange(0, total_days, 1.0 / SAMPLES_PER_DAY)


def compute_coordinates(body, days, chunk_size=CHUNK_SIZE):
    """Return the noiseless RA, declination, and altitude in degrees."""
    chunks = []
    for start in range(0, len(days), chunk_size):
        coords = apparent_position(body, days[start : start + chunk_size])
        chunks.append((coords.ra.deg, coords.dec.deg, apparent_altitude(coords)))

    ra, dec, alt = (np.concatenate(parts) for parts in zip(*chunks, strict=True))
    return ra, dec, alt


def remove_linear_trend(days, angles_rad):
    """Return the residuals of a straight line fit in degrees."""
    fit = np.polyfit(days, angles_rad, 1)
    return np.degrees(angles_rad - np.polyval(fit, days))


def build_trajectory(days, ra_deg, dec_deg, alt_deg):
    """Keep the samples above the horizon. The detrended angles are added."""
    above_horizon = alt_deg > 0
    days = days[above_horizon]
    ra_deg = ra_deg[above_horizon]
    dec_deg = dec_deg[above_horizon]

    return pd.DataFrame(
        {
            "time_point": days,
            "ra_filtered": ra_deg,
            "dec_filtered": dec_deg,
            "ra_detrended": remove_linear_trend(days, np.unwrap(np.radians(ra_deg))),
            "dec_detrended": remove_linear_trend(days, np.radians(dec_deg)),
        }
    )


def process_body(body):
    print(f"Analyzing {body.upper()}...")

    # Seed from the whole name so that each body has its own stable noise.
    rng = np.random.default_rng([42, *body.encode()])

    days = sample_days(TOTAL_DAYS)
    ra, dec, alt = compute_coordinates(body, days)
    ra_noisy, dec_noisy = add_pointing_noise(ra, dec, rng)
    return save_trajectory(body, build_trajectory(days, ra_noisy, dec_noisy, alt))


def main():
    TRAJECTORY_TABLES_DIR.mkdir(parents=True, exist_ok=True)
    print(f"Writing coordinate tables to: {TRAJECTORY_TABLES_DIR}")

    jobs = [(body.name,) for body in CELESTIAL_BODIES]
    for path in run_body_jobs(process_body, jobs):
        print(f"Saved trajectory data: {path}")

    print(f"All trajectory data written to: {TRAJECTORY_TABLES_DIR}")


if __name__ == "__main__":
    main()
