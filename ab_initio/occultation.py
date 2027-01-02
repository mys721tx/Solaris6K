from datetime import datetime, timedelta
from pathlib import Path

import numpy as np
import pandas as pd

from constants import CELESTIAL_BODIES, START_TIME_TT
from jobs import run_body_jobs
from observatory import add_pointing_noise, apparent_position
from trajectories import load_trajectory

output_tsv_path = Path("moon_occultation_events.tsv")
SIMULATION_START = datetime.strptime(START_TIME_TT, "%Y-%m-%d %H:%M:%S")

# Adaptive refinement settings.
COARSE_TRIGGER_MOON_RADII = 2.0
REFINEMENT_PADDING_MINUTES = 60.0
REFINEMENT_STEP_MINUTES = 1.0

HOUR_IN_DAYS = 1.0 / 24.0
MINUTE_IN_DAYS = 1.0 / 1440.0
MERGE_EPSILON_DAYS = 1.0 / 86400.0

OUTPUT_COLUMNS = [
    "body",
    "event_index",
    "external_ingress",
    "internal_ingress",
    "internal_egress",
    "external_egress",
    "external_occultation_time",
    "internal_occultation_time",
    "ingress_egress_center_angle_deg",
]


def merge_time_windows(windows, gap_days):
    if not windows:
        return []

    sorted_windows = sorted(windows, key=lambda window: window[0])
    merged = [sorted_windows[0]]

    for start, end in sorted_windows[1:]:
        last_start, last_end = merged[-1]
        if start - last_end <= gap_days + MERGE_EPSILON_DAYS:
            merged[-1] = (last_start, max(last_end, end))
        else:
            merged.append((start, end))

    return merged


def extend_window(window, padding_minutes):
    padding_days = padding_minutes * MINUTE_IN_DAYS
    return window[0] - padding_days, window[1] + padding_days


def interpolate_crossing_time(day_a, day_b, value_a, value_b, threshold):
    delta = value_b - value_a
    if delta == 0:
        return day_b
    ratio = (threshold - value_a) / delta
    ratio = np.clip(ratio, 0.0, 1.0)
    return day_a + (day_b - day_a) * ratio


def extract_contact_times(
    day_offsets, separations_deg, outer_threshold_deg, inner_threshold_deg
):
    external_ingress = None
    internal_ingress = None
    internal_egress = None
    external_egress = None

    for index in range(len(separations_deg) - 1):
        sep_a = separations_deg[index]
        sep_b = separations_deg[index + 1]
        day_a = day_offsets[index]
        day_b = day_offsets[index + 1]

        if external_ingress is None and sep_a > outer_threshold_deg >= sep_b:
            external_ingress = interpolate_crossing_time(
                day_a,
                day_b,
                sep_a,
                sep_b,
                outer_threshold_deg,
            )

        if internal_ingress is None and sep_a > inner_threshold_deg >= sep_b:
            internal_ingress = interpolate_crossing_time(
                day_a,
                day_b,
                sep_a,
                sep_b,
                inner_threshold_deg,
            )

        if internal_ingress is not None and internal_egress is None:
            if sep_a <= inner_threshold_deg < sep_b:
                internal_egress = interpolate_crossing_time(
                    day_a,
                    day_b,
                    sep_a,
                    sep_b,
                    inner_threshold_deg,
                )

        if external_ingress is not None and external_egress is None:
            if sep_a <= outer_threshold_deg < sep_b:
                external_egress = interpolate_crossing_time(
                    day_a,
                    day_b,
                    sep_a,
                    sep_b,
                    outer_threshold_deg,
                )

    return (
        external_ingress,
        internal_ingress,
        internal_egress,
        external_egress,
    )


def angular_separation_deg(ra1_deg, dec1_deg, ra2_deg, dec2_deg):
    ra1_rad = np.radians(ra1_deg)
    dec1_rad = np.radians(dec1_deg)
    ra2_rad = np.radians(ra2_deg)
    dec2_rad = np.radians(dec2_deg)

    cos_sep = np.sin(dec1_rad) * np.sin(dec2_rad) + np.cos(dec1_rad) * np.cos(
        dec2_rad
    ) * np.cos(ra1_rad - ra2_rad)
    cos_sep = np.clip(cos_sep, -1.0, 1.0)
    return np.degrees(np.arccos(cos_sep))


def wrapped_delta_ra_deg(ra_a_deg, ra_b_deg):
    return ((ra_a_deg - ra_b_deg + 180.0) % 360.0) - 180.0


def vector_angle_deg(vector_a, vector_b):
    if vector_a is None or vector_b is None:
        return None

    norm_a = np.linalg.norm(vector_a)
    norm_b = np.linalg.norm(vector_b)
    if norm_a == 0.0 or norm_b == 0.0:
        return None

    cosine = np.dot(vector_a, vector_b) / (norm_a * norm_b)
    cosine = np.clip(cosine, -1.0, 1.0)
    return float(np.degrees(np.arccos(cosine)))


def contact_snapshot(
    contact_points,
    fine_days,
    contact_time,
):
    if contact_time is None:
        return None

    contact_index = int(np.argmin(np.abs(fine_days - contact_time)))
    return contact_points.iloc[contact_index]


def center_to_body_vector(snapshot):
    if snapshot is None:
        return None

    return np.array(
        [
            wrapped_delta_ra_deg(snapshot["body_ra_noisy"], snapshot["moon_ra_noisy"]),
            snapshot["body_dec_noisy"] - snapshot["moon_dec_noisy"],
        ],
        dtype=float,
    )


def day_offset_to_date_string(day_offset):
    """Return the date. A missing contact gives an empty string."""
    if day_offset is None:
        return ""

    total_seconds = int(np.round(float(day_offset) * 86400.0))
    timestamp = SIMULATION_START + timedelta(seconds=total_seconds)
    return timestamp.strftime("%Y-%m-%d %H:%M:%S")


def format_occultation_duration(start_day_offset, end_day_offset):
    if start_day_offset is None or end_day_offset is None:
        return ""

    duration_seconds = int(
        np.round((float(end_day_offset) - float(start_day_offset)) * 86400.0)
    )
    if duration_seconds < 0:
        return ""

    return str(duration_seconds)


def find_coarse_windows(body_data, moon_data, threshold_deg):
    """Return the time windows in which the body is close to the moon."""
    coarse_data = body_data.merge(
        moon_data,
        on="time_point",
        how="inner",
        suffixes=("_body", "_moon"),
    )
    separation_deg = angular_separation_deg(
        coarse_data["ra_filtered_body"].to_numpy(),
        coarse_data["dec_filtered_body"].to_numpy(),
        coarse_data["ra_filtered_moon"].to_numpy(),
        coarse_data["dec_filtered_moon"].to_numpy(),
    )
    close_days = coarse_data["time_point"].to_numpy()[separation_deg <= threshold_deg]
    point_windows = [(float(day), float(day)) for day in close_days]
    return merge_time_windows(point_windows, gap_days=HOUR_IN_DAYS)


def refinement_days(window):
    """Return the fine time grid of a padded window."""
    start, end = extend_window(window, REFINEMENT_PADDING_MINUTES)
    step = REFINEMENT_STEP_MINUTES * MINUTE_IN_DAYS
    return np.arange(start, end + step / 2.0, step)


def observe_contact_points(body, days, rng):
    """Return noisy positions of the moon and the body."""
    points = {}
    for label, name in (("moon", "moon"), ("body", body)):
        coords = apparent_position(name, days)
        ra, dec = add_pointing_noise(coords.ra.deg, coords.dec.deg, rng)
        points[f"{label}_ra_noisy"] = ra
        points[f"{label}_dec_noisy"] = dec

    return pd.DataFrame(points)


def build_event(days, contact_points, moon_radius_deg, body_radius_deg):
    """Return the event columns. Disks that stay apart give None."""
    outer_threshold_deg = moon_radius_deg + body_radius_deg
    inner_threshold_deg = abs(moon_radius_deg - body_radius_deg)

    separation_deg = angular_separation_deg(
        contact_points["body_ra_noisy"].to_numpy(),
        contact_points["body_dec_noisy"].to_numpy(),
        contact_points["moon_ra_noisy"].to_numpy(),
        contact_points["moon_dec_noisy"].to_numpy(),
    )
    if np.min(separation_deg) > outer_threshold_deg:
        return None

    (
        external_ingress,
        internal_ingress,
        internal_egress,
        external_egress,
    ) = extract_contact_times(
        days,
        separation_deg,
        outer_threshold_deg,
        inner_threshold_deg,
    )

    # Internal contacts have a meaning only if the moon can cover the body.
    if moon_radius_deg <= body_radius_deg:
        internal_ingress = None
        internal_egress = None

    center_angle_deg = vector_angle_deg(
        center_to_body_vector(contact_snapshot(contact_points, days, external_ingress)),
        center_to_body_vector(contact_snapshot(contact_points, days, external_egress)),
    )

    return {
        "external_ingress": day_offset_to_date_string(external_ingress),
        "internal_ingress": day_offset_to_date_string(internal_ingress),
        "internal_egress": day_offset_to_date_string(internal_egress),
        "external_egress": day_offset_to_date_string(external_egress),
        "external_occultation_time": format_occultation_duration(
            external_ingress,
            external_egress,
        ),
        "internal_occultation_time": format_occultation_duration(
            internal_ingress,
            internal_egress,
        ),
        "ingress_egress_center_angle_deg": (
            "" if center_angle_deg is None else center_angle_deg
        ),
    }


def process_body(body, body_radius_deg, moon_radius_deg):
    rng = np.random.default_rng(42 + sum(ord(char) for char in body))

    columns = ["time_point", "ra_filtered", "dec_filtered"]
    windows = find_coarse_windows(
        load_trajectory(body, columns),
        load_trajectory("moon", columns),
        COARSE_TRIGGER_MOON_RADII * moon_radius_deg,
    )

    events = []
    for window in windows:
        days = refinement_days(window)
        contact_points = observe_contact_points(body, days, rng)
        event = build_event(days, contact_points, moon_radius_deg, body_radius_deg)
        if event is not None:
            events.append({"body": body, "event_index": len(events), **event})

    return events


def build_event_table(rows):
    events = pd.DataFrame(rows, columns=OUTPUT_COLUMNS)
    return events.sort_values(
        by=["body", "external_ingress", "event_index"],
        kind="stable",
    ).reset_index(drop=True)


def main():
    radii = {body.name: body.apparent_radius_deg for body in CELESTIAL_BODIES}
    moon_radius_deg = radii.pop("moon")

    jobs = [(name, radius, moon_radius_deg) for name, radius in radii.items()]
    results = run_body_jobs(process_body, jobs)
    events = build_event_table([row for rows in results for row in rows])

    events.to_csv(output_tsv_path, sep="\t", index=False)
    print(f"Wrote occultation event table to: {output_tsv_path}")


if __name__ == "__main__":
    main()
