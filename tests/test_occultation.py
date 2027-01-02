from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

from observatory import NOISE_STD_DEG
from occultation import (
    OUTPUT_COLUMNS,
    angular_separation_deg,
    build_event,
    build_event_table,
    day_offset_to_date_string,
    extract_contact_times,
    find_coarse_windows,
    format_occultation_duration,
    interpolate_crossing_time,
    merge_time_windows,
    observe_contact_points,
    refinement_days,
    vector_angle_deg,
    wrapped_delta_ra_deg,
)

MOON_RADIUS = 0.25
MINUTE = 1 / 1440


def crossing(closest_dec, speed_deg_per_min=0.01):
    """Return contact points of a body that passes a resting moon."""
    minutes = np.arange(-60, 61)
    points = pd.DataFrame(
        {
            "moon_ra_noisy": 0.0,
            "moon_dec_noisy": 0.0,
            "body_ra_noisy": minutes * speed_deg_per_min % 360,
            "body_dec_noisy": closest_dec,
        },
        index=range(len(minutes)),
    )
    return 1 + minutes * MINUTE, points


def test_windows_within_the_gap_are_merged():
    windows = [(5.0, 6.0), (0.0, 1.0), (1.5, 2.0)]
    assert merge_time_windows(windows, gap_days=0.5) == [(0.0, 2.0), (5.0, 6.0)]
    assert merge_time_windows([], gap_days=0.5) == []


def test_a_contained_window_keeps_the_later_end():
    assert merge_time_windows([(0.0, 5.0), (1.0, 2.0)], gap_days=0) == [(0.0, 5.0)]


def test_crossing_time_is_interpolated():
    assert interpolate_crossing_time(1.0, 2.0, 10.0, 0.0, 2.5) == 1.75
    assert interpolate_crossing_time(1.0, 2.0, 3.0, 3.0, 3.0) == 2.0


def test_all_contacts_are_found():
    separations = np.array([4.0, 2.0, 0.0, 2.0, 4.0])
    contacts = extract_contact_times(np.arange(5.0), separations, 3.0, 1.0)
    assert contacts == (0.5, 1.5, 2.5, 3.5)


def test_partial_pass_has_no_internal_contact():
    separations = np.array([4.0, 2.0, 4.0])
    contacts = extract_contact_times(np.arange(3.0), separations, 3.0, 1.0)
    assert contacts == (0.5, None, None, 1.5)


def test_angular_separation():
    assert angular_separation_deg(0, 0, 90, 0) == pytest.approx(90)
    assert angular_separation_deg(10, 90, 200, 90) == pytest.approx(0, abs=1e-6)
    assert angular_separation_deg(359.5, 0, 0.5, 0) == pytest.approx(1)


def test_ra_difference_is_wrapped():
    assert wrapped_delta_ra_deg(0.5, 359.5) == pytest.approx(1)
    assert wrapped_delta_ra_deg(359.5, 0.5) == pytest.approx(-1)


def test_vector_angle():
    east, north, zero = np.array([2.0, 0.0]), np.array([0.0, 3.0]), np.zeros(2)
    assert vector_angle_deg(east, north) == pytest.approx(90)
    assert vector_angle_deg(east, -east) == pytest.approx(180)
    assert vector_angle_deg(east, zero) is None
    assert vector_angle_deg(None, east) is None


def test_date_and_duration_strings():
    assert day_offset_to_date_string(1.5) == "1726-01-02 12:00:00"
    assert day_offset_to_date_string(None) == ""
    assert format_occultation_duration(1.0, 1.5) == "43200"
    assert format_occultation_duration(None, 1.5) == ""
    assert format_occultation_duration(1.5, 1.0) == ""


def test_coarse_windows_use_only_shared_close_samples():
    columns = ["time_point", "ra_filtered", "dec_filtered"]
    half_hour = 1 / 48
    days = [0.0, half_hour, 1.0, 2.0, 3.0]
    body = pd.DataFrame([(day, 0.0, 0.0) for day in days], columns=columns)
    # The moon is far away on day 1 and below the horizon on day 3.
    moon = pd.DataFrame(
        [(day, 50.0 if day == 1.0 else 0.1, 0.0) for day in days[:-1]],
        columns=columns,
    )
    assert find_coarse_windows(body, moon, 0.5) == [(0.0, half_hour), (2.0, 2.0)]
    assert find_coarse_windows(body, moon, 0.05) == []


def test_refinement_pads_an_hour_in_minute_steps():
    days = refinement_days((1.0, 1.0))
    assert len(days) == 121
    assert days[0] == pytest.approx(1 - 1 / 24)
    assert days[-1] == pytest.approx(1 + 1 / 24)


def test_contact_points_have_equal_on_sky_noise(monkeypatch):
    days = np.zeros(50_000)
    dec = {"moon": 0.0, "mars": 60.0}

    def position(body, days):
        return SimpleNamespace(
            ra=SimpleNamespace(deg=np.full(len(days), 180.0)),
            dec=SimpleNamespace(deg=np.full(len(days), dec[body])),
        )

    monkeypatch.setattr("occultation.apparent_position", position)
    points = observe_contact_points("mars", days, np.random.default_rng(1))

    for label, dec_deg in (("moon", 0.0), ("body", 60.0)):
        assert points[f"{label}_dec_noisy"].mean() == pytest.approx(dec_deg, abs=0.01)
        on_sky_ra = points[f"{label}_ra_noisy"] * np.cos(np.radians(dec_deg))
        assert on_sky_ra.std() == pytest.approx(NOISE_STD_DEG, rel=0.03)
        assert points[f"{label}_dec_noisy"].std() == pytest.approx(
            NOISE_STD_DEG, rel=0.03
        )


def test_central_event():
    days, points = crossing(closest_dec=0.0)
    event = build_event(days, points, MOON_RADIUS, 0.05)
    # The disks touch 0.30 degrees apart. The body is covered within 0.20.
    assert event["external_ingress"] == "1726-01-01 23:30:00"
    assert event["internal_ingress"] == "1726-01-01 23:40:00"
    assert event["internal_egress"] == "1726-01-02 00:20:00"
    assert event["external_egress"] == "1726-01-02 00:30:00"
    assert event["external_occultation_time"] == "3600"
    assert event["internal_occultation_time"] == "2400"
    assert event["ingress_egress_center_angle_deg"] == pytest.approx(180)


def test_grazing_event_has_no_internal_contact():
    days, points = crossing(closest_dec=0.22)
    event = build_event(days, points, MOON_RADIUS, 0.05)
    assert event["external_ingress"]
    assert event["internal_ingress"] == ""
    assert event["internal_occultation_time"] == ""


def test_larger_body_has_no_internal_contact():
    days, points = crossing(closest_dec=0.0)
    event = build_event(days, points, MOON_RADIUS, 0.30)
    assert event["external_ingress"]
    assert event["internal_ingress"] == event["internal_egress"] == ""


def test_a_miss_is_no_event():
    days, points = crossing(closest_dec=0.5)
    assert build_event(days, points, MOON_RADIUS, 0.05) is None


def test_event_table_is_sorted_and_keeps_its_columns_when_empty():
    rows = [
        {"body": "venus", "event_index": 0, "external_ingress": "1800-01-01"},
        {"body": "mars", "event_index": 1, "external_ingress": "1900-01-01"},
        {"body": "mars", "event_index": 0, "external_ingress": "1750-01-01"},
    ]
    table = build_event_table(rows)
    assert table["body"].tolist() == ["mars", "mars", "venus"]
    assert table["event_index"].tolist() == [0, 1, 0]
    assert build_event_table([]).columns.tolist() == OUTPUT_COLUMNS
