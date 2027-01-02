import numpy as np

import observatory
from make_data import (
    build_trajectory,
    compute_coordinates,
    remove_linear_trend,
    sample_days,
)


def test_samples_are_half_an_hour_apart():
    days = sample_days(2)
    assert len(days) == 96
    assert days[0] == 0
    np.testing.assert_allclose(np.diff(days), 0.5 / 24)


def test_chunks_match_a_single_pass(monkeypatch):
    # The built-in ephemeris works offline.
    monkeypatch.setattr(observatory, "EPHEMERIS", "builtin")
    days = sample_days(1)
    whole = compute_coordinates("moon", days, chunk_size=len(days))
    chunked = compute_coordinates("moon", days, chunk_size=7)

    for expected, actual in zip(whole, chunked, strict=True):
        assert len(actual) == len(days)
        np.testing.assert_array_equal(actual, expected)


def test_moon_rises_and_sets_within_a_day(monkeypatch):
    monkeypatch.setattr(observatory, "EPHEMERIS", "builtin")
    _, dec, alt = compute_coordinates("moon", sample_days(1))
    assert alt.min() < 0 < alt.max()
    assert np.abs(dec).max() < 30


def test_linear_trend_is_removed():
    days = np.linspace(0, 100, 1001)
    wave = 0.1 * np.sin(2 * np.pi * days)
    residual = remove_linear_trend(days, 3 + 0.5 * days + wave)
    np.testing.assert_allclose(residual, np.degrees(wave), atol=0.1)


def test_samples_below_the_horizon_are_removed():
    days = np.arange(6.0)
    alt = np.array([10.0, -1.0, 0.0, 5.0, 20.0, 30.0])
    table = build_trajectory(days, days * 2, days * 3, alt)
    assert table["time_point"].tolist() == [0.0, 3.0, 4.0, 5.0]
    assert table["ra_filtered"].tolist() == [0.0, 6.0, 8.0, 10.0]
    assert table["dec_filtered"].tolist() == [0.0, 9.0, 12.0, 15.0]


def test_ra_is_unwrapped_before_detrending():
    days = np.arange(100.0)
    table = build_trajectory(days, days * 13 % 360, np.zeros(100), np.ones(100))
    np.testing.assert_allclose(table["ra_detrended"], 0, atol=1e-9)
