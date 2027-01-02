import numpy as np
import pytest

from lomb_scargle import (
    build_peak_table,
    find_spectrum_peaks,
    format_period,
    frequency_grid,
    windowed_power,
)


def test_frequency_grid_starts_at_one_cycle_per_span():
    frequencies = frequency_grid(400)
    assert frequencies[0] == 1 / 400
    assert frequencies[-1] == 2


def test_known_period_is_recovered_from_uneven_samples():
    rng = np.random.default_rng(1)
    days = np.sort(rng.uniform(0, 1000, 3000))
    signal = np.sin(2 * np.pi * days / 27.3) + rng.normal(0, 0.1, len(days))
    frequencies = np.linspace(0.001, 0.2, 20_000)

    peaks = find_spectrum_peaks(windowed_power(days, signal, frequencies))
    assert 1 / frequencies[peaks[0]] == pytest.approx(27.3, rel=1e-3)


def test_peaks_are_sorted_by_power_and_small_peaks_are_removed():
    power = np.zeros(200)
    power[[30, 90, 150]] = [0.5, 1.0, 0.02]
    assert find_spectrum_peaks(power).tolist() == [90, 30]


def test_close_peaks_keep_only_the_highest():
    power = np.zeros(200)
    power[[50, 60]] = [0.8, 1.0]
    assert find_spectrum_peaks(power).tolist() == [60]


def test_peak_table_combines_both_powers():
    table = build_peak_table(
        np.array([1, 0]),
        np.array([0.5, 0.25]),
        np.array([1.0, 2.0]),
        np.array([10.0, 20.0]),
    )
    assert table["period_days"].tolist() == [4.0, 2.0]
    assert table["period_hours"].tolist() == [96.0, 48.0]
    assert table["power_combined"].tolist() == [22.0, 11.0]


@pytest.mark.parametrize(
    ("frequency", "label"), [(0.1, "10.00d"), (1.0, "1.00d"), (2.0, "12.0h")]
)
def test_period_label(frequency, label):
    assert format_period(frequency) == label
