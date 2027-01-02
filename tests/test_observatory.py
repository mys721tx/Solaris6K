import numpy as np
import pytest

from observatory import add_pointing_noise


@pytest.mark.parametrize("dec_deg", [0.0, 60.0])
def test_noise_on_the_sky_is_equal_in_both_directions(dec_deg):
    count = 200_000
    ra, dec = np.full(count, 180.0), np.full(count, dec_deg)
    ra_noisy, dec_noisy = add_pointing_noise(ra, dec, np.random.default_rng(1), 0.05)

    on_sky_ra = (ra_noisy - ra) * np.cos(np.radians(dec_deg))
    assert on_sky_ra.std() == pytest.approx(0.05, rel=0.02)
    assert (dec_noisy - dec).std() == pytest.approx(0.05, rel=0.02)


def test_noisy_ra_is_wrapped():
    ra = np.tile([0.0, 359.999], 500)
    ra_noisy, _ = add_pointing_noise(ra, np.zeros(1000), np.random.default_rng(1))
    assert ra_noisy.min() >= 0
    assert ra_noisy.max() <= 360
    # Some samples cross the boundary in each direction.
    assert (ra_noisy[::2] > 359).any()
    assert (ra_noisy[1::2] < 1).any()
