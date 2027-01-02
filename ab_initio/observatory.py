import astropy.units as u
import numpy as np
from astropy.coordinates import (
    AltAz,
    EarthLocation,
    get_body,
    solar_system_ephemeris,
)
from astropy.time import Time, TimeDelta
from astropy.utils import iers

from constants import START_TIME_TT

# Tell astropy to silently ignore the missing historical EOP data
iers.conf.iers_degraded_accuracy = "ignore"

# Use the local DE440 ephemeris (covers 1550–2650 AD).
# Switch to DE441 for a broader historical range (−13200 to +17191).
EPHEMERIS = "de440"

LOCATION = EarthLocation(lat=0 * u.deg, lon=0 * u.deg, height=0 * u.m)

# Use scale="tt" (Terrestrial Time) for pre-1960 dates.
# UTC is only formally defined from 1960 onward.
START_TIME = Time(START_TIME_TT, scale="tt")

# Pointing error in degrees (2 arcminutes)
NOISE_STD_DEG = 2.0 / 60.0


def use_ephemeris():
    """Select the ephemeris on first use. Importing this module stays cheap."""
    if solar_system_ephemeris.get() != EPHEMERIS:
        solar_system_ephemeris.set(EPHEMERIS)


def apparent_position(body, days):
    """Return the topocentric position of a body at days after the start."""
    use_ephemeris()
    times = START_TIME + TimeDelta(days * u.day)
    return get_body(body, times, location=LOCATION)


def apparent_altitude(coords):
    """Return the geometric altitude in degrees."""
    use_ephemeris()
    frame = AltAz(obstime=coords.obstime, location=LOCATION)
    return coords.transform_to(frame).alt.deg


def add_pointing_noise(ra_deg, dec_deg, rng, noise_std_deg=NOISE_STD_DEG):
    """Return RA and declination with the same on-sky error in both directions.

    The RA noise is divided by cos(dec). The RA is wrapped to 0-360 degrees.
    """
    ra_noise = rng.normal(0, noise_std_deg, size=len(ra_deg))
    dec_noise = rng.normal(0, noise_std_deg, size=len(dec_deg))
    ra_noisy = (ra_deg + ra_noise / np.cos(np.radians(dec_deg))) % 360.0
    return ra_noisy, dec_deg + dec_noise
