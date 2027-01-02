from pathlib import Path
from typing import NamedTuple

TOTAL_DAYS = 365.25 * 300  # 300 Years

START_TIME_TT = "1726-01-01 00:00:00"
START_DATE_LABEL = START_TIME_TT.split()[0]


class Body(NamedTuple):
    name: str
    x_limit: float  # Upper end of the spectrum plot in cycles per day
    orbital_period: float  # Days
    apparent_radius_deg: float


# Keep the settings of a body together so that it can be toggled in one place.
CELESTIAL_BODIES = [
    Body("sun", 0.007, 365.25, 0.2666),  # Sidereal year
    Body("moon", 0.08, 27.322, 0.2725),  # Sidereal month
    Body("mercury", 0.02, 87.969, 0.0012),
    Body("venus", 0.005, 224.701, 0.0040),
    Body("mars", 0.003, 686.971, 0.0018),
    Body("jupiter", 0.003, 4332.589, 0.0055),
    Body("saturn", 0.003, 10759.22, 0.0024),
]

# Anchor the tables to this folder so that every script finds them from any
# working directory.
TRAJECTORY_TABLES_DIR = Path(__file__).resolve().parent / "trajectories"

WORKER_COUNT = 8
