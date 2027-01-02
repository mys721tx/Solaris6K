import pandas as pd

from constants import TRAJECTORY_TABLES_DIR

HDF_KEY = "trajectory"


def trajectory_path(body):
    return TRAJECTORY_TABLES_DIR / f"{body}_trajectory.h5"


def save_trajectory(body, trajectory):
    path = trajectory_path(body)
    trajectory.to_hdf(path, key=HDF_KEY, mode="w")
    return path


def load_trajectory(body, columns):
    """Return the given columns of a trajectory table."""
    path = trajectory_path(body)
    if not path.exists():
        raise FileNotFoundError(f"Missing input HDF5 for {body}: {path}")

    trajectory = pd.read_hdf(path, key=HDF_KEY)
    if trajectory.empty:
        raise ValueError(f"Input HDF5 for {body} is empty: {path}")

    missing = set(columns).difference(trajectory.columns)
    if missing:
        raise ValueError(f"Input HDF5 for {body} is missing columns: {sorted(missing)}")

    return trajectory[list(columns)].copy()
