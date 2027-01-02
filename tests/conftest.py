import matplotlib
import pytest
from astropy.utils import iers

# The tests run offline. Agg draws to files.
matplotlib.use("Agg")
iers.conf.auto_download = False


@pytest.fixture
def tables_dir(tmp_path, monkeypatch):
    """Redirect the trajectory tables to a temporary folder."""
    monkeypatch.setattr("trajectories.TRAJECTORY_TABLES_DIR", tmp_path)
    return tmp_path
