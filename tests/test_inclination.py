import pandas as pd

from inclination import declination_range


def test_declination_range():
    assert declination_range(pd.Series([1.0, -2.0, 3.0])) == (-2.0, 3.0, 5.0)
