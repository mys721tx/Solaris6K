import pandas as pd
import pytest

from trajectories import load_trajectory, save_trajectory


def test_saved_columns_are_loaded(tables_dir):
    table = pd.DataFrame({"time_point": [0.0, 1.0], "a": [2.0, 3.0], "b": [4.0, 5.0]})
    path = save_trajectory("mars", table)

    assert path.parent == tables_dir
    loaded = load_trajectory("mars", ["time_point", "b"])
    pd.testing.assert_frame_equal(loaded, table[["time_point", "b"]])


def test_missing_file_is_rejected(tables_dir):
    with pytest.raises(FileNotFoundError, match="mars"):
        load_trajectory("mars", ["a"])


def test_empty_table_is_rejected(tables_dir):
    save_trajectory("mars", pd.DataFrame({"a": pd.Series(dtype=float)}))
    with pytest.raises(ValueError, match="is empty"):
        load_trajectory("mars", ["a"])


def test_missing_column_is_rejected(tables_dir):
    save_trajectory("mars", pd.DataFrame({"a": [1.0]}))
    with pytest.raises(ValueError, match=r"missing columns: \['b'\]"):
        load_trajectory("mars", ["a", "b"])
