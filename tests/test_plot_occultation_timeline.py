import pandas as pd
import pytest

from plot_occultation_timeline import (
    CONTACT_COLUMNS,
    parse_intervals,
    plot_occultation_timeline,
)


@pytest.fixture
def events():
    complete = ["1800-01-01 00:00:00", "1800-01-01 01:00:00"]
    rows = [
        ["mars", *complete, "1800-01-01 00:10:00", "1800-01-01 00:50:00"],
        ["sun", *complete, None, None],
        ["venus", complete[0], None, None, None],
    ]
    return pd.DataFrame(rows, columns=["body", *CONTACT_COLUMNS])


def test_events_without_both_external_contacts_are_removed(events):
    timeline = parse_intervals(events)
    assert timeline["body"].tolist() == ["mars", "sun"]
    assert timeline["internal_ingress_dt"].isna().tolist() == [False, True]


def test_plot_is_written_only_for_plottable_events(events, tmp_path):
    path = tmp_path / "timeline.png"
    assert plot_occultation_timeline(events[events["body"] == "venus"], path) is False
    assert not path.exists()
    assert plot_occultation_timeline(events, path) is True
    assert path.stat().st_size > 0
