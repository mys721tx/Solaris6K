import os

import pytest

from jobs import run_body_jobs


def describe(body, number):
    return f"{body}{number}"


def raise_for_mars(body):
    if body == "mars":
        raise ValueError("boom")
    return body


def die_for_mars(body):
    if body == "mars":
        os._exit(1)
    return body


def test_results_are_returned_in_job_order():
    jobs = [("sun", 1), ("moon", 2), ("mars", 3)]
    assert run_body_jobs(describe, jobs) == ["sun1", "moon2", "mars3"]


def test_exception_is_reported_with_its_traceback(capsys):
    with pytest.raises(RuntimeError, match="body jobs failed"):
        run_body_jobs(raise_for_mars, [("sun",), ("mars",)])

    output = capsys.readouterr().out
    assert "Failed MARS" in output
    assert "ValueError: boom" in output
    assert "in raise_for_mars" in output
    assert "Failed SUN" not in output


def test_killed_worker_is_reported(capsys):
    with pytest.raises(RuntimeError, match="body jobs failed"):
        run_body_jobs(die_for_mars, [("sun",), ("mars",)])

    output = capsys.readouterr().out
    assert "Failed MARS" in output
    assert "BrokenProcessPool" in output
