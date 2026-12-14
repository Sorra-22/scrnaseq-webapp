"""The turnaround calculation (benchmarks/compute_turnaround.py) on made-up numbers in temp files."""

from __future__ import annotations

import sqlite3
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "benchmarks"))
import compute_turnaround as ct  # noqa: E402


def _db(tmp_path: Path, runtime_s: float = 120.0) -> Path:
    p = tmp_path / "t.db"
    with sqlite3.connect(p) as con:
        con.execute("create table runs (run_id text, runtime_s real, status text)")
        con.execute("insert into runs values ('r1', ?, 'completed')", (runtime_s,))
    return p


def test_reduction_uses_runtime_from_database(tmp_path):
    csv = tmp_path / "t.csv"
    csv.write_text(
        "approach,dataset_id,run_id,date,hands_on_min,wall_clock_min,review_min,notes\n"
        "manual_notebook,d,,x,40,100,,\n"
        "pipeline,d,r1,x,,,8,\n"
    )
    (r,) = ct.compute(csv, _db(tmp_path, runtime_s=120.0))
    assert r["pipeline_runtime_min_from_db"] == 2.0
    assert r["pipeline_wall_clock_min"] == 10.0
    assert r["turnaround_reduction"] == pytest.approx(0.9)
    assert r["hands_on_reduction"] == pytest.approx(0.8)


def test_blank_template_is_rejected(tmp_path):
    template = Path(__file__).resolve().parents[1] / "benchmarks" / "turnaround.csv"
    with pytest.raises(SystemExit, match="empty|needs a run_id"):
        ct.compute(template, _db(tmp_path))


def test_unknown_run_is_rejected(tmp_path):
    csv = tmp_path / "t.csv"
    csv.write_text(
        "approach,dataset_id,run_id,date,hands_on_min,wall_clock_min,review_min,notes\n"
        "manual_notebook,d,,x,40,100,,\npipeline,d,nope,x,,,8,\n"
    )
    with pytest.raises(SystemExit, match="not in"):
        ct.compute(csv, _db(tmp_path))
