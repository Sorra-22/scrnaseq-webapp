"""The app's data layer (app/viewdata.py): read-only access and the summaries it computes."""

from __future__ import annotations

import sys
from datetime import datetime
from pathlib import Path

import pandas as pd
import pytest
from sqlalchemy import text
from sqlalchemy.exc import OperationalError

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "app"))
import viewdata as vd  # noqa: E402

from scpipe import db  # noqa: E402


def test_top_marker_genes_keeps_order_without_repeats():
    mk = pd.DataFrame(
        {"cluster_id": [0, 0, 0, 1, 1], "gene": ["A", "B", "C", "B", "D"], "rank": [1, 2, 3, 1, 2]}
    )
    assert vd.top_marker_genes(mk, 2) == ["A", "B", "D"]


def test_agreement_matches_definitions():
    obs = pd.DataFrame({"marker_label": ["T", "T", "B", "B"], "celltypist_label": ["T", "T", "B", "NK"]})
    out = vd.agreement(obs)
    assert out["fraction_same"] == 0.75
    assert 0 < out["ari"] < 1
    assert vd.confusion(obs).loc["B", "NK"] == 1


def test_app_database_connection_is_read_only(tmp_path):
    path = tmp_path / "t.db"
    engine = db.get_engine(path)
    db.start_run(
        engine,
        db.Run(
            run_id="r1",
            dataset_id="d",
            config_yaml="dataset:\n  name: D\n  species: human\n  tissue: t\n  url: https://x\n",
            config_hash="h",
            package_versions={},
            started_at=datetime(2026, 1, 1),
            status="completed",
            h5ad_path="x.h5ad",
        ),
    )
    ro = vd.get_engine(path)
    runs = vd.list_runs(ro)
    assert list(runs["dataset_name"]) == ["D"]
    with pytest.raises(OperationalError, match="readonly"), ro.begin() as conn:
        conn.execute(text("delete from runs"))
