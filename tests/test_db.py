"""Database writes (scpipe.db): one run's rows, run status updates, and all-or-nothing results."""

from __future__ import annotations

from datetime import datetime

import pandas as pd
import pytest
from sqlalchemy import func, select
from sqlalchemy.orm import Session

from scpipe import db

RUN_ID = "test_20260101-000000_abcdef12"


def _run(run_id: str = RUN_ID) -> db.Run:
    return db.Run(
        run_id=run_id,
        dataset_id="test",
        config_yaml="dataset: {id: test}\n",
        config_hash="abcdef12" * 8,
        package_versions={"scanpy": "1.11.5"},
        started_at=datetime(2026, 1, 1),
        status="running",
    )


def _results():
    qc = {
        "n_cells_raw": 120,
        "n_cells_post_qc": 100,
        "n_doublets_removed": 4,
        "n_genes_post_filter": 900,
        "median_counts": 5000.5,
        "median_genes": 1500.0,
        "median_pct_mito": 4.2,
        "thresholds": {"pct_counts_mt": {"upper_used": 12.0}},
    }
    sweep = pd.DataFrame(
        {
            "resolution": [0.2, 0.4],
            "n_clusters": [3, 5],
            "silhouette": [0.4, 0.3],
            "stability_ari": [0.99, 0.9],
            "chosen": [False, True],
        }
    )
    markers = pd.DataFrame(
        {
            "cluster_id": ["0", "0", "1"],
            "gene": ["A", "B", "C"],
            "rank": [1, 2, 1],
            "logfc": [3.0, 2.0, 4.0],
            "pval_adj": [1e-10, 1e-5, 1e-20],
        }
    )
    annotations = pd.DataFrame(
        {
            "cluster_id": ["0", "1"],
            "n_cells": [60, 40],
            "marker_label": ["T", "B"],
            "marker_score": [0.8, 0.6],
            "celltypist_label": ["T", "NK"],
            "celltypist_fraction": [0.9, 0.7],
            "labels_agree": [True, False],
        }
    )
    return {"step": 1.5, "other": 0.5}, qc, sweep, markers, annotations


def _count(engine, model, run_id) -> int:
    with Session(engine) as s:
        return s.scalar(select(func.count()).select_from(model).where(model.run_id == run_id))


def test_full_run_is_written(tmp_path):
    engine = db.get_engine(tmp_path / "sub" / "t.db")  # parent folder is created
    run = _run()
    db.start_run(engine, run)
    db.write_results(engine, RUN_ID, *_results())
    db.finish_run(engine, RUN_ID, status="completed", runtime_s=2.0, h5ad_path="x.h5ad")

    expected = {db.StepTiming: 2, db.QCSummary: 1, db.Clustering: 2, db.Marker: 3, db.Annotation: 2}
    for model, n in expected.items():
        assert _count(engine, model, RUN_ID) == n, model.__tablename__
    with Session(engine) as s:
        stored = s.get(db.Run, RUN_ID)
        assert (stored.status, stored.runtime_s, stored.h5ad_path) == ("completed", 2.0, "x.h5ad")
        assert stored.package_versions == {"scanpy": "1.11.5"}  # JSON round-trip
        qc = s.get(db.QCSummary, RUN_ID)
        assert qc.thresholds["pct_counts_mt"]["upper_used"] == 12.0
        chosen = s.scalars(select(db.Clustering).where(db.Clustering.chosen)).all()
        assert [c.resolution for c in chosen] == [0.4]
        ann = s.scalars(select(db.Annotation).order_by(db.Annotation.cluster_id)).all()
        assert [a.labels_agree for a in ann] == [True, False]


def test_results_are_all_or_nothing(tmp_path):
    """If writing results fails partway, no result rows are left behind (one transaction)."""
    engine = db.get_engine(tmp_path / "t.db")
    run = _run()
    db.start_run(engine, run)
    timings, qc, sweep, markers, annotations = _results()
    bad_markers = markers.drop(columns="logfc")  # fails after timings, QC and clustering were added
    with pytest.raises(AttributeError):
        db.write_results(engine, RUN_ID, timings, qc, sweep, bad_markers, annotations)
    for model in (db.StepTiming, db.QCSummary, db.Clustering, db.Marker, db.Annotation):
        assert _count(engine, model, RUN_ID) == 0
    db.finish_run(engine, RUN_ID, status="failed")
    with Session(engine) as s:
        assert s.get(db.Run, RUN_ID).status == "failed"  # the failed run stays visible


def test_awaiting_resolution_run_has_no_markers(tmp_path):
    engine = db.get_engine(tmp_path / "t.db")
    run = _run()
    db.start_run(engine, run)
    timings, qc, sweep, _, _ = _results()
    db.write_results(engine, RUN_ID, timings, qc, sweep, None, None)
    assert _count(engine, db.Marker, RUN_ID) == 0
    assert _count(engine, db.Clustering, RUN_ID) == 2
