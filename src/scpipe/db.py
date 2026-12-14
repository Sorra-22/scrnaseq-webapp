"""SQLite results database (results/scpipe.db) through SQLAlchemy 2.x.

Six tables, one row set per pipeline run. The `runs` row is written when a run starts (status
"running") and updated when it ends ("completed", "awaiting_resolution_choice" or "failed"), so a
crashed run is still visible. Everything else is written in one transaction at the end, so a
run never has half of its results in the database.

The Streamlit app reads only from this database and the h5ad files it points to.
"""

from __future__ import annotations

from datetime import datetime
from pathlib import Path

import pandas as pd
from sqlalchemy import JSON, Boolean, DateTime, Float, ForeignKey, Integer, String, Text, create_engine
from sqlalchemy.engine import Engine
from sqlalchemy.orm import DeclarativeBase, Mapped, Session, mapped_column


class Base(DeclarativeBase):
    pass


class Run(Base):
    __tablename__ = "runs"
    run_id: Mapped[str] = mapped_column(String, primary_key=True)
    dataset_id: Mapped[str] = mapped_column(String, index=True)
    config_yaml: Mapped[str] = mapped_column(Text)
    config_hash: Mapped[str] = mapped_column(String)
    package_versions: Mapped[dict] = mapped_column(JSON)
    started_at: Mapped[datetime] = mapped_column(DateTime)
    finished_at: Mapped[datetime | None] = mapped_column(DateTime, nullable=True)
    runtime_s: Mapped[float | None] = mapped_column(Float, nullable=True)
    status: Mapped[str] = mapped_column(String)
    h5ad_path: Mapped[str | None] = mapped_column(String, nullable=True)


class StepTiming(Base):
    __tablename__ = "step_timings"
    id: Mapped[int] = mapped_column(Integer, primary_key=True, autoincrement=True)
    run_id: Mapped[str] = mapped_column(ForeignKey("runs.run_id"), index=True)
    step_name: Mapped[str] = mapped_column(String)
    runtime_s: Mapped[float] = mapped_column(Float)


class QCSummary(Base):
    __tablename__ = "qc_summary"
    run_id: Mapped[str] = mapped_column(ForeignKey("runs.run_id"), primary_key=True)
    n_cells_raw: Mapped[int] = mapped_column(Integer)
    n_cells_post_qc: Mapped[int] = mapped_column(Integer)
    n_doublets_removed: Mapped[int] = mapped_column(Integer)
    n_genes_post_filter: Mapped[int] = mapped_column(Integer)
    median_counts: Mapped[float] = mapped_column(Float)
    median_genes: Mapped[float] = mapped_column(Float)
    median_pct_mito: Mapped[float] = mapped_column(Float)
    thresholds: Mapped[dict] = mapped_column(JSON)


class Clustering(Base):
    __tablename__ = "clustering"
    id: Mapped[int] = mapped_column(Integer, primary_key=True, autoincrement=True)
    run_id: Mapped[str] = mapped_column(ForeignKey("runs.run_id"), index=True)
    resolution: Mapped[float] = mapped_column(Float)
    n_clusters: Mapped[int] = mapped_column(Integer)
    silhouette: Mapped[float] = mapped_column(Float)
    stability_ari: Mapped[float] = mapped_column(Float)
    chosen: Mapped[bool] = mapped_column(Boolean)


class Marker(Base):
    __tablename__ = "markers"
    id: Mapped[int] = mapped_column(Integer, primary_key=True, autoincrement=True)
    run_id: Mapped[str] = mapped_column(ForeignKey("runs.run_id"), index=True)
    cluster_id: Mapped[str] = mapped_column(String)
    gene: Mapped[str] = mapped_column(String)
    rank: Mapped[int] = mapped_column(Integer)
    logfc: Mapped[float] = mapped_column(Float)
    pval_adj: Mapped[float] = mapped_column(Float)


class Annotation(Base):
    __tablename__ = "annotations"
    id: Mapped[int] = mapped_column(Integer, primary_key=True, autoincrement=True)
    run_id: Mapped[str] = mapped_column(ForeignKey("runs.run_id"), index=True)
    cluster_id: Mapped[str] = mapped_column(String)
    n_cells: Mapped[int] = mapped_column(Integer)
    marker_label: Mapped[str] = mapped_column(String)
    marker_score: Mapped[float] = mapped_column(Float)
    celltypist_label: Mapped[str] = mapped_column(String)
    celltypist_fraction: Mapped[float] = mapped_column(Float)
    labels_agree: Mapped[bool] = mapped_column(Boolean)


def get_engine(db_path: str | Path) -> Engine:
    db_path = Path(db_path)
    db_path.parent.mkdir(parents=True, exist_ok=True)
    engine = create_engine(f"sqlite:///{db_path}")
    Base.metadata.create_all(engine)
    return engine


def start_run(engine: Engine, run: Run) -> None:
    with Session(engine) as s, s.begin():
        s.add(run)


def finish_run(engine: Engine, run_id: str, **fields) -> None:
    with Session(engine) as s, s.begin():
        run = s.get(Run, run_id)
        for k, v in fields.items():
            setattr(run, k, v)


def write_results(
    engine: Engine,
    run_id: str,
    timings: dict[str, float],
    qc: dict,
    sweep: pd.DataFrame,
    markers: pd.DataFrame | None,
    annotations: pd.DataFrame | None,
) -> None:
    """Write all result rows for one run in a single transaction."""
    with Session(engine) as s, s.begin():
        s.add_all(StepTiming(run_id=run_id, step_name=k, runtime_s=v) for k, v in timings.items())
        s.add(
            QCSummary(
                run_id=run_id,
                n_cells_raw=qc["n_cells_raw"],
                n_cells_post_qc=qc["n_cells_post_qc"],
                n_doublets_removed=qc["n_doublets_removed"],
                n_genes_post_filter=qc["n_genes_post_filter"],
                median_counts=qc["median_counts"],
                median_genes=qc["median_genes"],
                median_pct_mito=qc["median_pct_mito"],
                thresholds=qc["thresholds"],
            )
        )
        s.add_all(
            Clustering(
                run_id=run_id,
                resolution=float(r.resolution),
                n_clusters=int(r.n_clusters),
                silhouette=float(r.silhouette),
                stability_ari=float(r.stability_ari),
                chosen=bool(r.chosen),
            )
            for r in sweep.itertuples()
        )
        if markers is not None:
            s.add_all(
                Marker(
                    run_id=run_id,
                    cluster_id=str(r.cluster_id),
                    gene=r.gene,
                    rank=int(r.rank),
                    logfc=float(r.logfc),
                    pval_adj=float(r.pval_adj),
                )
                for r in markers.itertuples()
            )
        if annotations is not None:
            s.add_all(
                Annotation(
                    run_id=run_id,
                    cluster_id=str(r.cluster_id),
                    n_cells=int(r.n_cells),
                    marker_label=r.marker_label,
                    marker_score=float(r.marker_score),
                    celltypist_label=r.celltypist_label,
                    celltypist_fraction=float(r.celltypist_fraction),
                    labels_agree=bool(r.labels_agree),
                )
                for r in annotations.itertuples()
            )
