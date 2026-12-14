"""Slim export of finished runs for the deployed app (Phase 6): `python -m scpipe export-app-data`.

For each run it writes app_data/<run_id>.h5ad with only what the app shows:
- obs (cluster, labels, QC metrics, marker scores) and the UMAP coordinates,
- log-normalized expression for a subset of genes: the highly variable genes, every stored
  marker gene of every cluster, the curated marker-list genes and the config's UMAP genes.
No raw counts layer, PCA or neighbor graphs. Expression is stored as float32, gzip-compressed.

It also writes app_data/scpipe.db: a copy of the results database holding only the exported
runs, with each run's h5ad_path pointing at its slim file. The app needs nothing else.
"""

from __future__ import annotations

import sqlite3
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp
import yaml
from anndata.io import read_elem

from scpipe import db
from scpipe.annotate import load_marker_file

TABLES = ["runs", "step_timings", "qc_summary", "clustering", "markers", "annotations"]
SIZE_LIMIT_MB = 50.0


def _run_row(src_db: Path, run_id: str) -> dict:
    with sqlite3.connect(src_db) as con:
        con.row_factory = sqlite3.Row
        row = con.execute("select * from runs where run_id = ?", (run_id,)).fetchone()
    if row is None:
        raise ValueError(f"run {run_id!r} not found in {src_db}")
    if row["status"] != "completed":
        raise ValueError(f"run {run_id!r} has status {row['status']!r}; only completed runs can be exported")
    return dict(row)


def genes_to_keep(var: pd.DataFrame, src_db: Path, run_id: str, config_yaml: str, root: Path) -> list[str]:
    """HVGs, stored markers, curated marker genes and UMAP sanity genes, in the data's gene order."""
    keep = set(var.index[var["highly_variable"].astype(bool)])
    with sqlite3.connect(src_db) as con:
        keep |= {g for (g,) in con.execute("select distinct gene from markers where run_id = ?", (run_id,))}
    cfg = yaml.safe_load(config_yaml)
    spec = load_marker_file(root / cfg["annotation"]["marker_file"])
    for entry in spec["cell_types"].values():
        keep |= set(entry["genes"])
    keep |= set(cfg.get("figures", {}).get("umap_genes", []))
    return [g for g in var.index if g in keep]


def slim_h5ad(src: Path, dst: Path, genes: list[str]) -> dict:
    """Write the slim AnnData. Returns a small summary for logging."""
    with h5py.File(src, "r") as f:
        obs = read_elem(f["obs"])
        var = read_elem(f["var"])
        umap = read_elem(f["obsm"]["X_umap"])
        X = read_elem(f["X"])
    idx = var.index.get_indexer(genes)
    X = sp.csr_matrix(X)[:, idx].astype(np.float32)
    keep_var_cols = [c for c in ["gene_ids", "highly_variable", "n_cells"] if c in var.columns]
    slim = ad.AnnData(X=X, obs=obs, var=var.iloc[idx][keep_var_cols].copy())
    slim.obsm["X_umap"] = np.asarray(umap, dtype=np.float32)
    slim.uns["export"] = {
        "source_h5ad": str(src),
        "n_genes_source": int(len(var)),
        "n_genes_kept": len(genes),
    }
    dst.parent.mkdir(parents=True, exist_ok=True)
    slim.write_h5ad(dst, compression="gzip")
    return {"cells": slim.n_obs, "genes": slim.n_vars, "of_genes": len(var), "mb": dst.stat().st_size / 1e6}


def copy_db(src_db: Path, dst_db: Path, run_ids: list[str], h5ad_paths: dict[str, str]) -> None:
    """Fresh database with the same schema, holding only the given runs."""
    if dst_db.exists():
        dst_db.unlink()
    db.get_engine(dst_db).dispose()  # creates the schema from the SQLAlchemy models
    marks = ",".join("?" for _ in run_ids)
    con = sqlite3.connect(dst_db)
    try:
        con.execute("attach database ? as src", (str(src_db),))
        for t in TABLES:
            cols = [r[1] for r in con.execute(f"pragma main.table_info({t})")]
            col_list = ",".join(cols)
            con.execute(
                f"insert into main.{t} ({col_list}) select {col_list} from src.{t} where run_id in ({marks})",
                run_ids,
            )
        for rid, path in h5ad_paths.items():
            con.execute("update main.runs set h5ad_path = ? where run_id = ?", (path, rid))
        con.commit()
        con.execute("detach database src")
        con.execute("vacuum")
    finally:
        con.close()


def export(run_ids: list[str], src_db: Path, out_dir: Path, root: Path) -> list[dict]:
    """Export runs to out_dir. Paths in the copied database are relative to root."""
    if not run_ids:
        raise ValueError("give at least one run ID")
    out_dir.mkdir(parents=True, exist_ok=True)
    for old in out_dir.glob("*.h5ad"):  # app_data holds exactly the exported runs
        old.unlink()
    report, paths = [], {}
    for rid in run_ids:
        row = _run_row(src_db, rid)
        src_h5ad = root / row["h5ad_path"]
        with h5py.File(src_h5ad, "r") as f:
            var = read_elem(f["var"])
        genes = genes_to_keep(var, src_db, rid, row["config_yaml"], root)
        dst = out_dir / f"{rid}.h5ad"
        info = slim_h5ad(src_h5ad, dst, genes)
        paths[rid] = str(dst.relative_to(root)) if dst.is_relative_to(root) else str(dst)
        report.append({"run_id": rid, **info})
    copy_db(src_db, out_dir / "scpipe.db", run_ids, paths)
    total = sum(p.stat().st_size for p in out_dir.iterdir() if p.is_file()) / 1e6
    report.append({"run_id": "TOTAL app_data", "mb": total})
    if total > SIZE_LIMIT_MB:
        raise RuntimeError(f"app_data is {total:.1f} MB, over the {SIZE_LIMIT_MB:.0f} MB limit")
    return report
