"""Read-only data access for the Streamlit app.

Everything the app shows comes from two places: the SQLite results database and the h5ad file
each run points to. Nothing here reruns any analysis. The functions only select, reshape and
summarise stored results (for example, mean expression of a gene per cluster for the dot plot).

No Streamlit code lives here, so these functions can be tested on their own. Caching is added
in app.py.

Paths:
- SCPIPE_DB: the database file (default results/scpipe.db in the repo, or app_data/scpipe.db when
  there are no local results, as on the deployed app).
- SCPIPE_ROOT: the folder that relative h5ad paths in the database are resolved against
  (default: the repo root).
"""

from __future__ import annotations

import json
import os
from dataclasses import dataclass
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp
import yaml
from anndata.io import read_elem
from sklearn.metrics import adjusted_rand_score
from sqlalchemy import create_engine, text
from sqlalchemy.engine import Engine

REPO = Path(__file__).resolve().parents[1]


def db_path() -> Path:
    """SCPIPE_DB if set; else the full local results; else the slim export used by the deployed app."""
    if "SCPIPE_DB" in os.environ:
        return Path(os.environ["SCPIPE_DB"])
    full = REPO / "results" / "scpipe.db"
    return full if full.exists() else REPO / "app_data" / "scpipe.db"


def data_root() -> Path:
    return Path(os.environ.get("SCPIPE_ROOT", REPO))


def get_engine(path: Path | None = None) -> Engine:
    path = Path(path or db_path())
    if not path.exists():
        raise FileNotFoundError(f"results database not found: {path}")
    # Read-only connection: the app can never change the database.
    return create_engine(f"sqlite:///file:{path}?mode=ro&uri=true")


def _query(engine: Engine, sql: str, **params) -> pd.DataFrame:
    with engine.connect() as conn:
        return pd.read_sql(text(sql), conn, params=params)


# ---- database tables -------------------------------------------------------------------------


def list_runs(engine: Engine, include_superseded: bool = False) -> pd.DataFrame:
    """Completed runs (newest first), with the dataset's display name taken from the stored config."""
    where = "" if include_superseded else "where status = 'completed'"
    runs = _query(
        engine,
        f"select run_id, dataset_id, status, started_at, runtime_s, config_yaml, config_hash, "
        f"package_versions, h5ad_path from runs {where} order by started_at desc",
    )
    cfgs = [yaml.safe_load(c) for c in runs["config_yaml"]]
    runs["dataset_name"] = [c["dataset"]["name"] for c in cfgs]
    runs["species"] = [c["dataset"]["species"] for c in cfgs]
    runs["tissue"] = [c["dataset"]["tissue"] for c in cfgs]
    runs["source_url"] = [c["dataset"]["url"] for c in cfgs]
    runs["umap_genes"] = [c.get("figures", {}).get("umap_genes", []) for c in cfgs]
    runs["package_versions"] = [json.loads(v) if isinstance(v, str) else v for v in runs["package_versions"]]
    return runs


def qc_summary(engine: Engine, run_id: str) -> dict:
    df = _query(engine, "select * from qc_summary where run_id = :r", r=run_id)
    if df.empty:
        return {}
    row = df.iloc[0].to_dict()
    if isinstance(row["thresholds"], str):
        row["thresholds"] = json.loads(row["thresholds"])
    return row


def step_timings(engine: Engine, run_id: str) -> pd.DataFrame:
    return _query(
        engine, "select step_name, runtime_s from step_timings where run_id = :r order by id", r=run_id
    )


def clustering_sweep(engine: Engine, run_id: str) -> pd.DataFrame:
    df = _query(
        engine,
        "select resolution, n_clusters, silhouette, stability_ari, chosen from clustering "
        "where run_id = :r order by resolution",
        r=run_id,
    )
    df["chosen"] = df["chosen"].astype(bool)
    return df


def markers(engine: Engine, run_id: str) -> pd.DataFrame:
    df = _query(
        engine,
        "select cluster_id, gene, rank, logfc, pval_adj from markers where run_id = :r",
        r=run_id,
    )
    df["cluster_id"] = df["cluster_id"].astype(int)
    return df.sort_values(["cluster_id", "rank"]).reset_index(drop=True)


def annotations(engine: Engine, run_id: str) -> pd.DataFrame:
    df = _query(
        engine,
        "select cluster_id, n_cells, marker_label, marker_score, celltypist_label, "
        "celltypist_fraction, labels_agree from annotations where run_id = :r",
        r=run_id,
    )
    df["cluster_id"] = df["cluster_id"].astype(int)
    df["labels_agree"] = df["labels_agree"].astype(bool)
    return df.sort_values("cluster_id").reset_index(drop=True)


# ---- cell-level data from the h5ad -----------------------------------------------------------


@dataclass
class CellData:
    """The parts of a run's h5ad the app needs: per-cell table, UMAP and log-normalized expression."""

    obs: pd.DataFrame
    umap: np.ndarray
    genes: pd.Index
    X: sp.csc_matrix  # cells x genes, column-compressed so one gene can be read quickly

    def gene_values(self, gene: str) -> np.ndarray:
        j = self.genes.get_loc(gene)
        return np.asarray(self.X[:, j].toarray()).ravel()


def resolve_h5ad(h5ad_path: str) -> Path:
    p = Path(h5ad_path)
    return p if p.is_absolute() else data_root() / p


def load_cells(h5ad_path: str | Path) -> CellData:
    """Read only obs, the UMAP coordinates and X from the h5ad (not the counts layer or graphs)."""
    with h5py.File(resolve_h5ad(str(h5ad_path)), "r") as f:
        obs = read_elem(f["obs"])
        umap = read_elem(f["obsm"]["X_umap"])
        var = read_elem(f["var"])
        X = read_elem(f["X"])
    X = sp.csc_matrix(X) if sp.issparse(X) else sp.csc_matrix(np.asarray(X))
    obs["cluster"] = obs["cluster"].astype(int)
    return CellData(obs=obs, umap=np.asarray(umap), genes=pd.Index(var.index), X=X)


def agreement(obs: pd.DataFrame) -> dict:
    """Cell-level agreement between marker labels and mapped CellTypist labels.

    Same definitions as the pipeline (scpipe.annotate.compare_annotations), recomputed from the
    labels stored in the h5ad.
    """
    m, c = obs["marker_label"].astype(str), obs["celltypist_label"].astype(str)
    return {"ari": float(adjusted_rand_score(m, c)), "fraction_same": float((m == c).mean())}


def confusion(obs: pd.DataFrame) -> pd.DataFrame:
    """Cells per (marker label, CellTypist label) pair. Rows: marker labels."""
    return pd.crosstab(obs["marker_label"].astype(str), obs["celltypist_label"].astype(str))


def dotplot_table(cells: CellData, genes: list[str]) -> pd.DataFrame:
    """Per cluster and gene: mean log-normalized expression and fraction of cells expressing it."""
    clusters = cells.obs["cluster"].to_numpy()
    rows = []
    for g in genes:
        v = cells.gene_values(g)
        df = pd.DataFrame({"cluster": clusters, "v": v})
        agg = df.groupby("cluster")["v"].agg(mean_expr="mean", frac_expr=lambda s: float((s > 0).mean()))
        agg["gene"] = g
        rows.append(agg.reset_index())
    return pd.concat(rows, ignore_index=True)


def top_marker_genes(marker_df: pd.DataFrame, per_cluster: int) -> list[str]:
    """The top N ranked markers of each cluster, in cluster order, without repeats."""
    seen: list[str] = []
    for _, grp in marker_df.sort_values(["cluster_id", "rank"]).groupby("cluster_id"):
        for g in grp["gene"].head(per_cluster):
            if g not in seen:
                seen.append(g)
    return seen
