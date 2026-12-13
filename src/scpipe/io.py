"""Loading 10x data (step 1), run IDs, package versions and writing run outputs (step 13)."""

from __future__ import annotations

import importlib.metadata
import json
import platform
from datetime import datetime
from pathlib import Path

import anndata as ad
import scanpy as sc

from scpipe.config import PipelineConfig

# Packages whose exact versions are recorded with every run.
TRACKED_PACKAGES = [
    "scanpy",
    "anndata",
    "numpy",
    "scipy",
    "pandas",
    "scikit-learn",
    "scikit-misc",
    "scikit-image",
    "igraph",
    "leidenalg",
    "umap-learn",
    "pynndescent",
    "celltypist",
    "h5py",
    "matplotlib",
    "pydantic",
    "SQLAlchemy",
]


def load_10x(path: Path) -> ad.AnnData:
    """Read a 10x filtered feature-barcode .h5 and keep raw counts in layers['counts'].

    Gene symbols are not unique in 10x references (a few symbols map to two Ensembl IDs),
    so var names are made unique by appending -1, -2, ...
    """
    adata = sc.read_10x_h5(path)
    adata.var_names_make_unique()
    adata.layers["counts"] = adata.X.copy()
    return adata


def make_run_id(cfg: PipelineConfig, now: datetime) -> str:
    return f"{cfg.dataset.id}_{now.strftime('%Y%m%d-%H%M%S')}_{cfg.config_hash()[:8]}"


def package_versions() -> dict[str, str]:
    versions = {"python": platform.python_version()}
    for pkg in TRACKED_PACKAGES:
        try:
            versions[pkg] = importlib.metadata.version(pkg)
        except importlib.metadata.PackageNotFoundError:
            versions[pkg] = "not installed"
    # Note: the conda-forge scikit-misc build reports 0.0.0 in its package metadata even though
    # conda installed 0.5.3 (pinned in environment.yml). We record what Python reports.
    return versions


def write_json(obj: dict, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(obj, indent=2, default=str))
