"""Shared fixtures. All data is synthetic and built in memory: no downloads, no real datasets."""

from __future__ import annotations

from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp

from scpipe.config import PipelineConfig, load_config

REPO = Path(__file__).resolve().parents[1]


@pytest.fixture
def repo_cwd(monkeypatch) -> Path:
    """Run from the repo root, because config paths (marker file, label map) are repo-relative."""
    monkeypatch.chdir(REPO)
    return REPO


@pytest.fixture
def cfg(repo_cwd) -> PipelineConfig:
    return load_config(REPO / "configs" / "pbmc10k.yaml")


@pytest.fixture
def raw_config_dict(repo_cwd) -> dict:
    import yaml

    return yaml.safe_load((REPO / "configs" / "pbmc10k.yaml").read_text())


def make_counts(n_per_type: int = 150, n_background: int = 300, seed: int = 0) -> ad.AnnData:
    """Synthetic raw-count AnnData with two cell types and mitochondrial genes.

    Genes: 3 mitochondrial (MT-1..3), 5 markers for type A (AMK1..5), 5 for type B (BMK1..5),
    and n_background shared genes. Type A cells express A markers highly and B markers barely;
    type B cells the reverse. obs["true_type"] holds the planted identity.
    """
    rng = np.random.default_rng(seed)
    n = 2 * n_per_type
    genes = (
        [f"MT-{i}" for i in range(1, 4)]
        + [f"AMK{i}" for i in range(1, 6)]
        + [f"BMK{i}" for i in range(1, 6)]
        + [f"G{i}" for i in range(n_background)]
    )
    true_type = np.array(["A"] * n_per_type + ["B"] * n_per_type)
    base = rng.gamma(2.0, 1.0, size=n_background)  # per-gene background level
    X = np.zeros((n, len(genes)))
    X[:, :3] = rng.poisson(5.0, size=(n, 3))
    hi, lo = 20.0, 0.2
    X[:, 3:8] = rng.poisson(np.where(true_type == "A", hi, lo)[:, None], size=(n, 5))
    X[:, 8:13] = rng.poisson(np.where(true_type == "B", hi, lo)[:, None], size=(n, 5))
    X[:, 13:] = rng.poisson(base, size=(n, n_background))
    adata = ad.AnnData(
        X=sp.csr_matrix(X.astype(np.float32)),
        obs=pd.DataFrame({"true_type": true_type}, index=[f"cell{i}" for i in range(n)]),
        var=pd.DataFrame(index=genes),
    )
    adata.layers["counts"] = adata.X.copy()
    return adata


@pytest.fixture
def counts_adata() -> ad.AnnData:
    return make_counts()
