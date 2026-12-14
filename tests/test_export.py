"""Slim export for the deployed app: keeps the chosen genes, values, obs and UMAP unchanged."""

from __future__ import annotations

import anndata as ad
import numpy as np

from scpipe.export import slim_h5ad


def test_slim_h5ad_keeps_selected_genes_and_values(tmp_path, counts_adata):
    full = counts_adata
    full.X = full.X.astype(np.float32)
    full.obsm["X_umap"] = np.random.default_rng(0).normal(size=(full.n_obs, 2))
    src = tmp_path / "full.h5ad"
    full.write_h5ad(src)

    genes = ["BMK2", "AMK1", "MT-1"]
    info = slim_h5ad(src, tmp_path / "slim.h5ad", genes)
    slim = ad.read_h5ad(tmp_path / "slim.h5ad")

    assert info["genes"] == 3 and info["of_genes"] == full.n_vars and info["cells"] == full.n_obs
    assert list(slim.var_names) == genes
    assert (slim.obs_names == full.obs_names).all()
    assert list(slim.obs.columns) == list(full.obs.columns)
    np.testing.assert_allclose(slim.obsm["X_umap"], full.obsm["X_umap"], rtol=1e-6)
    dense = lambda m: m.toarray() if hasattr(m, "toarray") else np.asarray(m)  # noqa: E731
    np.testing.assert_array_equal(dense(slim.X), dense(full[:, genes].X))
