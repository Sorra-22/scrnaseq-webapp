"""Normalization (step 5), HVG selection (step 6), PCA (step 7), neighbors and UMAP (step 8)."""

from __future__ import annotations

import anndata as ad
import numpy as np
import scanpy as sc

from scpipe.config import PipelineConfig


def normalize(adata: ad.AnnData, cfg: PipelineConfig) -> None:
    """Scale each cell to target_sum counts, then log1p. adata.X becomes log-normalized.

    Raw counts stay in adata.layers['counts']. 1e4 + log1p is what CellTypist models expect.
    """
    sc.pp.normalize_total(adata, target_sum=cfg.normalization.target_sum)
    sc.pp.log1p(adata)


def select_hvgs(adata: ad.AnnData, cfg: PipelineConfig) -> None:
    """seurat_v3 HVG selection on raw counts (it models the mean-variance trend of counts)."""
    sc.pp.highly_variable_genes(
        adata,
        flavor=cfg.hvg.flavor,
        n_top_genes=cfg.hvg.n_top_genes,
        layer="counts" if cfg.hvg.flavor == "seurat_v3" else None,
    )


def run_pca(adata: ad.AnnData, cfg: PipelineConfig) -> None:
    """PCA on the HVGs of the log-normalized matrix. adata.X is never overwritten."""
    if cfg.pca.scale:
        sub = adata[:, adata.var["highly_variable"]].copy()
        sc.pp.scale(sub, max_value=10)
        sc.pp.pca(sub, n_comps=cfg.pca.n_comps, random_state=cfg.pca.random_state)
        adata.obsm["X_pca"] = sub.obsm["X_pca"]
        adata.uns["pca"] = sub.uns["pca"]
    else:
        sc.pp.pca(
            adata,
            n_comps=cfg.pca.n_comps,
            mask_var="highly_variable",
            random_state=cfg.pca.random_state,
        )


def neighbors_and_umap(adata: ad.AnnData, cfg: PipelineConfig) -> None:
    sc.pp.neighbors(
        adata,
        n_neighbors=cfg.neighbors.n_neighbors,
        n_pcs=cfg.pca.n_pcs_for_neighbors,
        random_state=cfg.neighbors.random_state,
    )
    sc.tl.umap(adata, min_dist=cfg.umap.min_dist, random_state=cfg.umap.random_state)


def pca_variance_summary(adata: ad.AnnData) -> dict:
    ratio = np.asarray(adata.uns["pca"]["variance_ratio"])
    cum = np.cumsum(ratio)
    return {
        "variance_ratio": [float(x) for x in ratio],
        "cumulative": [float(x) for x in cum],
    }
