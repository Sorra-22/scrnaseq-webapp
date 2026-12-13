"""Leiden resolution sweep with silhouette and seed-stability ARI (step 9).

For each resolution:
- n_clusters: how many clusters Leiden finds (with the first seed).
- silhouette: how well separated the clusters are in PCA space, from -1 to 1. For each cell it
  compares the mean distance to its own cluster with the mean distance to the nearest other
  cluster. It is computed on the same PCs used for the neighbor graph, on a fixed random
  subsample of cells to keep it fast. It tends to favour few, coarse clusters, so it is not
  used on its own.
- stability_ari: Leiden is randomised. We rerun it with several seeds and compute the adjusted
  Rand index (ARI) between every pair of runs, then take the mean. ARI is 1 when two runs give
  the same partition and about 0 for chance agreement. High stability means the clusters are a
  property of the data, not of the random seed.
"""

from __future__ import annotations

from itertools import combinations

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
from sklearn.metrics import adjusted_rand_score, silhouette_score

from scpipe.config import PipelineConfig


def res_key(resolution: float) -> str:
    return f"leiden_r{resolution:.2f}"


def run_leiden(adata: ad.AnnData, resolution: float, seed: int, n_iterations: int) -> np.ndarray:
    tmp_key = "_leiden_tmp"
    sc.tl.leiden(
        adata,
        resolution=resolution,
        random_state=seed,
        flavor="igraph",
        n_iterations=n_iterations,
        directed=False,
        key_added=tmp_key,
    )
    labels = adata.obs[tmp_key].to_numpy()
    del adata.obs[tmp_key]
    return labels


def resolution_sweep(adata: ad.AnnData, cfg: PipelineConfig) -> pd.DataFrame:
    """Run the sweep. Stores the first-seed labels of each resolution in adata.obs."""
    cc = cfg.clustering
    X = adata.obsm["X_pca"][:, : cfg.pca.n_pcs_for_neighbors]
    sample_size = min(cc.silhouette_max_cells, adata.n_obs)
    rows = []
    for res in cc.resolutions:
        runs = [run_leiden(adata, res, s, cc.leiden_n_iterations) for s in cc.stability_seeds]
        aris = [adjusted_rand_score(a, b) for a, b in combinations(runs, 2)]
        labels = runs[0]
        n_clusters = len(np.unique(labels))
        sil = (
            float(
                silhouette_score(X, labels, sample_size=sample_size, random_state=cc.silhouette_random_state)
            )
            if n_clusters > 1
            else float("nan")
        )
        adata.obs[res_key(res)] = pd.Categorical(labels)
        rows.append(
            {
                "resolution": res,
                "n_clusters": n_clusters,
                "silhouette": sil,
                "stability_ari": float(np.mean(aris)),
                "stability_ari_min": float(np.min(aris)),
                "n_clusters_per_seed": ",".join(str(len(np.unique(r))) for r in runs),
            }
        )
        print(
            f"  res {res:.2f}: {n_clusters} clusters, silhouette {sil:.3f}, "
            f"stability ARI {np.mean(aris):.3f}",
            flush=True,
        )
    return pd.DataFrame(rows)


def set_chosen_clustering(adata: ad.AnnData, resolution: float) -> None:
    """Copy the chosen resolution's labels to adata.obs['cluster'], ordered by cluster size."""
    labels = adata.obs[res_key(resolution)].astype(str)
    # renumber so cluster 0 is the largest, which makes tables easier to read
    order = labels.value_counts().index
    mapping = {old: str(i) for i, old in enumerate(order)}
    adata.obs["cluster"] = pd.Categorical(labels.map(mapping), categories=[str(i) for i in range(len(order))])
