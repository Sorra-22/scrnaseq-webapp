"""Exploration: sensitivity of Phase 1 results to two parameters.

Not part of the pipeline. Produces evidence for DECISIONS.md.

A. doublets.expected_doublet_rate: how many cells does Scrublet call at different expected
   rates, and how much do the calls overlap with the config value's calls?
B. pca.n_pcs_for_neighbors: how much does the downstream clustering change with the number of
   PCs? Leiden at one fixed resolution (exploration only) is compared across PC counts with the
   adjusted Rand index (ARI; 1 = identical partitions, 0 = chance agreement).

Usage: python scripts/explore_phase1_params.py --config configs/pbmc10k.yaml
Writes results/explorations/<dataset_id>_phase1_params/.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc
from sklearn.metrics import adjusted_rand_score

from scpipe import io, preprocess, qc
from scpipe.config import load_config

RATES = [0.03, 0.05, 0.076, 0.10]
N_PCS = [10, 15, 20, 30, 40, 50]
EXPLORE_RESOLUTION = 0.5


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", type=Path, required=True)
    args = ap.parse_args()
    cfg = load_config(args.config)
    out = cfg.output.results_dir / "explorations" / f"{cfg.dataset.id}_phase1_params"
    out.mkdir(parents=True, exist_ok=True)

    adata = io.load_10x(cfg.dataset.h5_path())
    qc.add_qc_metrics(adata, cfg.qc)
    adata, _ = qc.filter_cells_and_genes(adata, cfg.qc)

    # A. doublet rate
    calls = {}
    rows = []
    for r in RATES:
        a = adata.copy()
        sc.pp.scrublet(a, expected_doublet_rate=r, random_state=cfg.doublets.random_state)
        calls[r] = set(a.obs_names[a.obs["predicted_doublet"].to_numpy()])
        rows.append(
            {
                "expected_rate": r,
                "threshold": round(float(a.uns["scrublet"]["threshold"]), 4),
                "n_called": len(calls[r]),
                "pct_called": round(100 * len(calls[r]) / a.n_obs, 2),
            }
        )
    ref = calls[cfg.doublets.expected_doublet_rate]
    for row in rows:
        s = calls[row["expected_rate"]]
        row["jaccard_vs_config"] = round(len(s & ref) / len(s | ref), 3) if s | ref else 1.0
    dbl = pd.DataFrame(rows)
    dbl.to_csv(out / "doublet_rate_sensitivity.csv", index=False)
    print(dbl.to_string(index=False))

    # B. number of PCs, on the pipeline's post-doublet cells
    adata, _ = qc.remove_doublets(adata, cfg.doublets)
    preprocess.normalize(adata, cfg)
    preprocess.select_hvgs(adata, cfg)
    preprocess.run_pca(adata, cfg)
    labels = {}
    for n in N_PCS:
        sc.pp.neighbors(
            adata, n_neighbors=cfg.neighbors.n_neighbors, n_pcs=n, random_state=cfg.neighbors.random_state
        )
        sc.tl.leiden(
            adata,
            resolution=EXPLORE_RESOLUTION,
            random_state=0,
            flavor="igraph",
            n_iterations=2,
            key_added=f"leiden_{n}",
        )
        labels[n] = adata.obs[f"leiden_{n}"].to_numpy()
    ari = pd.DataFrame(
        [[adjusted_rand_score(labels[i], labels[j]) for j in N_PCS] for i in N_PCS],
        index=[f"{n} PCs" for n in N_PCS],
        columns=[f"{n} PCs" for n in N_PCS],
    ).round(3)
    n_clusters = pd.Series({n: len(np.unique(labels[n])) for n in N_PCS}, name="n_clusters")
    ari.to_csv(out / "n_pcs_leiden_ari.csv")
    n_clusters.to_csv(out / "n_pcs_n_clusters.csv")
    print("\nLeiden ARI between PC counts (resolution", EXPLORE_RESOLUTION, ")\n", ari.to_string())
    print("\nclusters per PC count:", n_clusters.to_dict())
    print(f"\nwrote {out}")


if __name__ == "__main__":
    main()
