"""Exploration: is the mitochondrial ceiling removing damaged cells or healthy ones?

Not part of the pipeline. Produces evidence for the qc.pct_mito_ceiling decision.

1. How many cells pass full QC under different mito ceilings (other QC rules unchanged).
2. Do high-mito cells look damaged? Damaged cells typically have low total counts and few
   genes, because cytoplasmic mRNA leaks out while mitochondrial transcripts stay. Healthy cells
   with high mito should have normal counts and genes.
3. Is high mito concentrated in one cell type (biology) or spread across a separate low-quality
   group? A quick, exploration-only clustering of cells that pass the MAD rules (no ceiling).

Usage: python scripts/explore_mito_ceiling.py --config configs/pbmc10k.yaml
Writes results/explorations/<dataset_id>_mito/.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import scanpy as sc  # noqa: E402

from scpipe import io, qc  # noqa: E402
from scpipe.config import load_config  # noqa: E402

CEILINGS = [8, 10, 12, 15, 20, 100]  # 100 = no ceiling, MAD rule only
MITO_BINS = [0, 5, 8, 10, 12, 15, 20, 100]
EXPLORE_RESOLUTION = 0.5  # exploration only; the real resolution sweep is Phase 2


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", type=Path, required=True)
    args = ap.parse_args()
    cfg = load_config(args.config)
    out = cfg.output.results_dir / "explorations" / f"{cfg.dataset.id}_mito"
    out.mkdir(parents=True, exist_ok=True)

    adata = io.load_10x(cfg.dataset.h5_path())
    qc.add_qc_metrics(adata, cfg.qc)
    obs = adata.obs

    # 1. cells passing under each ceiling
    rows = []
    for c in CEILINGS:
        q = cfg.qc.model_copy(update={"pct_mito_ceiling": float(c)})
        mask, thr = qc.qc_outliers(adata, q)
        rows.append(
            {
                "ceiling_pct": c if c < 100 else "none (MAD only)",
                "mito_upper_used": round(thr["pct_counts_mt"]["upper_used"], 2),
                "n_removed_by_mito": thr["pct_counts_mt"]["n_flagged"],
                "n_cells_pass_qc": int((~mask).sum()),
            }
        )
    ceilings = pd.DataFrame(rows)
    ceilings.to_csv(out / "cells_by_ceiling.csv", index=False)
    print(ceilings.to_string(index=False))

    # 2. counts and genes by mito bin, on cells that pass the non-mito rules
    q_none = cfg.qc.model_copy(update={"pct_mito_ceiling": 100.0})
    mask_none, thr_none = qc.qc_outliers(adata, q_none)
    # switch the mito rule off entirely to get cells that pass only the non-mito rules
    q_off = cfg.qc.model_copy(update={"pct_mito_ceiling": 100.0, "mad_pct_mito": 1e9})
    mask_non_mito, _ = qc.qc_outliers(adata, q_off)
    sub = obs[~mask_non_mito]
    sub = sub.assign(mito_bin=pd.cut(sub["pct_counts_mt"], MITO_BINS, right=False))
    by_bin = (
        sub.groupby("mito_bin", observed=True)
        .agg(
            n_cells=("total_counts", "size"),
            median_total_counts=("total_counts", "median"),
            median_genes=("n_genes_by_counts", "median"),
        )
        .reset_index()
    )
    by_bin["mito_bin"] = by_bin["mito_bin"].astype(str)
    by_bin.to_csv(out / "counts_genes_by_mito_bin.csv", index=False)
    print("\n", by_bin.to_string(index=False))

    # 3. exploration clustering on cells passing MAD rules with no ceiling
    a = adata[~mask_none].copy()
    sc.pp.normalize_total(a, target_sum=cfg.normalization.target_sum)
    sc.pp.log1p(a)
    sc.pp.highly_variable_genes(a, flavor="seurat_v3", n_top_genes=cfg.hvg.n_top_genes, layer="counts")
    sc.pp.pca(a, n_comps=cfg.pca.n_comps, mask_var="highly_variable", random_state=0)
    sc.pp.neighbors(a, n_neighbors=cfg.neighbors.n_neighbors, n_pcs=cfg.pca.n_pcs_for_neighbors)
    sc.tl.umap(a, random_state=0)
    sc.tl.leiden(
        a,
        resolution=EXPLORE_RESOLUTION,
        random_state=0,
        flavor="igraph",
        n_iterations=2,
        key_added="explore_cluster",
    )
    genes = [g for g in cfg.figures.umap_genes if g in a.var_names]
    expr = (
        pd.DataFrame(a[:, genes].X.toarray(), columns=genes, index=a.obs_names)
        .groupby(a.obs["explore_cluster"], observed=True)
        .mean()
    )
    per_cluster = (
        a.obs.groupby("explore_cluster", observed=True)
        .agg(
            n_cells=("pct_counts_mt", "size"),
            median_pct_mito=("pct_counts_mt", "median"),
            pct_cells_above_8=("pct_counts_mt", lambda s: 100 * (s > 8).mean()),
            median_total_counts=("total_counts", "median"),
            median_genes=("n_genes_by_counts", "median"),
        )
        .join(expr.round(2))
        .reset_index()
    )
    per_cluster.to_csv(out / "mito_by_explore_cluster.csv", index=False)
    print("\n", per_cluster.round(1).to_string(index=False))

    # figures
    fig, ax = plt.subplots(figsize=(7, 4))
    ax.hist(obs["pct_counts_mt"], bins=np.arange(0, 40, 0.5), color="grey")
    ax.axvline(8, color="crimson", ls="--", label="8% ceiling (scverse book example)")
    ax.axvline(
        thr_none["pct_counts_mt"]["upper_used"],
        color="navy",
        ls="--",
        label=f"3-MAD upper ({thr_none['pct_counts_mt']['upper_used']:.1f}%)",
    )
    ax.axvline(float(np.median(obs["pct_counts_mt"])), color="k", ls=":", label="median")
    ax.set_xlabel("% mitochondrial counts")
    ax.set_ylabel("cells")
    ax.set_title(f"{cfg.dataset.id}: mitochondrial fraction, all {adata.n_obs:,} cells")
    ax.legend()
    fig.savefig(out / "mito_histogram.png", dpi=150, bbox_inches="tight")
    plt.close(fig)

    a.obs["above_8pct_mito"] = (a.obs["pct_counts_mt"] > 8).astype(str)
    fig = sc.pl.umap(
        a,
        color=["pct_counts_mt", "above_8pct_mito", "explore_cluster", "total_counts"] + genes,
        ncols=4,
        show=False,
        return_fig=True,
        frameon=False,
        s=4,
        vmax="p99",
    )
    fig.savefig(out / "umap_no_ceiling.png", dpi=150, bbox_inches="tight")
    plt.close(fig)

    (out / "summary.json").write_text(
        json.dumps(
            {
                "n_cells_raw": adata.n_obs,
                "median_pct_mito": float(np.median(obs["pct_counts_mt"])),
                "mad_upper_pct_mito": thr_none["pct_counts_mt"]["upper_used"],
                "n_cells_mad_rules_no_ceiling": int(a.n_obs),
                "explore_resolution": EXPLORE_RESOLUTION,
            },
            indent=2,
        )
    )
    print(f"\nwrote {out}")


if __name__ == "__main__":
    main()
