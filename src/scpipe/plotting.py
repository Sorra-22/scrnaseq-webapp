"""Static figures written to results/<run_id>/figures/. All use the non-interactive Agg backend."""

from __future__ import annotations

from pathlib import Path

import anndata as ad
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import scanpy as sc  # noqa: E402


def _save(fig: plt.Figure, path: Path, dpi: int) -> str:
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=dpi, bbox_inches="tight")
    plt.close(fig)
    return str(path)


def qc_violins(
    obs, thresholds: dict, top_col: str, title: str, path: Path, dpi: int, show_lines: bool
) -> str:
    """Violin + jittered points for the four QC metrics, with the filtering thresholds drawn."""
    panels = [
        ("total_counts", "Total counts per cell", "log1p_total_counts", True),
        ("n_genes_by_counts", "Genes detected per cell", "log1p_n_genes_by_counts", True),
        (top_col, "% counts in top 20 genes", top_col, False),
        ("pct_counts_mt", "% mitochondrial counts", "pct_counts_mt", False),
    ]
    fig, axes = plt.subplots(1, 4, figsize=(16, 4.5))
    rng = np.random.default_rng(0)
    for ax, (col, label, tkey, logscale) in zip(axes, panels, strict=True):
        v = obs[col].to_numpy(dtype=float)
        data = np.log10(v + 1) if logscale else v
        ax.violinplot(data, showextrema=False)
        ax.scatter(1 + rng.uniform(-0.2, 0.2, len(data)), data, s=0.5, alpha=0.3, c="k")
        if show_lines:
            t = thresholds[tkey]
            if tkey == "pct_counts_mt":
                lines = [t["upper_used"]]
            elif logscale:
                lines = [np.log10(t["lower_natural"] + 1), np.log10(t["upper_natural"] + 1)]
            else:
                lines = [t["lower"], t["upper"]]
            for y in lines:
                ax.axhline(y, color="crimson", ls="--", lw=1)
        ax.set_title(label)
        ax.set_xticks([])
        if logscale:
            ax.set_ylabel("log10(value + 1)")
    fig.suptitle(title)
    return _save(fig, path, dpi)


def counts_vs_genes(obs, path: Path, dpi: int) -> str:
    fig, ax = plt.subplots(figsize=(6, 5))
    order = np.argsort(obs["pct_counts_mt"].to_numpy())
    sca = ax.scatter(
        obs["total_counts"].to_numpy()[order],
        obs["n_genes_by_counts"].to_numpy()[order],
        c=obs["pct_counts_mt"].to_numpy()[order],
        s=2,
        cmap="viridis",
        vmax=np.percentile(obs["pct_counts_mt"], 99),
    )
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("Total counts")
    ax.set_ylabel("Genes detected")
    colors = obs["qc_outlier"].to_numpy()
    ax.scatter(
        obs["total_counts"].to_numpy()[colors],
        obs["n_genes_by_counts"].to_numpy()[colors],
        s=6,
        facecolors="none",
        edgecolors="crimson",
        linewidths=0.4,
        label="removed by QC",
    )
    ax.legend(loc="lower right")
    fig.colorbar(sca, label="% mitochondrial")
    ax.set_title("Counts vs genes before QC (red rings = removed)")
    return _save(fig, path, dpi)


def scrublet_hist(adata: ad.AnnData, path: Path, dpi: int) -> str:
    fig, axes = plt.subplots(1, 2, figsize=(11, 4))
    thr = adata.uns["scrublet"]["threshold"]
    axes[0].hist(adata.obs["doublet_score"], bins=80, color="grey")
    axes[0].set_yscale("log")
    axes[0].set_title("Observed cells")
    axes[1].hist(adata.uns["scrublet"]["doublet_scores_sim"], bins=80, color="grey")
    axes[1].set_yscale("log")
    axes[1].set_title("Simulated doublets")
    for ax in axes:
        ax.axvline(thr, color="crimson", ls="--", label=f"threshold {thr:.3f}")
        ax.set_xlabel("Scrublet doublet score")
        ax.legend()
    return _save(fig, path, dpi)


def pca_variance(ratio: list[float], n_used: int, path: Path, dpi: int) -> str:
    ratio_arr = np.asarray(ratio)
    x = np.arange(1, len(ratio_arr) + 1)
    fig, axes = plt.subplots(1, 2, figsize=(12, 4))
    axes[0].plot(x, ratio_arr, "o-", ms=3)
    axes[0].set_yscale("log")
    axes[0].set_ylabel("Variance ratio (log scale)")
    axes[1].plot(x, np.cumsum(ratio_arr), "o-", ms=3)
    axes[1].set_ylabel("Cumulative variance ratio")
    for ax in axes:
        ax.axvline(n_used, color="crimson", ls="--", label=f"PCs used: {n_used}")
        ax.set_xlabel("Principal component")
        ax.legend()
    fig.suptitle("PCA variance explained (2,000 HVGs)")
    return _save(fig, path, dpi)


def umap_panels(
    adata: ad.AnnData, keys: list[str], path: Path, dpi: int, title: str, legend_loc: str = "right margin"
) -> str:
    keys = [k for k in keys if k in adata.obs.columns or k in adata.var_names]
    fig = sc.pl.umap(
        adata,
        color=keys,
        ncols=4,
        show=False,
        return_fig=True,
        frameon=False,
        s=4,
        legend_loc=legend_loc,
        legend_fontsize=7,
        wspace=0.3,
    )
    fig.suptitle(title, y=1.02)
    return _save(fig, path, dpi)


def sweep_plot(sweep, chosen: float | None, path: Path, dpi: int) -> str:
    """Clusters, silhouette and seed-stability ARI across Leiden resolutions."""
    fig, axes = plt.subplots(1, 4, figsize=(18, 4))
    panels = [
        ("n_clusters", "Number of clusters"),
        ("silhouette", "Silhouette (PCA space)"),
        ("stability_ari", "Seed stability (mean pairwise ARI)"),
        ("n_types_found", "Known cell types separated"),
    ]
    for ax, (col, label) in zip(axes, panels, strict=True):
        ax.plot(sweep["resolution"], sweep[col], "o-")
        if col == "stability_ari":
            ax.plot(sweep["resolution"], sweep["stability_ari_min"], "x:", c="grey", label="min pair")
            ax.legend()
        if chosen is not None:
            ax.axvline(chosen, color="crimson", ls="--")
        ax.set_xlabel("Leiden resolution")
        ax.set_title(label)
    fig.suptitle("Resolution sweep" + (f" (chosen: {chosen})" if chosen is not None else ""))
    return _save(fig, path, dpi)


def marker_dotplot(adata: ad.AnnData, markers: dict[str, list[str]], path: Path, dpi: int) -> str:
    """Curated markers by cluster: dot size = fraction of cells expressing, colour = mean expr."""
    dp = sc.pl.dotplot(adata, markers, groupby="cluster", standard_scale="var", show=False, return_fig=True)
    dp.savefig(path, dpi=dpi, bbox_inches="tight")
    plt.close("all")
    return str(path)


def confusion_heatmap(conf, path: Path, dpi: int) -> str:
    frac = conf.div(conf.sum(axis=1), axis=0)
    fig, ax = plt.subplots(figsize=(1 + 0.7 * conf.shape[1], 1 + 0.5 * conf.shape[0]))
    im = ax.imshow(frac.to_numpy(), cmap="Blues", vmin=0, vmax=1)
    ax.set_xticks(range(conf.shape[1]), conf.columns, rotation=45, ha="right")
    ax.set_yticks(range(conf.shape[0]), conf.index)
    for i in range(conf.shape[0]):
        for j in range(conf.shape[1]):
            if conf.iat[i, j]:
                ax.text(
                    j,
                    i,
                    conf.iat[i, j],
                    ha="center",
                    va="center",
                    fontsize=7,
                    color="white" if frac.iat[i, j] > 0.5 else "black",
                )
    ax.set_xlabel("CellTypist label (mapped to coarse)")
    ax.set_ylabel("Marker-based label")
    ax.set_title("Cells per label pair (colour = row fraction)")
    fig.colorbar(im, label="fraction of marker-label cells")
    return _save(fig, path, dpi)
