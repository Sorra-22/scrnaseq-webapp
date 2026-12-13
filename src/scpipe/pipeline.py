"""Runs the pipeline steps in order, times each one, and writes outputs for the run."""

from __future__ import annotations

import time
from contextlib import contextmanager
from datetime import datetime
from pathlib import Path

import numpy as np
import yaml

from scpipe import io, plotting, preprocess, qc
from scpipe.config import PipelineConfig


class StepTimer:
    """Records wall-clock seconds per named step (used by the Phase 6 benchmark)."""

    def __init__(self) -> None:
        self.timings: dict[str, float] = {}

    @contextmanager
    def step(self, name: str):
        t0 = time.perf_counter()
        print(f"[{name}] ...", flush=True)
        yield
        self.timings[name] = round(time.perf_counter() - t0, 3)
        print(f"[{name}] done in {self.timings[name]:.1f}s", flush=True)


def run_pipeline(cfg: PipelineConfig, config_path: Path) -> dict:
    started = datetime.now()
    run_id = io.make_run_id(cfg, started)
    out = cfg.output.results_dir / run_id
    fig_dir = out / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)
    (out / "config.yaml").write_text(config_path.read_text())
    dpi = cfg.figures.dpi
    timer = StepTimer()
    figures: dict[str, str] = {}
    print(f"run_id: {run_id}")

    # 1. Load
    with timer.step("load"):
        adata = io.load_10x(cfg.dataset.h5_path())
    n_cells_raw, n_genes_raw = adata.n_obs, adata.n_vars

    # 2. QC metrics
    with timer.step("qc_metrics"):
        qc.add_qc_metrics(adata, cfg.qc)

    # 3. Cell and gene filtering
    with timer.step("qc_filter"):
        filtered, thresholds = qc.filter_cells_and_genes(adata, cfg.qc)
    top_col = f"pct_counts_in_top_{cfg.qc.top_n_genes}_genes"
    figures["qc_violin_pre"] = plotting.qc_violins(
        adata.obs,
        thresholds,
        top_col,
        f"QC metrics before filtering (n={adata.n_obs:,})",
        fig_dir / "qc_violin_pre.png",
        dpi,
        show_lines=True,
    )
    figures["qc_counts_vs_genes"] = plotting.counts_vs_genes(
        adata.obs, fig_dir / "qc_counts_vs_genes.png", dpi
    )
    n_cells_after_qc = filtered.n_obs
    adata = filtered

    # 4. Doublets
    with timer.step("doublets"):
        scored = adata  # remove_doublets adds scores to this object, then returns a filtered copy
        adata, doublet_info = qc.remove_doublets(scored, cfg.doublets)
    # plot scores for all cells, including the ones called doublets and removed
    figures["scrublet_scores"] = plotting.scrublet_hist(scored, fig_dir / "scrublet_scores.png", dpi)
    del scored
    figures["qc_violin_post"] = plotting.qc_violins(
        adata.obs,
        thresholds,
        top_col,
        f"QC metrics after filtering and doublet removal (n={adata.n_obs:,})",
        fig_dir / "qc_violin_post.png",
        dpi,
        show_lines=False,
    )

    # 5. Normalization
    with timer.step("normalize"):
        preprocess.normalize(adata, cfg)

    # 6. HVGs
    with timer.step("hvg"):
        preprocess.select_hvgs(adata, cfg)

    # 7. PCA
    with timer.step("pca"):
        preprocess.run_pca(adata, cfg)
    pca_summary = preprocess.pca_variance_summary(adata)
    figures["pca_variance"] = plotting.pca_variance(
        pca_summary["variance_ratio"], cfg.pca.n_pcs_for_neighbors, fig_dir / "pca_variance.png", dpi
    )

    # 8. Neighbors and UMAP
    with timer.step("neighbors_umap"):
        preprocess.neighbors_and_umap(adata, cfg)
    figures["umap_qc"] = plotting.umap_panels(
        adata,
        ["total_counts", "n_genes_by_counts", "pct_counts_mt", "doublet_score"],
        fig_dir / "umap_qc.png",
        dpi,
        "UMAP coloured by QC metrics",
    )
    if cfg.figures.umap_genes:
        figures["umap_genes"] = plotting.umap_panels(
            adata,
            cfg.figures.umap_genes,
            fig_dir / "umap_genes.png",
            dpi,
            "UMAP coloured by known marker genes (log-normalized expression)",
        )

    # 13 (partial). Write outputs
    with timer.step("write"):
        adata.write_h5ad(out / "adata.h5ad", compression="gzip")

    finished = datetime.now()
    obs = adata.obs
    summary = {
        "run_id": run_id,
        "dataset_id": cfg.dataset.id,
        "config_path": str(config_path),
        "config_hash": cfg.config_hash(),
        "started_at": started.isoformat(timespec="seconds"),
        "finished_at": finished.isoformat(timespec="seconds"),
        "runtime_s": round((finished - started).total_seconds(), 1),
        "status": "completed_steps_1_to_8",
        "package_versions": io.package_versions(),
        "step_timings_s": timer.timings,
        "qc": {
            "n_cells_raw": n_cells_raw,
            "n_genes_raw": n_genes_raw,
            "n_cells_after_qc_filter": n_cells_after_qc,
            "n_cells_removed_qc": n_cells_raw - n_cells_after_qc,
            "n_doublets_removed": doublet_info["n_doublets_removed"],
            "n_cells_post_qc": adata.n_obs,
            "n_genes_post_filter": adata.n_vars,
            "median_counts": float(np.median(obs["total_counts"])),
            "median_genes": float(np.median(obs["n_genes_by_counts"])),
            "median_pct_mito": float(np.median(obs["pct_counts_mt"])),
            "thresholds": thresholds,
            "doublets": doublet_info,
        },
        "hvg": {"flavor": cfg.hvg.flavor, "n_hvg": int(adata.var["highly_variable"].sum())},
        "pca": {
            "n_comps": cfg.pca.n_comps,
            "scaled": cfg.pca.scale,
            "n_pcs_for_neighbors": cfg.pca.n_pcs_for_neighbors,
            **pca_summary,
        },
        "figures": figures,
        "h5ad_path": str(out / "adata.h5ad"),
    }
    io.write_json(summary, out / "summary.json")
    with open(out / "thresholds.yaml", "w") as fh:
        yaml.safe_dump(thresholds, fh, sort_keys=False)
    print(f"wrote {out}")
    return summary
