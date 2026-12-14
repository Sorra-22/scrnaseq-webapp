"""Runs the pipeline steps in order, times each one, and writes outputs for the run."""

from __future__ import annotations

import time
from contextlib import contextmanager
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

from scpipe import annotate, cluster, db, io, plotting, preprocess, qc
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
    """Run every step for one config and record the run in the results database."""
    started = datetime.now()
    run_id = io.make_run_id(cfg, started)
    engine = db.get_engine(cfg.output.db_path)
    db.start_run(
        engine,
        db.Run(
            run_id=run_id,
            dataset_id=cfg.dataset.id,
            config_yaml=config_path.read_text(),
            config_hash=cfg.config_hash(),
            package_versions=io.package_versions(),
            started_at=started,
            status="running",
        ),
    )
    try:
        return _run_steps(cfg, config_path, run_id, started, engine)
    except BaseException:
        finished = datetime.now()
        db.finish_run(
            engine,
            run_id,
            status="failed",
            finished_at=finished,
            runtime_s=round((finished - started).total_seconds(), 1),
        )
        raise


def _run_steps(cfg: PipelineConfig, config_path: Path, run_id: str, started: datetime, engine) -> dict:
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

    # 9. Leiden resolution sweep
    with timer.step("cluster_sweep"):
        sweep = cluster.resolution_sweep(adata, cfg)

    # 11a. Curated-marker scores per cell (independent of clustering). Done before choosing a
    # resolution so the sweep can report which known populations each resolution separates.
    with timer.step("marker_scoring"):
        spec = annotate.load_marker_file(cfg.annotation.marker_file)
        used_markers = annotate.score_cell_types(adata, spec, cfg)
    cell_types = list(spec["cell_types"])
    types_found = []
    for res in cfg.clustering.resolutions:
        lab = annotate.assign_cluster_labels(
            adata.obs, cell_types, cluster.res_key(res), cfg.annotation.unknown_score_threshold
        )
        found = sorted(set(lab["marker_label"]) - {annotate.UNKNOWN})
        types_found.append(
            {
                "n_types_found": len(found),
                "types_found": "; ".join(found),
                "n_unknown_clusters": int((lab["marker_label"] == annotate.UNKNOWN).sum()),
            }
        )
    sweep = pd.concat([sweep, pd.DataFrame(types_found)], axis=1)
    chosen = cfg.clustering.chosen_resolution
    sweep["chosen"] = sweep["resolution"] == chosen
    sweep.to_csv(out / "clustering_sweep.csv", index=False)
    figures["clustering_sweep"] = plotting.sweep_plot(sweep, chosen, fig_dir / "clustering_sweep.png", dpi)
    print(sweep.drop(columns=["types_found"]).to_string(index=False))

    annotation_summary: dict = {}
    markers = table = None
    if chosen is None:
        status = "awaiting_resolution_choice"
        print("clustering.chosen_resolution is null: sweep written, stopping before annotation.")
    else:
        status = "completed"
        cluster.set_chosen_clustering(adata, chosen)

        # 10. Data-driven marker genes per cluster
        with timer.step("rank_markers"):
            markers = annotate.rank_markers(adata, cfg)
        markers.to_csv(out / "markers.csv", index=False)

        # 11b. Cluster labels from curated-marker scores
        clusters = annotate.assign_cluster_labels(
            adata.obs, cell_types, "cluster", cfg.annotation.unknown_score_threshold
        )

        # 12. CellTypist cross-check
        with timer.step("celltypist"):
            annotate.run_celltypist(adata, cfg)
        table, annotation_summary = annotate.compare_annotations(adata, clusters)
        table.to_csv(out / "annotations.csv", index=False)
        conf = annotate.confusion(adata)
        conf.to_csv(out / "confusion_marker_vs_celltypist.csv")
        print(table.drop(columns=["second_score"]).round(3).to_string(index=False))
        print(annotation_summary)

        figures["umap_annotation"] = plotting.umap_panels(
            adata,
            ["cluster", "marker_label", "celltypist_label"],
            fig_dir / "umap_annotation.png",
            dpi,
            f"Leiden resolution {chosen}: clusters, marker labels, CellTypist labels",
            legend_loc="on data",
        )
        figures["umap_celltypist_fine"] = plotting.umap_panels(
            adata,
            ["celltypist_fine"],
            fig_dir / "umap_celltypist_fine.png",
            dpi,
            f"CellTypist {cfg.celltypist.model} labels (majority voting)",
        )
        figures["marker_dotplot"] = plotting.marker_dotplot(
            adata, used_markers, fig_dir / "marker_dotplot.png", dpi
        )
        figures["confusion"] = plotting.confusion_heatmap(conf, fig_dir / "confusion.png", dpi)
        annotation_summary["used_marker_genes"] = used_markers

    # 13. Write outputs
    with timer.step("write"):
        adata.write_h5ad(out / "adata.h5ad", compression="gzip")

    finished = datetime.now()
    obs = adata.obs
    summary = {
        "run_id": run_id,
        "dataset_id": cfg.dataset.id,
        "config_path": str(config_path),
        "config_hash": cfg.config_hash(),
        "resource_sha256": cfg.resource_hashes(),
        "started_at": started.isoformat(timespec="seconds"),
        "finished_at": finished.isoformat(timespec="seconds"),
        "runtime_s": round((finished - started).total_seconds(), 1),
        "status": status,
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
        "clustering": {
            "chosen_resolution": chosen,
            "sweep": sweep.to_dict(orient="records"),
        },
        "annotation": annotation_summary,
        "figures": figures,
        "h5ad_path": str(out / "adata.h5ad"),
    }
    io.write_json(summary, out / "summary.json")

    # 13. Database rows (results in one transaction, then the runs row is closed)
    db.write_results(engine, run_id, timer.timings, summary["qc"], sweep, markers, table)
    db.finish_run(
        engine,
        run_id,
        status=status,
        finished_at=finished,
        runtime_s=summary["runtime_s"],
        h5ad_path=summary["h5ad_path"],
    )
    with open(out / "thresholds.yaml", "w") as fh:
        yaml.safe_dump(thresholds, fh, sort_keys=False)
    print(f"wrote {out}")
    return summary
