"""Marker genes (step 10), marker-score annotation (step 11), CellTypist cross-check (step 12)."""

from __future__ import annotations

from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import yaml
from sklearn.metrics import adjusted_rand_score

from scpipe.config import PipelineConfig

UNKNOWN = "Unknown"
UNMAPPED = "Unmapped"


# ---------- step 10: data-driven marker genes ----------


def rank_markers(adata: ad.AnnData, cfg: PipelineConfig, groupby: str = "cluster") -> pd.DataFrame:
    """Wilcoxon rank-sum test of each cluster against all other cells, on log-normalized data.

    Returns the top n genes per cluster with log fold change and BH-adjusted p-value.
    """
    sc.tl.rank_genes_groups(
        adata, groupby=groupby, method=cfg.markers.method, use_raw=False, key_added="markers"
    )
    df = sc.get.rank_genes_groups_df(adata, group=None, key="markers")
    df = df.rename(
        columns={"group": "cluster_id", "names": "gene", "logfoldchanges": "logfc", "pvals_adj": "pval_adj"}
    )
    df["rank"] = df.groupby("cluster_id", observed=True).cumcount() + 1
    df = df[df["rank"] <= cfg.markers.n_top]
    return df[["cluster_id", "gene", "rank", "logfc", "scores", "pval_adj"]].reset_index(drop=True)


# ---------- step 11: curated-marker scoring ----------


def load_marker_file(path: Path) -> dict:
    """Load resources/markers/<tissue>.yaml. Every cell type must have genes and a source."""
    spec = yaml.safe_load(Path(path).read_text())
    if "source" not in spec or "cell_types" not in spec:
        raise ValueError(f"{path}: needs 'source' and 'cell_types'")
    papers = spec.get("paper_sources", {})
    for name, entry in spec["cell_types"].items():
        if not entry.get("genes"):
            raise ValueError(f"{path}: cell type {name!r} has no genes")
        # Genes that PanglaoDB cannot back may be added from a named paper. Each one must name
        # a key in paper_sources and say where in the paper the statement is.
        for item in entry.get("paper_genes", []):
            if item.get("source") not in papers or not item.get("evidence"):
                gene = item.get("gene")
                raise ValueError(f"{path}: {name!r} paper gene {gene!r} needs a known source and evidence")
            if item["gene"] not in entry["genes"]:
                entry["genes"].append(item["gene"])
    return spec


def score_cell_types(adata: ad.AnnData, spec: dict, cfg: PipelineConfig) -> dict[str, list[str]]:
    """Add one score column per cell type to adata.obs (score_<type>).

    sc.tl.score_genes gives each cell the mean expression of the marker genes minus the mean
    expression of a reference set of genes with similar overall expression levels. A score
    above 0 means the markers are higher than expected for genes of that expression level.
    Returns the genes actually used per type (markers missing from the data are dropped).
    """
    used = {}
    for name, entry in spec["cell_types"].items():
        genes = [g for g in entry["genes"] if g in adata.var_names]
        missing = sorted(set(entry["genes"]) - set(genes))
        if missing:
            print(f"  {name}: markers not in data after gene filtering: {missing}")
        if not genes:
            raise ValueError(f"no marker genes for {name!r} are present in the data")
        sc.tl.score_genes(
            adata,
            genes,
            score_name=score_col(name),
            ctrl_size=cfg.annotation.score_ctrl_size,
            n_bins=cfg.annotation.score_n_bins,
            random_state=cfg.annotation.score_random_state,
        )
        used[name] = genes
    return used


def score_col(name: str) -> str:
    return "score_" + name.replace(" ", "_")


def assign_cluster_labels(
    obs: pd.DataFrame, cell_types: list[str], groupby: str, threshold: float
) -> pd.DataFrame:
    """Give each cluster the cell type with the highest mean score; Unknown below threshold."""
    cols = [score_col(c) for c in cell_types]
    means = obs.groupby(groupby, observed=True)[cols].mean()
    means.columns = cell_types
    ranked = np.sort(means.to_numpy(), axis=1)
    out = pd.DataFrame(
        {
            "cluster_id": means.index.astype(str),
            "n_cells": obs.groupby(groupby, observed=True).size().to_numpy(),
            "best_type": means.idxmax(axis=1).to_numpy(),
            "marker_score": ranked[:, -1],
            "second_type": [means.columns[np.argsort(r)[-2]] for r in means.to_numpy()],
            "second_score": ranked[:, -2],
        }
    )
    out["score_margin"] = out["marker_score"] - out["second_score"]
    out["marker_label"] = np.where(out["marker_score"] >= threshold, out["best_type"], UNKNOWN)
    return out


# ---------- step 12: CellTypist cross-check ----------


def load_label_map(path: Path, model: str) -> dict[str, str]:
    """Return {fine CellTypist label: coarse label} for one model."""
    spec = yaml.safe_load(Path(path).read_text())
    if model not in spec["models"]:
        raise ValueError(f"{path}: no mapping for model {model!r}")
    mapping = {}
    for coarse, fines in spec["models"][model]["map"].items():
        for fine in fines:
            if fine in mapping:
                raise ValueError(f"{path}: {fine!r} mapped twice")
            mapping[fine] = coarse
    return mapping


def run_celltypist(adata: ad.AnnData, cfg: PipelineConfig) -> None:
    """Annotate cells with CellTypist and add fine and coarse labels to adata.obs.

    CellTypist is a logistic regression classifier trained on a reference atlas. With majority
    voting, it over-clusters the data and gives every cell in a small cluster that cluster's most
    common prediction, which smooths out single-cell noise.
    """
    import celltypist
    from celltypist import models

    # CellTypist does not fetch a missing model by itself. Download it once into the CellTypist
    # folder (~/.celltypist, or $CELLTYPIST_FOLDER) so a fresh environment (Docker) can run.
    # (A file check, because models.get_all_models() downloads every model when the folder is empty.)
    if not (Path(models.models_path) / cfg.celltypist.model).is_file():
        models.download_models(model=[cfg.celltypist.model])
    pred = celltypist.annotate(
        adata, model=cfg.celltypist.model, majority_voting=cfg.celltypist.majority_voting
    )
    labels = pred.predicted_labels
    col = "majority_voting" if cfg.celltypist.majority_voting else "predicted_labels"
    adata.obs["celltypist_fine"] = labels[col].astype(str).to_numpy()
    adata.obs["celltypist_cell_prediction"] = labels["predicted_labels"].astype(str).to_numpy()
    adata.obs["celltypist_conf"] = pred.probability_matrix.max(axis=1).to_numpy()
    mapping = load_label_map(cfg.celltypist.label_map, cfg.celltypist.model)
    adata.obs["celltypist_label"] = adata.obs["celltypist_fine"].map(mapping).fillna(UNMAPPED).astype(str)


def compare_annotations(adata: ad.AnnData, clusters: pd.DataFrame) -> tuple[pd.DataFrame, dict]:
    """Per-cluster agreement table and cell-level ARI between marker and CellTypist labels."""
    obs = adata.obs
    label_of = dict(zip(clusters["cluster_id"], clusters["marker_label"], strict=True))
    obs["marker_label"] = obs["cluster"].astype(str).map(label_of)

    ct = (
        obs.groupby("cluster", observed=True)["celltypist_label"]
        .agg(
            celltypist_label=lambda s: s.value_counts().index[0],
            celltypist_fraction=lambda s: s.value_counts(normalize=True).iloc[0],
        )
        .reset_index()
        .rename(columns={"cluster": "cluster_id"})
    )
    ct["cluster_id"] = ct["cluster_id"].astype(str)
    table = clusters.merge(ct, on="cluster_id")
    table["labels_agree"] = table["marker_label"] == table["celltypist_label"]

    ari = adjusted_rand_score(obs["marker_label"], obs["celltypist_label"])
    cells_agree = float((obs["marker_label"] == obs["celltypist_label"]).mean())
    summary = {
        "cell_level_ari": float(ari),
        "fraction_cells_same_label": cells_agree,
        "n_clusters_agree": int(table["labels_agree"].sum()),
        "n_clusters": int(len(table)),
    }
    return table, summary


def confusion(adata: ad.AnnData) -> pd.DataFrame:
    return pd.crosstab(adata.obs["marker_label"], adata.obs["celltypist_label"])
