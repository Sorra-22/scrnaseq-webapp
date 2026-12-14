"""Annotation assignment (pipeline steps 11 and 12) on synthetic data and hand-made scores."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest
import scanpy as sc
import yaml

from scpipe import annotate


def test_assign_picks_highest_mean_score_per_cluster():
    obs = pd.DataFrame(
        {
            "cluster": ["0", "0", "1", "1"],
            "score_T_cell": [0.9, 0.7, 0.1, 0.0],
            "score_B_cell": [0.1, 0.2, 0.5, 0.7],
        }
    )
    out = annotate.assign_cluster_labels(obs, ["T cell", "B cell"], "cluster", threshold=0.0)
    assert list(out["marker_label"]) == ["T cell", "B cell"]
    assert list(out["n_cells"]) == [2, 2]
    assert out.loc[0, "marker_score"] == pytest.approx(0.8)
    assert out.loc[0, "second_type"] == "B cell"
    assert out.loc[0, "score_margin"] == pytest.approx(0.8 - 0.15)


def test_unknown_only_below_threshold():
    """Spec step 11: 'Unknown' below the threshold. A score equal to the threshold keeps its label."""
    obs = pd.DataFrame(
        {"cluster": ["0", "1", "2"], "score_X": [-0.1, 0.0, 0.3], "score_Y": [-0.2, -0.5, 0.1]}
    )
    out = annotate.assign_cluster_labels(obs, ["X", "Y"], "cluster", threshold=0.0)
    assert list(out["marker_label"]) == [annotate.UNKNOWN, "X", "X"]


def _normalized(adata):
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    return adata


def test_scoring_recovers_planted_types(cfg, counts_adata):
    adata = _normalized(counts_adata)
    small = cfg.model_copy(update={"annotation": cfg.annotation.model_copy(update={"score_ctrl_size": 20})})
    spec = {
        "cell_types": {
            "Type A": {"genes": ["AMK1", "AMK2", "AMK3", "AMK4", "AMK5"]},
            "Type B": {"genes": ["BMK1", "BMK2", "BMK3", "BMK4", "BMK5", "NOT_IN_DATA"]},
        }
    }
    used = annotate.score_cell_types(adata, spec, small)
    assert "NOT_IN_DATA" not in used["Type B"]  # missing markers are dropped, not fatal
    adata.obs["cluster"] = np.where(adata.obs["true_type"] == "A", "0", "1")
    out = annotate.assign_cluster_labels(adata.obs, ["Type A", "Type B"], "cluster", threshold=0.0)
    assert dict(zip(out["cluster_id"], out["marker_label"], strict=True)) == {"0": "Type A", "1": "Type B"}
    assert (out["score_margin"] > 1).all()


def test_scoring_fails_if_no_marker_present(cfg, counts_adata):
    adata = _normalized(counts_adata)
    with pytest.raises(ValueError, match="no marker genes"):
        annotate.score_cell_types(adata, {"cell_types": {"Z": {"genes": ["NOPE"]}}}, cfg)


def test_marker_file_paper_genes_need_source(tmp_path):
    spec = {
        "source": {"name": "x"},
        "paper_sources": {"p1": {"citation": "c"}},
        "cell_types": {
            "T": {"genes": ["A"], "paper_genes": [{"gene": "B", "source": "p1", "evidence": "Fig 1"}]}
        },
    }
    p = tmp_path / "m.yaml"
    p.write_text(yaml.safe_dump(spec))
    assert annotate.load_marker_file(p)["cell_types"]["T"]["genes"] == ["A", "B"]
    spec["cell_types"]["T"]["paper_genes"][0]["source"] = "unknown_paper"
    p.write_text(yaml.safe_dump(spec))
    with pytest.raises(ValueError, match="known source"):
        annotate.load_marker_file(p)


def test_shipped_marker_files_load(repo_cwd):
    for f in ["pbmc.yaml", "mouse_brain_e18.yaml"]:
        spec = annotate.load_marker_file(repo_cwd / "resources" / "markers" / f)
        assert all(entry["genes"] for entry in spec["cell_types"].values())


def test_label_map_rejects_duplicates(tmp_path, repo_cwd):
    p = tmp_path / "map.yaml"
    p.write_text(yaml.safe_dump({"models": {"m.pkl": {"map": {"T": ["x"], "B": ["x"]}}}}))
    with pytest.raises(ValueError, match="mapped twice"):
        annotate.load_label_map(p, "m.pkl")
    with pytest.raises(ValueError, match="no mapping"):
        annotate.load_label_map(p, "other.pkl")
    real = annotate.load_label_map(repo_cwd / "resources" / "celltypist_label_map.yaml", "Immune_All_Low.pkl")
    assert real["Classical monocytes"] == "CD14 Mono"


def test_compare_annotations_agreement():
    import anndata as ad

    obs = pd.DataFrame(
        {
            "cluster": pd.Categorical(["0"] * 4 + ["1"] * 4),
            "celltypist_label": ["T", "T", "T", "NK", "B", "B", "Unmapped", "Unmapped"],
        }
    )
    adata = ad.AnnData(obs=obs)
    clusters = pd.DataFrame({"cluster_id": ["0", "1"], "marker_label": ["T", "Plasma"]})
    table, summary = annotate.compare_annotations(adata, clusters)
    table = table.set_index("cluster_id")
    assert table.loc["0", "labels_agree"] and table.loc["0", "celltypist_fraction"] == 0.75
    assert not table.loc["1", "labels_agree"]
    assert summary["n_clusters_agree"] == 1
    assert summary["fraction_cells_same_label"] == pytest.approx(3 / 8)
