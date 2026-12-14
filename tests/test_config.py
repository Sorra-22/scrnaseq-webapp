"""Config validation (pydantic schema in scpipe.config) and the config hash used in run IDs."""

from __future__ import annotations

import copy
import shutil

import pytest
import yaml
from pydantic import ValidationError

from scpipe.config import PipelineConfig, load_config


def test_both_shipped_configs_validate(repo_cwd):
    for name in ["pbmc10k", "e18brain"]:
        cfg = load_config(repo_cwd / "configs" / f"{name}.yaml")
        assert cfg.dataset.id == name
        assert cfg.clustering.chosen_resolution in cfg.clustering.resolutions


def _expect_invalid(raw: dict, match: str):
    with pytest.raises(ValidationError, match=match):
        PipelineConfig.model_validate(raw)


def test_unknown_key_rejected(raw_config_dict):
    raw = copy.deepcopy(raw_config_dict)
    raw["qc"]["mad_pct_mitoo"] = 3  # typo must not be silently ignored
    _expect_invalid(raw, "Extra inputs are not permitted")


def test_missing_key_rejected(raw_config_dict):
    raw = copy.deepcopy(raw_config_dict)
    del raw["qc"]["pct_mito_ceiling"]
    _expect_invalid(raw, "Field required")


def test_out_of_range_values_rejected(raw_config_dict):
    raw = copy.deepcopy(raw_config_dict)
    raw["qc"]["pct_mito_ceiling"] = 150
    _expect_invalid(raw, "less than or equal to 100")
    raw = copy.deepcopy(raw_config_dict)
    raw["doublets"]["expected_doublet_rate"] = 0
    _expect_invalid(raw, "greater than 0")


def test_more_pcs_than_computed_rejected(raw_config_dict):
    raw = copy.deepcopy(raw_config_dict)
    raw["pca"]["n_pcs_for_neighbors"] = raw["pca"]["n_comps"] + 1
    _expect_invalid(raw, "cannot exceed")


def test_mito_prefix_must_match_species(raw_config_dict):
    raw = copy.deepcopy(raw_config_dict)
    raw["qc"]["mito_prefix"] = "mt-"  # mouse prefix on a human dataset
    _expect_invalid(raw, "does not match species")


def test_chosen_resolution_must_be_swept(raw_config_dict):
    raw = copy.deepcopy(raw_config_dict)
    raw["clustering"]["chosen_resolution"] = 0.7
    _expect_invalid(raw, "chosen_resolution")


def test_resolutions_sorted_and_unique(raw_config_dict):
    raw = copy.deepcopy(raw_config_dict)
    raw["clustering"]["resolutions"] = [1.2, 0.2, 0.6]
    raw["clustering"]["chosen_resolution"] = 0.6
    assert PipelineConfig.model_validate(raw).clustering.resolutions == [0.2, 0.6, 1.2]
    raw["clustering"]["resolutions"] = [0.2, 0.2]
    raw["clustering"]["chosen_resolution"] = None
    _expect_invalid(raw, "unique")


def test_hash_ignores_comments_and_key_order(repo_cwd, raw_config_dict, tmp_path):
    original = load_config(repo_cwd / "configs" / "pbmc10k.yaml")
    reordered = dict(reversed(list(raw_config_dict.items())))
    p = tmp_path / "c.yaml"
    p.write_text("# a different comment\n" + yaml.safe_dump(reordered, sort_keys=False))
    assert load_config(p).config_hash() == original.config_hash()


def test_hash_changes_with_a_parameter(raw_config_dict):
    a = PipelineConfig.model_validate(raw_config_dict)
    raw = copy.deepcopy(raw_config_dict)
    raw["qc"]["pct_mito_ceiling"] = 14.9
    assert PipelineConfig.model_validate(raw).config_hash() != a.config_hash()


def test_hash_changes_with_marker_file_contents(repo_cwd, raw_config_dict, tmp_path):
    """DECISIONS D3.7: editing a marker list must give a new run ID."""
    markers = tmp_path / "markers.yaml"
    shutil.copy(repo_cwd / raw_config_dict["annotation"]["marker_file"], markers)
    raw = copy.deepcopy(raw_config_dict)
    raw["annotation"]["marker_file"] = str(markers)
    before = PipelineConfig.model_validate(raw).config_hash()
    markers.write_text(markers.read_text() + "\n# edited\n")
    assert PipelineConfig.model_validate(raw).config_hash() != before
