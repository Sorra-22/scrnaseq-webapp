"""Config schema and loader.

Every analysis parameter comes from a YAML file validated here. Unknown keys are
rejected (extra="forbid") so a typo in a config fails loudly instead of being
silently ignored and replaced by a default.
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Literal

import yaml
from pydantic import BaseModel, ConfigDict, Field, field_validator, model_validator


class _Strict(BaseModel):
    model_config = ConfigDict(extra="forbid", frozen=True)


class DatasetConfig(_Strict):
    id: str = Field(pattern=r"^[a-z0-9_]+$")
    name: str
    url: str = Field(pattern=r"^https://")
    filename: str
    species: Literal["human", "mouse"]
    tissue: str
    raw_dir: Path = Path("data/raw")

    def h5_path(self) -> Path:
        return self.raw_dir / self.id / self.filename


class QCConfig(_Strict):
    mito_prefix: str = Field(min_length=1)
    top_n_genes: int = Field(gt=0)
    mad_log1p_total_counts: float = Field(gt=0)
    mad_log1p_n_genes: float = Field(gt=0)
    mad_pct_counts_top_genes: float = Field(gt=0)
    mad_pct_mito: float = Field(gt=0)
    pct_mito_ceiling: float = Field(gt=0, le=100)
    min_cells_per_gene: int = Field(ge=0)


class DoubletConfig(_Strict):
    expected_doublet_rate: float = Field(gt=0, lt=1)
    random_state: int = 0


class NormalizationConfig(_Strict):
    target_sum: float = Field(gt=0)


class HVGConfig(_Strict):
    flavor: Literal["seurat_v3", "seurat", "cell_ranger"]
    n_top_genes: int = Field(gt=0)


class PCAConfig(_Strict):
    n_comps: int = Field(gt=1)
    scale: bool
    n_pcs_for_neighbors: int = Field(gt=1)
    random_state: int = 0


class NeighborsConfig(_Strict):
    n_neighbors: int = Field(gt=1)
    random_state: int = 0


class UMAPConfig(_Strict):
    min_dist: float = Field(ge=0)
    random_state: int = 0


class ClusteringConfig(_Strict):
    resolutions: list[float] = Field(min_length=1)
    stability_seeds: list[int] = Field(min_length=2)
    silhouette_max_cells: int = Field(gt=1)
    silhouette_random_state: int = 0
    leiden_n_iterations: int = Field(ge=-1)  # -1 = iterate until the partition stops improving
    chosen_resolution: float | None = None

    @field_validator("resolutions")
    @classmethod
    def _positive_sorted_unique(cls, v: list[float]) -> list[float]:
        if any(r <= 0 for r in v):
            raise ValueError("resolutions must be positive")
        if len(set(v)) != len(v):
            raise ValueError("resolutions must be unique")
        return sorted(v)

    @model_validator(mode="after")
    def _chosen_in_sweep(self) -> ClusteringConfig:
        if self.chosen_resolution is not None and self.chosen_resolution not in self.resolutions:
            raise ValueError("chosen_resolution must be one of the swept resolutions")
        return self


class MarkerConfig(_Strict):
    method: Literal["wilcoxon", "t-test", "logreg"]
    n_top: int = Field(gt=0)


class AnnotationConfig(_Strict):
    marker_file: Path
    unknown_score_threshold: float
    score_ctrl_size: int = Field(gt=0)
    score_n_bins: int = Field(gt=0)
    score_random_state: int = 0


class CellTypistConfig(_Strict):
    model: str = Field(pattern=r"\.pkl$")
    majority_voting: bool
    label_map: Path


class FiguresConfig(_Strict):
    umap_genes: list[str] = Field(default_factory=list)  # sanity-check genes drawn on the UMAP
    dpi: int = Field(default=150, gt=0)


class OutputConfig(_Strict):
    results_dir: Path
    db_path: Path


class PipelineConfig(_Strict):
    dataset: DatasetConfig
    qc: QCConfig
    doublets: DoubletConfig
    normalization: NormalizationConfig
    hvg: HVGConfig
    pca: PCAConfig
    neighbors: NeighborsConfig
    umap: UMAPConfig
    clustering: ClusteringConfig
    markers: MarkerConfig
    annotation: AnnotationConfig
    celltypist: CellTypistConfig
    figures: FiguresConfig
    output: OutputConfig

    @model_validator(mode="after")
    def _cross_checks(self) -> PipelineConfig:
        if self.pca.n_pcs_for_neighbors > self.pca.n_comps:
            raise ValueError("pca.n_pcs_for_neighbors cannot exceed pca.n_comps")
        expected_prefix = {"human": "MT-", "mouse": "mt-"}[self.dataset.species]
        if self.qc.mito_prefix != expected_prefix:
            raise ValueError(
                f"qc.mito_prefix {self.qc.mito_prefix!r} does not match species "
                f"{self.dataset.species!r} (expected {expected_prefix!r})"
            )
        return self

    def config_hash(self) -> str:
        """SHA-256 of the validated config in canonical JSON form.

        Hashing the parsed config (not the raw file) means comments and key order
        do not change the hash, but any parameter change does. The contents of the
        resource files the config points to (marker list, CellTypist label map) are
        hashed too, so editing a marker list also gives a new run ID.
        """
        payload = {"config": self.model_dump(mode="json"), "resources": self.resource_hashes()}
        canonical = json.dumps(payload, sort_keys=True, separators=(",", ":"))
        return hashlib.sha256(canonical.encode()).hexdigest()

    def resource_hashes(self) -> dict[str, str]:
        """SHA-256 of each resource file the run reads, keyed by its path."""
        paths = [self.annotation.marker_file, self.celltypist.label_map]
        return {str(p): hashlib.sha256(Path(p).read_bytes()).hexdigest() for p in paths}


def load_config(path: str | Path) -> PipelineConfig:
    with open(path) as fh:
        raw = yaml.safe_load(fh)
    return PipelineConfig.model_validate(raw)
