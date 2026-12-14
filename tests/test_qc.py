"""QC threshold logic (pipeline step 3): MAD bounds, which cells are flagged, gene filtering."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from scpipe import qc as qcmod


def test_mad_bounds_uses_unscaled_mad():
    # median 3, absolute deviations [2,1,0,1,97] -> MAD 1 (unscaled, not 1.4826)
    lo, hi = qcmod.mad_bounds(np.array([1.0, 2.0, 3.0, 4.0, 100.0]), n_mads=5)
    assert (lo, hi) == (-2.0, 8.0)


def _obs_with_qc(n: int = 200, seed: int = 1) -> pd.DataFrame:
    """Well-behaved QC metrics for n cells, to which outliers are then added by hand."""
    rng = np.random.default_rng(seed)
    return pd.DataFrame(
        {
            "log1p_total_counts": rng.normal(8.0, 0.2, n),
            "log1p_n_genes_by_counts": rng.normal(7.0, 0.2, n),
            "pct_counts_in_top_20_genes": rng.normal(20.0, 1.0, n),
            "pct_counts_mt": rng.normal(5.0, 0.5, n).clip(0.5),
        }
    )


class _Holder:
    """qc_outliers only reads adata.obs and adata.n_obs."""

    def __init__(self, obs: pd.DataFrame):
        self.obs = obs
        self.n_obs = len(obs)


def test_qc_outliers_flags_planted_bad_cells(cfg):
    obs = _obs_with_qc()
    obs.loc[0, "log1p_total_counts"] = 3.0  # far too few counts
    obs.loc[1, "log1p_n_genes_by_counts"] = 12.0  # far too many genes
    obs.loc[2, "pct_counts_mt"] = 40.0  # high mito
    mask, th = qcmod.qc_outliers(_Holder(obs), cfg.qc)
    assert mask[:3].all()
    # 5 unscaled MADs is about 3.4 standard deviations, so normal data adds at most a stray cell
    # (here 200 cells): the planted cell plus 0 or 1 more per metric.
    assert th["log1p_total_counts"]["n_flagged"] in (1, 2)
    assert th["log1p_n_genes_by_counts"]["n_flagged"] in (1, 2)
    assert th["pct_counts_in_top_20_genes"]["n_flagged"] in (0, 1)
    # 3 MADs (unscaled) is about 2 standard deviations, so the mito rule also flags the upper
    # tail of normal data (a few percent of cells) on top of the planted cell.
    assert 1 <= th["pct_counts_mt"]["n_flagged"] <= 0.05 * len(obs)
    assert set(th) == {
        "log1p_total_counts",
        "log1p_n_genes_by_counts",
        "pct_counts_in_top_20_genes",
        "pct_counts_mt",
    }
    assert th["log1p_total_counts"]["lower_natural"] == pytest.approx(
        np.expm1(th["log1p_total_counts"]["lower"])
    )


def test_mito_rule_is_upper_only(cfg):
    obs = _obs_with_qc()
    obs.loc[0, "pct_counts_mt"] = 0.0  # unusually LOW mito must not be removed (DECISIONS D1.2)
    mask, th = qcmod.qc_outliers(_Holder(obs), cfg.qc)
    assert not mask[0]
    assert th["pct_counts_mt"]["n_below_mad_lower_not_removed"] >= 1


def test_mito_hard_ceiling_applies_when_mad_bound_is_higher(cfg):
    obs = _obs_with_qc()
    obs["pct_counts_mt"] = np.linspace(5, 40, len(obs))  # wide spread -> MAD upper bound far above 15
    mask, th = qcmod.qc_outliers(_Holder(obs), cfg.qc)
    mt = th["pct_counts_mt"]
    assert mt["mad_upper"] > cfg.qc.pct_mito_ceiling
    assert mt["upper_used"] == cfg.qc.pct_mito_ceiling
    assert mt["n_flagged"] == int((obs["pct_counts_mt"] > cfg.qc.pct_mito_ceiling).sum())


def test_add_qc_metrics_requires_mito_genes(cfg, counts_adata):
    counts_adata.var_names = [g.replace("MT-", "XX-") for g in counts_adata.var_names]
    with pytest.raises(ValueError, match="mito prefix"):
        qcmod.add_qc_metrics(counts_adata, cfg.qc)


def test_filter_cells_and_genes_end_to_end(cfg, counts_adata):
    # plant one empty-ish cell and one gene seen in only 2 cells
    X = counts_adata.X.toarray()
    X[0, :] = 0
    X[0, :20] = 1
    X[:, -1] = 0
    X[1:3, -1] = 1
    counts_adata.X = type(counts_adata.X)(X)
    qcmod.add_qc_metrics(counts_adata, cfg.qc)
    filtered, th = qcmod.filter_cells_and_genes(counts_adata, cfg.qc)
    assert "cell0" not in filtered.obs_names
    assert counts_adata.var_names[-1] not in filtered.var_names  # min_cells_per_gene = 20
    assert th["genes"]["n_genes_after"] == filtered.n_vars
    assert th["n_cells_flagged_any"] == counts_adata.n_obs - filtered.n_obs
