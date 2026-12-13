"""QC metrics (step 2), MAD-based cell filtering and gene filtering (step 3), doublets (step 4).

The filtering follows the scverse best-practices QC chapter (Heumos et al. 2023): a cell is an
outlier for a metric if it lies more than k median absolute deviations (MADs) from that metric's
median. MAD is used instead of standard deviation because QC distributions are skewed and have
long tails; the median and MAD are not pulled around by the very outliers we want to remove.
"""

from __future__ import annotations

import anndata as ad
import numpy as np
import scanpy as sc
from scipy.stats import median_abs_deviation

from scpipe.config import DoubletConfig, QCConfig


def add_qc_metrics(adata: ad.AnnData, qc: QCConfig) -> None:
    """Add per-cell QC metrics to adata.obs (computed on raw counts in adata.X)."""
    adata.var["mt"] = adata.var_names.str.startswith(qc.mito_prefix)
    n_mt = int(adata.var["mt"].sum())
    if n_mt == 0:
        raise ValueError(f"no genes start with mito prefix {qc.mito_prefix!r}; check the config")
    sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], percent_top=[qc.top_n_genes], log1p=True, inplace=True)


def mad_bounds(values: np.ndarray, n_mads: float) -> tuple[float, float]:
    """Return (lower, upper) = median -/+ n_mads * MAD. MAD is unscaled, as in the scverse book."""
    med = float(np.median(values))
    mad = float(median_abs_deviation(values))
    return med - n_mads * mad, med + n_mads * mad


def qc_outliers(adata: ad.AnnData, qc: QCConfig) -> tuple[np.ndarray, dict]:
    """Flag low-quality cells. Returns (outlier mask, thresholds dict).

    Two-sided MAD rules on log1p total counts, log1p genes per cell and percent counts in the
    top genes. Mitochondrial percent uses an upper bound only (median + k*MAD, and a hard
    ceiling): a low mito fraction is not a sign of a damaged cell. See DECISIONS.md D1.2.
    """
    obs = adata.obs
    pct_top_col = f"pct_counts_in_top_{qc.top_n_genes}_genes"
    rules = {
        "log1p_total_counts": qc.mad_log1p_total_counts,
        "log1p_n_genes_by_counts": qc.mad_log1p_n_genes,
        pct_top_col: qc.mad_pct_counts_top_genes,
    }
    mask = np.zeros(adata.n_obs, dtype=bool)
    thresholds: dict[str, dict] = {}
    for col, k in rules.items():
        lo, hi = mad_bounds(obs[col].to_numpy(), k)
        flagged = (obs[col] < lo) | (obs[col] > hi)
        mask |= flagged.to_numpy()
        entry = {"n_mads": k, "lower": lo, "upper": hi, "n_flagged": int(flagged.sum())}
        if col.startswith("log1p_"):
            # also report bounds on the natural scale so they are readable
            entry["lower_natural"] = float(np.expm1(lo))
            entry["upper_natural"] = float(np.expm1(hi))
        thresholds[col] = entry

    mt = obs["pct_counts_mt"].to_numpy()
    mt_lo, mt_hi = mad_bounds(mt, qc.mad_pct_mito)
    mt_upper = min(mt_hi, qc.pct_mito_ceiling)
    mt_flag = mt > mt_upper
    mask |= mt_flag
    thresholds["pct_counts_mt"] = {
        "n_mads": qc.mad_pct_mito,
        "mad_upper": mt_hi,
        "hard_ceiling": qc.pct_mito_ceiling,
        "upper_used": mt_upper,
        "n_flagged": int(mt_flag.sum()),
        # evidence for the one-sided choice: how many cells a lower MAD bound would have removed
        "mad_lower_not_applied": mt_lo,
        "n_below_mad_lower_not_removed": int((mt < mt_lo).sum()),
    }
    return mask, thresholds


def filter_cells_and_genes(adata: ad.AnnData, qc: QCConfig) -> tuple[ad.AnnData, dict]:
    """Remove QC outlier cells, then genes detected in fewer than qc.min_cells_per_gene cells."""
    mask, thresholds = qc_outliers(adata, qc)
    adata.obs["qc_outlier"] = mask
    filtered = adata[~mask].copy()
    n_genes_before = filtered.n_vars
    sc.pp.filter_genes(filtered, min_cells=qc.min_cells_per_gene)
    thresholds["genes"] = {
        "min_cells_per_gene": qc.min_cells_per_gene,
        "n_genes_before": n_genes_before,
        "n_genes_after": filtered.n_vars,
    }
    thresholds["n_cells_flagged_any"] = int(mask.sum())
    return filtered, thresholds


def remove_doublets(adata: ad.AnnData, cfg: DoubletConfig) -> tuple[ad.AnnData, dict]:
    """Score doublets with Scrublet on raw counts and drop predicted doublets.

    Scrublet simulates doublets by adding pairs of observed cells together, embeds real and
    simulated cells together, and scores each real cell by how many simulated doublets are among
    its nearest neighbours. Cells above a threshold set automatically from the score histogram
    are called doublets.
    """
    # adata.X still holds raw counts at this point; scrublet expects counts.
    sc.pp.scrublet(adata, expected_doublet_rate=cfg.expected_doublet_rate, random_state=cfg.random_state)
    n_doublets = int(adata.obs["predicted_doublet"].sum())
    threshold = adata.uns["scrublet"].get("threshold")
    info = {
        "expected_doublet_rate": cfg.expected_doublet_rate,
        "score_threshold": None if threshold is None else float(threshold),
        "n_doublets_removed": n_doublets,
        "pct_doublets_removed": 100 * n_doublets / adata.n_obs,
    }
    return adata[~adata.obs["predicted_doublet"].to_numpy()].copy(), info
