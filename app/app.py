"""Single-cell RNA-seq results explorer (read-only).

Launch from the repo root:
    streamlit run app/app.py

The app reads the SQLite results database and the h5ad file of the selected run. It never
reruns any analysis. See app/viewdata.py for the data access and docs/DECISIONS.md (Phase 4)
for the design choices.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import plotly.graph_objects as go
import streamlit as st
import viewdata as vd
from plotly.subplots import make_subplots

st.set_page_config(page_title="Single-cell RNA-seq explorer", layout="wide")

# ---- colours (dataviz reference palette, light mode) -----------------------------------------
# Categorical slots in their validated order. Groups past 8 reuse a colour with a different
# marker shape, and every group is also labelled on the plot, so colour is never the only cue.
SLOTS = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
SYMBOLS = ["circle", "square", "diamond"]
MAX_GROUPS = len(SLOTS) * len(SYMBOLS)  # beyond this, the smallest groups fold into "Other"
BACKGROUND = "#c8c8c8"  # cells that are not highlighted / "Other"
# Sequential single-hue ramp (blue 100 -> 700) for gene expression and QC metrics.
SEQ = [
    [0.0, "#d5dbe3"],  # grey-blue floor so cells with zero expression stay visible on white
    [0.15, "#b6d5f8"],
    [0.3, "#84b9f3"],
    [0.45, "#519ced"],
    [0.6, "#257de0"],
    [0.75, "#1b64be"],
    [0.9, "#0f4a96"],
    [1.0, "#0e3d7e"],
]
TEXT = "#191919"
TEXT_2 = "#666666"
GRID = "#e6e6e6"

COLOR_OPTIONS = {
    "Cluster": "cluster",
    "Cell type (marker genes)": "marker_label",
    "Cell type (CellTypist, grouped)": "celltypist_label",
    "Cell type (CellTypist, detailed)": "celltypist_fine",
    "Gene expression": None,
    "Quality-control metric": None,
}
QC_METRICS = {
    "Total counts (UMIs per cell)": "total_counts",
    "Genes detected per cell": "n_genes_by_counts",
    "Mitochondrial reads (%)": "pct_counts_mt",
    "Counts in top 20 genes (%)": "pct_counts_in_top_20_genes",
    "Doublet score (Scrublet)": "doublet_score",
}


def base_layout(fig: go.Figure, height: int) -> go.Figure:
    fig.update_layout(
        height=height,
        template="simple_white",
        font={"color": TEXT, "size": 13},
        margin={"l": 10, "r": 10, "t": 40, "b": 10},
        hoverlabel={"bgcolor": "white", "font_color": TEXT},
    )
    return fig


# ---- cached data access ----------------------------------------------------------------------


@st.cache_resource
def engine():
    return vd.get_engine()


@st.cache_data
def runs_table() -> pd.DataFrame:
    return vd.list_runs(engine())


@st.cache_data
def run_tables(run_id: str) -> dict:
    e = engine()
    return {
        "qc": vd.qc_summary(e, run_id),
        "timings": vd.step_timings(e, run_id),
        "sweep": vd.clustering_sweep(e, run_id),
        "markers": vd.markers(e, run_id),
        "annotations": vd.annotations(e, run_id),
    }


@st.cache_resource(max_entries=2)
def cells(h5ad_path: str) -> vd.CellData:
    return vd.load_cells(h5ad_path)


@st.cache_data
def gene_values(h5ad_path: str, gene: str) -> np.ndarray:
    return cells(h5ad_path).gene_values(gene)


@st.cache_data
def dotplot_data(h5ad_path: str, genes: tuple[str, ...]) -> pd.DataFrame:
    return vd.dotplot_table(cells(h5ad_path), list(genes))


@st.cache_data
def agreement_stats(h5ad_path: str) -> tuple[dict, pd.DataFrame]:
    obs = cells(h5ad_path).obs
    return vd.agreement(obs), vd.confusion(obs)


# ---- sidebar: run choice, dataset info, QC summary -------------------------------------------

try:
    runs = runs_table()
except FileNotFoundError as exc:
    st.error(f"{exc}. Run the pipeline first: python -m scpipe run --config configs/pbmc10k.yaml")
    st.stop()
if runs.empty:
    st.error("The results database has no completed runs yet.")
    st.stop()

st.sidebar.title("Single-cell explorer")
st.sidebar.caption("Browse finished analyses. Nothing here changes the results.")
labels = {r.run_id: f"{r.dataset_name}" for r in runs.itertuples()}
run_id = st.sidebar.selectbox(
    "Dataset (analysis run)",
    runs["run_id"],
    format_func=lambda r: labels[r],
    help="Each entry is one finished run of the pipeline on one dataset.",
)
run = runs.set_index("run_id").loc[run_id]
tables = run_tables(run_id)
qc = tables["qc"]
h5ad = run["h5ad_path"]

st.sidebar.subheader("Dataset")
st.sidebar.markdown(
    f"- **Species:** {run['species']}\n"
    f"- **Tissue:** {run['tissue'].replace('_', ' ')}\n"
    f"- **Source:** [10x Genomics file]({run['source_url']})\n"
    f"- **Run ID:** `{run_id}`"
)

st.sidebar.subheader("Quality control")
c1, c2 = st.sidebar.columns(2)
c1.metric("Cells before QC", f"{qc['n_cells_raw']:,}")
c2.metric("Cells kept", f"{qc['n_cells_post_qc']:,}")
c1.metric("Doublets removed", f"{qc['n_doublets_removed']:,}")
c2.metric("Genes kept", f"{qc['n_genes_post_filter']:,}")
c1.metric("Median counts", f"{qc['median_counts']:,g}")
c2.metric("Median genes", f"{qc['median_genes']:,g}")
st.sidebar.metric("Median mitochondrial reads", f"{qc['median_pct_mito']:.1f}%")
with st.sidebar.expander("QC thresholds used"):
    th = qc["thresholds"]
    rows = []
    for metric, v in th.items():
        if isinstance(v, dict) and "n_mads" in v:
            upper = v.get("upper_used", v.get("upper"))
            rows.append(
                {
                    "metric": metric,
                    "MADs": v["n_mads"],
                    "lower": v.get("lower_natural", v.get("lower")),
                    "upper": v.get("upper_natural", upper),
                    "cells flagged": v.get("n_flagged"),
                }
            )
    st.dataframe(pd.DataFrame(rows), hide_index=True)
    st.caption(
        "Cells outside these bounds were removed. Counts and genes are shown on their natural "
        "scale; mitochondrial reads are removed only above the upper bound."
    )

# ---- main area -------------------------------------------------------------------------------

st.title(run["dataset_name"])
st.caption(
    f"{qc['n_cells_post_qc']:,} cells after quality control. "
    "Use the tabs to explore the cell map, marker genes, how the clusters were checked, and how "
    "the two cell-type annotations compare."
)

tab_umap, tab_markers, tab_valid, tab_annot, tab_run = st.tabs(
    ["Cell map (UMAP)", "Marker genes", "Clustering check", "Annotation comparison", "Run details"]
)


def categorical_umap(cd: vd.CellData, col: str, highlight: list[str]) -> go.Figure:
    obs, xy = cd.obs, cd.umap
    values = obs[col].astype(str)
    order = values.value_counts()
    groups = list(order.index)
    if col == "cluster":
        groups = [str(g) for g in sorted(obs["cluster"].unique())]
    fold = set(order.index[MAX_GROUPS - 1 :]) if len(order) > MAX_GROUPS else set()
    hover = (
        "Cluster "
        + obs["cluster"].astype(str)
        + "<br>Marker label: "
        + obs["marker_label"].astype(str)
        + "<br>CellTypist: "
        + obs["celltypist_fine"].astype(str)
    ).to_numpy()
    fig = go.Figure()
    keep = [g for g in groups if g not in fold]
    # Background first: folded groups, or everything not highlighted.
    if highlight:
        bg = ~values.isin(highlight).to_numpy()
    else:
        bg = values.isin(fold).to_numpy()
    if bg.any():
        fig.add_trace(
            go.Scattergl(
                x=xy[bg, 0],
                y=xy[bg, 1],
                mode="markers",
                name="Other" if not highlight else "Not highlighted",
                marker={"size": 3, "color": BACKGROUND},
                text=hover[bg],
                hovertemplate="%{text}<extra></extra>",
            )
        )
    shown = highlight if highlight else keep
    for i, g in enumerate(shown):
        m = (values == g).to_numpy()
        name = f"Cluster {g}" if col == "cluster" else g
        fig.add_trace(
            go.Scattergl(
                x=xy[m, 0],
                y=xy[m, 1],
                mode="markers",
                name=f"{name} ({m.sum():,})",
                marker={"size": 3.5, "color": SLOTS[i % len(SLOTS)], "symbol": SYMBOLS[i // len(SLOTS)]},
                text=hover[m],
                hovertemplate="%{text}<extra></extra>",
            )
        )
        # Direct label at the group's median position, for groups with at least 1% of cells
        # (smaller groups are still in the legend and the hover text).
        if col != "cluster" and m.sum() < 0.01 * len(values):
            continue
        cx, cy = np.median(xy[m, 0]), np.median(xy[m, 1])
        fig.add_annotation(
            x=cx,
            y=cy,
            text=g,
            showarrow=False,
            font={"size": 11, "color": TEXT},
            bgcolor="rgba(255,255,255,0.75)",
        )
    fig.update_xaxes(visible=False)
    fig.update_yaxes(visible=False, scaleanchor="x")
    fig.update_layout(legend={"itemsizing": "constant", "font": {"size": 11}})
    return base_layout(fig, 640)


def continuous_umap(cd: vd.CellData, values: np.ndarray, title: str) -> go.Figure:
    xy = cd.umap
    order = np.argsort(values)  # draw high values last so they are not hidden
    obs = cd.obs.iloc[order]
    hover = (
        "Cluster "
        + obs["cluster"].astype(str)
        + "<br>Marker label: "
        + obs["marker_label"].astype(str)
        + f"<br>{title}: "
        + pd.Series(values[order]).round(2).astype(str).to_numpy()
    ).to_numpy()
    fig = go.Figure(
        go.Scattergl(
            x=xy[order, 0],
            y=xy[order, 1],
            mode="markers",
            text=hover,
            hovertemplate="%{text}<extra></extra>",
            marker={"size": 3.5, "color": values[order], "colorscale": SEQ, "colorbar": {"title": title}},
        )
    )
    fig.update_xaxes(visible=False)
    fig.update_yaxes(visible=False, scaleanchor="x")
    return base_layout(fig, 640)


with tab_umap:
    cd = cells(h5ad)
    left, right = st.columns([1, 3])
    with left:
        choice = st.radio("Colour cells by", list(COLOR_OPTIONS), help="What each dot's colour shows.")
        col = COLOR_OPTIONS[choice]
        fig = None
        if choice == "Gene expression":
            defaults = [g for g in run["umap_genes"] if g in cd.genes]
            options = list(cd.genes)
            gene = st.selectbox(
                "Gene (type to search)",
                options,
                index=options.index(defaults[0]) if defaults else 0,
                help="Expression is log-normalized counts (counts per 10,000, then log1p).",
            )
            if defaults:
                st.caption("Genes used as sanity checks for this dataset: " + ", ".join(defaults))
            st.caption(f"{len(options):,} genes can be searched in this copy of the data.")
            fig = continuous_umap(cd, gene_values(h5ad, gene), gene)
        elif choice == "Quality-control metric":
            qc_label = st.selectbox("Metric", list(QC_METRICS))
            fig = continuous_umap(
                cd, cd.obs[QC_METRICS[qc_label]].to_numpy(dtype=float), qc_label.split(" (")[0]
            )
        else:
            groups = cd.obs[col].astype(str)
            group_names = (
                [str(g) for g in sorted(cd.obs["cluster"].unique())]
                if col == "cluster"
                else list(groups.value_counts().index)
            )
            highlight = st.multiselect(
                "Highlight up to 3 groups (optional)",
                group_names,
                max_selections=3,
                help="Colours only the chosen groups and greys out the rest.",
            )
            if len(group_names) > MAX_GROUPS and not highlight:
                st.caption(
                    f"Only the {MAX_GROUPS - 1} largest groups get their own colour; the rest are grey."
                )
            fig = categorical_umap(cd, col, highlight)
        st.caption(
            "UMAP places cells with similar gene expression near each other. Distances between "
            "far-apart groups are not meaningful. Hover over a cell for its details."
        )
    with right:
        st.plotly_chart(fig, width="stretch", config={"displaylogo": False})

with tab_markers:
    mk = tables["markers"]
    ann = tables["annotations"].set_index("cluster_id")
    st.markdown(
        "Marker genes are the genes most specifically higher in one cluster than in all other cells "
        "(Wilcoxon rank-sum test). The top 25 per cluster are stored."
    )
    st.subheader("Top markers of one cluster")
    with st.container():
        cl = st.selectbox(
            "Cluster",
            sorted(mk["cluster_id"].unique()),
            format_func=lambda c: (
                f"Cluster {c}: {ann.loc[c, 'marker_label']} ({ann.loc[c, 'n_cells']:,} cells)"
            ),
        )
        tbl = mk[mk["cluster_id"] == cl][["rank", "gene", "logfc", "pval_adj"]].rename(
            columns={
                "rank": "Rank",
                "gene": "Gene",
                "logfc": "log2 fold change",
                "pval_adj": "Adjusted p-value",
            }
        )
        st.dataframe(
            tbl,
            hide_index=True,
            height=420,
            width="stretch",
            column_config={
                "log2 fold change": st.column_config.NumberColumn(format="%.2f"),
                "Adjusted p-value": st.column_config.NumberColumn(format="%.1e"),
            },
        )
        st.caption(
            "An adjusted p-value shown as 0 is smaller than the computer can store (below about 1e-308)."
        )
        st.download_button(
            "Download all markers (CSV)", mk.to_csv(index=False), file_name=f"{run_id}_markers.csv"
        )
    st.subheader("Dot plot: top markers across all clusters")
    with st.container():
        n_per = st.slider("Top markers per cluster in the dot plot", 1, 5, 2)
        genes = vd.top_marker_genes(mk, n_per)
        dp = dotplot_data(h5ad, tuple(genes))
        dp["row"] = dp["cluster"].map(lambda c: f"{c}: {ann.loc[c, 'marker_label']}")
        rows_order = [f"{c}: {ann.loc[c, 'marker_label']}" for c in sorted(dp["cluster"].unique())]
        fig = go.Figure(
            go.Scatter(
                x=dp["gene"],
                y=dp["row"],
                mode="markers",
                marker={
                    "size": dp["frac_expr"] * 18 + 2,
                    "color": dp["mean_expr"],
                    "colorscale": SEQ,
                    "colorbar": {"title": "Mean<br>expression"},
                    "line": {"width": 0},
                },
                customdata=np.stack([dp["frac_expr"] * 100, dp["mean_expr"]], axis=1),
                hovertemplate="%{y}<br>%{x}<br>%{customdata[0]:.0f}% of cells express it"
                "<br>mean expression %{customdata[1]:.2f}<extra></extra>",
            )
        )
        fig.update_yaxes(categoryorder="array", categoryarray=rows_order[::-1], title=None, gridcolor=GRID)
        fig.update_xaxes(
            categoryorder="array",
            categoryarray=genes,
            tickmode="array",
            tickvals=genes,
            tickangle=-60,
            title=None,
        )
        base_layout(fig, max(420, 26 * len(rows_order) + 140))
        st.plotly_chart(fig, width="stretch", config={"displaylogo": False})
        st.caption(
            "Dot size: share of the cluster's cells in which the gene is detected. "
            "Dot colour: mean log-normalized expression in the cluster."
        )

with tab_valid:
    sw = tables["sweep"]
    chosen = sw[sw["chosen"]]
    st.markdown(
        "The Leiden clustering was run at several **resolutions** (higher means more, smaller "
        "clusters). Each was scored two ways, and one resolution was chosen."
    )
    fig = make_subplots(
        rows=1,
        cols=3,
        horizontal_spacing=0.08,
        subplot_titles=(
            "Number of clusters",
            "Silhouette (separation, higher is better)",
            "Stability across 5 seeds (ARI)",
        ),
    )
    for i, (colname, fmt) in enumerate(
        [("n_clusters", "%{y}"), ("silhouette", "%{y:.3f}"), ("stability_ari", "%{y:.3f}")]
    ):
        fig.add_trace(
            go.Scatter(
                x=sw["resolution"],
                y=sw[colname],
                mode="lines+markers",
                showlegend=False,
                line={"color": SLOTS[0], "width": 2},
                marker={"size": 8, "color": SLOTS[0]},
                hovertemplate="resolution %{x}<br>" + fmt + "<extra></extra>",
            ),
            row=1,
            col=i + 1,
        )
        if not chosen.empty:
            fig.add_vline(
                x=float(chosen["resolution"].iloc[0]),
                line={"color": TEXT_2, "dash": "dash", "width": 2},
                annotation_text="chosen",
                annotation_position="bottom left",
                row=1,
                col=i + 1,
            )
    step = float(sw["resolution"].diff().min()) if len(sw) > 1 else 0.2
    fig.update_xaxes(
        title="Resolution",
        gridcolor=GRID,
        range=[sw["resolution"].min() - step / 2, sw["resolution"].max() + step / 2],
    )
    # Zero-based y-axes, so small differences are not drawn as large swings.
    fig.update_yaxes(gridcolor=GRID, rangemode="tozero")
    fig.update_yaxes(range=[0, max(0.5, float(sw["silhouette"].max()) * 1.15)], row=1, col=2)
    fig.update_yaxes(range=[0, 1.02], row=1, col=3)
    base_layout(fig, 360)
    fig.update_annotations(font_size=13)
    st.plotly_chart(fig, width="stretch", config={"displaylogo": False})
    if not chosen.empty:
        r = chosen.iloc[0]
        st.info(
            f"Chosen resolution: **{r['resolution']:g}** (dashed line), "
            f"giving {int(r['n_clusters'])} clusters "
            f"with silhouette {r['silhouette']:.3f} and stability {r['stability_ari']:.3f}. "
            "The reasoning is recorded in docs/DECISIONS.md."
        )
    st.caption(
        "Silhouette compares how close each cell is to its own cluster versus the nearest other "
        "cluster (on the PCA coordinates, up to 5,000 cells). Stability is the mean adjusted Rand "
        "index between clusterings run with 5 different random seeds: 1 means the same clusters every time."
    )
    st.dataframe(
        sw.rename(
            columns={
                "resolution": "Resolution",
                "n_clusters": "Clusters",
                "silhouette": "Silhouette",
                "stability_ari": "Stability (ARI)",
                "chosen": "Chosen",
            }
        ),
        hide_index=True,
        column_config={
            "Silhouette": st.column_config.NumberColumn(format="%.3f"),
            "Stability (ARI)": st.column_config.NumberColumn(format="%.3f"),
        },
    )

with tab_annot:
    ann = tables["annotations"]
    stats, conf = agreement_stats(h5ad)
    st.markdown(
        "Each cluster was labelled twice, independently: once from curated **marker genes**, and "
        "once by **CellTypist**, a pre-trained classifier. CellTypist's detailed labels were grouped "
        "into the same cell types as the marker lists so the two can be compared."
    )
    m1, m2, m3 = st.columns(3)
    m1.metric("Clusters where the labels agree", f"{int(ann['labels_agree'].sum())} of {len(ann)}")
    m2.metric("Cells with the same label", f"{stats['fraction_same'] * 100:.1f}%")
    m3.metric(
        "Agreement beyond chance (ARI)",
        f"{stats['ari']:.3f}",
        help="Adjusted Rand index between the two cell-level labelings. "
        "1 = identical, 0 = no better than chance.",
    )

    show = (
        ann.assign(Agree=ann["labels_agree"].map({True: "Yes", False: "No"}))
        .rename(
            columns={
                "cluster_id": "Cluster",
                "n_cells": "Cells",
                "marker_label": "Marker-gene label",
                "marker_score": "Marker score",
                "celltypist_label": "CellTypist label (majority)",
                "celltypist_fraction": "Share of cells with that CellTypist label",
            }
        )
        .drop(columns="labels_agree")
    )
    only_disagree = st.toggle("Show only clusters where the labels disagree")
    if only_disagree:
        show = show[show["Agree"] == "No"]
    st.dataframe(
        show,
        hide_index=True,
        column_config={
            "Marker score": st.column_config.NumberColumn(format="%.2f"),
            "Share of cells with that CellTypist label": st.column_config.ProgressColumn(
                format="%.2f", min_value=0.0, max_value=1.0
            ),
        },
    )
    st.caption(
        '"Unmapped" means CellTypist gave a label that has no matching marker-gene cell type '
        "(for example a cell type the marker lists do not cover)."
    )

    st.subheader("Cell-level comparison")
    frac = conf.div(conf.sum(axis=1), axis=0)
    fig = go.Figure(
        go.Heatmap(
            z=frac.to_numpy(),
            x=list(frac.columns),
            y=list(frac.index),
            colorscale=SEQ,
            zmin=0,
            zmax=1,
            customdata=conf.to_numpy(),
            xgap=2,
            ygap=2,
            colorbar={"title": "Share of<br>row"},
            hovertemplate="Marker label: %{y}<br>CellTypist: %{x}<br>"
            "%{customdata:,} cells (%{z:.0%} of row)<extra></extra>",
        )
    )
    fig.update_xaxes(title="CellTypist label (grouped)", tickangle=-45)
    fig.update_yaxes(title="Marker-gene label", autorange="reversed")
    base_layout(fig, max(420, 32 * len(frac) + 180))
    st.plotly_chart(fig, width="stretch", config={"displaylogo": False})
    st.caption(
        "Each row is one marker-gene label; colour shows where its cells went under CellTypist. "
        "A perfect match would light up only the matching cell in each row."
    )
    with st.expander("Table of cell counts"):
        st.dataframe(conf)

with tab_run:
    t = tables["timings"]
    st.markdown(
        f"Total pipeline runtime: **{run['runtime_s']:.1f} s** (started {str(run['started_at'])[:19]})."
    )
    fig = go.Figure(
        go.Bar(
            x=t["runtime_s"],
            y=t["step_name"],
            orientation="h",
            marker={"color": SLOTS[0]},
            hovertemplate="%{y}: %{x:.1f} s<extra></extra>",
        )
    )
    fig.update_yaxes(autorange="reversed", title=None)
    fig.update_xaxes(title="Seconds", gridcolor=GRID)
    base_layout(fig, 40 + 26 * len(t))
    st.plotly_chart(fig, width="stretch", config={"displaylogo": False})
    c1, c2 = st.columns(2)
    with c1:
        st.markdown("**Package versions**")
        st.dataframe(
            pd.DataFrame(sorted(run["package_versions"].items()), columns=["package", "version"]),
            hide_index=True,
        )
    with c2:
        st.markdown(f"**Pipeline config** (hash `{run['config_hash'][:8]}`)")
        st.code(run["config_yaml"], language="yaml")
