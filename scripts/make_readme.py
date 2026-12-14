"""Generate README.md from the results database, run summaries and the benchmark result.

Every number in the README comes from one of these sources; none is typed by hand:
- results/scpipe.db (completed runs): QC, clustering sweep, annotation agreement, step timings
- results/<run_id>/summary.json: cell-level ARI and fraction of cells with the same label
- benchmarks/turnaround_result.json: the turnaround benchmark (if it has been computed)
- data/manifest.yaml: dataset URLs and checksums

It also copies three figures per run into docs/figures/ so the README can show them.
Text settings that are decisions rather than results (live demo URL, rebuild note) live in
docs/readme_settings.yaml.

Usage: python scripts/make_readme.py
"""

from __future__ import annotations

import json
import shutil
import sqlite3
from pathlib import Path

import pandas as pd
import yaml

REPO = Path(__file__).resolve().parents[1]
DB = REPO / "results" / "scpipe.db"
FIG_DIR = REPO / "docs" / "figures"
FIGURES = {
    "umap_annotation.png": "Annotated UMAP (marker-gene labels)",
    "clustering_sweep.png": "Leiden resolution sweep",
    "confusion.png": "Marker labels vs CellTypist labels",
}
MERMAID = """```mermaid
flowchart LR
  A[10x .h5 counts] --> B[QC metrics]
  B --> C[MAD outlier filter]
  C --> D[Scrublet doublets]
  D --> E[Normalize + log1p]
  E --> F[HVG seurat_v3]
  F --> G[PCA]
  G --> H[Neighbors + UMAP]
  H --> I[Leiden sweep]
  I --> J[Marker genes]
  J --> K[Marker annotation]
  K --> L[CellTypist cross-check]
  L --> M[(SQLite + h5ad + figures)]
  M --> N[Streamlit app]
```"""
BANNED = ["powerful", "cutting-edge", "seamless", "robust", "—"]


def load(db: Path) -> dict:
    con = sqlite3.connect(db)
    q = lambda sql: pd.read_sql(sql, con)  # noqa: E731
    runs = q("select * from runs where status = 'completed' order by dataset_id desc")
    ids = "','".join(runs["run_id"])
    data = {
        "runs": runs,
        "qc": q(f"select * from qc_summary where run_id in ('{ids}')"),
        "sweep": q(f"select * from clustering where run_id in ('{ids}') order by run_id, resolution"),
        "ann": q(f"select * from annotations where run_id in ('{ids}')"),
        "timings": q(f"select * from step_timings where run_id in ('{ids}')"),
    }
    con.close()
    return data


def dataset_name(run: pd.Series) -> str:
    return yaml.safe_load(run["config_yaml"])["dataset"]["name"]


def md_table(df: pd.DataFrame) -> str:
    cols = list(df.columns)
    lines = ["| " + " | ".join(cols) + " |", "|" + "|".join("---" for _ in cols) + "|"]
    lines += ["| " + " | ".join(str(v) for v in row) + " |" for row in df.itertuples(index=False)]
    return "\n".join(lines)


def section_results(d: dict) -> str:
    out = []
    qc_rows, ann_rows = [], []
    for run in d["runs"].itertuples():
        qc = d["qc"].set_index("run_id").loc[run.run_id]
        summary = json.loads((REPO / Path(run.h5ad_path).parent / "summary.json").read_text())["annotation"]
        ann = d["ann"][d["ann"]["run_id"] == run.run_id]
        chosen = d["sweep"][(d["sweep"]["run_id"] == run.run_id) & (d["sweep"]["chosen"] == 1)].iloc[0]
        name = dataset_name(pd.Series(run._asdict()))
        qc_rows.append(
            {
                "Dataset": name,
                "Cells (raw)": f"{qc.n_cells_raw:,}",
                "Cells after QC": f"{qc.n_cells_post_qc:,}",
                "Doublets removed": f"{qc.n_doublets_removed:,}",
                "Genes kept": f"{qc.n_genes_post_filter:,}",
                "Median counts": f"{qc.median_counts:,g}",
                "Median genes": f"{qc.median_genes:,g}",
                "Median mito %": f"{qc.median_pct_mito:.2f}",
            }
        )
        ann_rows.append(
            {
                "Dataset": name,
                "Resolution": f"{chosen.resolution:g}",
                "Clusters": int(chosen.n_clusters),
                "Silhouette": f"{chosen.silhouette:.3f}",
                "Stability (ARI, 5 seeds)": f"{chosen.stability_ari:.3f}",
                "Clusters where labels agree": f"{int(ann.labels_agree.sum())} of {len(ann)}",
                "Cells with same label": f"{summary['fraction_cells_same_label'] * 100:.1f}%",
                "Cell-level ARI": f"{summary['cell_level_ari']:.3f}",
            }
        )
    n_min = int(d["qc"]["n_cells_post_qc"].min())
    out.append(
        "### Datasets after quality control\n\n"
        + md_table(pd.DataFrame(qc_rows))
        + f"\n\nThe smaller dataset keeps {n_min:,} cells after QC and doublet removal "
        + ("(more than 5,000)." if n_min > 5000 else "(fewer than 5,000).")
    )
    out.append(
        "### Clustering and annotation at the chosen resolution\n\n"
        "Labels agree when the marker-gene label of a cluster equals the coarse label of the most common "
        "CellTypist prediction in it. ARI compares the two labelings cell by cell (1 = identical).\n\n"
        + md_table(pd.DataFrame(ann_rows))
    )
    sweeps = []
    for run in d["runs"].itertuples():
        s = d["sweep"][d["sweep"]["run_id"] == run.run_id]
        t = pd.DataFrame(
            {
                "Resolution": s.resolution.map("{:g}".format),
                "Clusters": s.n_clusters,
                "Silhouette": s.silhouette.map("{:.3f}".format),
                "Stability (ARI)": s.stability_ari.map("{:.3f}".format),
                "Chosen": s.chosen.map({1: "yes", 0: ""}),
            }
        )
        sweeps.append(f"**{dataset_name(pd.Series(run._asdict()))}**\n\n" + md_table(t))
    out.append("### Resolution sweep\n\n" + "\n\n".join(sweeps))
    return "\n\n".join(out)


def section_figures(d: dict) -> str:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    parts = []
    for run in d["runs"].itertuples():
        src = REPO / Path(run.h5ad_path).parent / "figures"
        imgs = []
        for f, caption in FIGURES.items():
            dst = FIG_DIR / f"{run.dataset_id}_{f}"
            shutil.copyfile(src / f, dst)
            imgs.append(f"![{caption}](docs/figures/{dst.name})")
        parts.append(f"**{dataset_name(pd.Series(run._asdict()))}**\n\n" + "\n\n".join(imgs))
    return "\n\n".join(parts)


def section_benchmark(d: dict) -> str:
    path = REPO / "benchmarks" / "turnaround_result.json"
    runtimes = ", ".join(f"{r.dataset_id} {r.runtime_s:.0f} s" for r in d["runs"].itertuples())
    text = (
        "The pipeline's own runtime on a laptop (from the `runs` table): "
        + runtimes
        + ". The benchmark compares the time to go from raw data to reviewed results with the pipeline "
        "against the same analysis done by hand in `notebooks/manual_baseline.ipynb`. Protocol: "
        "`benchmarks/README.md`.\n\n"
    )
    if not path.exists():
        return text + "Result: not measured yet."
    rows = []
    for r in json.loads(path.read_text()):
        rows.append(
            {
                "Dataset": r["dataset_id"],
                "Manual, wall clock (min)": f"{r['manual_wall_clock_min']:.1f}",
                "Manual, hands-on (min)": f"{r['manual_hands_on_min']:.1f}",
                "Pipeline run (min)": f"{r['pipeline_runtime_min_from_db']:.1f}",
                "Pipeline review (min)": f"{r['pipeline_review_min']:.1f}",
                "Turnaround reduction": f"{r['turnaround_reduction'] * 100:.1f}%",
                "Hands-on reduction": f"{r['hands_on_reduction'] * 100:.1f}%",
            }
        )
    return text + md_table(pd.DataFrame(rows))


def section_data() -> str:
    man = yaml.safe_load((REPO / "data" / "manifest.yaml").read_text())
    rows = []
    for k, v in man["datasets"].items():
        rows.append(
            {
                "Dataset ID": k,
                "Source": v["url"],
                "Size (bytes)": f"{v['size_bytes']:,}",
                "SHA-256": f"`{v['sha256']}`",
            }
        )
    return md_table(pd.DataFrame(rows))


def build() -> str:
    settings = yaml.safe_load((REPO / "docs" / "readme_settings.yaml").read_text())
    d = load(DB)
    demo = settings.get("demo_url")
    demo_line = f"Live demo: {demo}" if demo else "Live demo: not deployed yet."
    rebuild = settings.get("rebuild_note")
    parts = [
        "# Single-cell RNA-seq pipeline and interactive explorer",
        "<!-- Generated by scripts/make_readme.py from results/scpipe.db, run summaries and "
        "benchmarks/turnaround_result.json. Edit the script, not this file. -->",
        demo_line,
        *([rebuild] if rebuild else []),
        "## What this project does",
        "- Runs a single-cell RNA-seq analysis from a 10x Genomics count matrix to annotated cell types "
        "with one command and one config file: quality control, doublet removal, normalization, highly "
        "variable genes, PCA, UMAP, Leiden clustering with a resolution sweep, marker genes, marker-based "
        "annotation, and a CellTypist cross-check.\n"
        "- Validates the clustering (silhouette and stability across random seeds at each resolution) and "
        "the annotation (agreement with an independent classifier).\n"
        "- Stores run metadata and results in a SQLite database.\n"
        "- Serves a read-only Streamlit app for exploring the results without writing code.\n\n"
        "Every analysis choice, the alternatives considered and the numbers behind it are in "
        "[`docs/DECISIONS.md`](docs/DECISIONS.md).",
        "## Pipeline",
        MERMAID,
        "## Results",
        section_results(d),
        "## Figures",
        section_figures(d),
        "## Turnaround benchmark",
        section_benchmark(d),
        "## Data",
        section_data()
        + "\n\nDownloaded and checksummed by `scripts/download_data.py`. Marker lists: PanglaoDB, plus one "
        "gene from a named paper (sources in `resources/markers/`).",
        "## Run it locally",
        "```bash\nmamba env create -f environment.yml\nconda activate scpipe\n"
        "python scripts/download_data.py\npython -m scpipe run --config configs/pbmc10k.yaml\n"
        "python -m scpipe run --config configs/e18brain.yaml\nstreamlit run app/app.py\n```",
        "## Run it with Docker",
        "```bash\ndocker build -t scpipe .\n"
        'docker run --rm -v "$PWD/data:/app/data" scpipe python scripts/download_data.py\n'
        'docker run --rm -v "$PWD/data:/app/data" -v "$PWD/results:/app/results" '
        "-v scpipe-models:/app/.celltypist scpipe python -m scpipe run --config configs/pbmc10k.yaml\n"
        'docker run --rm -p 8501:8501 -v "$PWD/results:/app/results" scpipe\n```\n\n'
        "Results in the container match the laptop exactly up to PCA; cluster boundaries can differ "
        "slightly after that because of floating-point differences between platforms "
        "(`docs/DECISIONS.md` D5.5). The numbers above come from the laptop runs.",
        "## Tests",
        "```bash\npytest -q\nruff check .\n```\n\nTests use small synthetic data and need no downloads. "
        "GitHub Actions runs both on every push (`.github/workflows/ci.yml`).",
        "## Deployed app",
        "The deployed app reads only `app_data/`: slim copies of the final runs and the database, "
        "written by `python -m scpipe export-app-data --run-id <id>`. It has every gene used in the "
        "analysis views (highly variable genes, top markers, marker-list genes), not the whole "
        "transcriptome. Its Python packages are pinned in `app/requirements.txt`, which Streamlit "
        "Community Cloud uses instead of `environment.yml` because it sits next to the app.\n\n"
        "To deploy on Streamlit Community Cloud: push the repo to GitHub, choose Create app, "
        "pick the repo and branch, set the main file path to `app/app.py`, and choose Python 3.11 "
        "under Advanced settings.",
    ]
    text = "\n\n".join(parts) + "\n"
    found = [w for w in BANNED if w in text.lower()]
    if found:
        raise SystemExit(f"README contains banned words or characters: {found}")
    return text


if __name__ == "__main__":
    (REPO / "README.md").write_text(build())
    print("wrote README.md")
