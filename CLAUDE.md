# CLAUDE.md: Single-Cell RNA-seq Interactive Web Application (rebuild)

This file is the standing brief for this repo. Read it at the start of every session and follow it over your default habits.

## 1. Goal

Rebuild my portfolio project "Single-Cell RNA-seq Interactive Web Application" so that every claim on my resume is backed by code, results, and numbers in this repo. I will be asked about this project in co-op and PhD interviews, so I need to understand and defend every step. Correctness and clarity matter more than feature count.

Context on me: I'm an MS Bioinformatics student with a pharmacy background. Explain the reasoning behind analysis choices, not Python syntax.

The resume bullets this repo must support:

1. "Delivered marker-gene cell-type annotation and clustering validation across 5,000+ single cells per dataset, with interactive UMAP exploration through a Scanpy-powered Streamlit interface."
2. "Backed the app with a SQL layer storing run metadata and annotation results, enabling coding-free exploration by nontechnical scientific partners."
3. "Automated the end-to-end workflow (QC, normalization, HVG selection, PCA, UMAP) into a reproducible, scalable pipeline, cutting analysis turnaround by ~70%."

Section 10 maps each claim to the evidence that proves it.

## 2. Rules for the agent

- Work one phase at a time (Section 9). At every STOP, give me: what you built, the key numbers, paths to figures, and any decisions you made. Then wait for me to reply "approved" before starting the next phase.
- Never invent numbers, citations, dataset URLs, marker-gene sources, or benchmark timings. If you can't verify something, say so and ask.
- Every number in the README must come from a file in `results/`, `benchmarks/`, or the SQLite database. Generate README tables from those sources with a script, not by hand.
- Log every analysis choice in `docs/DECISIONS.md`: what was chosen, why, what alternative was considered, and the figure or number that supports it. Write it so I could explain it out loud in an interview.
- Ask before adding any dependency not listed in Section 3.
- No AWS, no paid services, no cloud compute in this version. Everything runs on a laptop.
- Never commit raw data, full `.h5ad` files, or any file over 50 MB.
- Small commits with clear messages, at least one per phase.
- Do not edit my resume, and do not describe results in docs that the repo doesn't produce.
- Writing style for README and docs: plain and specific. No hype words (powerful, cutting-edge, seamless, robust), no em dashes.

## 3. Stack

- Python 3.11
- Analysis: scanpy, anndata, scikit-misc (for seurat_v3 HVG), celltypist, scikit-learn (silhouette, ARI), igraph, leidenalg
- Storage: SQLite through SQLAlchemy 2.x
- App: streamlit, plotly
- Config and CLI: pyyaml, pydantic (config validation), typer
- Quality: pytest, ruff
- Environment: `environment.yml` (conda/mamba) with pinned versions, plus a `Dockerfile`
- CI: GitHub Actions (ruff + pytest)

Record exact package versions in each run's metadata (Section 6).

## 4. Data

- Use at least two public 10x Genomics datasets, each with more than 5,000 cells after QC. This is a hard requirement because bullet 1 says "5,000+ single cells per dataset."
- Primary dataset: 10x PBMC 10k v3 (filtered feature-barcode matrix, .h5). Find the official 10x download link and confirm it works. Do not guess the URL.
- Second dataset: propose 2 or 3 candidates at the Phase 0 checkpoint. Criteria: public 10x filtered .h5, more than 5,000 cells after QC, well-documented cell types with published markers, and a matching CellTypist model if possible. I pick.
- Do NOT use scanpy's built-in pbmc3k (about 2,700 cells). It contradicts the resume.
- `scripts/download_data.py` downloads each dataset into `data/raw/<dataset_id>/` and records the URL, file size, and SHA-256 checksum in `data/manifest.yaml`. Gitignore `data/*` but commit `data/manifest.yaml`.

## 5. Pipeline spec

One command runs everything from a config file:

```
python -m scpipe run --config configs/pbmc10k.yaml
```

All parameters live in the config. No hardcoded thresholds in code.

Steps, in order:

1. **Load** the 10x .h5 with `sc.read_10x_h5`, make var names unique, and keep raw counts in `adata.layers["counts"]`.
2. **QC metrics**: total counts, genes per cell, percent mitochondrial (prefix set in config: `MT-` for human, `mt-` for mouse), percent counts in top 20 genes.
3. **Cell filtering** with MAD-based outlier detection, following the scverse single-cell best practices approach: 5 MADs on log1p total counts, log1p genes per cell, and percent in top 20 genes; 3 MADs on percent mito plus a hard ceiling set in config. Filter genes detected in fewer than N cells (N in config). Save the computed thresholds.
4. **Doublets**: `sc.pp.scrublet` on raw counts. Remove predicted doublets and record how many.
5. **Normalization**: `normalize_total` to 10,000 counts per cell, then `log1p`. CellTypist expects this exact normalization.
6. **HVG selection**: `seurat_v3` flavor on the counts layer, 2,000 genes by default.
7. **PCA**: 50 components. Save the variance-ratio plot and record how many PCs go into the neighbor graph and why.
8. **Neighbors and UMAP**.
9. **Leiden resolution sweep** (default 0.2 to 1.2 in steps of 0.2). For each resolution, record the number of clusters, silhouette score on the PCA embedding (subsample to 5,000 cells if slow), and stability as mean ARI across 5 random seeds. Pick a resolution and log the reasoning in DECISIONS.md. Silhouette alone tends to favor coarse clusterings, so also check whether known populations separate.
10. **Marker genes**: `rank_genes_groups` (Wilcoxon) on log-normalized data. Keep the top 25 per cluster.
11. **Marker-based annotation**: curated marker lists in `resources/markers/<tissue>.yaml`, with a cited source for every list (PanglaoDB, CellMarker, or a named paper). Score with `sc.tl.score_genes`, give each cluster the cell type with the highest mean score, and label it "Unknown" below a configurable score threshold.
12. **CellTypist cross-check**: run the right model (for PBMC, `Immune_All_Low.pkl`) with majority voting. Map fine labels to the coarse marker labels with `resources/celltypist_label_map.yaml`. Report per-cluster agreement and cell-level ARI between the two annotations.
13. **Write outputs**: `results/<run_id>/adata.h5ad`, `results/<run_id>/figures/*.png`, `results/<run_id>/summary.json`, and database rows (Section 6).

Run ID format: `<dataset_id>_<YYYYMMDD-HHMMSS>_<first 8 chars of config hash>`.

Time each step and store the timings. The Phase 6 benchmark needs them.

## 6. Database schema (SQLite at `results/scpipe.db`)

- `runs`: run_id (PK), dataset_id, config_yaml, config_hash, package_versions (JSON), started_at, finished_at, runtime_s, status, h5ad_path
- `step_timings`: run_id, step_name, runtime_s
- `qc_summary`: run_id, n_cells_raw, n_cells_post_qc, n_doublets_removed, n_genes_post_filter, median_counts, median_genes, median_pct_mito, thresholds (JSON)
- `clustering`: run_id, resolution, n_clusters, silhouette, stability_ari, chosen (bool)
- `markers`: run_id, cluster_id, gene, rank, logfc, pval_adj
- `annotations`: run_id, cluster_id, n_cells, marker_label, marker_score, celltypist_label, celltypist_fraction, labels_agree (bool)

SQLAlchemy models live in `src/scpipe/db.py`. The app reads only from the database and saved h5ad files. It never reruns the analysis.

## 7. Streamlit app (`app/app.py`)

A read-only explorer. Someone who doesn't code should be able to use it with nothing more than the sidebar labels.

- Sidebar: choose a run (from the `runs` table), dataset info, QC summary.
- UMAP explorer: Plotly scatter colored by cluster, marker-based cell type, CellTypist label, any gene (search box), or QC metric.
- Markers: top markers per cluster as a table, plus a dot plot.
- Clustering validation: resolution sweep plot (clusters, silhouette, stability) with the chosen resolution marked.
- Annotation comparison: marker labels vs CellTypist labels as a confusion table, with agreement per cluster.
- Use `st.cache_data` and `st.cache_resource` so switching views stays fast.

## 8. Repo layout

Repo name is a suggestion; confirm with me at Phase 0.

```
scrnaseq-webapp/
  CLAUDE.md
  README.md
  environment.yml
  Dockerfile
  .github/workflows/ci.yml
  configs/                  # one YAML per dataset
  data/                     # gitignored except manifest.yaml
  resources/
    markers/                # curated marker lists with cited sources
    celltypist_label_map.yaml
  src/scpipe/
    __main__.py             # CLI: run, export-app-data
    config.py
    qc.py
    preprocess.py
    cluster.py
    annotate.py
    db.py
    io.py
  app/app.py
  app_data/                 # slim export for deployment (Phase 6)
  notebooks/manual_baseline.ipynb
  benchmarks/
  scripts/download_data.py
  tests/
  docs/
    DECISIONS.md
    user_feedback.md
  results/                  # gitignored
```

## 9. Phases and checkpoints

**Phase 0: Setup.** Repo skeleton, `environment.yml`, `.gitignore`, config schema, `download_data.py`, data manifest. Propose second-dataset candidates.
STOP: show the tree, the environment file, and the dataset candidates.

**Phase 1: Core pipeline (steps 1 to 8) on PBMC 10k.**
STOP: show QC violin plots, thresholds, cells before and after QC, doublets removed, PCA variance plot, UMAP.

**Phase 2: Clustering validation and annotation (steps 9 to 12).**
STOP: show the resolution sweep, the chosen resolution with reasoning, the annotated UMAP, and marker vs CellTypist agreement. Flag any cluster that looks wrong.

**Phase 3: Database layer and second dataset.** Write all results to SQLite. Run the full pipeline on dataset 2.
STOP: show row counts per table and one sample query per table.

**Phase 4: Streamlit app.**
STOP: give me the launch command and a list of things to click through.

**Phase 5: Tests, Docker, CI.** pytest on a small synthetic AnnData (no downloads in tests) covering the QC threshold function, config validation, DB writes, and annotation assignment. A Dockerfile that runs both the pipeline and the app. GitHub Actions running ruff and pytest.
STOP: show test results and the Docker build and run commands.

**Phase 6: Benchmark, README, deploy.**
- Run the turnaround benchmark (protocol below).
- `python -m scpipe export-app-data --run-id <id>` writes a slim, compressed h5ad (obs, UMAP coordinates, expression for HVGs plus top markers) and a copy of the database into `app_data/`, under 50 MB total.
- Deploy the app on Streamlit Community Cloud or Hugging Face Spaces using only `app_data/`.
- README: what the project does, a pipeline diagram, figures, results tables generated from the database, the benchmark result, how to run locally and with Docker, and the live demo link.
- Create `docs/user_feedback.md` as a short template (tasks tried, what was confusing, what worked) for a labmate or classmate to fill in after using the app.
STOP: ask me (a) whether the README should note that this is a 2026 rebuild of a 2025 project, and (b) whether the benchmark result means I should change the ~70% figure on my resume.

### Turnaround benchmark protocol

- Baseline: `notebooks/manual_baseline.ipynb`, a step-by-step notebook that does the same analysis by hand (load, QC, normalize, HVG, PCA, UMAP, cluster, markers, annotate). I run it myself and record my hands-on time and wall-clock time in `benchmarks/turnaround.csv`.
- Pipeline: time from one `scpipe run` command to results viewable in the app, using the stored step timings plus my review time, which I record.
- You write the CSV template and the script that computes the reduction. You never fill in my timings.
- Report the measured reduction exactly as it comes out.

## 10. Definition of done

| Resume claim | Evidence in this repo |
|---|---|
| 5,000+ single cells per dataset | `qc_summary.n_cells_post_qc` above 5,000 for both datasets, shown in the README |
| Marker-gene cell-type annotation | `resources/markers/` with cited sources, `annotations` table, annotated UMAP |
| Clustering validation | Resolution sweep with silhouette and seed-stability ARI, CellTypist agreement, DECISIONS.md entry |
| Interactive UMAP through Streamlit | Working app and live demo link |
| SQL layer storing run metadata and annotations | `scpipe.db` schema, app reading from it |
| Coding-free exploration by nontechnical partners | App usable without code; `docs/user_feedback.md` filled in by a real user (I arrange this) |
| Automated, reproducible end-to-end workflow | Single CLI command, pinned environment, Docker, passing CI, checksummed data |
| ~70% turnaround reduction | `benchmarks/turnaround.csv` and computed result; resume figure updated if it differs |
