# Analysis and design decisions

Each entry: what was chosen, why, the alternative considered, and the evidence. Entries are grouped by phase.

## Phase 0: Setup

### D0.1 Primary dataset source

- **Chosen:** 10x Genomics "10k PBMCs from a Healthy Donor (v3 chemistry)", filtered feature-barcode matrix, from the 10x CDN:
  `https://cf.10xgenomics.com/samples/cell-exp/3.0.0/pbmc_10k_v3/pbmc_10k_v3_filtered_feature_bc_matrix.h5`
- **Why:** Required by the project brief. The filtered matrix is the Cell Ranger output after cell calling, so empty droplets are already removed and our QC only needs to deal with low-quality cells and doublets.
- **Alternative:** the raw (unfiltered) matrix, which would let us run our own empty-droplet detection. Not needed for this project and adds a step the resume does not claim.
- **Evidence:** the URL returned HTTP 200 on 2026-12-13. The file is 37,491,093 bytes with SHA-256 `ebc5dedc938830e20f8e1aafb893b0a9e0bf88584f3ef2d00b232dd277a188af` (see `data/manifest.yaml`). It contains 11,769 barcodes and 33,538 features, all "Gene Expression", genome GRCh38, 13 genes starting with `MT-`.
- **Not verified:** the 10x dataset landing page returned HTTP 429 (rate limited) when fetched by script, so the link was confirmed from the 10x CDN directly, not by reading it off the landing page.

### D0.2 Config validation is strict

- **Chosen:** every config section is a pydantic model with `extra="forbid"`. An unknown or misspelled key is an error.
- **Why:** with lenient parsing, a typo like `mad_pct_mitoo: 3` would be silently ignored and the code default used instead. That breaks the rule that every parameter of a run is visible in its config.
- **Alternative:** plain `yaml.safe_load` and dictionary lookups. Less code, but no type checks and no protection from typos.
- **Cross-checks:** `pca.n_pcs_for_neighbors <= pca.n_comps`; the mito prefix must match the species (`MT-` human, `mt-` mouse); `clustering.chosen_resolution` must be one of the swept resolutions.

### D0.3 Config hash is computed on the parsed config

- **Chosen:** SHA-256 of the validated config serialized as sorted, compact JSON. The run ID uses its first 8 characters.
- **Why:** editing a comment or reordering keys does not change the analysis, so it should not change the hash. Changing any parameter does.
- **Alternative:** hashing the raw YAML file bytes. Simpler, but two runs with identical parameters could get different hashes.
- **Evidence:** `python -m scpipe validate --config configs/pbmc10k.yaml` prints `config_hash=5e642dfc` for the current config.

### D0.4 QC defaults follow the scverse best-practices QC chapter

- **Chosen:** 5 MADs for log1p total counts, log1p genes per cell and percent counts in the top 20 genes; 3 MADs for percent mitochondrial counts plus a hard ceiling of 8%; remove genes detected in fewer than 20 cells.
- **Why:** MAD thresholds adapt to each dataset's own distribution instead of using fixed cutoffs copied from another experiment. 5 MADs is permissive on purpose: it removes clear outliers while keeping small but real populations. The mito metric gets a tighter 3 MADs because high mitochondrial fraction is a direct sign of damaged cells.
- **Source:** Heumos et al., "Best practices for single-cell analysis across modalities", Nature Reviews Genetics (2023), and its companion online book (sc-best-practices.org), Quality Control chapter.
- **Alternative:** fixed thresholds (for example, more than 200 genes and less than 5% mito, as in older Seurat tutorials). These do not adapt across tissues or chemistries.
- **Status:** the values will be checked against the QC violin plots in Phase 1.

### D0.5 Values left provisional until the data is seen

These are in the config so the schema is complete, but they will be decided from results and logged here:

| Parameter | Placeholder | Decided in |
|---|---|---|
| `doublets.expected_doublet_rate` | 0.05 (scanpy default) | Phase 1 |
| `pca.n_pcs_for_neighbors` | 30 | Phase 1, from the variance-ratio plot |
| `clustering.chosen_resolution` | null | Phase 2, from the resolution sweep |
| `annotation.unknown_score_threshold` | 0.0 | Phase 2 |

### D0.6 Environment pinning

- **Chosen:** a conda environment (conda-forge and bioconda) resolved once on macOS arm64, then every Section 3 package pinned to the exact resolved version in `environment.yml`.
- **Why:** pinning what actually resolved and was tested is more honest than pinning versions chosen by hand. Exact versions are also written into each run's metadata (Phase 3).
- **Alternative:** a pip `requirements.txt`. igraph and leidenalg have compiled parts that install more reliably from conda-forge.
- **Note:** only top-level packages are pinned, so transitive dependencies can still drift. The Dockerfile (Phase 5) will be the fully frozen environment.
