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
- **Status:** checked in Phase 1. The MAD rules were kept. The 8% hard ceiling was replaced for PBMC 10k; see D1.1.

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

### D0.7 Second dataset: E18 mouse brain

- **Chosen:** 10x Genomics E18 mouse brain 10k (v3 chemistry), filtered matrix:
  `https://cf.10xgenomics.com/samples/cell-exp/3.0.0/neuron_10k_v3/neuron_10k_v3_filtered_feature_bc_matrix.h5`
  Config: `configs/e18brain.yaml`. CellTypist model: `Developing_Mouse_Brain.pkl` (described by CellTypist as cell types from the embryonic mouse brain between gastrulation and birth).
- **Why:** it differs from PBMC 10k in species (mouse, mm10) and tissue, so running it tests the parts of the pipeline that must change per dataset: mito prefix (`mt-`), marker file and CellTypist model. That supports the claim that the workflow is reusable, not tuned to one dataset.
- **Alternatives considered:**
  - 10x PBMC 10k 3' v3.1 (2020), 11,485 cells before QC. Lowest risk, since markers and model are shared with PBMC 10k, but it only shows reproducibility within one tissue.
  - 10x mouse heart 10k (v3), 7,713 cells before QC. Dropped: the margin above 5,000 cells after QC is small, and CellTypist has no mouse heart model for the cross-check.
- **Evidence:** the file is 45,353,844 bytes with SHA-256 `51854fb88a8c56d74648f64dfe251c472d2034f1475d3c2e8b531f098eb249b1`. It contains 11,843 barcodes and 31,053 features, all "Gene Expression", genome mm10, 13 genes starting with `mt-`.
- **Expected difficulty:** embryonic brain cells form a developmental continuum (progenitors to immature neurons to neurons). Expect lower silhouette scores and lower marker vs CellTypist agreement than PBMC, because some clusters will be intermediate states rather than discrete types.
- **Not verified:** the 10x landing page (and its exact tissue description) could not be read by script (HTTP 429).

### D0.8 Repo name

- **Chosen:** `scrnaseq-webapp`, as suggested in CLAUDE.md. The local folder is renamed from `sc-rnaseq-prj` between sessions, because renaming the folder an active session runs in breaks that session.

## Phase 1: Core pipeline on PBMC 10k

Run: `pbmc10k_20261213-170943_22980ea5`. All numbers below come from `results/<run_id>/summary.json`, `results/<run_id>/thresholds.yaml`, or the exploration outputs named in each entry.

### D1.1 Mitochondrial ceiling raised from 8% to 15% for PBMC 10k

- **Chosen:** `qc.pct_mito_ceiling: 15`. The active cutoff is the dataset's own 3-MAD upper bound, 14.0%, because it is lower than the ceiling. The ceiling stays in place as a safety net.
- **Why:** with the 8% ceiling from the scverse book's example, 8,228 of 11,769 cells (70%) were removed and only 3,327 remained. The median cell in this dataset has 9.1% mito, so 8% cut through the middle of the distribution instead of trimming its tail. Three pieces of evidence say the cells between 8% and 14% are healthy:
  1. Cells in that range have normal library sizes. Median total counts and genes: 7,594 and 2,106 at 5 to 8% mito, 7,149 and 2,048 at 8 to 10%, 6,233 and 1,859 at 10 to 12%. Damaged cells lose cytoplasmic mRNA, so they would show low counts and genes. That drop only appears above 15% (4,611 and 1,572 at 15 to 20%; 3,370 and 1,310 above 20%).
  2. High mito is spread across every cell type. In an exploration clustering without a ceiling, 53% to 90% of the cells in every cluster were above 8%, including T cells, NK cells, B cells and monocytes. There was no separate high-mito, low-count cluster.
  3. An 8% ceiling would remove cell types unevenly: about 90% of the NK/CD8 cluster and 83 to 85% of the B cell clusters, versus about 53% of the largest T cell cluster. This would distort cell-type proportions.
- **Alternatives considered:** 8% (3,448 cells pass before doublet removal, below the 5,000 requirement); 10% (7,303 pass, still removes many healthy-looking cells and skews composition); 12% (9,458 pass). 15% or higher all give the same 10,326 cells, because the MAD bound takes over at 14.0%.
- **Why 15 and not higher:** 15% is where the counts and genes per cell start to drop, so it is a defensible limit to keep for datasets where the MAD bound might be very loose.
- **Not done:** the cell-count requirement was not used to pick the threshold. The threshold follows the damage signal; the cell count is a consequence.
- **Evidence:** `results/explorations/pbmc10k_mito/` (`cells_by_ceiling.csv`, `counts_genes_by_mito_bin.csv`, `mito_by_explore_cluster.csv`, `mito_histogram.png`, `umap_no_ceiling.png`), made by `scripts/explore_mito_ceiling.py`. The exploration clustering (Leiden, resolution 0.5) was only used for this check.
- **For E18 brain:** its config keeps 8% as a placeholder. It will be checked against that dataset's own distribution in Phase 3, not copied from PBMC.

### D1.2 Mitochondrial rule is one-sided

- **Chosen:** remove cells above median + 3 MAD (or the ceiling) only. Low mito fraction is not a removal criterion.
- **Why:** a low mitochondrial fraction does not indicate a damaged or empty droplet. The other three metrics (counts, genes, top-20 percent) stay two-sided because both tails of those are informative (low: empty or broken droplets; high: possible multiplets).
- **Alternative:** two-sided MAD, as in the scverse book's helper function. On this dataset it would have removed 114 more cells with mito below 4.3%.
- **Evidence:** `thresholds.yaml`, keys `mad_lower_not_applied` and `n_below_mad_lower_not_removed`.

### D1.3 QC result for PBMC 10k

| Metric | Lower | Upper | Cells flagged |
|---|---|---|---|
| Total counts (5 MAD on log1p) | 1,271 | 33,450 | 524 |
| Genes per cell (5 MAD on log1p) | 552 | 6,570 | 536 |
| % counts in top 20 genes (5 MAD) | 15.0 | 37.4 | 794 |
| % mito (3 MAD, upper only) | none | 14.0 | 1,246 |

A cell can be flagged by more than one rule; 1,443 cells were flagged by at least one. 11,769 cells before QC, 10,326 after QC, 486 doublets removed, 9,840 cells in the final object. Genes detected in at least 20 cells: 15,775 of 33,538.

### D1.4 Doublet detection: Scrublet after QC, expected rate 0.05

- **Chosen:** `sc.pp.scrublet` on raw counts of the QC-filtered cells, `expected_doublet_rate: 0.05` (scanpy's default), automatic score threshold.
- **Why the rate does not matter much here:** the expected rate rescales the doublet scores, and the automatic threshold moves with them. Rates of 0.05, 0.076 and 0.10 called exactly the same 486 cells (Jaccard overlap 1.0). Only 0.03 changed the calls, to 458 cells (Jaccard 0.94).
- **Why the automatic threshold is trustworthy here:** the observed score histogram is bimodal, and the threshold (0.196) falls in the gap between the singlet peak and the second mode (`figures/scrublet_scores.png`). If the histogram were not bimodal, the automatic threshold would be unreliable and a manual one would be needed.
- **Alternative considered:** running Scrublet before QC filtering. Low-quality cells would then be included when Scrublet simulates doublets. The project spec places it after filtering, and that is what was done.
- **Result:** 486 doublets removed, 4.7% of the QC-passing cells.
- **Evidence:** `results/explorations/pbmc10k_phase1_params/doublet_rate_sensitivity.csv`, made by `scripts/explore_phase1_params.py`.

### D1.5 scikit-image added as a dependency (approved)

- scanpy's Scrublet sets its automatic threshold with Otsu's method from scikit-image, which was not in the original stack. Approved and pinned at 0.26.0. The alternative was a manually chosen threshold in the config.

### D1.6 PCA on log-normalized HVGs without scaling

- **Chosen:** `pca.scale: false`. PCA runs on the log-normalized expression of the 2,000 HVGs.
- **Why:** scaling gives every gene unit variance, so a lowly expressed, noisy gene counts as much as a strongly varying marker gene. Without scaling, genes with larger log-expression variance (typically the cell-type markers) contribute more.
- **Alternative:** scaling to unit variance with clipping at 10, the default in Seurat and the classic scanpy tutorial. It is available through the config option.
- **Not done:** scaled and unscaled PCA were not compared on this dataset. The marker-gene UMAP (`figures/umap_genes.png`) shows T, CD8 T, NK, B, CD14 monocyte, CD16 monocyte and platelet populations separating with the unscaled version.

### D1.7 30 PCs for the neighbor graph

- **Chosen:** `pca.n_pcs_for_neighbors: 30`.
- **Why:** in `figures/pca_variance.png` the variance per PC falls steeply until about PC 10 and flattens out by about PC 15 to 20. Past that each PC adds 0.1 to 0.2% of variance. 30 PCs sits past the elbow, so it keeps the signal of small populations that may only appear in later PCs, while leaving out the flat tail.
- **Sensitivity check:** Leiden clustering (exploration only, resolution 0.5, one seed) was run for 10, 15, 20, 30, 40 and 50 PCs. 10 PCs was clearly different from all others (ARI 0.64 to 0.68). From 15 to 50 PCs the cluster count was stable (14 or 15), and the ARI between choices ranged from 0.67 to 0.89, with no consistent trend by distance between PC counts (for example 30 vs 50 was 0.85 but 30 vs 40 was 0.67). This suggests the remaining differences come mostly from Leiden's own variability, which Phase 2's seed-stability measurement will quantify, rather than from the PC count.
- **Alternatives:** 15 to 20 PCs (at the elbow) would also be defensible; 10 is too few.
- **Evidence:** `results/explorations/pbmc10k_phase1_params/n_pcs_leiden_ari.csv` and `n_pcs_n_clusters.csv`.

### D1.8 Version pins added to fix a library incompatibility

- **Problem:** pynndescent 0.7 and 0.8 return a newer scipy sparse type (`csr_array`) that scanpy 1.11.5's neighbor code cannot read, so Scrublet failed. scanpy 1.12 requires Python 3.12, which the project fixes at 3.11.
- **Fix:** pin `pynndescent=0.5.13` (returns the older `csr_matrix` type) and `umap-learn=0.5.12`. scipy stays at 1.17.1.
- **Note:** the conda-forge build of scikit-misc reports version 0.0.0 to Python even though 0.5.3 is installed. Run metadata records what Python reports, so `scikit-misc: 0.0.0` in `summary.json` means 0.5.3.

### D1.9 Step timings are not stable between runs

Identical runs took 19.2 s and 43.5 s in total, mostly because Scrublet took 11.9 s in one run and 28.9 s in another. The laptop was doing other work at the same time. For the Phase 6 benchmark, timings should come from several runs on an otherwise idle machine.

## Phase 2: Clustering validation and annotation on PBMC 10k

First full run: `pbmc10k_20261213-175507_0f73b8c9` (resolution 0.4). Run after the review: `pbmc10k_20261213-220220_95d23ac9` (resolution 1.2). Final Phase 2 run, after D2.9: `pbmc10k_20261213-220618_95d23ac9`. Numbers come from each run's `clustering_sweep.csv`, `annotations.csv`, `markers.csv` and `summary.json`.

### D2.1 Marker lists: short, verified against PanglaoDB

- **Chosen:** `resources/markers/pbmc.yaml`, 10 cell types with 3 to 5 genes each. Every gene is checked by `scripts/verify_markers.py` against the PanglaoDB marker table (Franzen et al. 2019, Database, doi:10.1093/database/baz046) for the named PanglaoDB cell type and human species. The check writes `resources/markers/pbmc.verification.tsv` with PanglaoDB's sensitivity and specificity for each gene, and fails if any gene is not listed. The PanglaoDB file (sha256 `6779952a...`) is recorded in `data/manifest.yaml`. It was downloaded by hand because the site blocks scripted downloads.
- **Why short lists:** `score_genes` averages the marker genes. Genes that are also expressed in other cell types pull the scores of different types toward each other. A few specific genes give clearer separation.
- **Changes made by the check:**
  - Removed NCAM1 (NK) and CDKN1C (CD16 monocytes): not in PanglaoDB for those types.
  - Removed MZB1 and JCHAIN from Plasma. PanglaoDB lists both as pDC markers too (sensitivity 0.95 and 1.00). With them in the list, the pDC cluster was labelled Plasma and no pDC cluster was found at any resolution. After removing them, the pDC cluster was found at every resolution from 0.2 to 1.2 and no cluster was labelled Plasma.
  - Replaced IL3RA (CD123) in pDC with PTCRA. IL3RA is the standard flow cytometry pDC marker but PanglaoDB reports scRNA-seq sensitivity 0.00 for it.
- **Limitation:** PanglaoDB has one "Monocytes" type. The CD14 vs CD16 monocyte split uses the standard classical/non-classical definition, so PanglaoDB verifies those genes as monocyte markers only.

### D2.2 Leiden resolution sweep: 1.2 chosen (changed from 0.4 after review)

| Resolution | Clusters | Silhouette | Stability ARI (mean, min pair) | Known types found |
|---|---|---|---|---|
| 0.2 | 10 | 0.422 | 0.999, 0.999 | 8 (no CD8 T) |
| 0.4 | 13 | 0.322 | 0.858, 0.780 | 9 |
| 0.6 | 15 | 0.253 | 0.876, 0.817 | 9 |
| 0.8 | 16 | 0.251 | 0.851, 0.725 | 9 |
| 1.0 | 19 | 0.226 | 0.788, 0.686 | 9 |
| 1.2 | 20 | 0.188 | 0.796, 0.707 | 9 |

- Silhouette falls steadily as resolution rises, as expected: finer clusters sit closer together in PCA space. Used alone it would pick 0.2, which merges CD8 T cells into other clusters.
- 0.4 was chosen first as the lowest resolution where all 9 marker types are the best label of some cluster, with the highest silhouette among those and the same 13 clusters from all 5 seeds.
- **Problem found in review:** "types found" only checks that each label appears somewhere, not that clusters are pure. Comparing with CellTypist showed that naive CD4 and naive CD8 T cells stay in one cluster at every resolution up to 1.0 (316 naive CD8 with 1,187 naive CD4 at 0.4). They separate only at 1.2 (a cluster of 306 naive CD8 and 23 naive CD4).
- **Final choice: 1.2** (approved at the Phase 2 review). Separating naive CD4 from naive CD8 T cells, two canonical blood populations, was judged more important than the higher silhouette and stability at 0.4. The split is not a seed artefact: across all 5 seeds at 1.2, one cluster held 306 or 307 of the 316 CellTypist naive CD8 cells and 23 to 25 naive CD4 cells. Cost: silhouette 0.19 instead of 0.32 and mean stability ARI 0.80 instead of 0.86; some populations (CD14 monocytes, B cells, CD4 T) are split into several clusters that receive the same label, which does not change the cell-level labels.
- Leiden is run until the partition stops improving (`leiden_n_iterations: -1`) rather than for a fixed 2 iterations, so seed stability measures the data and not an unfinished optimisation.

### D2.3 CellTypist label map

- **Chosen:** `resources/celltypist_label_map.yaml` maps 47 of the 98 `Immune_All_Low.pkl` labels to the coarse marker types. Every label name was checked against the model's label list.
- **Rule:** a fine label is mapped only when its name makes the coarse type clear. Ambiguous or non-blood labels (for example "Monocytes" without classical or non-classical, progenitors, tissue macrophages) stay "Unmapped". Forcing them into the nearest type would inflate agreement.
- MAIT, gamma-delta and NKT cells map to "Other T", which the marker annotation cannot produce, so these count as disagreements.

### D2.4 First annotation result at resolution 0.4 (superseded by D2.8)

10 of 13 clusters agree. Cell-level ARI between marker labels and mapped CellTypist labels: 0.737. 75.3% of cells get the same label from both. Three clusters were flagged:

- **Cluster 2 (1,505 cells), marker label CD8 T, CellTypist CD4 T (79%).** Naive T cells (CCR7 in 71%, SELL in 81%; top Wilcoxon markers are ribosomal protein genes). CellTypist splits it into 1,187 naive CD4 and 316 naive CD8. CD4 mRNA is detected in only 26% of cells and CD8A in 20%, so the marker scores are close (CD8 T 0.48 vs CD4 T 0.42) and the cluster label is wrong for most cells.
- **Cluster 3 (905 cells), marker label NK, CellTypist Other T (70%).** T cells (CD3E in 96%) with MAIT features (SLC4A10 34%, KLRB1 75%, GZMK 85%); CellTypist calls 631 of them MAIT cells and 260 effector or memory CD8 T. They express cytotoxic genes shared with NK cells (NKG7 99%, GNLY 47%), and the marker file has no type for innate-like T cells, so NK scores highest.
- **Cluster 12 (26 cells), marker label cDC with a weak score (0.11), CellTypist Megakaryocyte precursor (100%, unmapped).** CD34 in 100% of cells, top markers CD34, PRSS57, SOX4, CDK6, CYTL1: circulating hematopoietic stem and progenitor cells. Median 18,907 counts and 4,028 genes, about 3 times the dataset median, consistent with larger progenitor cells. Doublet score median 0.10, below the 0.196 cutoff.

### D2.5 Innate-like T marker type added (approved)

- **Chosen:** a marker type "Innate-like T" with KLRB1 (CD161), ZBTB16 (PLZF) and RORA, from PanglaoDB's "Natural killer T cells" list. CellTypist's MAIT, NKT and gamma-delta labels map to it.
- **Why:** MAIT and similar T cells express cytotoxic genes shared with NK cells, so with no type of their own they were labelled NK (D2.4, cluster 3). The genes were picked on biology (the PLZF-driven innate-like T program and CD161) rather than by which genes fit this dataset best, to avoid fitting the markers to the answer.
- **Caveat:** PanglaoDB reports human scRNA-seq sensitivity 0.00 for all three genes, meaning they are listed from curation but PanglaoDB's own human data did not measure them. Same for the HSPC genes in D2.6.
- **Alternative:** leave the type out and report the mislabel as a limitation.

### D2.6 HSPC marker type added (approved)

- **Chosen:** "HSPC" with CD34, BAALC, HLF and MEIS1 from PanglaoDB's "Hematopoietic stem cells" list. CellTypist progenitor labels (HSC/MPP, CMP, GMP, MEMP, megakaryocyte-erythroid-mast cell progenitor, megakaryocyte precursor, ELP, neutrophil-myeloid progenitor) map to it.
- **Why:** a 26-cell cluster with CD34 in every cell was weakly labelled cDC. A small number of CD34+ progenitors circulate in healthy blood.
- **Alternative:** label it Unknown through the score threshold.

### D2.7 Unknown score threshold: 0

- **Chosen:** `annotation.unknown_score_threshold: 0`. A cluster is Unknown if even its best cell-type score is below 0 (a score of exactly 0 keeps its label, as the spec says "below"; pinned by `tests/test_annotate.py::test_unknown_only_below_threshold`).
- **Why:** `score_genes` subtracts the mean expression of reference genes with matched overall expression, so 0 means "the markers are no higher than background". A cluster must show at least some marker enrichment to be labelled.
- **Why not higher:** at resolution 1.2 the score size did not separate right from wrong labels. The wrong Treg label scored 0.373, while the correct HSPC and CD4 T labels scored 0.414 and 0.440. Errors came from which genes are in the lists (D2.8), not from weak scores. Any cutoff above 0 would be fitted to this dataset without evidence that it helps.
- **Result:** no cluster was Unknown at any resolution.

### D2.8 Annotation result at resolution 1.2, before D2.9 (superseded)

17 of 20 clusters agree. Cell-level ARI between marker labels and mapped CellTypist labels: 0.901 (0.737 at 0.4 before D2.5 and D2.6). 92.1% of cells get the same label from both. Naive CD8 T cells form their own cluster (cluster 11, 331 cells, CD8B in 92%), MAIT cells are labelled Innate-like T (cluster 8, 98% agreement) and the HSPC cluster is labelled HSPC (cluster 18, 100%).

Remaining flags (`results/pbmc10k_20261213-220220_95d23ac9/annotations.csv`):

- **Cluster 10 (385 cells): marker label NK, CellTypist CD8 T (67%).** Effector and memory CD8 T cells plus some MAIT cells (CD3E 96%, CD8A 61%; CellTypist 258 cytotoxic CD8, 127 MAIT). Cause: the NK list contains NKG7 and GNLY, cytotoxic granule genes that cytotoxic T cells also express (NKG7 in 100% of this cluster). Genes that separate NK from these T cells are KLRF1 (26% here vs 97% in the NK cluster) and FCGR3A (28% vs 84%).
- **Cluster 14 (114 cells): marker label CD8 T, CellTypist CD4 T (100%, all Regulatory T cells).** Tregs: FOXP3 39%, CTLA4 44%, IL2RA 37%, CD8A only 6%. Cause: the CD4 T list contains IL7R, and Tregs are characteristically IL7R (CD127) low, which pulls their CD4 score under the CD8 score.
- **Cluster 16 (61 cells): Platelet, agrees, but CellTypist calls 21 of the cells naive CD4 T.** PPBP and PF4 are in 100% of the cells; median counts 3,299. Most likely platelets attached to T cells, which is common in blood preparations. Label kept.
- **Cluster 19 (16 cells): marker label Innate-like T, CellTypist ILC3 (100%, unmapped).** Innate lymphoid cells: CD3E in only 6%, KLRB1 94%. The marker file has no ILC type; given 16 cells, this is reported rather than fixed.

### D2.9 Marker fixes after the 1.2 review: NK changed, CD4 T kept

Both fixes from D2.8 were tried (approved), one at a time, and judged on all clusters, not only the two they targeted.

- **NK: NKG7 and GNLY removed, kept.** New list: KLRF1, KLRD1, FCGR3A. NKG7 and GNLY are cytotoxic granule genes that effector CD8 T cells also express. Cluster 10 (effector CD8 T plus some MAIT) changed from NK to CD8 T, and the real NK cluster (5) kept its NK label with a margin of 0.92. FCGR3A (CD16) is now in both the NK and the CD16 monocyte lists; the other genes in each list separate them.
- **CD4 T: removing IL7R was tried and reverted.** It fixed the Treg cluster (14), but broke two large CD4 clusters: cluster 2 (1,099 naive CD4 T) became CD8 T by a margin of 0.002, and cluster 3 (1,070 memory CD4 T) became Innate-like T. Cell-level ARI fell from 0.901 to 0.685 (run `pbmc10k_20261213-220505_95d23ac9`). The reason: CD4 mRNA is detected in only a minority of CD4 T cells, so without IL7R the CD4 score rests mainly on CD3D and CD3E, which CD8 T cells share. Memory CD4 T cells also express KLRB1 and RORA, which tipped them toward Innate-like T. IL7R was put back.
- **Lesson:** a mean-score approach needs at least one well-detected gene that separates each pair of similar types. Changing one list can move clusters that were not the target, so every change was checked against the whole table.

### D2.10 Final annotation result for PBMC 10k (resolution 1.2)

Run `pbmc10k_20261213-220618_95d23ac9`. 18 of 20 clusters agree. Cell-level ARI between marker labels and mapped CellTypist labels: 0.914. 94.8% of cells get the same label from both.

Progression: 0.737 at resolution 0.4 with the first markers (D2.4), 0.901 at 1.2 with the Innate-like T and HSPC types (D2.8), 0.914 after the NK fix (D2.9).

Remaining disagreements, kept and documented rather than fixed:

- **Cluster 14 (114 cells): marker label CD8 T, CellTypist CD4 T (all Regulatory T cells).** Tregs (FOXP3 39%, CTLA4 44%, IL2RA 37%, CD8A 6%) are IL7R low, so they lose the CD4 score's IL7R contribution. The fix that would correct them (D2.9) mislabels about 2,200 conventional CD4 T cells. A Treg marker type would be the proper fix; not added, to keep the marker set at canonical PBMC populations.
- **Cluster 19 (16 cells): marker label Innate-like T, CellTypist ILC3 (unmapped).** Innate lymphoid cells (CD3E in 6%, KLRB1 94%). There is no ILC marker type.
- **Cluster 16 (61 cells): Platelet, agrees.** 21 cells are called naive CD4 T by CellTypist; all cells express PPBP and PF4. Most likely platelets attached to T cells.
- **Cluster 10 (385 cells): CD8 T, agrees at 67%.** The rest are MAIT cells (127, CellTypist). Effector CD8 T and MAIT cells are transcriptionally close and form one cluster at this resolution.

## Phase 3: Database layer and second dataset (E18 mouse brain)

Final runs at the end of Phase 3: `pbmc10k_20261213-222229_bd888be3` and `e18brain_20261213-222324_f04557eb`. These were re-run in Phase 4 with identical results (D4.5). Earlier runs stay in the database with status `superseded`.

### D3.1 Database design

- **Chosen:** SQLite at `results/scpipe.db` through SQLAlchemy 2.x models in `src/scpipe/db.py`. Six tables, with columns exactly as in the project spec: `runs`, `step_timings`, `qc_summary`, `clustering`, `markers`, `annotations`. Every table except `runs` refers to a run through `run_id`.
- **When rows are written:** a `runs` row is inserted with status `running` before any analysis starts. All result rows are written in one transaction at the end, and the run is then marked `completed` with its finish time, runtime and h5ad path. If any step raises an error, the run is marked `failed` and the error is re-raised. So a crash never leaves half a run's results in the database, and failed attempts stay visible.
- **Why SQLite:** one file, no server, ships with Python, and it can be copied into `app_data/` for deployment (Phase 6). The data are small (a few thousand rows per run).
- **Alternative considered:** reading the per-run CSV and JSON files directly in the app. That works for one run but makes "list all runs" or "compare runs" a matter of walking directories and parsing files. A table with a key per run answers those with one query.
- **Superseded runs:** older runs are kept and marked `superseded` rather than deleted, so the history of the choices below stays inspectable.

### D3.2 E18 mitochondrial ceiling: 15%, the 3-MAD bound is the active limit

- **Chosen:** `pct_mito_ceiling: 15`, same as PBMC. For E18 the 3-MAD upper bound is 10.96% mito, which is below 15%, so the MAD bound decides which cells are removed (1,988 cells).
- **What the exploration showed** (`results/explorations/e18brain_mito/`, `scripts/explore_mito_ceiling.py`): an 8% ceiling would keep 8,038 cells, 10% would keep 9,111, and any ceiling from 12% up keeps 9,443 (the MAD bound takes over). Cells with more mito RNA do have fewer counts (median 7,672 counts at 5 to 8% mito, 4,914 at 8 to 10%, 3,975 at 10 to 12%), which is the expected sign of stressed or damaged cells. No exploration cluster had a median mito above 6.6% (17 clusters, `mito_by_explore_cluster.csv`), so mito is not concentrated in one cell type.
- **Why not 8%:** it would remove 1,405 more cells than the MAD rule, and the MAD rule already removes the high-mito tail that is defined by this dataset's own spread.
- **Why keep a ceiling at all:** it is a safety net for a dataset where the MAD bound would be very high. Keeping the same value as PBMC keeps the two configs comparable.

### D3.3 E18 doublet rate and number of PCs: kept at the PBMC values

- **Doublet rate 0.05:** rates of 0.076 and 0.10 called 273 cells, overlapping the 253 cells called at 0.05 with Jaccard 0.93. Rate 0.03 called only 1 cell, because the automatic threshold jumped to 0.497. The threshold at 0.05 (0.240) sits at the dip before a shoulder of high-scoring cells (`figures/scrublet_scores.png`). 253 doublets is 2.7% of QC-passing cells.
- **Limitation:** the simulated doublet scores have a large low-score mode. Doublets made of two similar cells (for example two neighbouring stages of the same lineage) score low, and Scrublet will miss them. That limitation is the same for any expected rate.
- **30 PCs:** 30 PCs explain 44.9% of the variance (10 PCs: 35.3%, 50 PCs: 48.8%); by PC 26 to 35 each PC adds 0.2 to 0.3%. Leiden at resolution 0.5 gave 15 to 18 clusters for 10 to 50 PCs, with pairwise ARI 0.63 to 0.78 and no trend with PC count. This dataset is a developmental continuum, and the seed-to-seed ARI at low resolution is in the same range (0.70 to 0.73 at 0.2 and 0.4, D3.4), so these differences reflect where Leiden cuts a continuum, not a PC choice that is clearly better.
- **Evidence:** `results/explorations/e18brain_phase1_params/`, made by `scripts/explore_phase1_params.py --config configs/e18brain.yaml`.

### D3.4 E18 resolution: 1.2

| Resolution | Clusters | Silhouette | Stability ARI (mean over 5 seeds) |
|---|---|---|---|
| 0.2 | 11 | 0.187 | 0.733 |
| 0.4 | 15 | 0.190 | 0.699 |
| 0.6 | 18 | 0.183 | 0.853 |
| 0.8 | 20 | 0.181 | 0.860 |
| 1.0 | 23 | 0.187 | 0.848 |
| 1.2 | 24 | 0.175 | 0.877 |

- **Chosen:** 1.2.
- **Why:** silhouette is flat across the whole sweep (0.175 to 0.190), so unlike PBMC it gives no reason to prefer coarse clusters. In a continuum of differentiating cells there are no well-separated groups for silhouette to reward. Stability is highest at 1.2 (0.877, every seed gave 24 clusters). The low-resolution partitions are the least stable (0.70 to 0.73), because Leiden can cut a continuous trajectory in several nearly equal ways.
- **Known populations:** the same 7 marker types are found at every resolution (Radial glia, Intermediate progenitor, Excitatory neuron, Inhibitory neuron, Cajal-Retzius, Pericyte, Microglia). Higher resolution does not invent new types; it splits the large neuron and progenitor groups into stages and subtypes, which CellTypist also distinguishes.
- **Alternative:** 0.6 to 0.8 (18 to 20 clusters, stability 0.85 to 0.86) would also be defensible.
- **Evidence:** `results/<run>/clustering_sweep.csv` and `figures/clustering_sweep.png`, and the `clustering` table.

### D3.5 E18 marker list: PanglaoDB, plus one gene from a named paper

- **Base:** 11 types, every gene verified against PanglaoDB for mouse by `scripts/verify_markers.py` (`resources/markers/mouse_brain_e18.verification.tsv`). Seven genes from my first draft failed verification and were replaced before any run (Fabp7, Vim, Neurod6, C1qa, Col1a1, Kcnj13, Folr1).
- **Problem 1, weak excitatory scores:** the PanglaoDB excitatory genes are poorly detected at E18. Slc17a6 and Slc17a7 (VGLUT2 and VGLUT1) are detected in only 2 to 44% of cells in each excitatory cluster, while Neurod6 and Neurod2 are detected in more than 90% of them. PanglaoDB has no Neurod2 entry and lists Neurod6 only under dopaminergic neurons.
- **Fix 1:** Neurod6 added under `paper_genes`, citing Loo et al. 2019 (Nat Commun 10:134, doi:10.1038/s41467-018-08079-9). In that study of E14.5 and P0 mouse cortex, Neurod6 is the broad marker the authors use for excitatory neurons (Results, first section, and Fig. 1d-e). The full text was read to confirm this. Neurod2 is not named as a marker there, so it was not added. The verifier lists paper genes with their source and evidence instead of checking them against PanglaoDB.
- **Effect of fix 1 alone:** no label changed (cell-level ARI stayed 0.708, run `e18brain_20261213-221922_0912ef02`). The excitatory scores remained low because the other four genes in the list still pull the mean down.
- **Problem 2, cluster 4 called Cajal-Retzius:** cluster 4 (505 cells) is excitatory neurons (Neurod6 100%, Bcl11b 80%) but had a higher Cajal-Retzius score (0.090) than excitatory score (0.037). The cause was Calb2, detected in 39% of the cluster. It had almost no Reln (2%) and no Lhx1 (0%).
- **Fix 2:** Calb2 replaced by Trp73 and Lhx5 in the Cajal-Retzius list (now Reln, Trp73, Lhx1, Lhx5). Both are PanglaoDB Cajal-Retzius markers. PanglaoDB itself lists Calb2 under seven other cell types (including interneurons and neurons), and here it is detected in 39 to 60% of Neurod6-positive clusters 4 and 20. Trp73 is detected only in the real Cajal-Retzius cluster (22: 93%; at most 0.4% in every other cluster). Loo et al. name Reln, Trp73, Lhx1 and Lhx5 as canonical Cajal-Retzius markers, so the new list agrees with the paper as well.
- **Effect of fix 2:** cluster 4 became Excitatory neuron, agreeing with CellTypist. Cell-level ARI rose from 0.708 to 0.828, and clusters in agreement from 18 to 19 of 24. No other cluster changed label.
- **Guard against tuning to CellTypist:** each change has a reason that does not depend on the agreement number (gene detection in this dataset plus a cited source), and each was judged on the whole table, as in D2.9.
- **Types never found:** Endothelial, OPC, Meningeal and Choroid plexus are never the top type of any cluster. Lum, Ttr, Clic6 and Kl are removed by gene filtering (detected in fewer than 20 cells), which suggests that choroid plexus and meningeal cells are almost absent from this dissection. Endothelial cells are merged with pericytes (D3.8).

### D3.6 E18 Unknown threshold: 0, same as PBMC

- **Why:** the reasoning of D2.7 holds here too. The weakest correct labels are excitatory clusters with scores of 0.022 to 0.050 (clusters 7, 4, 12), which CellTypist confirms at 100%. Any threshold above about 0.02 would make correct clusters Unknown. At the chosen resolution no cluster is Unknown.

### D3.7 Run IDs now cover the marker and label-map files

- **Problem found:** the run ID's config hash covered only the config parameters. Editing a marker file gave a new result under the same hash (three E18 runs ended in `0912ef02` with different marker lists).
- **Fix:** `config_hash()` now hashes the config together with the SHA-256 of the marker file and the CellTypist label map. Each file's SHA-256 is also written to `summary.json` under `resource_sha256`. Any change to an input now gives a new run ID.
- **Side effect:** PBMC's hash changed from `95d23ac9` to `bd888be3` with no change in parameters. The re-run reproduced `annotations.csv` byte for byte (compared with `cmp`), so D2.10's numbers stand under the new run ID.

### D3.8 Final annotation result for E18 mouse brain (resolution 1.2)

Run `e18brain_20261213-222324_f04557eb`. 9,190 cells after QC and doublet removal (11,843 raw), 15,107 genes. 19 of 24 clusters agree. Cell-level ARI between marker labels and mapped CellTypist labels: 0.828. 83.0% of cells get the same label from both.

The model is `Developing_Mouse_Brain.pkl`. Its 174 labels are finer than the 11 marker types; 80 are mapped (`resources/celltypist_label_map.yaml`).

Remaining disagreements, kept and documented:

- **Clusters 6 (459 cells) and 18 (230 cells): marker label Radial glia, CellTypist mostly "Glioblast: Forebrain" (63% and 97%), which is unmapped.** These are astrocyte-lineage progenitors: Sox2 91 to 97%, Aldh1l1 47 to 60%, Gfap 16 to 24%. Cluster 18 is cycling (Mki67 96%). Glioblasts come from radial glia, so the marker label is not wrong, only coarser. The glioblast labels were left unmapped on purpose. Mapping them to Radial glia would turn two disagreements into agreements by redefinition alone, and the marker file has no astrocyte-precursor type to map them to.
- **Cluster 14 (297 cells): marker label Radial glia, CellTypist split between GABAergic neuroblast (153) and glioblast (140).** Cycling ventral progenitors: Ascl1 72%, Dlx2 61%, Olig2 49%, Mki67 69%. The Radial glia score beats Inhibitory neuron by only 0.006. These cells sit between progenitor and interneuron, and both tools see that.
- **Cluster 15 (272 cells): marker label Radial glia, CellTypist split between glutamatergic neuron (144) and glioblast (126).** Most likely low-quality cells: median 1,179 counts and 880 genes, against 7,597 and 2,968 for the whole dataset. Their mito percentage is normal (4.7%), so the mito filter did not catch them; they passed the 5-MAD lower bounds on counts (518) and genes (534). Their top-ranked genes are Gm42418, Malat1 and Son rather than cell-type genes. The cluster is kept, flagged here, and not removed: removing it would mean adding a QC rule after seeing the clusters.
- **Cluster 20 (171 cells): marker label Intermediate progenitor, CellTypist glutamatergic neuron (65%).** Newborn neurons at the transition: Eomes 49%, Neurod6 82%. A boundary call between two adjacent stages.
- **Cluster 21 (133 cells): Pericyte, agrees at 51%.** CellTypist calls 68 cells pericytes and 65 endothelial. Cldn5 51% and Pecam1 42% alongside Pdgfrb 51% and Rgs5 56%: the two vascular types are merged into one cluster at this resolution because there are few of each.

## Phase 4: Streamlit app

### D4.1 The app reads stored results only, and only the parts it needs

- **Chosen:** `app/app.py` (page) plus `app/viewdata.py` (data access, no Streamlit code). The database is opened read-only (SQLite `mode=ro`), so the app cannot change results. From each run's h5ad the app reads only the cell table (`obs`), the UMAP coordinates and the log-normalized expression matrix, not the raw counts layer or the neighbor graphs.
- **Why:** the project spec says the app reads the database and saved h5ad files and never reruns the analysis. Reading only three parts of the file loads a run in about 0.5 to 0.6 s (measured for both runs) instead of loading the full 125 to 150 MB file.
- **Expression lookups:** the matrix is converted once to column-compressed form, so reading one gene for all cells is a single column slice. Loaded runs, query results, gene values and dot-plot tables are cached (`st.cache_resource` for the loaded data, `st.cache_data` for derived tables), so switching tabs or colourings does not reread anything.
- **Paths:** `SCPIPE_DB` and `SCPIPE_ROOT` environment variables point the app at another database and data folder. Phase 6 will use this to run the app on the slim `app_data/` export.
- **Alternative considered:** loading the whole AnnData with `read_h5ad`. Simpler code, but slower and it holds the counts layer and graphs in memory for nothing.

### D4.2 Only completed runs are listed

- **Chosen:** the run menu lists runs with status `completed`, labelled by the dataset's name from the stored config. Superseded, failed and in-progress runs are not offered.
- **Why:** a non-technical user choosing between seven runs, five of them superseded, would not know which to pick. The history stays in the database for anyone who queries it (`scripts/db_sample_queries.sql`).

### D4.3 Chart design

- **Categories with more than 8 groups:** the colour palette has 8 slots (validated reference palette). Clusters and cell types often exceed 8, so groups 9 to 24 reuse a colour with a different marker shape, and every group is labelled on the plot at its median position, so colour is never the only way to tell groups apart. Beyond 24 groups (only the detailed CellTypist labels), the smallest groups are shown in grey as "Other". A highlight box colours up to 3 chosen groups and greys the rest, for reading one population at a time. On-plot labels are skipped for groups under 1% of cells, to limit overlap; they remain in the legend and hover text.
- **Gene expression and QC metrics:** one blue hue from light to dark. The lowest step is a grey-blue rather than near-white, so cells with zero expression still show the shape of the map on a white background.
- **Resolution sweep:** three small panels side by side (clusters, silhouette, stability), not one chart with two y-axes, because the three measures have different scales. All y-axes start at 0. With auto-scaled axes, the E18 silhouette values (0.175 to 0.190) looked like large swings, which contradicts D3.4. The chosen resolution is marked with a labelled dashed line.
- **Confusion heatmap:** each row (marker label) is normalised to sum to 1, so large and small cell types can be read on the same colour scale. Exact cell counts are in the hover text and in a table below.
- **Theme:** fixed light theme with the palette's blue as the accent colour, since the colours were chosen for a light background and Streamlit's default red accent reads as a warning on the agreement bars.

### D4.4 Agreement numbers in the app are recomputed from the stored labels

- The per-cluster table comes from the `annotations` table. The cell-level ARI and the share of cells with the same label are not stored in the database (they are in `summary.json`), so the app recomputes them from the per-cell labels in the h5ad with the same definitions as `scpipe.annotate.compare_annotations`. Both match the pipeline: PBMC 0.914 and 94.8%, E18 0.828 and 83.0%.

### D4.5 Final runs after Phase 4

- Runs: `pbmc10k_20261213-231937_bd888be3` and `e18brain_20261213-232034_f04557eb`.
- **Why re-run:** the database stores the config file's full text, and the stored text still had the comments from before the Phase 3 clean-up. The comments do not change the hash, and the re-runs reproduced `annotations.csv` and `clustering_sweep.csv` byte for byte. The two Phase 3 runs are marked `superseded`.

## Phase 5: Tests, Docker, CI

### D5.1 Tests use small synthetic data only

- **Chosen:** 31 pytest tests in `tests/`, running in about 1.5 s. No test downloads data or reads the real datasets. `tests/conftest.py` builds a 300-cell AnnData with two planted cell types (5 marker genes each, high in one type and near zero in the other), 3 mitochondrial genes and 300 background genes.
- **What is covered** (the four areas the spec names, plus the app's data layer):
  - QC thresholds (6 tests): MAD is unscaled; planted bad cells are flagged; the mito rule is upper-only (D1.2); the hard ceiling takes over when the MAD bound is higher; a missing mito prefix is an error; cell and gene filtering end to end.
  - Config validation (11): both shipped configs load; unknown keys, missing keys and out-of-range values are rejected; more neighbor PCs than computed PCs, a mito prefix that does not match the species, and a chosen resolution outside the sweep are rejected; the hash ignores comments and key order but changes with a parameter or with the marker file's contents (D3.7).
  - Database writes (3): a full run writes the expected rows and JSON fields; a failure partway through `write_results` leaves no result rows (one transaction) and the run can still be marked failed; a sweep-only run has no marker rows.
  - Annotation (8): the highest mean score wins; Unknown only below the threshold; scoring recovers the planted types on synthetic data; paper-sourced marker genes need a known source; label-map duplicates are rejected; per-cluster and cell-level agreement.
  - App data layer (3): marker gene selection, agreement numbers, and the database connection really is read-only.
- **Why synthetic:** the tests check logic, not biology. Planted answers make every expected value known in advance, and CI stays fast and offline.
- **Two test expectations were wrong at first, and what they showed:** 3 unscaled MADs is about 2 standard deviations, so on normal data the mito rule flags a few percent of cells by design; 5 unscaled MADs is about 3.4 standard deviations, so a stray normal cell can still be flagged in 200 cells. The assertions now state these facts.
- **Mismatch found and fixed:** D2.7 said a cluster is Unknown at or below the threshold; the code (and the spec) use strictly below. D2.7 was corrected and a test pins the behaviour.

### D5.2 CellTypist model downloaded if missing

- **Problem:** CellTypist does not fetch a missing model by itself (it raises "No such file"). On this laptop the models were already present from Phase 0, so a fresh environment such as Docker would have failed at step 12.
- **Fix:** `run_celltypist` downloads just the configured model if its file is absent. It checks the file directly, because `models.get_all_models()` downloads all 61 models when the folder is empty (found while testing this).
- **Checked:** a fresh download of `Developing_Mouse_Brain.pkl` is byte-identical to the file used for the runs. SHA-256 of the models used: `Immune_All_Low.pkl` 290874d35dac039d4c9218c343fde4aac1077709b72a331ce7266f6828c36502, `Developing_Mouse_Brain.pkl` 52d94194410d6ffeb3cfb750dff1654a3b3d612154c5a1b095f1ec859caa20a6. The CellTypist server serves the latest version of a model, so a future model update could change results; these hashes identify the version used here.

### D5.3 Docker image

- **Chosen:** `Dockerfile` on `mambaorg/micromamba:2.10.0-ubuntu24.04`, installing the same `environment.yml` as local use. The pinned versions were resolved on macOS arm64; a dry-run solve for linux-64 and linux-aarch64 succeeded with every pin (glibc 2.39 assumed, as in Ubuntu 24.04). Data, results and CellTypist models are mounted at run time, not baked into the image, so the image holds no data.
- **Commands:**
  - Build: `docker build -t scpipe .`
  - Download data: `docker run --rm -v "$PWD/data:/app/data" scpipe python scripts/download_data.py`
  - Run the pipeline: `docker run --rm -v "$PWD/data:/app/data" -v "$PWD/results:/app/results" -v scpipe-models:/app/.celltypist scpipe python -m scpipe run --config configs/pbmc10k.yaml`
  - Run the app: `docker run --rm -p 8501:8501 -v "$PWD/results:/app/results" scpipe`, then open http://localhost:8501
- **Status (verified 2026-12-14, Docker 29.10.1, linux/arm64):** the image builds (2.96 GB). Inside the container all 31 tests pass and `ruff check` is clean; the pipeline ran end to end on both datasets (E18 70 s, PBMC 67 s wall clock), downloading each CellTypist model on first use (D5.2); the app served the laptop's results through a read-only mount with the same numbers as on the laptop.
- **Fix found while verifying:** the first container run failed because Docker created the named model volume owned by root, and the container runs as a non-root user. The image now creates `/app/.celltypist` owned by that user, so a new volume inherits it.
- **Tests are not copied into the image;** mount them to run: `docker run --rm -v "$PWD/tests:/app/tests:ro" scpipe pytest -q`.

### D5.4 CI

- **Chosen:** `.github/workflows/ci.yml` on every push and pull request: set up the pinned environment with `mamba-org/setup-micromamba` (cached), then `ruff check`, `ruff format --check` and `pytest`.
- **Status:** not run yet. The repository has no GitHub remote.

### D5.5 Results across platforms: same steps, small differences after PCA

The same config (same hash) was run on the laptop (macOS arm64) and in the container (Linux arm64), with the same package versions.

| Step | E18 brain | PBMC 10k |
|---|---|---|
| QC thresholds, cells kept, doublets, genes kept | identical | identical |
| HVG selection | identical | identical |
| PCA | equal to about 1e-6 in variance ratios, at most 4e-4 in cell coordinates | same pattern |
| Leiden clusters at the chosen resolution 1.2, ARI laptop vs container | 0.91 (24 clusters on both) | 0.72 (20 vs 21 clusters) |
| Marker label, same for each cell | 98.1% | 98.5% |
| CellTypist label, same for each cell | 100% | 97.1% |
| Cell-level ARI, marker vs CellTypist | 0.828 laptop, 0.805 container | 0.914 laptop, 0.909 container |
| Clusters where the labels agree | 19 of 24, both | 18 of 20 laptop, 19 of 21 container |

- **Cause:** the math libraries differ between the two systems, so PCA differs in the last digits. The nearest-neighbor search and Leiden amplify such tiny differences into a few cells changing cluster. This is the same kind of variation the seed-stability measure captures: the laptop-vs-container ARI at 1.2 (0.91 and 0.72) is in the range of the seed-to-seed ARI on one machine (0.877 and 0.796).
- **Where the differences land:** in E18 all 174 cells whose marker label differs move between Intermediate progenitor and Excitatory neuron, the developmental boundary already flagged in D3.8. No cell type appears or disappears.
- **What "reproducible" means here:** on one platform, re-running reproduced `annotations.csv` and `clustering_sweep.csv` byte for byte (checked on the laptop, D3.7 and D4.5). Across platforms, every step up to PCA is identical and the conclusions hold, but cluster numbers and the last digits of the agreement scores can differ. The numbers in this repo and README come from the laptop runs.
- **Not done:** forcing bit-identical results across platforms (for example by pinning the BLAS library build) was not attempted.

## Phase 6: Benchmark, app export, README, deployment

### D6.1 jupyterlab and ipykernel added for the baseline notebook
- **Chosen:** `jupyterlab=4.7.0` and `ipykernel=7.4.0` in `environment.yml` (approved at the start of Phase 6). No other package changed.
- **Why:** the turnaround benchmark needs a manual notebook run in the same environment as the pipeline, so both use the same package versions and the comparison measures the workflow, not the software.
- **Alternative:** a separate notebook environment. Rejected because version differences would add a second variable to the timing comparison.

### D6.2 Manual baseline notebook does the same analysis by hand
- **Chosen:** `notebooks/manual_baseline.ipynb` runs the PBMC analysis with plain scanpy calls, step by step, without importing `scpipe`. Choices a person would make by looking at plots (mito ceiling 15, 30 PCs, resolution 1.2) are in cells marked "YOUR CHOICE". The first and last cells record wall-clock time.
- **Check that it is the same analysis:** an executed copy (not committed) kept 10,326 cells after QC filtering, removed 486 doublets and ended with 9,840 cells, the same as the pipeline. Its clusters at resolution 1.2 had ARI 1.0 against the pipeline's, and the marker labels were 100% identical. Silhouette values differ in the third decimal (0.427 vs 0.422 at resolution 0.2) because the 5,000-cell subsample uses a different random draw.
- **Why it matters:** if the notebook did less work than the pipeline, the benchmark would understate the saving; if it did more, it would overstate it.

### D6.3 Turnaround benchmark: what is measured and who measures it
- **Chosen:** `benchmarks/turnaround.csv` has one row for the manual notebook and one for the pipeline. The manual row holds the person's hands-on and wall-clock minutes. The pipeline row holds a `run_id` and the person's review minutes; the pipeline's run time is read from `runs.runtime_s` in the database, not typed in. `benchmarks/compute_turnaround.py` reports two numbers:
  - turnaround reduction = 1 - (pipeline run time + review time) / manual wall-clock time
  - hands-on reduction = 1 - review time / manual hands-on time
- **Why:** the resume claims a turnaround reduction, so wall-clock time is the main number. Hands-on time is reported as well because it is what a scientist actually saves.
- **What the repo does not do:** fill in timings. The CSV is a blank template and the script refuses to run on blank values. The README shows "not measured yet" until `benchmarks/turnaround_result.json` exists.

### D6.4 Slim export for the deployed app
- **Chosen:** `python -m scpipe export-app-data --run-id <id>` writes, per run, an h5ad with all cells, all `obs` columns, the UMAP coordinates (float32), and expression (log-normalized, float32, gzip) for highly variable genes, every gene in the `markers` table, every gene in the curated marker lists and the UMAP sanity genes. It also writes `app_data/scpipe.db`, a new database with the same schema holding only the exported runs, with `h5ad_path` pointing into `app_data/`.
- **Numbers:** PBMC 12.0 MB (9,840 cells, 2,099 of 15,775 genes), E18 9.3 MB (9,190 cells, 2,093 of 15,107 genes), database 0.19 MB; 21.5 MB in total, under the 50 MB limit. The export stops with an error if the total goes over 50 MB.
- **Check:** the app reading `app_data/` shows the same agreement numbers as with the full results (E18 19 of 24 clusters, 83.0%, ARI 0.828; PBMC ARI 0.914).
- **Trade-off:** in the deployed app the gene search covers about 2,100 genes instead of about 15,000. The gene tab says how many genes can be searched so a user is not surprised.
- **Alternative:** keep every gene with sparse storage. Rejected because it would be close to or over the 50 MB limit and most of those genes are not used by any view.

### D6.5 The app finds its data without configuration
- **Chosen:** the app uses `SCPIPE_DB` if set, else `results/scpipe.db` if it exists, else `app_data/scpipe.db`.
- **Why:** on a laptop with results the app shows the full data; in the deployed copy, where `results/` does not exist, it falls back to the slim export with no settings to change.

### D6.6 Deployment on Streamlit Community Cloud
- **Chosen:** Streamlit Community Cloud (approved at the start of Phase 6), entry point `app/app.py`, Python 3.11, packages from `app/requirements.txt`.
- **Why a separate requirements file:** Streamlit Community Cloud uses a dependency file in the entry point's folder before one at the repo root. The app needs only the reading side (streamlit, plotly, pandas, anndata, SQLAlchemy and a few others), not scanpy, CellTypist or Jupyter, so the deployed install is smaller and faster. Versions are pinned to the same ones as `environment.yml`.
- **Check:** in a clean virtual environment installed only from `app/requirements.txt` (no scanpy), with a copy of the committed files and no `results/` folder, the app loaded both runs and showed the numbers above with no errors.
- **Not done by the repo:** pushing to GitHub and creating the app on Streamlit Community Cloud. Those are done by the repo owner; the live link then goes in `docs/readme_settings.yaml`.

### D6.7 README generated from results
- **Chosen:** `scripts/make_readme.py` writes `README.md` from `results/scpipe.db` (completed runs only), each run's `summary.json`, `benchmarks/turnaround_result.json` if present, and `data/manifest.yaml`. It copies three figures per run into `docs/figures/` (1.4 MB) because `results/` is not committed. Settings that are decisions rather than results (demo link, a note about the rebuild) are in `docs/readme_settings.yaml`. The script stops if the text contains one of the banned words or an em dash.
- **Why:** every number in the README then comes from a stored result, and rerunning the script after a new run or a filled-in benchmark updates them all at once.
