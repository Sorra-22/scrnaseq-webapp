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

- **Chosen:** `annotation.unknown_score_threshold: 0`. A cluster is Unknown if even its best cell-type score is at or below 0.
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
