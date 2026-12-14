-- One sample query per table of results/scpipe.db (Phase 3 checkpoint).
-- Run with: sqlite3 -header -column results/scpipe.db < scripts/db_sample_queries.sql

-- Row counts per table
select 'runs' tbl, count(*) n from runs union all
select 'step_timings', count(*) from step_timings union all
select 'qc_summary', count(*) from qc_summary union all
select 'clustering', count(*) from clustering union all
select 'markers', count(*) from markers union all
select 'annotations', count(*) from annotations;

-- runs: completed runs with runtime and the scanpy version recorded
select run_id, dataset_id, status, round(runtime_s, 1) runtime_s,
       json_extract(package_versions, '$.scanpy') scanpy
from runs where status = 'completed';

-- step_timings: slowest steps of each completed run
select t.run_id, t.step_name, round(t.runtime_s, 1) runtime_s
from step_timings t join runs r using (run_id)
where r.status = 'completed' order by t.run_id, t.runtime_s desc;

-- qc_summary: cells before and after QC (resume claim: 5,000+ cells per dataset)
select q.run_id, n_cells_raw, n_cells_post_qc, n_doublets_removed, n_genes_post_filter,
       median_counts, median_genes, round(median_pct_mito, 2) median_pct_mito
from qc_summary q join runs r using (run_id) where r.status = 'completed';

-- clustering: the chosen resolution of each completed run
select c.run_id, resolution, n_clusters, round(silhouette, 3) silhouette,
       round(stability_ari, 3) stability_ari
from clustering c join runs r using (run_id) where r.status = 'completed' and chosen = 1;

-- markers: top 5 markers of PBMC cluster 5 (NK cells)
select m.run_id, cluster_id, gene, rank, round(logfc, 2) logfc, pval_adj
from markers m join runs r using (run_id)
where r.status = 'completed' and r.dataset_id = 'pbmc10k' and cluster_id = 5 and rank <= 5;

-- annotations: clusters and cells where marker and CellTypist labels agree
select a.run_id, count(*) clusters, sum(labels_agree) clusters_agree,
       sum(case when labels_agree then n_cells else 0 end) cells_agree, sum(n_cells) cells
from annotations a join runs r using (run_id) where r.status = 'completed' group by a.run_id;
