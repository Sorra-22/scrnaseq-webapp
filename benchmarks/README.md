# Turnaround benchmark

Measures how much faster the automated pipeline is than doing the same analysis by hand. You
record your own times; nothing in this folder is filled in automatically except the pipeline's
runtime, which is read from the results database.

## 1. Manual baseline

1. Make sure the data is downloaded: `python scripts/download_data.py`.
2. Open `notebooks/manual_baseline.ipynb` in JupyterLab (`jupyter lab`) with the `scpipe`
   environment as the kernel.
3. Start a stopwatch for hands-on time. Pause it when you are not actively working.
4. Run every cell in order and make each **YOUR CHOICE** decision after looking at the output.
5. In the `manual_notebook` row of `turnaround.csv`, fill in `date`, `hands_on_min` (stopwatch)
   and `wall_clock_min` (printed by the last cell).

## 2. Pipeline

1. Run `python -m scpipe run --config configs/pbmc10k.yaml` and note the run ID it prints.
2. Open the app (`streamlit run app/app.py`), select the run, and review the results the way you
   reviewed the notebook. Time this review.
3. In the `pipeline` row, fill in `run_id`, `date` and `review_min`. Leave `hands_on_min` and
   `wall_clock_min` empty: the pipeline's runtime is taken from the database.

## 3. Compute

```bash
python benchmarks/compute_turnaround.py
```

It prints the turnaround reduction (wall clock) and the hands-on reduction and writes
`turnaround_result.json`, which the README generator reads. The numbers are reported as they come
out.

## Notes

- Do the manual run first, before you have seen the pipeline's choices for that dataset in this
  session, or note in `notes` that you already knew them.
- The manual notebook's typed-in choices equal the pipeline's, so both produce the same clusters
  and labels (checked: cluster ARI 1.0, identical marker labels). The benchmark therefore compares
  time for the same result.
