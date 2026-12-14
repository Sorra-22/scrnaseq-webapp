"""Compute the analysis-turnaround reduction from benchmarks/turnaround.csv.

Protocol (CLAUDE.md, Phase 6; details in benchmarks/README.md):
- manual_notebook row: you run notebooks/manual_baseline.ipynb and record your hands-on time
  (hands_on_min) and the total wall-clock time (wall_clock_min).
- pipeline row: you give the run_id of a `python -m scpipe run` and record how long you spent
  reviewing the results in the app (review_min). The pipeline's own runtime is NOT typed in: it is
  read from the runs table of the results database for that run_id.

Turnaround (wall clock):
    manual   = wall_clock_min
    pipeline = runtime from the database + review_min
Hands-on time:
    manual   = hands_on_min
    pipeline = review_min (starting the command is counted as part of review)
Reduction = 1 - pipeline / manual, reported exactly as computed, not rounded to a target.

Writes benchmarks/turnaround_result.json. Exits with a message if any required value is missing.
"""

from __future__ import annotations

import argparse
import json
import sqlite3
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parent


def _number(row: pd.Series, col: str) -> float:
    val = row.get(col)
    if pd.isna(val) or str(val).strip() == "":
        sys.exit(
            f"benchmarks/turnaround.csv: '{col}' is empty for the {row['approach']} row ({row['dataset_id']})"
        )
    val = float(val)
    if val < 0:
        sys.exit(f"benchmarks/turnaround.csv: '{col}' must not be negative")
    return val


def pipeline_runtime_min(db_path: Path, run_id: str) -> float:
    with sqlite3.connect(db_path) as con:
        row = con.execute("select runtime_s, status from runs where run_id = ?", (run_id,)).fetchone()
    if row is None:
        sys.exit(f"run_id {run_id!r} is not in {db_path}")
    runtime_s, status = row
    if status not in ("completed", "superseded") or runtime_s is None:
        sys.exit(f"run {run_id!r} has status {status!r}; use a run that finished")
    return runtime_s / 60.0


def compute(csv_path: Path, db_path: Path) -> list[dict]:
    df = pd.read_csv(csv_path, dtype=str)
    results = []
    for dataset, grp in df.groupby("dataset_id"):
        manual = grp[grp["approach"] == "manual_notebook"]
        pipe = grp[grp["approach"] == "pipeline"]
        if len(manual) != 1 or len(pipe) != 1:
            sys.exit(f"{dataset}: need exactly one manual_notebook row and one pipeline row")
        m, p = manual.iloc[0], pipe.iloc[0]
        if pd.isna(p["run_id"]) or not str(p["run_id"]).strip():
            sys.exit(f"{dataset}: the pipeline row needs a run_id")
        manual_wall, manual_hands = _number(m, "wall_clock_min"), _number(m, "hands_on_min")
        review = _number(p, "review_min")
        runtime = pipeline_runtime_min(db_path, p["run_id"].strip())
        pipe_wall = runtime + review
        results.append(
            {
                "dataset_id": dataset,
                "pipeline_run_id": p["run_id"].strip(),
                "manual_wall_clock_min": manual_wall,
                "manual_hands_on_min": manual_hands,
                "pipeline_runtime_min_from_db": runtime,
                "pipeline_review_min": review,
                "pipeline_wall_clock_min": pipe_wall,
                "turnaround_reduction": 1 - pipe_wall / manual_wall,
                "hands_on_reduction": 1 - review / manual_hands,
            }
        )
    return results


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--csv", type=Path, default=HERE / "turnaround.csv")
    ap.add_argument("--db", type=Path, default=REPO / "results" / "scpipe.db")
    ap.add_argument("--out", type=Path, default=HERE / "turnaround_result.json")
    args = ap.parse_args()
    results = compute(args.csv, args.db)
    args.out.write_text(json.dumps(results, indent=2) + "\n")
    for r in results:
        print(
            f"{r['dataset_id']}: manual {r['manual_wall_clock_min']:.1f} min wall clock, "
            f"pipeline {r['pipeline_wall_clock_min']:.1f} min "
            f"({r['pipeline_runtime_min_from_db']:.1f} run + {r['pipeline_review_min']:.1f} review): "
            f"turnaround reduction {r['turnaround_reduction'] * 100:.1f}%; "
            f"hands-on reduction {r['hands_on_reduction'] * 100:.1f}%"
        )
    print(f"wrote {args.out}")


if __name__ == "__main__":
    main()
