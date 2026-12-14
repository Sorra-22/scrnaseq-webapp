"""Command-line entry point: `python -m scpipe <command>`."""

from pathlib import Path
from typing import Annotated

import typer

from scpipe.config import load_config

ConfigOpt = Annotated[Path, typer.Option(exists=True, help="Path to a pipeline YAML config.")]
RunIdOpt = Annotated[list[str], typer.Option(help="Run ID to export (repeat for several runs).")]

app = typer.Typer(help="scRNA-seq pipeline: QC, normalization, HVG, PCA, UMAP, clustering, annotation.")


@app.command()
def validate(config: ConfigOpt) -> None:
    """Validate a config file and print its hash."""
    cfg = load_config(config)
    typer.echo(f"OK  dataset={cfg.dataset.id}  config_hash={cfg.config_hash()[:8]}")


@app.command()
def run(config: ConfigOpt) -> None:
    """Run the pipeline. Phase 1 covers steps 1 to 8 (load through UMAP)."""
    from scpipe.pipeline import run_pipeline  # heavy imports only when running

    cfg = load_config(config)
    run_pipeline(cfg, config)


@app.command("export-app-data")
def export_app_data(
    run_id: RunIdOpt,
    db_path: Annotated[Path, typer.Option(help="Source results database.")] = Path("results/scpipe.db"),
    out_dir: Annotated[Path, typer.Option(help="Output folder for the deployed app.")] = Path("app_data"),
) -> None:
    """Write slim h5ad files and a database copy for the given runs to app_data/ (under 50 MB)."""
    from scpipe.export import export  # heavy imports only when exporting

    report = export(run_id, db_path, out_dir, Path.cwd())
    for r in report:
        extra = f"  {r['cells']:,} cells, {r['genes']:,} of {r['of_genes']:,} genes" if "cells" in r else ""
        typer.echo(f"{r['run_id']}: {r['mb']:.1f} MB{extra}")


if __name__ == "__main__":
    app()
