"""Command-line entry point: `python -m scpipe <command>`."""

from pathlib import Path
from typing import Annotated

import typer

from scpipe.config import load_config

ConfigOpt = Annotated[Path, typer.Option(exists=True, help="Path to a pipeline YAML config.")]
RunIdOpt = Annotated[str, typer.Option(help="Run ID to export.")]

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
def export_app_data(run_id: RunIdOpt) -> None:
    """Write a slim h5ad and database copy to app_data/. Implemented in Phase 6."""
    raise typer.Exit("export-app-data is not implemented yet (Phase 6)")


if __name__ == "__main__":
    app()
