# scRNA-seq pipeline and interactive explorer

Work in progress. Phase 0 (setup) is done. The full README, with results tables generated from the database, is written in Phase 6.

## Setup

```bash
mamba env create -f environment.yml
conda activate scpipe
python scripts/download_data.py
python -m scpipe validate --config configs/pbmc10k.yaml
```

See `CLAUDE.md` for the project plan and `docs/DECISIONS.md` for the reasoning behind each analysis choice.
