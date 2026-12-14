# Container for the pipeline and the Streamlit app, built from the same pinned environment.yml
# as local use. See README / docs/DECISIONS.md D5.3 for the run commands.
FROM mambaorg/micromamba:2.10.0-ubuntu24.04

USER root
RUN mkdir -p /app && chown $MAMBA_USER:$MAMBA_USER /app
USER $MAMBA_USER
WORKDIR /app

# 1. Environment (its own layer, so code changes do not reinstall packages).
#    environment.yml ends with `pip install -e .`, which needs the package source.
COPY --chown=$MAMBA_USER:$MAMBA_USER environment.yml pyproject.toml ./
COPY --chown=$MAMBA_USER:$MAMBA_USER src ./src
RUN micromamba install -y -n base -f environment.yml && micromamba clean --all --yes

# 2. Code, configs and curated resources. Data and results are mounted at run time.
COPY --chown=$MAMBA_USER:$MAMBA_USER configs ./configs
COPY --chown=$MAMBA_USER:$MAMBA_USER resources ./resources
COPY --chown=$MAMBA_USER:$MAMBA_USER scripts ./scripts
COPY --chown=$MAMBA_USER:$MAMBA_USER app ./app
COPY --chown=$MAMBA_USER:$MAMBA_USER .streamlit ./.streamlit
COPY --chown=$MAMBA_USER:$MAMBA_USER data/manifest.yaml ./data/manifest.yaml

# CellTypist models are downloaded on first use into this folder (mount a volume to keep them).
# The folder is created here, owned by the app user, so a new named volume mounted on it gets the
# same owner (otherwise Docker creates it as root and the download fails).
ENV CELLTYPIST_FOLDER=/app/.celltypist \
    MPLBACKEND=Agg
RUN mkdir -p /app/.celltypist/data/models /app/results

EXPOSE 8501
# Default: the app. Override the command to run the pipeline (see D5.3).
CMD ["streamlit", "run", "app/app.py", "--server.address=0.0.0.0", "--server.port=8501"]
