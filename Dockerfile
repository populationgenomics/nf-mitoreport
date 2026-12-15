# cpg_container: the Python environment for every task that isn't a tool image's (the sample sheet, the MitoMap
# download and remap, the index page and registration), and the pipeline's own scripts.
#
# The packages are installed from uv.lock, so the image runs the versions the tests ran. Nextflow stages bin/ and puts
# it first on PATH in each task, so the copy here only serves running the image by hand.
# the same Python as .python-version, which the tests run on (test/test_versions.py)
FROM python:3.13-slim-trixie

# the image tag's version, read by .github/workflows/get_version.py. Kept equal to pyproject.toml's version
ENV VERSION=0.1.0

LABEL \
  version="v${VERSION}" \
  description="nf-mitoreport: metamist, cpg-utils, jinja2 and the pipeline's scripts"

ARG DEBIAN_FRONTEND=noninteractive
ENV TZ=Australia/Sydney \
    PYTHONDONTWRITEBYTECODE=1 \
    UV_COMPILE_BYTECODE=1 \
    UV_LINK_MODE=copy \
    UV_PROJECT_ENVIRONMENT=/opt/venv \
    PATH=/nf-mitoreport/bin:/opt/venv/bin:${PATH}

# procps: Nextflow's task wrapper reads ps for its resource metrics
RUN apt-get update -y && \
    apt-get install -y --no-install-recommends \
        ca-certificates \
        procps && \
    rm -r /var/lib/apt/lists/* && \
    rm -r /var/cache/apt/*

WORKDIR /nf-mitoreport

# dependencies first, so a change to the scripts alone doesn't reinstall them. uv is only needed for this step
COPY pyproject.toml uv.lock ./
RUN --mount=from=ghcr.io/astral-sh/uv:0.13,source=/uv,target=/bin/uv \
    uv sync --locked --no-dev --no-install-project

COPY bin bin/
COPY assets assets/
