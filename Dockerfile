# syntax=docker/dockerfile:1
# cpg_container: the Python environment for every task that isn't a tool image's (the sample sheet, the MitoMap
# download and remap, haplocheck and its parse, the index page and registration), and the pipeline's own scripts.
#
# The packages are installed from uv.lock, so the image runs the versions the tests ran. Nextflow stages bin/ and puts
# it first on PATH in each task, so the copy here only serves running the image by hand.
# the same Python as .python-version, which the tests run on (test/test_versions.py)
FROM python:3.13-slim-trixie

# the image tag's version, read by .github/workflows/get_version.py. Kept equal to pyproject.toml's version
ENV VERSION=0.1.0

LABEL \
  version="v${VERSION}" \
  description="nf-mitoreport: metamist, cpg-utils, jinja2, haplocheckCLI and the pipeline's scripts"

ARG DEBIAN_FRONTEND=noninteractive
ENV TZ=Australia/Sydney \
    PYTHONDONTWRITEBYTECODE=1 \
    UV_COMPILE_BYTECODE=1 \
    UV_LINK_MODE=copy \
    UV_PROJECT_ENVIRONMENT=/opt/venv \
    PATH=/nf-mitoreport/bin:/opt/venv/bin:${PATH}

# procps: Nextflow's task wrapper reads ps for its resource metrics. The JRE runs haplocheckCLI
RUN apt-get update -y && \
    apt-get install -y --no-install-recommends \
        ca-certificates \
        default-jre-headless \
        procps && \
    rm -r /var/lib/apt/lists/* && \
    rm -r /var/cache/apt/*

# haplocheckCLI, as cpg-flow-mito's haplocheckcli image: the jar committed at this SHA, the repo's last commit (2020).
# It has no releases, so the jar is pinned by checksum too. Run as java -jar /haplocheckCLI.jar <dir of VCFs>
ARG HAPLOCHECK_SHA=64293b3481d52025a01a293f6cc891546c30660e
ADD --checksum=sha256:89705c3a16bd6c42073e8882337d3bb632a5f21ca5fa995bf05374388a33ea12 \
    https://raw.githubusercontent.com/leklab/haplocheckCLI/${HAPLOCHECK_SHA}/haplocheckCLI.jar /haplocheckCLI.jar

WORKDIR /nf-mitoreport

# dependencies first, so a change to the scripts alone doesn't reinstall them. uv is only needed for this step
COPY pyproject.toml uv.lock ./
RUN --mount=from=ghcr.io/astral-sh/uv:0.13,source=/uv,target=/bin/uv \
    uv sync --locked --no-dev --no-install-project

COPY bin bin/
COPY assets assets/
