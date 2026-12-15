# nf-mitoreport

Mitochondrial variant calling and MitoReports, built in Nextflow.

Takes Metamist cohorts, which can span several datasets, and for each aligned short-read sequencing group without a
MitoReport: realigns its chrM reads to chrM and shifted chrM, calls them with Mutect2, filters them (with a
contamination estimate from haplocheck and verifyBamID where one can be made), annotates them with VEP and builds an
interactive [MitoReport](https://github.com/bioinfomethods/mitoreport). It's a port of `cpg-flow-mito`, which follows
the Broad's `MitochondriaPipeline.wdl`, with the same images, command lines and filters.

Each SG's outputs go to its own dataset's buckets (`mito/<SG>.*`, or `exome/mito/<SG>.*`), and its report is
registered as a `mitoreport` analysis with the mito VCF and mito CRAM as secondary files. Once every SG of a dataset
has a mito VCF, the dataset gets a joint call (`mito_joint_vcf`) and, if the run registers, an index page linking the
reports (`dataset_report`), both named for the dataset's SG hash. An SG that fails is dropped, and its dataset's joint call
and index page are held back. The run records go to the analysis dataset (`--dataset`). It runs on Google Batch.

```bash
nextflow run main.nf \
    --dataset <analysis dataset> --accessLevel standard --sequencing_type genome --arGuid <guid> \
    --cohorts COH1,COH2

# recovery: relaunch with -resume and the same params. It carries on with the sample sheet it built, and runs only
# the tasks that failed or never ran, then the joint calls and index pages they held back
nextflow run main.nf -resume ...

# offline wiring check (outputs under results/<dataset>[-analysis|-web]/). In stub mode the sample sheet comes from
# the directory named by process.withName:BUILD_SAMPLESHEET.ext.stub_samplesheet, holding samplesheet.tsv and
# datasets.tsv. Every reference must be given as a local file: see test/test_nextflow_stub.py
nextflow run main.nf -profile test -stub -c sheet.config --dataset ds --sequencing_type genome --cohorts COH1 ...
```

To analyse an SG again, delete its per-SG files, its `mitoreport` analysis, and every joint call (file and analysis)
that includes it. There is no force option ([ADR 0001](docs/adr/0001-sg-hash-identity-and-reanalysis-by-deletion.md)).

## Before the first run

- The analysis types `mitoreport`, `mito_joint_vcf` and `dataset_report` must exist in Metamist.
- The `cpg_container` image (`images/nf-mitoreport:<version>-<n>`) must have been built: see [Image](#image).
- Results from `cpg-flow-mito` must be registered as `mitoreport` analyses (with `mito_vcf` and `mito_cram`), or
  their SGs are analysed again and fail the pre-flight check on their existing files.
  `bin/create_mitoreport_analyses.py` does this: run it with `--dry-run <json>` first, then without.

## To run from Analysis-Runner

Using a local params.json file to supply cohorts, containers, etc.:

```bash
analysis-runner seqera \
  --dataset DATASET \
  --access-level [test|standard|full] \
  --repository https://github.com/populationgenomics/nf-mitoreport \
  [--revision dev] \
  --params-file runtime_params.json
```

## Image

`cpg_container` runs the sample sheet, the MitoMap download and remap, haplocheck, the index page and registration.
It's built from this repository's [Dockerfile](Dockerfile): Python 3.13 (as `.python-version`) with the packages in
`uv.lock`, a JRE and haplocheckCLI's jar (pinned by commit and checksum), and `bin/` and `assets/`. The other tool
steps use CPG's tool images, as cpg-flow-mito does.

- A push to `main` builds `australia-southeast1-docker.pkg.dev/cpg-common/images/nf-mitoreport:<version>-<n>`, where
  `<version>` is the Dockerfile's `ENV VERSION` and `<n>` counts up from 1.
- A push to any other branch builds the same tag into `images-dev`, so a branch can be run for real with
  `--cpg_container australia-southeast1-docker.pkg.dev/cpg-common/images-dev/nf-mitoreport:<tag>`.
- CI builds the image on every PR and runs `test/check_image.sh` against it. To do the same locally:

```bash
docker build --platform linux/amd64 -t nf-mitoreport:check . && test/check_image.sh nf-mitoreport:check
```

## Development

```bash
uv sync
uv run pytest -rs        # stub-run tests need nextflow on PATH
uv run ruff check . && uv run ruff format --check .
nextflow lint main.nf modules subworkflows
```

Documentation:
- [docs/DESIGN.md](docs/DESIGN.md): design brief, flow, outputs, resources, status and open issues
- [GLOSSARY.md](GLOSSARY.md): domain terms
- [docs/adr/](docs/adr/): decisions

Versioning:

This repository adheres to [Semantic Versioning](https://semver.org/), and can be updated using
[uv](https://docs.astral.sh/uv/):

```shell
uv version --bump [patch|minor|major]
```

The version is also the Dockerfile's `ENV VERSION`, and the version in the default `cpg_container` tag in
`nextflow.config`. `test/test_versions.py` fails until all three match. A new version's first image is `<version>-1`.
