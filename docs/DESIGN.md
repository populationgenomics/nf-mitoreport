# nf-mitoreport: design brief

This pipeline calls variants in the mitochondrial genome of each sequencing group in a set of Metamist cohorts, and
builds an interactive MitoReport for each one. It then merges each dataset's mito VCFs into a joint call, and writes
an index page linking to that dataset's reports. It's a Nextflow (≥ 26.04, strict syntax) pipeline that runs on
Google Batch, and it can be tested offline with stub runs.

It ports `cpg-flow-mito`, a Hail Batch / cpg-flow workflow that itself reimplements the Broad's
`MitochondriaPipeline.wdl`. The port is faithful: it uses the same tool versions, images (bar haplocheck's), command
lines, regions and filters, and changes behaviour only where this document says so. Everything around the analysis
follows the conventions of `nf-align` and `nf-combine`.

Terms are defined in [GLOSSARY.md](../GLOSSARY.md). Decisions are recorded in [adr/](adr/), most importantly
[ADR 0001](adr/0001-sg-hash-identity-and-reanalysis-by-deletion.md), which covers how per-dataset outputs are
identified and how an SG is reanalysed.

## Changes from cpg-flow-mito

| cpg-flow-mito                                                                            | nf-mitoreport                                                                                           |
|------------------------------------------------------------------------------------------|---------------------------------------------------------------------------------------------------------|
| `web` analysis with `meta.stage = MitoReport`                                            | `mitoreport` analysis, with `mito_vcf` and `mito_cram` as secondary files                               |
| separate `mito-cram` analysis                                                            | none: the mito CRAM is a secondary file of the `mitoreport` analysis                                    |
| VEP-annotated per-SG VCF kept at `mito/<sg>.mito.vep.vcf.gz`                             | intermediate only, not kept                                                                             |
| joint call `vcf` analysis at `mito/<hash>/GenerateMitoJointCall/merged_mito.vcf.bgz`     | `mito_joint_vcf` analysis at `mito/joint_call/<sg_hash>.vcf.bgz`, with `sg_hash` in meta                |
| VEP-annotated joint call (`AnnotateMitoJointCall`)                                       | dropped                                                                                                 |
| index page rebuilt every run, at a fixed path, from every report in the dataset          | written once per SG hash, linking only to that hash's SGs; a `dataset_report` analysis                  |
| `skip_contamination`, a manual run-wide switch                                           | per-SG automatic fallback, recorded in the analysis meta                                                |
| verifyBamID read from `qc/verify_bamid/<sg>.verify-bamid.selfSM`                         | taken from the `cram_qc` analysis matching the CRAM, when there is one                                  |
| one failure stops the whole run                                                          | the failed SG is dropped, and its dataset's joint call and index page are held back                     |
| `force_stages`                                                                           | no force: an SG is redone by deleting its outputs (ADR 0001)                                            |
| reference FASTA from config                                                              | the CRAM analysis's `meta.ref_fasta`, falling back to the DRAGEN-masked FASTA                           |
| haplocheck in the `haplocheckcli` image                                                  | the same jar, in this repo's `cpg_container` image (Settled during implementation)                      |

## Scope of a run

A run processes the SGs of one or more cohorts for one sequencing type. Its cohorts can contain SGs from several
datasets. Each SG's outputs go to its own dataset's buckets and are registered in its own dataset's Metamist project.
The run's own records go to the analysis dataset. The service account needs read and write access to the main,
analysis and web buckets of every dataset involved.

| param                 | meaning                                                                                                                                                         |
|-----------------------|-----------------------------------------------------------------------------------------------------------------------------------------------------------------|
| `dataset`             | the analysis dataset: the run's records go to its bucket                                                                                                        |
| `cohorts`             | the cohorts whose SGs are processed. Mandatory, and the only input: there is no `sgids` or `samplesheet` input                                                  |
| `sequencing_type`     | `genome` or `exome`                                                                                                                                             |
| `accessLevel`         | `full` / `standard` (equivalent), or `test`. Selects `<dataset>` or `<dataset>-test` in Metamist, and the `-main` or `-test` buckets                             |
| `arGuid`              | analysis-runner GUID, used in resource labels, the run-records directory and every registered analysis. Mandatory                                               |
| `register`            | default `true`. If `false`, outputs are written but not registered, and no index pages are made (§6)                                                            |
| `register_wait_minutes` | default 30. How long registration waits for `publishDir` to finish copying a file before it fails (§7)                                                        |
| `output_root`         | tests only: replaces every bucket root                                                                                                                          |
| `mitomap_annotations` | optional. A MitoMap annotations file to use as is, bypassing this month's download and remap. It is assumed to be remapped already                              |
| `mitomap_cache_root`  | where monthly MitoMap snapshots are kept. Defaults to `gs://cpg-common-main/mitoreport_ref`                                                                     |
| `mitomap_server`      | the MitoMap host to download from. Defaults to `https://fr.mitomap.org`                                                                                         |
| `aligned_ref_fasta`   | the reference for CRAMs whose analysis has no `meta.ref_fasta`. Defaults to the DRAGEN-masked FASTA, `gs://cpg-common-main/references/hg38/v0/dragen_reference/Homo_sapiens_assembly38_masked.fasta` |
| `web_url_root`        | the URL that a dataset's web bucket is served at, used for the links on index pages. `https://main-web.populationgenomics.org.au`, or `test-web` for test runs   |
| `vaf_filter_threshold`, `f_score_beta`, `max_alt_allele_count` | the filters, as in cpg-flow-mito (0.01, 1.0, 4)                                                                        |
| `mito_*` references   | the chrM and shifted-chrM FASTAs and dicts, shift-back chain, control region intervals, blacklist, chrM GFF3 and VEP 110 cache, as in cpg-flow-mito             |
| `microprotein_parents`| map from MitoMap microprotein to its parent gene(s), as in cpg-flow-mito                                                                                        |
| `*_container`         | one per tool image, as in cpg-flow-mito's `mito_images` (bar haplocheck's), plus `cpg_container`, built from this repo's Dockerfile (metamist, cpg_utils, jinja2, requests, haplocheckCLI and `bin/`) |

## Flow

```
--cohorts ─ BUILD_SAMPLESHEET ─▶ samplesheet.tsv (one row per SG) + datasets.tsv (one row per dataset)
                                         │
                                         ▼
                                     PREFLIGHT ─ any per-SG output exists ─▶ fail
                                         │
               ┌─────────────────────────┴───────────────────────────┐
               ▼ rows to analyse                                     ▼ done rows
   MitoMap annotations (cached monthly)                              │
               │                                                     │
   REALIGN ─▶ GENOTYPE ─▶ VEP ─▶ MITOREPORT ─▶ REGISTER_MITOREPORT   │
                  │                                     │            │
                  ▼ mito VCF                            ▼ report     ▼ mito VCF, report path
                  └──────────────┬──────────────────────┴────────────┘
                                 ▼ grouped by dataset, once every SG behind its SG hash has arrived
             ┌───────────────────┴────────────────────┐
             ▼ unless registered                       ▼ unless registered, and only if the run registers
     JOINT_CALL ─▶ REGISTER_JOINT_CALL         INDEX_PAGE ─▶ REGISTER_INDEX_PAGE
```

### 1. Sample sheet (`BUILD_SAMPLESHEET`, `bin/build_samplesheet.py`)

- One GraphQL query covering the cohorts and their SGs. For each SG it fetches the sample's project and participant,
  and the SG's active `cram`, `cram_qc` and `mitoreport` analyses. The same query fetches every involved project's
  active `mito_joint_vcf` and `dataset_report` analyses.
- Cohorts that are missing, inactive or empty fail the run. An SG in several cohorts is kept once. SGs of another
  sequencing type are skipped with a warning. An SG whose project's `-test` suffix doesn't match `accessLevel` fails
  the run. Errors are collected and reported together.
- **Done:** an SG with an active, completed `mitoreport` analysis. Its row records the report path and the
  `mito_vcf` secondary file, and the VCF's existence is checked. If it's missing, the run fails: a result is redone
  by deleting both its files and its analysis, so a half-deleted one is a mistake to fix by hand.
- **To analyse:** an SG with no `mitoreport` but an active, completed `cram` analysis. The highest analysis ID
  wins. Its row records:
  - the CRAM;
  - its reference, from `meta.ref_fasta`, or `aligned_ref_fasta` if that's missing;
  - the `verifybamid` secondary file of the `cram_qc` analysis whose `outputs.path` is the CRAM, or nothing if
    there's no such analysis.
- **Skipped:** an SG with neither, because it isn't aligned yet. It is logged with a warning, and is in neither the
  sheet nor its dataset's SG hash.
- Every row records its SG's dataset (its project without `-test`) and participant external ID, which the index
  page shows.
- **SG hash**, one per dataset, over the dataset's done and to-analyse SGs. It's nf-combine's formula: the first 38
  hex characters of the SHA-256 of the sorted SG IDs, joined, followed by `_<count>`.
- `datasets.tsv` has one row per dataset, with its SG hash and two flags: whether an active `mito_joint_vcf` with
  that `sg_hash` exists, and whether an active `dataset_report` with `type = mitoreport` and that `sg_hash` exists.
  If a joint call or index page file exists at its hash path but has no analysis, the run fails, and the error asks
  for the file to be registered or deleted by hand.
- Existence checks use `cpg_utils`' directory-cached `exists`, as nf-combine does.

Sample sheet columns: `sg_id, dataset, participant, kind (analyse|done), cram, cram_ref, verifybamid, mitoreport,
mito_vcf`.

### 2. Pre-flight (`PREFLIGHT`, `exec:`)

Files are never overwritten: CPG's bucket permissions don't allow it, and `publishDir` with `overwrite: false`
skips an existing target silently. So, as in nf-align:

- **Run records:** the run fails if `<analysis dataset bucket>/mito_samplesheets/<arGuid>/samplesheet.tsv` already
  exists (skipped on `-resume`).
- **Per-SG outputs:** every file a `kind = analyse` row would publish is checked, one directory listing per
  destination. The MitoReport is published as a whole directory, which `publishDir` skips if anything is already in
  it, so the check looks for the `mitoreport-<sg>` directory itself, not its `index.html`: a partly published report
  clashes too. If any exist, the run fails and lists them all. The step is a native process, so it is cached on
  `-resume` and writes a `preflight.passed` marker.
- **Per-dataset outputs** are covered by the sample sheet's checks: an existing, registered one is done, and an
  existing, unregistered one fails the run.

### 3. MitoMap annotations

These are needed only if some row is to be analysed. A run with nothing to analyse skips this step.

- If `mitomap_annotations` is set, that file is used.
- Otherwise the snapshot is `<mitomap_cache_root>/<YYYY-MM>/`, with the month taken in Australia/Brisbane time:
  - If `mito_map_annotations.remapped.json` exists, it is used.
  - If not, the raw `mito_map_annotations.json` is used if present, and downloaded from `mitomap_server` if not.
    The microprotein remap is then run on it: `to-vcf`, then `bcftools csq` (`-C 2`, `--local-csq`), then
    `apply`, as in cpg-flow-mito.
- **No fallback:** if the download fails, the run fails. Older snapshots are never used without being asked for,
  because a quiet fallback could go unnoticed for months. Use `mitomap_annotations` to choose a snapshot on purpose.

### 4. Per-SG analysis

This is the same as cpg-flow-mito's `RealignMito`, `GenotypeMito` and `MitoReport`:

1. **Realign:**
   - `gatk PrintReads -L chrM` from the CRAM, reading only the chrM region of the CRAM over a mount, with the row's
     reference;
   - bwa against chrM and against shifted chrM, each followed by Picard MarkDuplicates;
   - `CollectWgsMetrics` (mean and median coverage) and coverage at every base, with the two coverage tracks merged.
2. **Genotype:**
   - Mutect2 on `chrM:576-16024` (non-shifted) and `chrM:8025-9144` (shifted);
   - liftover and combine, then merge the stats;
   - filter round 1: blacklist, max alt alleles, AF 0.
3. **Contamination:** split multiallelics, keeping PASS sites, then haplocheck, then parse.
   - The estimate is the higher of haplocheck's and verifyBamID's FREEMIX, or haplocheck's alone when the row has no
     `verifybamid`.
   - **Fallback:** if haplocheck can't make an estimate (round 1 left no PASS calls for it to work from), it isn't
     run, and the SG is filtered without one. A haplocheck failure when there are PASS calls is a failure like any
     other, and drops the SG (§8).
   - Which source was used is recorded as `contamination` in the analysis meta: `haplocheck+verifybamid`,
     `haplocheck` or `none`.
4. **Genotype, continued:**
   - filter round 2: the VAF threshold and the contamination estimate;
   - split multiallelics, which gives the **mito VCF**.
5. **VEP 110** on the mito VCF (`--everything --mane_select --allele_number --minimal`, offline cache from the mount).
   The output is an intermediate only.
6. **MitoReport:**
   - `mitoreport.jar mito-report`, with the MitoMap annotations, the bundled gnomAD chrM sites and the control BAMs;
   - the `vafRange` default edited to `[.1,1]`;
   - the whole report directory published to the web bucket.

### 5. Outputs

These follow cpg-flow-mito's layout, so old and new results sit side by side. `<t>` is `exome/` for exomes and empty
for genomes.

| file                                        | where                                                                |
|---------------------------------------------|----------------------------------------------------------------------|
| mito CRAM (+ `.crai`)                       | `gs://cpg-<ds>-main/<t>mito/<sg>.mito.cram`                          |
| shifted mito CRAM (+ `.crai`)               | `gs://cpg-<ds>-main/<t>mito/<sg>.shifted_mito.cram`                  |
| base-level coverage                         | `gs://cpg-<ds>-main/<t>mito/<sg>.base_level_coverage.tsv`            |
| mito VCF (+ `.tbi`)                         | `gs://cpg-<ds>-main/<t>mito/<sg>.mito.vcf.bgz`                       |
| coverage and sensitivity metrics, haplocheck | `gs://cpg-<ds>-main-analysis/<t>mito/<sg>.*`                        |
| MitoReport                                  | `gs://cpg-<ds>-main-web/<t>mito/mitoreport-<sg>/index.html` (+ assets) |
| joint call (+ `.tbi`)                       | `gs://cpg-<ds>-main/<t>mito/joint_call/<sg_hash>.vcf.bgz`            |
| index page                                  | `gs://cpg-<ds>-main-web/mitoreport/<sg_hash>/<sequencing_type>_index.html` |
| run records                                 | `gs://cpg-<analysis dataset>-main/mito_samplesheets/<arGuid>/`       |

`-main` becomes `-test` at the test access level. `publishDir` is set in `conf/base.config`, with `mode: 'copy',
overwrite: false`. As in nf-align, there is no `output {}` block, because workflow outputs can only publish to one
bucket.

### 6. Per-dataset outputs

Each dataset's done and newly analysed SGs are gathered with `groupKey(dataset, n)` and `groupTuple()`, where `n` is
the dataset's SG count from the sheet. A dataset that lost an SG never completes its group, and `groupTuple` discards
an incomplete group when its input ends, so the dataset gets **no joint call and no index page** from this run. Writing either one without that SG would take its SG hash's path, and the complete version
could then never be written there.

- **Joint call** (if `datasets.tsv` says none is registered):
  - each mito VCF is stripped of genotypes with more than two alleles (cpg-flow-mito's awk pre-filter);
  - then `bcftools merge -0 -W=tbi`, with `--force-single` for a one-SG dataset.
- **Index page** (if none is registered, and only if the run registers): `bin/build_index.py` renders cpg-flow-mito's Jinja template with each SG's
  participant and report URL. The URL is the report's web-bucket path, with `gs://cpg-<ds>-main-web` replaced by
  `<web_url_root>/<ds>`. Done SGs' report paths come from the sheet. New SGs' report paths come from the run.
  There's no Metamist query. A run with `register = false` makes no index page: the page would link reports that
  aren't registered, which the next run analyses again, and it would be an unregistered file at its SG hash's path,
  which fails the next run's sample sheet. In a registering run, a new SG reaches the page only after
  `REGISTER_MITOREPORT`, which has waited for its report to be published, so the page can read each report's date.

### 7. Registration (`REGISTER_*`)

Registration happens in a process that calls `python3 -m cpg_utils.metamist_registration`. That process first polls
until the published file exists, because `publishDir` copies asynchronously. Every analysis is registered in the
dataset's own Metamist project (`<ds>` or `<ds>-test`).

| type             | output            | secondary files          | linked to               | meta                                                                     |
|------------------|-------------------|--------------------------|-------------------------|--------------------------------------------------------------------------|
| `mitoreport`     | report `index.html` | `mito_vcf`, `mito_cram` | the SG                  | `sequencing_type`, `ar-guid`, `contamination`                            |
| `mito_joint_vcf` | joint call        | `index`                  | every SG behind the hash | `sg_hash`, `sequencing_type`, `ar-guid`                                 |
| `dataset_report` | index page        | none                     | every SG behind the hash | `type = mitoreport`, `sg_hash`, `sequencing_type`, `ar-guid`            |

The three types have to exist in Metamist before a run that registers.

### 8. Failures

- **Per-SG and per-dataset tasks:** OOM (137, 140) and Google Batch VM faults (50001–50004, 50006) are retried
  twice, each time on the next machine size. Any other failure is **ignored**: the SG is dropped, and so are its
  dataset's joint call and index page. The rest of the run carries on, and it still exits 0.
- **Registration** is retried once and then ignored.
- **`BUILD_SAMPLESHEET`, `PREFLIGHT`, the run-records check and the MitoMap step** fail the whole run.
- **Recovery** is `-resume`, or a new run once the cause is fixed. A dropped SG has no `mitoreport`, so a new run
  analyses it again, after its partial files (if any) are deleted so that the pre-flight check passes. Its dataset's
  joint call and index page are then made by that run.
- **Reanalysis** (ADR 0001): delete the SG's per-SG files, its `mitoreport` analysis, and every joint call (file and
  analysis) that includes it. Index pages link by path, so they stay correct once the report is remade, and need not
  be deleted.

## Resources (`conf/base.config`)

The resources are carried over from cpg-flow-mito's job definitions and expressed as an exact `machineType` for each
attempt, as nf-align does, with spot VMs (`maxSpotAttempts = 3`). `withName:` selectors are used rather than labels.
Containers are set by closures over params.

## Testing

As in the sibling repos:

- `test/test_build_samplesheet.py` validates the query against the metamist client's bundled schema. It runs rows,
  hashes and errors against Metamist-shaped dicts from `conftest.py`, with `query` and `exists` monkeypatched.
- `test/test_nextflow_stub.py` runs `nextflow run main.nf -stub -profile test`. The sheet `BUILD_SAMPLESHEET`'s stub
  hands over (`ext.stub_samplesheet`) is built by `build_sheet` from `conftest.cohort_sgs`, and a test may edit it
  first. Placeholder files stand in for the references and data. The tests assert on the published layout, the
  registration commands (rendered with `--dry`), what the joint call and index page stubs were given, and which
  tasks ran. Failures are injected with `beforeScript`, and the contamination fallback with `ext.stub_no_estimate`.
  The tests are skipped when `nextflow` isn't on PATH.
- `build_index.py`, `parse_contamination.py` and `reannotate_microproteins.py` have unit tests, the last ported from
  cpg-flow-mito.
- `test/test_versions.py` checks that `pyproject.toml`, the Dockerfile's `ENV VERSION` and the default
  `cpg_container` tag carry the same version, that the image's Python is `.python-version`'s, and how
  `get_version.py` picks the next tag.
- `test/test_create_mitoreport_analyses.py` validates its query against the bundled schema, and runs registration
  against Metamist-shaped dicts, with `query`, `exists` and `create_new` monkeypatched.
- `test/check_image.sh <image>` checks a built `cpg_container`: each of its scripts' `--help` (which imports all the
  script needs), the `cpg_utils` modules registration uses, and `ps`. It also runs haplocheck as `HAPLOCHECK` does,
  on a small VCF mixing haplogroups H and U5, and checks that `parse_contamination.py` reads a 0.1 estimate from it.
- CI runs ruff, pytest (with Nextflow installed, so the stub tests run) and `nextflow lint`, and builds the image
  and runs `test/check_image.sh` against it.

## Accepted gaps

- **Reanalysis is manual,** and if a deleted MitoReport's joint call is forgotten, the stale joint call is reused
  (ADR 0001).
- **Concurrent runs** for the same SG can both pass the pre-flight check. The second run's publish is skipped
  silently, and it registers the first run's files.
- **Two runs in the first days of a month** can both try to download and remap the month's MitoMap snapshot. The
  second can't overwrite, so it fails at that step.
- **cpg-flow-mito's joint calls** (type `vcf`) are ignored, so every dataset's first nf-mitoreport run rebuilds one.
- **Existing results** have to be registered as `mitoreport` analyses (with `mito_vcf` and `mito_cram`) before the
  first run, or their SGs are analysed again and fail the pre-flight check on their existing files.

## Open questions

These were not settled in design. The current plan for each:

- **Unregistered per-SG files.** The shifted mito CRAM, the base-level coverage and the metrics stay in the layout,
  but no analysis tracks them. The plan is to keep them as cpg-flow-mito did, and have the pre-flight check cover
  them.
- **Haplocheck fails, verifyBamID is available.** The fallback could use verifyBamID's FREEMIX alone rather than no
  estimate. The plan is no estimate (`none`), matching the old `skip_contamination` behaviour.
- **Index page title and template:** carried over unchanged.

## Implementation status (2026-12-15)

### Done

- **Python** (`bin/`): `build_samplesheet.py`, `build_index.py`, `parse_contamination.py`, and
  `generate_annotation_data.py` and `reannotate_microproteins.py` ported from cpg-flow-mito, plus the one-off
  `create_mitoreport_analyses.py`, which is written and unit-tested but hasn't been run against Metamist (Not done
  yet, step 3). Unit tests in `test/` (50 passing, including
  `test_versions.py`), with the reannotation tests ported. `ruff check` and `ruff format` are
  clean. `pyproject.toml` and `uv.lock` are in place. Python is 3.13 everywhere: `.python-version` (local runs and
  CI), the image, and the `requires-python` floor.
- **Nextflow:** `main.nf`, `nextflow.config`, `conf/base.config`, the `MITOMAP` and `MITO` subworkflows, and a module
  with a stub for every process. `nextflow lint` is clean.
- **Stub tests** (`test/test_nextflow_stub.py`, 38 passing in about 5 to 8 minutes; 88 tests in all): two datasets with
  done, to-analyse and skipped SGs. They cover the published layout (§5), the registration commands (§7), joint calls
  and index pages over done and new SGs, the contamination fallback (via `ext.stub_no_estimate`), per-CRAM references
  and verifyBamID, held-back per-dataset outputs (a failed step, a failed registration, a failed joint call), `-resume`
  finishing a failed SG and then its dataset, registered per-dataset outputs not being remade, a run with nothing to
  analyse, every MitoMap source (and a failed download), the pre-flight check (including a partly published report)
  and the run-records check, no index page without registration, exomes, the test access level, `web_url_root`,
  resource labels, params from config files, invalid params and bad sample sheets.
- **CI** (`.github/workflows`): ruff, pytest with Nextflow 26.10.3, `nextflow lint`, and an image build with
  `test/check_image.sh`. `README.md` is in place.
- **Image** (`Dockerfile`, `.dockerignore`): `cpg_container`, pushed to `images` on merge to `main` and to
  `images-dev` from other branches (`build_deploy_main.yaml`, `dev_auto_build.yaml`, `get_version.py`, adapted from
  cpg-flow-mito's). Both run `test/check_image.sh` before pushing. The default `cpg_container` is
  `images/nf-mitoreport:0.1.0-1`, which exists once the first merge to `main` has built it. It holds the Python
  environment, `bin/`, `assets/` and haplocheckCLI. Built and checked locally for linux/amd64, including a haplocheck
  run whose report `parse_contamination.py` reads.

### Not done yet

Nothing has run against real data yet. Of the containers, only `cpg_container` (which includes haplocheck) has been
built and run, locally; the tool images haven't been run. Before the first real run:

1. Merge to `main`, so that the `nf-mitoreport:0.1.0-1` image is built. The repo needs the `production` and
   `development` GitHub environments with the image deployer secrets (`PROD_IMG_DEPLOYER_POOL`/`_SA`,
   `DEV_IMG_DEPLOYER_POOL`/`_SA`), as cpg-flow-mito has.
2. Create the `mitoreport`, `mito_joint_vcf` and `dataset_report` analysis types in Metamist.
3. Register cpg-flow-mito's existing results as `mitoreport` analyses, with `mito_vcf` and `mito_cram` (Accepted
   gaps), with `bin/create_mitoreport_analyses.py` (modelled on cpg-flow-align-genotype's
   `create_cram_qc_analyses.py`). It registers an SG only if all three files exist at this pipeline's paths, and
   reports any SG with only some of them. Its analyses' meta has `contamination = unknown`, as cpg-flow-mito didn't
   record it. It's in the `cpg_container` image (`check_image.sh` runs its `--help`), so it can be run from
   analysis-runner with that image: first with `--dry-run <json>`, to review, then without. Unit tests are in
   `test/test_create_mitoreport_analyses.py`; it hasn't been run against Metamist yet.
4. Run at the test access level on a small cohort, and check:
   - that Google Batch reads the CRAM and the VEP cache over gcsfuse, how fast, and that `SUBSET_CHRM` fetches only
     the chrM slice (see "Over a mount" below);
   - each tool's command line in its real image, which the stubs don't run (haplocheck's has run, in `check_image.sh`);
   - that each tool image has `ps` (procps), which Nextflow's task wrapper uses for its resource metrics. The
     `haplocheckcli` image didn't, which is one reason haplocheck moved into `cpg_container`. The rest are unchecked;
   - the MitoMap download and remap, and that a second run in the same month reuses the snapshot;
   - the published layout, the registered analyses, and that the index page's links resolve.
5. Compare one SG's mito VCF and report against cpg-flow-mito's for the same CRAM.

### Decisions made during implementation

- **Steps that share an image share a task.** This means fewer VMs. Command lines are unchanged. The per-SG tasks
  are: `SUBSET_CHRM`, `REALIGN` (both references), `MARK_DUPLICATES` (both), `COLLECT_COVERAGE` (WgsMetrics and both
  HsMetrics), `MERGE_COVERAGE` (R), `MUTECT2` (both regions and MergeMutectStats), `LIFTOVER_AND_COMBINE`,
  `FILTER_INITIAL` (round 1, split, PASS only), `HAPLOCHECK` (with the parse), `FILTER_FINAL` (round 2 and split),
  `VEP` and `MITOREPORT`.
- **Contamination fallback trigger:** the fallback applies when round 1 leaves no PASS calls. In that case haplocheck
  isn't run and no `haplocheck.txt` is published. A haplocheck failure with PASS calls still drops the SG.
  `parse_contamination.py` runs beside haplocheck, in `cpg_container`.
- **Over a mount:** the CRAM and the VEP cache are ordinary `path` inputs. On Google Batch they are read through the
  executor's gcsfuse mounts. The mechanism was checked against Nextflow 26.10.3's Google plugin (nf-google 1.29.1),
  and the VEP reference's layout against the bucket. How it performs is checked only by a real run (Not done yet).
  - gcsfuse runs on the VM, not in the container. Nextflow asks Batch to mount each bucket that a task's inputs or
    work dir use as a GCS volume under `/mnt/disks/<bucket>`, then bind-mounts it into the container. No image needs
    gcsfuse or a FUSE library, and the VEP step runs in `vep_container` anyway.
  - The default mount options are `-o rw -implicit-dirs` (`google.batch.gcsfuseOptions`). `-implicit-dirs` lets a
    GCS "directory" such as the VEP cache appear without placeholder objects. The mount is read-write, where
    cpg-flow-mito's cloudfuse mount was read-only, so nothing stops a tool writing to it. VEP `--offline` with its
    indexes present shouldn't write.
  - The VEP reference is as VEP expects. Under `gs://cpg-common-main/references/vep/110/mount/vep/homo_sapiens/`, the
    cache is in `110_GRCh38/` (with `MT/`), and the FASTA is in `110/` with its `.fai` and `.gzi`. Without them, VEP
    would try to build the indexes beside the FASTA, which would mean writing into the mount. The paths are
    cpg-flow-mito's.
  - Caching doesn't walk the cache. Nextflow's standard cache mode hashes a directory input by its own path, size and
    timestamp; only the `sha256` mode walks the tree.
- **Per-dataset paths** are worked out once, in `main.nf`. The sample sheet builder gets them as templates with
  `{dataset}` and `{sg_hash}` placeholders.
- **`output_root` layout:** `<root>/<ds>`, `<root>/<ds>-analysis` and `<root>/<ds>-web`.
- **SGs that aren't short-read** are skipped with a warning, as nf-align does.
- **cpg-flow-mito's inline R** has moved to `bin/merge_coverage.R`, because a heredoc can't survive the indentation
  of Nextflow scripts. `reannotate_microproteins.py` takes the `microprotein_parents` mapping as `--mapping` JSON
  instead of reading cpg config.
- **SG grouping** (§6): a new SG arrives after `REGISTER_MITOREPORT`, or after `MITOREPORT` if the run doesn't
  register (when only the joint call is made).
- **The `INDEX_PAGE` stub** writes the `build_index.py` command it would run into the page, so the stub tests can
  check the web URL and prefix.

### Settled during implementation

- **Undefined-parameter warnings.** At session start, `.nextflow.log` (not the console) warns about access to
  undefined parameters for each `*_container` param. nf-align logs the same warnings for its containers, from the
  same closures over params in `conf/base.config`. They're harmless: the stub tests check that a container set in a
  config file reaches its task.
- **A pipeline image for `cpg_container`.** `nf_base` has no jinja2, which the index page needs, so the repo builds
  its own image (`Dockerfile`), as cpg-flow-mito does, rather than adding jinja2 to `nf_base`. It installs from
  `uv.lock` on the same Python as the tests (`.python-version`, 3.13), so the image runs the versions the tests
  ran: the lock resolves some packages differently by Python version. It's `python:3.13-slim-trixie` with procps
  (for Nextflow's task metrics), not `nf_base`, which would add build tools and unlocked copies of metamist and
  cpg-utils. Its version is the project's, checked by `test/test_versions.py`. The build was checked locally
  (linux/amd64): every script's `--help` runs, and `build_index.py` renders a page with the right link.
- **haplocheck is in `cpg_container`.** The `haplocheckcli` image lacks procps, so it would need rebuilding anyway,
  and with haplocheck here `parse_contamination.py` runs on the same Python as everything else, which let the Python
  floor rise to 3.13. It's the same tool: leklab's haplocheckCLI jar at the commit cpg-flow-mito's image pins
  (`64293b34`, the repo's last commit, from 2020), fetched by URL and checked against its SHA-256. The command line
  is unchanged. The jar is Java 8 bytecode, and runs on trixie's default JRE (OpenJDK 21): `check_image.sh` runs it.
  The JRE takes the image from about 590 MB to about 870 MB. The `haplocheck_container` param is gone.
- **`--force-single`** is supported by bcftools 1.23, so also by 1.24. The joint call script was run with bcftools
  1.23 on one VCF and on two: `-W=tbi` writes the `.tbi`, and the genotype with three alleles is stripped.

### Open issues

None known.
