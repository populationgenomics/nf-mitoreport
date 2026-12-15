#!/usr/bin/env python3

"""
Build the MitoReport sample sheet for one sequencing type from a list of Metamist cohorts, and one row per dataset
saying which of its per-dataset outputs are already registered.

Run by the BUILD_SAMPLESHEET process at the start of main.nf (see docs/DESIGN.md, "Sample sheet"):
- one query covers the cohorts, their SGs (with each one's cram, cram_qc and mitoreport analyses) and every involved
  project's mito_joint_vcf and dataset_report analyses
- missing (or not visible to this run), inactive and empty cohorts fail the run. An SG in several cohorts is kept
  once. SGs of another sequencing type, or that aren't short-read, are skipped with a warning. An SG whose project's
  -test suffix doesn't match the access level fails the run
- done: an SG with a mitoreport analysis. Its row carries the report and its mito_vcf secondary file, which must
  exist: a result is redone by deleting its files and its analysis together, so a half-deleted one is an error
- analyse: an SG without a mitoreport, but with a cram analysis (the highest ID wins). Its row carries the CRAM, the
  reference it was written against (meta.ref_fasta, or --aligned-ref-fasta), and the verifybamid secondary file of
  the cram_qc analysis of that same CRAM, if there is one
- skipped: an SG with neither isn't aligned yet. It's logged, and left out of the sheet and its dataset's SG hash
- each dataset's SG hash covers its done and to-analyse SGs. datasets.tsv says whether a mito_joint_vcf, and a
  dataset_report of type mitoreport, carrying that sg_hash are registered. A file at either's path without an analysis
  fails the run: a person must register or delete it
- every error is collected and reported at once

The per-dataset output paths come from main.nf as templates, with {dataset} and {sg_hash} placeholders, so they're
worked out in one place.

    build_samplesheet.py --access-level standard --sequencing-type genome --cohorts COH1 COH2 \\
        --aligned-ref-fasta gs://.../masked.fasta \\
        --joint-call-path 'gs://cpg-{dataset}-main/mito/joint_call/{sg_hash}.vcf.bgz' \\
        --index-page-path 'gs://cpg-{dataset}-main-web/mitoreport/{sg_hash}/genome_index.html'
"""

import csv
import hashlib
import logging
from argparse import ArgumentParser, Namespace
from dataclasses import dataclass, field
from pathlib import Path

from cpg_utils.existence_checks import exists as cached_exists
from metamist.graphql import gql, query

logger = logging.getLogger(__name__)

COLUMNS = ['sg_id', 'dataset', 'participant', 'kind', 'cram', 'cram_ref', 'verifybamid', 'mitoreport', 'mito_vcf']
DATASET_COLUMNS = ['dataset', 'sg_hash', 'joint_call_registered', 'index_page_registered']
SEQUENCING_TYPES = {'genome', 'exome'}
ACCESS_LEVELS = {'full', 'standard', 'test'}

# one round trip. The project analyses come through each SG's sample, as the involved projects aren't known up front
COHORTS_QUERY = """
query BuildMitoSamplesheet($cohorts: [String!]!) {
    cohorts(id: {in_: $cohorts}) {
        id
        status
        sequencingGroups {
            id
            type
            technology
            sample {
                participant {
                    externalId
                }
                project {
                    name
                    analyses(
                        type: {in_: ["mito_joint_vcf", "dataset_report"]}, status: {eq: COMPLETED}, active: {eq: true}
                    ) {
                        id
                        type
                        outputs
                        meta
                    }
                }
            }
            analyses(type: {in_: ["cram", "cram_qc", "mitoreport"]}, status: {eq: COMPLETED}, active: {eq: true}) {
                id
                type
                outputs
                meta
            }
        }
    }
}
"""


def exists(path: str) -> bool:
    """
    cpg_utils' directory-cached check, as nf-combine uses. A folder that doesn't exist holds nothing: in GCS it lists
    as empty, and locally it raises, which cpg_utils would log as an error.
    """
    try:
        return cached_exists(path, verbose=False)
    except FileNotFoundError:
        return False


class SamplesheetError(Exception):
    """Invalid cohorts, or SGs and per-dataset outputs in a state the run can't carry on from."""


@dataclass
class Sheet:
    """The sample sheet rows, and the per-dataset rows."""

    rows: list[dict] = field(default_factory=list)
    datasets: list[dict] = field(default_factory=list)


def fetch_cohort_sgs(cohort_ids: list[str]) -> list[dict]:
    """
    The SGs of these cohorts, in cohort order and possibly repeated. Fails on any cohort that is missing (or not
    visible to this run's credentials), inactive, or empty.
    """
    cohorts = query(gql(COHORTS_QUERY), variables={'cohorts': cohort_ids})['cohorts']

    missing = sorted(set(cohort_ids) - {cohort['id'] for cohort in cohorts})
    inactive = sorted(cohort['id'] for cohort in cohorts if cohort['status'] != 'active')
    empty = sorted(cohort['id'] for cohort in cohorts if not cohort['sequencingGroups'])
    if missing or inactive or empty:
        raise SamplesheetError(
            f'Unusable cohorts - missing or not visible to this run: {missing}, inactive: {inactive}, empty: {empty}',
        )
    return [sg for cohort in cohorts for sg in cohort['sequencingGroups']]


def primary_path(analysis: dict) -> str:
    """An analysis's outputs.path, or '' for one without a file."""
    outputs = analysis.get('outputs')
    return (outputs.get('path') or '') if isinstance(outputs, dict) else ''


def secondary_path(analysis: dict, key: str) -> str:
    """
    The path of one of an analysis's secondary files, or ''. cpg_utils.metamist_registration's
    --secondary <key>=<path> puts it at outputs.secondary_files.<key>.path.
    """
    outputs = analysis.get('outputs')
    if not isinstance(outputs, dict):
        return ''
    return ((outputs.get('secondary_files') or {}).get(key) or {}).get('path') or ''


def latest(analyses: list[dict], analysis_type: str) -> dict | None:
    """The analysis of this type with the highest ID that has a file, if any."""
    found = [a for a in analyses if a['type'] == analysis_type and primary_path(a)]
    return max(found, key=lambda a: a['id']) if found else None


def sg_hash(sg_ids: list[str]) -> str:
    """nf-combine's formula: the first 38 hex characters of the SHA-256 of the sorted IDs, joined, then _<count>."""
    return f'{hashlib.sha256("".join(sorted(sg_ids)).encode()).hexdigest()[:38]}_{len(sg_ids)}'


def row_for(sg: dict, dataset: str, aligned_ref_fasta: str) -> dict | None:
    """
    An SG's sample sheet row: done if it has a MitoReport, to analyse if it has a CRAM, else None (not aligned yet).

    Raises:
        SamplesheetError: a MitoReport without its mito VCF, as a file or as a secondary file.
    """
    sg_id = sg['id']
    participant = ((sg['sample'].get('participant') or {}).get('externalId')) or ''
    base = {'sg_id': sg_id, 'dataset': dataset, 'participant': participant}

    if report := latest(sg['analyses'], 'mitoreport'):
        vcf = secondary_path(report, 'mito_vcf')
        if not vcf:
            raise SamplesheetError(f'{sg_id}: mitoreport analysis {report["id"]} has no mito_vcf secondary file')
        if not exists(vcf):
            raise SamplesheetError(
                f'{sg_id}: mitoreport analysis {report["id"]} is active, but its mito VCF is missing: {vcf}. '
                'Delete the rest of its files and the analysis, to analyse it again',
            )
        return base | {'kind': 'done', 'mitoreport': primary_path(report), 'mito_vcf': vcf}

    if cram := latest(sg['analyses'], 'cram'):
        cram_path = primary_path(cram)
        qc = latest([a for a in sg['analyses'] if primary_path(a) == cram_path], 'cram_qc')
        return base | {
            'kind': 'analyse',
            'cram': cram_path,
            # recorded by nf-align; CRAMs made before it were written against aligned_ref_fasta
            'cram_ref': (cram.get('meta') or {}).get('ref_fasta') or aligned_ref_fasta,
            'verifybamid': secondary_path(qc, 'verifybamid') if qc else '',
        }

    logger.warning(f'{sg_id}: skipping, it has neither a MitoReport nor a CRAM')
    return None


def registered(analyses: list[dict], analysis_type: str, hash_value: str, **meta: str) -> bool:
    """Whether one of a project's analyses of this type carries this sg_hash (and these meta values) in its meta."""
    wanted = {'sg_hash': hash_value} | meta
    return any(
        a['type'] == analysis_type and all((a.get('meta') or {}).get(k) == v for k, v in wanted.items())
        for a in analyses
    )


def dataset_rows(
    rows: list[dict],
    project_analyses: dict[str, list[dict]],
    joint_call_path: str,
    index_page_path: str,
    errors: list[str],
) -> list[dict]:
    """
    One row per dataset in the sheet: its SG hash, and whether its joint call and index page are registered. A file
    at either's path without an analysis is added to errors.
    """
    datasets = []
    for dataset in sorted({row['dataset'] for row in rows}):
        hash_value = sg_hash([row['sg_id'] for row in rows if row['dataset'] == dataset])
        analyses = project_analyses[dataset]
        flags = {
            'joint_call_registered': registered(analyses, 'mito_joint_vcf', hash_value),
            'index_page_registered': registered(analyses, 'dataset_report', hash_value, type='mitoreport'),
        }
        paths = {'joint_call_registered': joint_call_path, 'index_page_registered': index_page_path}
        for flag, is_registered in flags.items():
            path = paths[flag].format(dataset=dataset, sg_hash=hash_value)
            if not is_registered and exists(path):
                errors.append(
                    f'{dataset}: {path} exists, but has no active analysis carrying sg_hash {hash_value}. '
                    'Register it or delete it, then run again',
                )
        datasets.append({'dataset': dataset, 'sg_hash': hash_value} | {k: str(v).lower() for k, v in flags.items()})
    return datasets


def build_sheet(  # noqa: PLR0913, PLR0917
    sgs: list[dict],
    access_level: str,
    sequencing_type: str,
    aligned_ref_fasta: str,
    joint_call_path: str,
    index_page_path: str,
) -> Sheet:
    """
    Rows for every in-scope SG, each SG once, and one row per dataset. Reports every problem at once.

    joint_call_path and index_page_path are templates with {dataset} and {sg_hash} placeholders.
    """
    sheet = Sheet()
    seen: set[str] = set()
    errors: list[str] = []
    project_analyses: dict[str, list[dict]] = {}
    for sg in sgs:
        if sg['id'] in seen:
            continue
        seen.add(sg['id'])
        # a test run must never publish to a -main bucket, nor a full run to a -test one
        project = sg['sample']['project']['name']
        if project.endswith('-test') != (access_level == 'test'):
            errors.append(f'{sg["id"]}: project {project} does not match access level {access_level}')
            continue
        if sg['technology'] != 'short-read' or sg['type'] != sequencing_type:
            logger.warning(
                f'{sg["id"]}: skipping {sg["technology"]} {sg["type"]}, this run is short-read {sequencing_type}',
            )
            continue
        dataset = project.removesuffix('-test')
        project_analyses.setdefault(dataset, sg['sample']['project'].get('analyses') or [])
        try:
            if row := row_for(sg, dataset, aligned_ref_fasta):
                sheet.rows.append(row)
        except SamplesheetError as error:
            errors.append(str(error))

    sheet.datasets = dataset_rows(sheet.rows, project_analyses, joint_call_path, index_page_path, errors)

    if errors:
        raise SamplesheetError('\n'.join(errors))
    if not sheet.rows:
        raise SamplesheetError(f'No short-read {sequencing_type} sequencing groups to analyse or report')
    return sheet


def write_tsv(rows: list[dict], columns: list[str], path: str | Path) -> None:
    with Path(path).open('w', newline='') as handle:
        writer = csv.DictWriter(handle, columns, delimiter='\t', restval='')
        writer.writeheader()
        writer.writerows(rows)


def main(args: Namespace) -> None:
    sgs = fetch_cohort_sgs(sorted(set(args.cohorts)))
    sheet = build_sheet(
        sgs,
        args.access_level,
        args.sequencing_type,
        args.aligned_ref_fasta,
        args.joint_call_path,
        args.index_page_path,
    )
    write_tsv(sheet.rows, COLUMNS, 'samplesheet.tsv')
    write_tsv(sheet.datasets, DATASET_COLUMNS, 'datasets.tsv')
    n_done = sum(row['kind'] == 'done' for row in sheet.rows)
    logger.info(
        f'{args.sequencing_type} at access level {args.access_level}: {len(sheet.rows)} SGs from '
        f'{len(sheet.datasets)} dataset(s), {len(sheet.rows) - n_done} to analyse, {n_done} already done',
    )


if __name__ == '__main__':
    logging.basicConfig(level=logging.INFO, format='%(levelname)s %(message)s')
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--access-level', required=True, choices=sorted(ACCESS_LEVELS))
    parser.add_argument('--sequencing-type', required=True, choices=sorted(SEQUENCING_TYPES))
    parser.add_argument('--cohorts', required=True, nargs='+', help='Metamist cohort IDs')
    parser.add_argument(
        '--aligned-ref-fasta',
        required=True,
        help="the reference of a CRAM whose analysis doesn't record one",
    )
    parser.add_argument('--joint-call-path', required=True, help='template, with {dataset} and {sg_hash}')
    parser.add_argument('--index-page-path', required=True, help='template, with {dataset} and {sg_hash}')
    main(parser.parse_args())
