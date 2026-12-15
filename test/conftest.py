"""Metamist-shaped fixtures shared by the sample sheet and stub-run tests. Metamist is never contacted."""

from pathlib import Path

import pytest

PROJECT = 'ds'
OTHER = 'other'  # a second dataset, so runs span two


def touch(path: Path) -> str:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.touch()
    return str(path)


def sg(
    sg_id: str,
    analyses: list[dict] | None = None,
    project: str = PROJECT,
    project_analyses: list[dict] | None = None,
    **fields: object,
) -> dict:
    """A sequencing group, shaped like the sample sheet query's cohort SGs."""
    return {
        'id': sg_id,
        'type': 'genome',
        'technology': 'short-read',
        'sample': {
            'participant': {'externalId': f'{sg_id}-EXT'},
            'project': {'name': project, 'analyses': project_analyses or []},
        },
        'analyses': analyses or [],
    } | fields


def cohort(cohort_id: str, sgs: list[dict], status: str = 'active') -> dict:
    return {'id': cohort_id, 'status': status, 'sequencingGroups': sgs}


def cram_analysis(analysis_id: int, output: str, **meta: str) -> dict:
    """A CRAM analysis as nf-align registers it."""
    secondary = {'index': {'path': f'{output}.crai'}}
    return {'id': analysis_id, 'type': 'cram', 'outputs': {'path': output, 'secondary_files': secondary}, 'meta': meta}


def cram_qc_analysis(analysis_id: int, cram: str, verifybamid: str | None = None) -> dict:
    """A CRAM QC analysis as nf-align registers it: the CRAM is its primary file, verifyBamID's report a secondary."""
    secondary = {'verifybamid': {'path': verifybamid}} if verifybamid else {}
    return {'id': analysis_id, 'type': 'cram_qc', 'outputs': {'path': cram, 'secondary_files': secondary}, 'meta': {}}


def mitoreport_analysis(analysis_id: int, report: str, vcf: str | None, cram: str = 'gs://b/x.mito.cram') -> dict:
    """A mitoreport analysis as this pipeline registers it."""
    secondary = {'mito_cram': {'path': cram}} | ({'mito_vcf': {'path': vcf}} if vcf else {})
    outputs = {'path': report, 'secondary_files': secondary}
    return {'id': analysis_id, 'type': 'mitoreport', 'outputs': outputs, 'meta': {'contamination': 'haplocheck'}}


def joint_call_analysis(analysis_id: int, sg_hash: str, path: str = 'gs://b/joint.vcf.bgz') -> dict:
    meta = {'sg_hash': sg_hash, 'sequencing_type': 'genome'}
    return {'id': analysis_id, 'type': 'mito_joint_vcf', 'outputs': {'path': path}, 'meta': meta}


def dataset_report_analysis(analysis_id: int, sg_hash: str, kind: str = 'mitoreport') -> dict:
    meta = {'type': kind, 'sg_hash': sg_hash, 'sequencing_type': 'genome'}
    return {'id': analysis_id, 'type': 'dataset_report', 'outputs': {'path': 'gs://b/index.html'}, 'meta': meta}


@pytest.fixture
def cohort_sgs(tmp_path: Path) -> list[dict]:
    """
    SGs across two datasets, as local placeholder files so a stub run can stage them. Already-done SGs' files sit
    where this pipeline publishes them, under <tmp_path>/results (the stub runs' output_root).

    PROJECT: CPG1 (to analyse, with verifyBamID), CPG2 (to analyse, no CRAM QC, its CRAM's reference recorded),
    CPG3 (done), CPG6 (not aligned: skipped). OTHER: CPG4 (to analyse), CPG5 (done).
    """
    data = tmp_path / 'data'
    out = tmp_path / 'results'
    touch(data / 'masked.fasta.fai')
    touch(data / 'ref.fasta.fai')
    crams = {}
    for sg_id in ['CPG1', 'CPG2', 'CPG4']:
        crams[sg_id] = touch(data / f'{sg_id}.cram')
        touch(data / f'{sg_id}.cram.crai')
    verifybamid = touch(data / 'CPG1.verify-bamid.selfSM')

    def done(sg_id: str, ds: str) -> dict:
        report = touch(out / f'{ds}-web' / 'mito' / f'mitoreport-{sg_id}' / 'index.html')
        vcf = touch(out / ds / 'mito' / f'{sg_id}.mito.vcf.bgz')
        return mitoreport_analysis(10, report, vcf, cram=str(out / ds / 'mito' / f'{sg_id}.mito.cram'))

    return [
        sg('CPG1', [cram_analysis(1, crams['CPG1']), cram_qc_analysis(2, crams['CPG1'], verifybamid)]),
        sg('CPG2', [cram_analysis(3, crams['CPG2'], ref_fasta=touch(data / 'ref.fasta'))]),
        sg('CPG3', [done('CPG3', PROJECT)]),
        sg('CPG4', [cram_analysis(4, crams['CPG4'])], project=OTHER),
        sg('CPG5', [done('CPG5', OTHER)], project=OTHER),
        sg('CPG6'),
    ]
