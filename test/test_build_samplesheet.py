"""bin/build_samplesheet.py: Metamist responses -> sample sheet and dataset rows. The query is validated against the
schema bundled with the metamist client; responses are hand-built dicts in the shape it returns, and the existence
check is patched, so storage is never contacted."""

import build_samplesheet
import pytest
from build_samplesheet import COHORTS_QUERY, SamplesheetError, build_sheet, fetch_cohort_sgs, sg_hash
from conftest import (
    OTHER,
    PROJECT,
    cohort,
    cram_analysis,
    cram_qc_analysis,
    dataset_report_analysis,
    joint_call_analysis,
    mitoreport_analysis,
    sg,
)
from metamist.graphql import gql, validate

MASKED = 'gs://refs/masked.fasta'
JOINT = 'gs://cpg-{dataset}-main/mito/joint_call/{sg_hash}.vcf.bgz'
INDEX = 'gs://cpg-{dataset}-main-web/mitoreport/{sg_hash}/genome_index.html'


@pytest.fixture(autouse=True)
def present(monkeypatch) -> set[str]:
    """Paths the patched existence check reports as present: a done SG's VCF unless removed, and nothing else."""
    found: set[str] = set()
    monkeypatch.setattr(build_samplesheet, 'exists', lambda path: path in found or path.endswith('.mito.vcf.bgz'))
    return found


def build(sgs: list[dict], access_level: str = 'standard', sequencing_type: str = 'genome'):
    return build_sheet(sgs, access_level, sequencing_type, MASKED, JOINT, INDEX)


def analysed(sg_id: str, **fields) -> dict:
    return sg(sg_id, [cram_analysis(1, f'gs://b/{sg_id}.cram')], **fields)


def done(sg_id: str, **fields) -> dict:
    report = f'gs://cpg-ds-main-web/mito/mitoreport-{sg_id}/index.html'
    return sg(sg_id, [mitoreport_analysis(5, report, f'gs://cpg-ds-main/mito/{sg_id}.mito.vcf.bgz')], **fields)


def test_query_matches_metamist_schema():
    assert validate(gql(COHORTS_QUERY), use_local_schema=True)


def test_rows_classify_done_analyse_and_skip(cohort_sgs, caplog):
    sheet = build(cohort_sgs)
    assert [(r['sg_id'], r['dataset'], r['kind']) for r in sheet.rows] == [
        ('CPG1', PROJECT, 'analyse'),
        ('CPG2', PROJECT, 'analyse'),
        ('CPG3', PROJECT, 'done'),
        ('CPG4', OTHER, 'analyse'),
        ('CPG5', OTHER, 'done'),
    ]
    assert 'CPG6: skipping, it has neither a MitoReport nor a CRAM' in caplog.text
    cpg1, cpg2, cpg3 = sheet.rows[:3]
    assert cpg1['verifybamid'].endswith('CPG1.verify-bamid.selfSM')
    assert cpg1['cram_ref'] == MASKED  # its analysis records no reference
    assert cpg2['cram_ref'].endswith('ref.fasta')
    assert cpg2['verifybamid'] == ''  # no CRAM QC
    assert cpg3['mitoreport'].endswith('mitoreport-CPG3/index.html')
    assert cpg3['mito_vcf'].endswith('CPG3.mito.vcf.bgz')
    assert ('cram' not in cpg3, cpg3['participant']) == (True, 'CPG3-EXT')


def test_a_mitoreport_wins_over_a_cram():
    analyses = [
        cram_analysis(9, 'gs://b/CPG1.cram'),
        mitoreport_analysis(3, 'gs://w/index.html', 'gs://b/x.mito.vcf.bgz'),
    ]
    assert build([sg('CPG1', analyses)]).rows[0]['kind'] == 'done'


def test_latest_cram_wins_with_its_own_cram_qc():
    analyses = [
        cram_analysis(9, 'gs://b/new.cram'),
        cram_analysis(3, 'gs://b/old.cram'),
        cram_qc_analysis(4, 'gs://b/old.cram', 'gs://b/old.selfSM'),
        cram_qc_analysis(10, 'gs://b/new.cram', 'gs://b/new.selfSM'),
        cram_qc_analysis(11, 'gs://b/new.cram', 'gs://b/newer.selfSM'),
    ]
    row = build([sg('CPG1', analyses)]).rows[0]
    assert (row['cram'], row['verifybamid']) == ('gs://b/new.cram', 'gs://b/newer.selfSM')
    # QC of an earlier CRAM doesn't count for the current one
    row = build([sg('CPG1', analyses[:3])]).rows[0]
    assert (row['cram'], row['verifybamid']) == ('gs://b/new.cram', '')


def test_analyses_without_a_file_are_ignored():
    analyses = [{'id': 1, 'type': 'cram', 'outputs': None, 'meta': None}]
    with pytest.raises(SamplesheetError, match='No short-read genome sequencing groups'):
        build([sg('CPG1', analyses)])


def test_sgs_are_deduplicated_and_filtered_to_the_sequencing_type(caplog):
    sgs = [analysed('CPG1'), analysed('CPG2', type='exome'), analysed('CPG1'), analysed('CPG3', technology='long-read')]
    assert [r['sg_id'] for r in build(sgs).rows] == ['CPG1']
    assert [r['sg_id'] for r in build(sgs, sequencing_type='exome').rows] == ['CPG2']
    assert 'CPG3: skipping long-read genome' in caplog.text


def test_test_projects_give_their_dataset_without_the_suffix():
    sgs = [analysed('CPG1', project='ds-test'), analysed('CPG2', project='other-test')]
    assert [r['dataset'] for r in build(sgs, access_level='test').rows] == [PROJECT, OTHER]


@pytest.mark.parametrize('access_level', ['full', 'standard'])
def test_test_projects_fail_a_production_run_and_vice_versa(access_level):
    sgs = [analysed('CPG1'), analysed('CPG2', project='ds-test')]
    with pytest.raises(SamplesheetError) as error:
        build(sgs, access_level=access_level)
    assert str(error.value) == f'CPG2: project ds-test does not match access level {access_level}'
    with pytest.raises(SamplesheetError) as error:
        build(sgs, access_level='test')
    assert str(error.value) == 'CPG1: project ds does not match access level test'


def test_a_mitoreport_without_its_vcf_fails_the_run():
    no_secondary = sg('CPG1', [mitoreport_analysis(5, 'gs://w/CPG1/index.html', None)])
    missing = sg('CPG2', [mitoreport_analysis(6, 'gs://w/CPG2/index.html', 'gs://b/CPG2.gone.vcf')])
    with pytest.raises(SamplesheetError) as error:
        build([no_secondary, missing, analysed('CPG3')])
    lines = str(error.value).splitlines()
    assert lines[0] == 'CPG1: mitoreport analysis 5 has no mito_vcf secondary file'
    assert lines[1].startswith(
        'CPG2: mitoreport analysis 6 is active, but its mito VCF is missing: gs://b/CPG2.gone.vcf'
    )


def test_sg_hash_is_nf_combines_formula():
    # sha256('CPG1CPG2'), the IDs sorted whatever the order given
    assert sg_hash(['CPG2', 'CPG1']) == sg_hash(['CPG1', 'CPG2'])
    assert sg_hash(['CPG1', 'CPG2']).endswith('_2')
    assert len(sg_hash(['CPG1']).split('_')[0]) == 38


def test_one_dataset_row_per_dataset_over_its_done_and_analysed_sgs(cohort_sgs):
    sheet = build(cohort_sgs)
    assert sheet.datasets == [
        {
            'dataset': PROJECT,
            'sg_hash': sg_hash(['CPG1', 'CPG2', 'CPG3']),  # not CPG6, which isn't aligned
            'joint_call_registered': 'false',
            'index_page_registered': 'false',
        },
        {
            'dataset': OTHER,
            'sg_hash': sg_hash(['CPG4', 'CPG5']),
            'joint_call_registered': 'false',
            'index_page_registered': 'false',
        },
    ]


def test_registered_per_dataset_outputs_are_flagged_by_their_sg_hash():
    current = sg_hash(['CPG1', 'CPG2'])
    project_analyses = [
        joint_call_analysis(1, current),
        dataset_report_analysis(2, sg_hash(['CPG1'])),  # another SG set's
        dataset_report_analysis(3, current, kind='other_pipeline'),
    ]
    sheet = build(
        [done('CPG1', project_analyses=project_analyses), analysed('CPG2', project_analyses=project_analyses)]
    )
    assert sheet.datasets[0] == {
        'dataset': PROJECT,
        'sg_hash': current,
        'joint_call_registered': 'true',
        'index_page_registered': 'false',
    }
    project_analyses.append(dataset_report_analysis(4, current))
    sheet = build(
        [done('CPG1', project_analyses=project_analyses), analysed('CPG2', project_analyses=project_analyses)]
    )
    assert sheet.datasets[0]['index_page_registered'] == 'true'


def test_unregistered_per_dataset_files_fail_the_run(present):
    hash_value = sg_hash(['CPG1'])
    joint = JOINT.format(dataset=PROJECT, sg_hash=hash_value)
    index = INDEX.format(dataset=PROJECT, sg_hash=hash_value)
    present.update({joint, index})
    with pytest.raises(SamplesheetError) as error:
        build([analysed('CPG1')])
    assert str(error.value).splitlines() == [
        f'{PROJECT}: {joint} exists, but has no active analysis carrying sg_hash {hash_value}. '
        'Register it or delete it, then run again',
        f'{PROJECT}: {index} exists, but has no active analysis carrying sg_hash {hash_value}. '
        'Register it or delete it, then run again',
    ]
    # registered, they're simply done
    analyses = [joint_call_analysis(1, hash_value), dataset_report_analysis(2, hash_value)]
    assert build([analysed('CPG1', project_analyses=analyses)]).datasets[0]['joint_call_registered'] == 'true'


def test_unusable_cohorts_fail_together(monkeypatch):
    result = {'cohorts': [cohort('COH2', [], status='active'), cohort('COH3', [analysed('CPG1')], status='archived')]}
    monkeypatch.setattr(build_samplesheet, 'query', lambda _query, **_kwargs: result)
    with pytest.raises(SamplesheetError) as error:
        fetch_cohort_sgs(['COH1', 'COH2', 'COH3'])
    assert str(error.value) == (
        "Unusable cohorts - missing or not visible to this run: ['COH1'], inactive: ['COH3'], empty: ['COH2']"
    )


def test_sgs_of_every_cohort_are_returned(monkeypatch):
    result = {'cohorts': [cohort('COH1', [analysed('CPG1')]), cohort('COH2', [analysed('CPG1'), analysed('CPG2')])]}
    monkeypatch.setattr(build_samplesheet, 'query', lambda _query, **_kwargs: result)
    assert [s['id'] for s in fetch_cohort_sgs(['COH1', 'COH2'])] == ['CPG1', 'CPG1', 'CPG2']
