"""Offline `nextflow run -stub` checks of main.nf's wiring: the per-SG chain and its published layout, registration,
the contamination fallback, each dataset's joint call and index page (and holding them back when an SG fails), the
MitoMap sources, the run-records and pre-flight checks and -resume, exomes, the test access level and invalid params.
The SGs span two datasets (conftest.cohort_sgs), and the sample sheet the stub hands over is built from them by
build_samplesheet.build_sheet. Placeholder files stand in for data. Skipped when nextflow isn't on PATH."""

import csv
import shutil
import subprocess
from datetime import datetime
from pathlib import Path
from zoneinfo import ZoneInfo

import pytest
from build_samplesheet import COLUMNS, DATASET_COLUMNS, build_sheet, sg_hash, write_tsv
from conftest import OTHER, PROJECT, touch

pytestmark = pytest.mark.skipif(shutil.which('nextflow') is None, reason='nextflow not installed')

MAIN_NF = Path(__file__).parents[1] / 'main.nf'
# conftest.cohort_sgs: CPG1, CPG2 and CPG4 to analyse, CPG3 and CPG5 done, CPG6 not aligned (skipped)
NEW_BY_DATASET = {PROJECT: {'CPG1', 'CPG2'}, OTHER: {'CPG4'}}
DONE_BY_DATASET = {PROJECT: {'CPG3'}, OTHER: {'CPG5'}}
NEW = {'CPG1', 'CPG2', 'CPG4'}
SGS = {ds: sorted(NEW_BY_DATASET[ds] | DONE_BY_DATASET[ds]) for ds in (PROJECT, OTHER)}
HASH = {ds: sg_hash(sg_ids) for ds, sg_ids in SGS.items()}
# a task's tag -> the dataset billed for it: each SG's, or the dataset's own
DATASET = {sg_id: ds for ds, sg_ids in SGS.items() for sg_id in sg_ids} | {PROJECT: PROJECT, OTHER: OTHER}
PER_SG = [
    'SUBSET_CHRM',
    'REALIGN',
    'MARK_DUPLICATES',
    'COLLECT_COVERAGE',
    'MERGE_COVERAGE',
    'MUTECT2',
    'LIFTOVER_AND_COMBINE',
    'FILTER_INITIAL',
    'HAPLOCHECK',
    'FILTER_FINAL',
    'VEP',
    'MITOREPORT',
]
MITOMAP_PROCESSES = ['DOWNLOAD_MITOMAP', 'MICROPROTEINS_TO_VCF', 'MICROPROTEINS_CSQ', 'REANNOTATE_MICROPROTEINS']


def read_tsv(path: Path) -> list[dict]:
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter='\t'))


# each dataset's outputs are under <output_root>/<ds>[-analysis|-web], and the run records under the analysis dataset's
def main_dir(out: Path, ds: str, prefix: str = '') -> Path:
    return out / ds / prefix / 'mito'


def analysis_dir(out: Path, ds: str, prefix: str = '') -> Path:
    return out / f'{ds}-analysis' / prefix / 'mito'


def web_dir(out: Path, ds: str, prefix: str = '') -> Path:
    return out / f'{ds}-web' / prefix / 'mito'


def joint_call(out: Path, ds: str, prefix: str = '') -> Path:
    return main_dir(out, ds, prefix) / 'joint_call' / f'{HASH[ds]}.vcf.bgz'


def index_page(out: Path, ds: str, sequencing_type: str = 'genome') -> Path:
    return out / f'{ds}-web' / 'mitoreport' / HASH[ds] / f'{sequencing_type}_index.html'


def run_dir(out: Path, ar_guid: str = 'local-test') -> Path:
    return out / PROJECT / 'mito_samplesheets' / ar_guid


def main_files(sg_id: str) -> set[str]:
    crams = {f'{sg_id}.{name}{ext}' for name in ['mito.cram', 'shifted_mito.cram'] for ext in ['', '.crai']}
    return crams | {f'{sg_id}.base_level_coverage.tsv', f'{sg_id}.mito.vcf.bgz', f'{sg_id}.mito.vcf.bgz.tbi'}


def analysis_files(sg_id: str, haplocheck: bool = True) -> set[str]:
    names = ['coverage_metrics', 'coverage_mean', 'coverage_median', 'theoretical_sensitivity']
    return {f'{sg_id}.{name}.txt' for name in names + (['haplocheck'] if haplocheck else [])}


def this_month() -> str:
    """The MitoMap snapshot's month, as main.nf's mitomapPlan() works it out."""
    return datetime.now(ZoneInfo('Australia/Brisbane')).strftime('%Y-%m')


@pytest.fixture
def run(tmp_path, cohort_sgs):
    """
    Run main.nf in stub mode over a sheet with done, to-analyse and skipped SGs across two datasets, with PROJECT as
    the analysis dataset; returns (result, output_root, trace rows). BUILD_SAMPLESHEET's stub hands over
    sheet/samplesheet.tsv and sheet/datasets.tsv, which a test may edit before its first run. The MitoMap annotations
    are given (--mitomap_annotations), unless a test chooses otherwise.
    """
    out = tmp_path / 'results'
    data = tmp_path / 'data'
    # each to-analyse CRAM's reference needs its .dict beside it; conftest made the CRAMs and the .fai files
    for name in ['masked.fasta', 'masked.dict', 'ref.dict']:
        touch(data / name)
    sheet = build_sheet(
        cohort_sgs,
        'standard',
        'genome',
        str(data / 'masked.fasta'),
        f'{out}/{{dataset}}/mito/joint_call/{{sg_hash}}.vcf.bgz',
        f'{out}/{{dataset}}-web/mitoreport/{{sg_hash}}/genome_index.html',
    )
    sheet_dir = tmp_path / 'sheet'
    sheet_dir.mkdir()
    write_tsv(sheet.rows, COLUMNS, sheet_dir / 'samplesheet.tsv')
    write_tsv(sheet.datasets, DATASET_COLUMNS, sheet_dir / 'datasets.tsv')
    sheet_config = tmp_path / 'sheet.config'
    sheet_config.write_text(f"process {{ withName: 'BUILD_SAMPLESHEET' {{ ext.stub_samplesheet = '{sheet_dir}' }} }}\n")

    refs = tmp_path / 'refs'
    for fasta in ['chrM.fasta', 'shifted.fasta']:
        for ext in ['', '.fai', '.amb', '.ann', '.bwt', '.pac', '.sa']:
            touch(refs / f'{fasta}{ext}')
    mito_refs = {
        'mito_fasta': 'chrM.fasta',
        'mito_dict': 'chrM.dict',
        'mito_shifted_fasta': 'shifted.fasta',
        'mito_shifted_dict': 'shifted.dict',
        'mito_shift_back_chain': 'ShiftBack.chain',
        'mito_non_control_region_interval': 'non_control_region.interval_list',
        'mito_shifted_control_region_interval': 'control_region_shifted.interval_list',
        'mito_blacklist_sites': 'blacklist.bed',
        'mito_gff3': 'chrM.gff3.gz',
    }
    for name in [*mito_refs.values(), 'blacklist.bed.idx', 'vep/homo_sapiens/110_GRCh38/info.txt']:
        touch(refs / name)
    annotations = touch(refs / 'annotations.json')

    def _run(
        *args: str,
        sequencing_type: str = 'genome',
        ar_guid: str = 'local-test',
        mitomap: tuple = ('--mitomap_annotations', annotations),
        omit: tuple = (),  # mito references left off the command line
    ):
        trace = tmp_path / 'trace.txt'
        trace.unlink(missing_ok=True)
        result = subprocess.run(
            [
                'nextflow', 'run', str(MAIN_NF), '-stub', '-profile', 'test',
                '-with-trace', str(trace),
                '-c', str(sheet_config),
                '--cohorts', 'COH1,COH2',
                '--output_root', str(out),
                '--dataset', PROJECT,
                '--arGuid', ar_guid,
                '--sequencing_type', sequencing_type,
                '--aligned_ref_fasta', str(data / 'masked.fasta'),
                *(arg for p, name in mito_refs.items() if p not in omit for arg in (f'--{p}', str(refs / name))),
                '--mito_vep_mount', str(refs / 'vep'),
                *mitomap,
                *args,
            ],
            cwd=tmp_path,
            capture_output=True,
            text=True,
            check=False,
        )  # fmt: skip
        tasks = read_tsv(trace) if trace.exists() else []
        return result, out, tasks

    return _run


def process_of(task: dict) -> str:
    """A trace row's process, without its subworkflow: 'MITO:VEP (CPG1)' -> 'VEP'."""
    return task['name'].split(' ')[0].split(':')[-1]


def task_names(tasks: list[dict], process: str) -> set[str]:
    """Tags of the trace's tasks for one process, e.g. {'CPG1', 'CPG4'}, or {'ds'} for a per-dataset one."""
    return {t['name'].split('(')[1].rstrip(')') for t in tasks if process_of(t) == process}


def completed(tasks: list[dict]) -> set[str]:
    """Names of the tasks that ran, other than building the sample sheet, which every new run does first."""
    return {t['name'] for t in tasks if t['status'] == 'COMPLETED' and t['name'] != 'BUILD_SAMPLESHEET (standard)'}


def task_dir(tasks: list[dict], tmp_path: Path, name: str) -> Path:
    """The work dir of the task with this name, e.g. 'REGISTER_MITOREPORT (CPG1)'."""
    workdir = next(t for t in tasks if t['name'] == name)['hash']
    return next((tmp_path / 'work').glob(f'{workdir}*'))


def command(tasks: list[dict], tmp_path: Path, name: str) -> str:
    """What a stub task echoed: the registration command it would run."""
    return (task_dir(tasks, tmp_path, name) / '.command.out').read_text()


def inject(tmp_path: Path, name: str, selectors: dict[str, str]) -> str:
    """A config failing tasks from beforeScript, as a stub never fails: {process: Groovy condition on meta}."""
    config = tmp_path / name
    lines = [
        f"    withName: '{p}' {{ beforeScript = {{ {cond} ? 'exit 1' : 'true' }} }}" for p, cond in selectors.items()
    ]
    config.write_text('process {\n' + '\n'.join(lines) + '\n}\n')
    return str(config)


def listed(console: str) -> set[str]:
    """The paths the pre-flight check listed as already existing, one per indented line."""
    return {line.strip() for line in console.splitlines() if line.startswith('  ')}


def edit_datasets(tmp_path: Path, **flags: dict[str, str]) -> None:
    """Set datasets.tsv's flags for a dataset, e.g. ds={'joint_call_registered': 'true'}."""
    path = tmp_path / 'sheet' / 'datasets.tsv'
    rows = read_tsv(path)
    for row in rows:
        row.update(flags.get(row['dataset'], {}))
    write_tsv(rows, DATASET_COLUMNS, path)


def edit_rows(tmp_path: Path, keep=lambda _row: True, **changes: dict[str, str]) -> None:
    """Drop sample sheet rows, and change fields of others by SG ID, e.g. CPG1={'cram_ref': ''}."""
    path = tmp_path / 'sheet' / 'samplesheet.tsv'
    rows = [row for row in read_tsv(path) if keep(row)]
    for row in rows:
        row.update(changes.get(row['sg_id'], {}))
    write_tsv(rows, COLUMNS, path)


def test_new_sgs_are_analysed_and_published_to_their_own_dataset(run, tmp_path):
    result, out, tasks = run()
    assert result.returncode == 0, result.stdout + result.stderr

    # every step runs once per SG to analyse, and never for a done or skipped one
    for process in PER_SG:
        assert task_names(tasks, process) == NEW, process
    assert not task_names(tasks, 'REGISTER_MITOREPORT')  # the test profile doesn't register

    for ds, sg_ids in NEW_BY_DATASET.items():
        done = DONE_BY_DATASET[ds]
        # the done SG's VCF (made by conftest) is left alone, and nothing else of it is published
        assert {p.name for p in main_dir(out, ds).iterdir()} == {
            *(name for sg_id in sg_ids for name in main_files(sg_id)),
            *(f'{sg_id}.mito.vcf.bgz' for sg_id in done),
            'joint_call',
        }
        assert {p.name for p in analysis_dir(out, ds).iterdir()} == {
            name for sg_id in sg_ids for name in analysis_files(sg_id)
        }
        # the whole report directory, with its assets
        assert {p.name for p in web_dir(out, ds).iterdir()} == {f'mitoreport-{s}' for s in sg_ids | done}
        for sg_id in sg_ids:
            report = web_dir(out, ds) / f'mitoreport-{sg_id}'
            assert {str(p.relative_to(report)) for p in report.rglob('*')} == {
                'index.html',
                'js',
                'js/app.aa325a53.js',
            }
        # one joint call, named for the dataset's SG hash. No index page: the run doesn't register
        assert {p.name for p in joint_call(out, ds).parent.iterdir()} == {
            f'{HASH[ds]}.vcf.bgz',
            f'{HASH[ds]}.vcf.bgz.tbi',
        }
        assert not (out / f'{ds}-web' / 'mitoreport').exists()
    assert not task_names(tasks, 'INDEX_PAGE')

    # the run records go to the analysis dataset only, as the stub handed them over
    assert {p.name for p in run_dir(out).iterdir()} == {'samplesheet.tsv', 'datasets.tsv'}
    assert not (out / OTHER / 'mito_samplesheets').exists()
    for name in ['samplesheet.tsv', 'datasets.tsv']:
        assert (run_dir(out) / name).read_text() == (tmp_path / 'sheet' / name).read_text()
    # the skipped SG gets nothing
    assert not list(out.rglob('*CPG6*'))


def test_each_dataset_joint_call_and_index_page_cover_its_done_and_new_sgs(run, tmp_path):
    result, out, tasks = run('--register', 'true')
    assert result.returncode == 0, result.stdout + result.stderr
    assert task_names(tasks, 'JOINT_CALL') == {PROJECT, OTHER}
    assert task_names(tasks, 'INDEX_PAGE') == {PROJECT, OTHER}
    for ds, sg_ids in SGS.items():
        # the stub lists the VCFs it would merge: every SG's, in SG ID order, which is the samples' order
        assert joint_call(out, ds).read_text().split() == [f'vcfs/{sg_id}.mito.vcf.bgz' for sg_id in sg_ids]
        # each SG's report, new ones from where this run published them, done ones from the sample sheet
        reports = read_tsv(task_dir(tasks, tmp_path, f'INDEX_PAGE ({ds})') / 'reports.tsv')
        assert reports == [
            {
                'sg_id': sg_id,
                'participant': f'{sg_id}-EXT',
                'path': str(web_dir(out, ds) / f'mitoreport-{sg_id}' / 'index.html'),
            }
            for sg_id in sg_ids
        ]
        # one index page, named for the dataset's SG hash, linking the reports from the dataset's web bucket to where
        # it's served
        assert [p.name for p in index_page(out, ds).parent.iterdir()] == ['genome_index.html']
        page = index_page(out, ds).read_text()
        assert f'--dataset {ds} ' in page
        assert f'--web-prefix {out / f"{ds}-web"} --web-url https://main-web.populationgenomics.org.au/{ds} ' in page


def test_registration_uses_the_published_paths_and_the_datasets_project(run, tmp_path):
    result, out, tasks = run('--register', 'true')
    assert result.returncode == 0, result.stdout + result.stderr
    assert task_names(tasks, 'REGISTER_MITOREPORT') == NEW
    assert task_names(tasks, 'REGISTER_JOINT_CALL') == {PROJECT, OTHER}
    assert task_names(tasks, 'REGISTER_INDEX_PAGE') == {PROJECT, OTHER}

    # one mitoreport per SG: its report, with the mito VCF and mito CRAM as secondary files
    for sg_id, ds in [('CPG1', PROJECT), ('CPG4', OTHER)]:
        report = web_dir(out, ds) / f'mitoreport-{sg_id}' / 'index.html'
        mito = main_dir(out, ds)
        assert command(tasks, tmp_path, f'REGISTER_MITOREPORT ({sg_id})').split('--dry ')[1].rstrip() == (
            f'--project {ds} --output {report} --type mitoreport '
            f'--secondary mito_vcf={mito}/{sg_id}.mito.vcf.bgz mito_cram={mito}/{sg_id}.mito.cram '
            f'--sgs {sg_id} --meta sequencing_type=genome ar-guid=local-test contamination='
            + ('haplocheck+verifybamid' if sg_id == 'CPG1' else 'haplocheck')
        )

    # each dataset's joint call and index page, linked to every SG behind its SG hash, done or new
    for ds, sg_ids in SGS.items():
        meta = f'sg_hash={HASH[ds]} sequencing_type=genome ar-guid=local-test'
        vcf = joint_call(out, ds)
        assert command(tasks, tmp_path, f'REGISTER_JOINT_CALL ({ds})').split('--dry ')[1].rstrip() == (
            f'--project {ds} --output {vcf} --type mito_joint_vcf --secondary index={vcf}.tbi '
            f'--sgs {" ".join(sg_ids)} --meta {meta}'
        )
        assert command(tasks, tmp_path, f'REGISTER_INDEX_PAGE ({ds})').split('--dry ')[1].rstrip() == (
            f'--project {ds} --output {index_page(out, ds)} --type dataset_report '
            f'--sgs {" ".join(sg_ids)} --meta type=mitoreport {meta}'
        )


def test_an_sg_haplocheck_cant_estimate_for_is_filtered_without_an_estimate(run, tmp_path):
    # the HAPLOCHECK stub stands for the fallback (no PASS calls, so no haplocheck) for the SGs named here
    config = tmp_path / 'no_estimate.config'
    config.write_text("process { withName: 'HAPLOCHECK' { ext.stub_no_estimate = ['CPG1', 'CPG4'] } }\n")
    result, out, tasks = run('-c', str(config), '--register', 'true')
    assert result.returncode == 0, result.stdout + result.stderr

    # CPG1 has a verifyBamID report, but without haplocheck's estimate it's filtered with none at all
    for sg_id, source in [('CPG1', 'none'), ('CPG2', 'haplocheck'), ('CPG4', 'none')]:
        assert command(tasks, tmp_path, f'REGISTER_MITOREPORT ({sg_id})').rstrip().endswith(f'contamination={source}')
    assert {p.name for p in analysis_dir(out, PROJECT).iterdir()} == analysis_files(
        'CPG1',
        haplocheck=False,
    ) | analysis_files('CPG2')
    assert {p.name for p in analysis_dir(out, OTHER).iterdir()} == analysis_files('CPG4', haplocheck=False)
    # filtered anyway, so its dataset's joint call goes ahead
    assert task_names(tasks, 'JOINT_CALL') == {PROJECT, OTHER}

    # filter round 2 reads the estimate file, which is empty without one
    for sg_id, estimate in [('CPG1', ''), ('CPG2', '0.01')]:
        staged = task_dir(tasks, tmp_path, f'MITO:FILTER_FINAL ({sg_id})') / 'contamination.txt'
        assert staged.read_text().strip() == estimate


def test_verifybamid_is_staged_only_for_an_sg_with_one(run, tmp_path):
    result, _out, tasks = run()
    assert result.returncode == 0, result.stdout + result.stderr
    staged = {p.name for p in task_dir(tasks, tmp_path, 'MITO:HAPLOCHECK (CPG1)').iterdir()}
    assert 'CPG1.verify-bamid.selfSM' in staged
    for sg_id in ['CPG2', 'CPG4']:
        assert not list(task_dir(tasks, tmp_path, f'MITO:HAPLOCHECK ({sg_id})').glob('*selfSM'))


def test_each_cram_is_read_against_its_own_reference(run, tmp_path):
    # CPG2's CRAM analysis records its reference; the others fall back to --aligned_ref_fasta
    result, _out, tasks = run()
    assert result.returncode == 0, result.stdout + result.stderr
    for sg_id, ref in [('CPG1', 'masked'), ('CPG2', 'ref'), ('CPG4', 'masked')]:
        staged = task_dir(tasks, tmp_path, f'MITO:SUBSET_CHRM ({sg_id})') / 'ref'
        assert {p.name for p in staged.iterdir()} == {f'{ref}.fasta', f'{ref}.fasta.fai', f'{ref}.dict'}


@pytest.mark.parametrize(
    ('selectors', 'held_back'),
    [
        # a failed per-SG step
        ({'MUTECT2': "meta.id == 'CPG1'"}, PROJECT),
        # a failed registration: the report exists, but isn't registered, so the next run analyses it again
        ({'REGISTER_MITOREPORT': "meta.id == 'CPG4'"}, OTHER),
    ],
)
def test_a_failed_sg_holds_back_its_datasets_joint_call_and_index_page(run, tmp_path, selectors, held_back):
    result, out, tasks = run('-c', inject(tmp_path, 'fail.config', selectors), '--register', 'true')
    # ignored failures don't fail the run
    assert result.returncode == 0, result.stdout + result.stderr
    complete = ({PROJECT, OTHER} - {held_back}).pop()
    for process in ['JOINT_CALL', 'INDEX_PAGE', 'REGISTER_JOINT_CALL', 'REGISTER_INDEX_PAGE']:
        assert task_names(tasks, process) == {complete}, process
    assert not (out / held_back / 'mito' / 'joint_call').exists()
    assert not (out / f'{held_back}-web' / 'mitoreport').exists()
    assert joint_call(out, complete).exists()
    assert index_page(out, complete).exists()


def test_a_failed_per_dataset_output_doesnt_hold_back_the_other(run, tmp_path):
    result, out, tasks = run(
        '-c', inject(tmp_path, 'fail.config', {'JOINT_CALL': "meta.id == 'ds'"}), '--register', 'true'
    )
    assert result.returncode == 0, result.stdout + result.stderr
    assert task_names(tasks, 'REGISTER_JOINT_CALL') == {OTHER}
    assert task_names(tasks, 'REGISTER_INDEX_PAGE') == {PROJECT, OTHER}
    assert not joint_call(out, PROJECT).exists()
    assert index_page(out, PROJECT).exists()


def test_resume_finishes_a_failed_sg_and_then_its_dataset(run, tmp_path):
    fail = inject(tmp_path, 'fail.config', {'MITOREPORT': "meta.id == 'CPG1'"})
    result, out, tasks = run('-c', fail, '--register', 'true')
    assert result.returncode == 0, result.stdout + result.stderr
    assert task_names(tasks, 'JOINT_CALL') == {OTHER}
    assert (main_dir(out, PROJECT) / 'CPG1.mito.vcf.bgz').exists()

    # the sample sheet and the pre-flight check are cached, so CPG1's published files aren't a clash, and only its
    # failed task, and what waited on it, run
    result, out, tasks = run('-resume', '--register', 'true')
    assert result.returncode == 0, result.stdout + result.stderr
    assert {'BUILD_SAMPLESHEET (standard)', 'PREFLIGHT'} <= {t['name'] for t in tasks if t['status'] == 'CACHED'}
    assert completed(tasks) == {
        'MITO:MITOREPORT (CPG1)',
        'REGISTER_MITOREPORT (CPG1)',
        f'JOINT_CALL ({PROJECT})',
        f'INDEX_PAGE ({PROJECT})',
        f'REGISTER_JOINT_CALL ({PROJECT})',
        f'REGISTER_INDEX_PAGE ({PROJECT})',
    }
    assert joint_call(out, PROJECT).read_text().split() == [f'vcfs/{s}.mito.vcf.bgz' for s in SGS[PROJECT]]


def test_registered_per_dataset_outputs_are_not_made_again(run, tmp_path):
    edit_datasets(
        tmp_path,
        ds={'joint_call_registered': 'true'},
        other={'joint_call_registered': 'true', 'index_page_registered': 'true'},
    )
    result, out, tasks = run('--register', 'true')
    assert result.returncode == 0, result.stdout + result.stderr
    assert not task_names(tasks, 'JOINT_CALL')
    assert task_names(tasks, 'INDEX_PAGE') == {PROJECT}
    assert task_names(tasks, 'REGISTER_INDEX_PAGE') == {PROJECT}
    assert not (main_dir(out, PROJECT) / 'joint_call').exists()
    assert f'{OTHER}: the joint call and index page of SG hash {HASH[OTHER]} are already registered' in (
        result.stdout + result.stderr
    )
    # the SGs are still analysed and registered
    assert task_names(tasks, 'REGISTER_MITOREPORT') == NEW


def test_a_run_with_nothing_to_analyse_only_makes_the_per_dataset_outputs(run, tmp_path):
    edit_rows(tmp_path, keep=lambda row: row['kind'] == 'done')
    edit_datasets(tmp_path, **{ds: {'sg_hash': sg_hash(sorted(sg_ids))} for ds, sg_ids in DONE_BY_DATASET.items()})
    # MitoMap's annotations aren't needed, so this month's snapshot, which would be downloaded, is never looked for
    result, out, tasks = run('--register', 'true', mitomap=('--mitomap_cache_root', str(tmp_path / 'mitomap')))
    assert result.returncode == 0, result.stdout + result.stderr
    assert {process_of(t) for t in tasks} == {
        'BUILD_SAMPLESHEET',
        'PREFLIGHT',
        'JOINT_CALL',
        'INDEX_PAGE',
        'REGISTER_JOINT_CALL',
        'REGISTER_INDEX_PAGE',
    }
    assert not (tmp_path / 'mitomap').exists()
    for ds, sg_ids in DONE_BY_DATASET.items():
        (sg_id,) = sg_ids
        vcf = main_dir(out, ds) / 'joint_call' / f'{sg_hash([sg_id])}.vcf.bgz'
        assert vcf.read_text().split() == [f'vcfs/{sg_id}.mito.vcf.bgz']


@pytest.mark.parametrize(
    ('present', 'ran', 'staged'),
    [
        # this month's snapshot is complete: used as it is
        (['mito_map_annotations.json', 'mito_map_annotations.remapped.json'], [], 'mito_map_annotations.remapped.json'),
        # downloaded, but not remapped (e.g. an earlier run failed partway): remapped
        (['mito_map_annotations.json'], MITOMAP_PROCESSES[1:], 'mito_map_annotations.remapped.json'),
        # a new month: downloaded, then remapped
        ([], MITOMAP_PROCESSES, 'mito_map_annotations.remapped.json'),
    ],
)
def test_mitomap_annotations_come_from_this_months_snapshot(run, tmp_path, present, ran, staged):
    cache = tmp_path / 'mitomap'
    snapshot = cache / this_month()
    for name in present:
        (snapshot / name).parent.mkdir(parents=True, exist_ok=True)
        (snapshot / name).write_text('[]\n')
    result, _out, tasks = run(mitomap=('--mitomap_cache_root', str(cache)))
    assert result.returncode == 0, result.stdout + result.stderr
    assert {process_of(t) for t in tasks} & set(MITOMAP_PROCESSES) == set(ran)
    # what was made is kept in the snapshot, for the month's later runs
    assert {p.name for p in snapshot.iterdir()} == {'mito_map_annotations.json', 'mito_map_annotations.remapped.json'}
    for sg_id in NEW:
        assert (task_dir(tasks, tmp_path, f'MITO:MITOREPORT ({sg_id})') / staged).exists()


def test_given_mitomap_annotations_are_used_as_they_are(run, tmp_path):
    result, _out, tasks = run()
    assert result.returncode == 0, result.stdout + result.stderr
    assert not {process_of(t) for t in tasks} & set(MITOMAP_PROCESSES)
    assert (task_dir(tasks, tmp_path, 'MITO:MITOREPORT (CPG1)') / 'annotations.json').exists()
    assert f'MitoMap annotations: {tmp_path}/refs/annotations.json' in result.stdout + result.stderr


def test_a_failed_mitomap_download_fails_the_run(run, tmp_path):
    fail = inject(tmp_path, 'fail.config', {'DOWNLOAD_MITOMAP': 'true'})
    result, _out, tasks = run('-c', fail, mitomap=('--mitomap_cache_root', str(tmp_path / 'mitomap')))
    assert result.returncode != 0
    assert [t['status'] for t in tasks if process_of(t) == 'DOWNLOAD_MITOMAP'] == ['FAILED']
    # no fallback to an earlier month, and no SG gets a report
    assert not task_names(tasks, 'MITOREPORT')
    assert not (tmp_path / 'mitomap').exists()


def test_existing_outputs_fail_the_run_before_any_analysis(run):
    _result, out, _tasks = run()
    touch(main_dir(out, OTHER) / 'CPG9.mito.cram')  # unrelated, ignored
    (main_dir(out, OTHER) / 'CPG4.mito.cram').unlink()  # one SG partly present still clashes on the rest

    # a new arGuid, so the run-records check passes
    result, _out, tasks = run(ar_guid='second')
    assert result.returncode != 0
    # log.error goes to stderr, or to stdout when nextflow detects an AI agent (e.g. CLAUDECODE is set)
    console = result.stdout + result.stderr
    # 3 SGs x 13 outputs (7 main, 5 analysis and the report directory), less the deleted CRAM. Unregistered files
    # clash too
    assert '38 output(s) already exist' in console
    assert f'{main_dir(out, OTHER)}/CPG4.mito.cram.crai' in console
    assert f'{main_dir(out, PROJECT)}/CPG1.shifted_mito.cram' in console
    assert f'{main_dir(out, PROJECT)}/CPG1.base_level_coverage.tsv' in console
    assert f'{analysis_dir(out, PROJECT)}/CPG1.haplocheck.txt' in console
    # the report directory as a whole, not its index.html
    assert f'{web_dir(out, PROJECT)}/mitoreport-CPG1' in listed(console)
    # a done SG's files are its own, not a clash
    assert 'CPG3' not in console
    assert 'CPG9' not in console
    assert not completed(tasks)


def test_resume_checks_again_after_a_failed_pre_flight_check(run, tmp_path):
    # a failed check isn't cached, so a resumed run still stops on a file it didn't write. A partly published report,
    # without its index.html, clashes too: publishDir would skip the whole directory
    touch(web_dir(tmp_path / 'results', PROJECT) / 'mitoreport-CPG2' / 'js' / 'app.aa325a53.js')
    clash = web_dir(tmp_path / 'results', PROJECT) / 'mitoreport-CPG2'
    for args in [(), ('-resume',)]:
        result, _out, tasks = run(*args)
        assert result.returncode != 0
        assert '1 output(s) already exist' in result.stdout + result.stderr
        assert str(clash) in listed(result.stdout + result.stderr)
        assert not completed(tasks)


def test_reusing_an_ar_guid_fails_before_any_task(run):
    result, out, _tasks = run()
    assert result.returncode == 0, result.stdout + result.stderr

    result, _out, tasks = run()
    assert result.returncode != 0
    console = result.stdout + result.stderr
    assert 'Run records for arGuid local-test already exist' in console
    assert f'{run_dir(out)}/samplesheet.tsv' in console
    assert not tasks


def test_resume_skips_the_checks_it_passed(run):
    result, _out, _tasks = run()
    assert result.returncode == 0, result.stdout + result.stderr

    # the outputs and run records exist, but the first attempt passed the pre-flight check, which is cached, and
    # -resume skips the run-records check
    result, out, tasks = run('-resume')
    assert result.returncode == 0, result.stdout + result.stderr
    assert {'BUILD_SAMPLESHEET (standard)', 'PREFLIGHT'} <= {t['name'] for t in tasks}
    assert {t['status'] for t in tasks} == {'CACHED'}
    assert joint_call(out, PROJECT).exists()


def test_exomes_are_published_under_exome(run, tmp_path):
    result, out, tasks = run('--register', 'true', sequencing_type='exome')
    assert result.returncode == 0, result.stdout + result.stderr
    for ds, sg_ids in NEW_BY_DATASET.items():
        assert {p.name for p in main_dir(out, ds, 'exome').glob('*.mito.cram')} == {f'{s}.mito.cram' for s in sg_ids}
        assert {p.name for p in analysis_dir(out, ds, 'exome').iterdir()} == {
            name for sg_id in sg_ids for name in analysis_files(sg_id)
        }
        assert {p.name for p in web_dir(out, ds, 'exome').iterdir()} == {f'mitoreport-{s}' for s in sg_ids}
        assert joint_call(out, ds, 'exome').exists()
        # the index page is named for the sequencing type instead
        assert index_page(out, ds, 'exome').exists()
        assert not index_page(out, ds).exists()
        # nothing new outside exome/: the genome folder holds only the done SGs' files conftest made
        assert {p.name for p in main_dir(out, ds).iterdir()} == {f'{s}.mito.vcf.bgz' for s in DONE_BY_DATASET[ds]}
    assert 'sequencing_type=exome' in command(tasks, tmp_path, 'REGISTER_MITOREPORT (CPG1)')
    assert 'sequencing_type=exome' in command(tasks, tmp_path, f'REGISTER_JOINT_CALL ({PROJECT})')


def test_test_access_level_registers_in_test_projects(run, tmp_path):
    result, out, tasks = run('--accessLevel', 'test', '--register', 'true')
    assert result.returncode == 0, result.stdout + result.stderr
    for name, ds in [('REGISTER_MITOREPORT (CPG4)', OTHER), (f'REGISTER_JOINT_CALL ({PROJECT})', PROJECT)]:
        assert f'--project {ds}-test ' in command(tasks, tmp_path, name)
    assert f'--project {OTHER}-test ' in command(tasks, tmp_path, f'REGISTER_INDEX_PAGE ({OTHER})')
    # output_root decides the location, not the access level; the reports are served from the test web host
    assert '--web-url https://test-web.populationgenomics.org.au/ds ' in index_page(out, PROJECT).read_text()


def test_web_url_root_sets_the_index_page_links(run):
    result, out, _tasks = run('--register', 'true', '--web_url_root', 'https://example.org/web/')
    assert result.returncode == 0, result.stdout + result.stderr
    assert '--web-url https://example.org/web/other ' in index_page(out, OTHER).read_text()


def test_per_sg_and_per_dataset_tasks_are_labelled_with_their_dataset(run, tmp_path):
    config = tmp_path / 'labels.config'
    processes = '|'.join([*PER_SG, 'JOINT_CALL', 'INDEX_PAGE', 'REGISTER_MITOREPORT', 'REGISTER_JOINT_CALL'])
    config.write_text(
        'process {\n'
        f"    withName: '{processes}|REGISTER_INDEX_PAGE' {{\n"
        '        beforeScript = { "echo LABEL=${task.resourceLabels.dataset}" }\n'
        '    }\n'
        '    withName: \'BUILD_SAMPLESHEET\' { beforeScript = { "echo LABEL=${task.resourceLabels.dataset}" } }\n'
        '}\n',
    )
    result, _out, tasks = run('-c', str(config), '--register', 'true')
    assert result.returncode == 0, result.stdout + result.stderr
    labelled = [t for t in tasks if t['name'] not in {'BUILD_SAMPLESHEET (standard)', 'PREFLIGHT'}]
    # 12 per-SG steps and a registration for each of 3 SGs, and 4 for each of 2 datasets
    assert len(labelled) == 3 * 13 + 2 * 4
    for t in labelled:
        tag = t['name'].split('(')[1].rstrip(')')
        # beforeScript's output goes to the task log, not .command.out
        assert f'LABEL={DATASET[tag]}' in (task_dir(tasks, tmp_path, t['name']) / '.command.log').read_text()
    # run-level tasks are billed to the analysis dataset
    log = (task_dir(tasks, tmp_path, 'BUILD_SAMPLESHEET (standard)') / '.command.log').read_text()
    assert f'LABEL={PROJECT}' in log


def test_params_set_in_a_config_file_reach_the_containers_and_labels(run, tmp_path):
    # conf/base.config reads params lazily: read while the config is parsed, a param from a later config file
    # (or the test profile's arGuid) would be missed, leaving the default image and a null label
    config = tmp_path / 'image.config'
    config.write_text(
        "params.vep_container = 'from-config'\n"
        'process {\n'
        '    withName: \'VEP\' { beforeScript = { "echo IMAGE=${task.container}" } }\n'
        "    withName: 'BUILD_SAMPLESHEET' { beforeScript = { \"echo GUID=${task.resourceLabels['ar-guid']}\" } }\n"
        '}\n',
    )
    result, _out, tasks = run('-c', str(config))
    assert result.returncode == 0, result.stdout + result.stderr
    assert 'IMAGE=from-config' in (task_dir(tasks, tmp_path, 'MITO:VEP (CPG1)') / '.command.log').read_text()
    assert 'GUID=local-test' in (task_dir(tasks, tmp_path, 'BUILD_SAMPLESHEET (standard)') / '.command.log').read_text()


@pytest.mark.parametrize(
    ('args', 'message'),
    [
        (('--sequencing_type', 'wgs'), "--sequencing_type must be genome or exome, got 'wgs'"),
        (('--accessLevel', 'prod'), "--accessLevel must be full, standard or test, got 'prod'"),
        (('--cohorts', ' , '), '--cohorts must name at least one cohort'),
        (('--microprotein_parents', 'MT-HN'), '--microprotein_parents must be a map of microprotein to parent gene'),
        (('--register', 'maybe'), 'Parameter `register` with type Boolean cannot be assigned to maybe'),
    ],
)
def test_invalid_params_fail_early(run, args, message):
    result, _out, tasks = run(*args)
    assert result.returncode != 0
    assert message in result.stdout + result.stderr
    assert not tasks


def test_missing_required_params_fail_early(run, tmp_path):
    # mito_fasta has a default, so unset it from config, and leave it off the command line
    unset = tmp_path / 'no_fasta.config'
    unset.write_text('params.mito_fasta = null\n')
    result, _out, tasks = run('-c', str(unset), omit=('mito_fasta',))
    assert result.returncode != 0
    assert 'Parameter `mito_fasta` is required' in result.stdout + result.stderr
    assert not tasks


@pytest.mark.parametrize(
    ('changes', 'message'),
    [
        ({'CPG1': {'cram_ref': ''}}, 'CPG1: analyse rows need cram, and cram_ref'),
        ({'CPG2': {'cram_ref': '/refs/ref.fa.bgz'}}, "CPG2: can't read a CRAM written against /refs/ref.fa.bgz"),
        ({'CPG3': {'mito_vcf': ''}}, 'CPG3: done rows need mitoreport and mito_vcf'),
        ({'CPG4': {'dataset': ''}}, 'CPG4: a row needs dataset, the dataset the SG belongs to'),
        ({'CPG4': {'kind': 'skipped'}}, "Unknown kind 'skipped' for CPG4, expected analyse or done"),
        (
            {'CPG4': {'dataset': 'third'}},
            'datasets.tsv must have one row per dataset in the sample sheet: missing [third]',
        ),
    ],
)
def test_a_bad_sample_sheet_fails_before_any_analysis(run, tmp_path, changes, message):
    edit_rows(tmp_path, **changes)
    result, _out, tasks = run()
    assert result.returncode != 0
    assert message in result.stdout + result.stderr
    assert not completed(tasks)
