"""bin/build_index.py: a dataset's reports -> its MitoReport index page, from cpg-flow-mito's template."""

from pathlib import Path

import pytest
from build_index import add_timestamps, read_reports, render
from conftest import touch

TEMPLATE = Path(__file__).parents[1] / 'assets' / 'mito_index.html.jinja'
PREFIX = 'gs://cpg-ds-main-web'
URL = 'https://main-web.populationgenomics.org.au/ds'


def reports_tsv(tmp_path: Path, rows: list[tuple[str, str, str]]) -> Path:
    path = tmp_path / 'reports.tsv'
    path.write_text('sg_id\tparticipant\tpath\n' + ''.join('\t'.join(row) + '\n' for row in rows))
    return path


def test_links_replace_the_web_bucket_with_its_url_sorted_by_sg(tmp_path):
    tsv = reports_tsv(
        tmp_path,
        [
            ('CPG2', 'P2', f'{PREFIX}/exome/mito/mitoreport-CPG2/index.html'),
            ('CPG1', 'P1', f'{PREFIX}/mito/mitoreport-CPG1/index.html'),
        ],
    )
    reports = read_reports(tsv, PREFIX, URL)
    assert list(reports) == ['CPG1', 'CPG2']
    assert reports['CPG1']['url'] == f'{URL}/mito/mitoreport-CPG1/index.html'
    assert reports['CPG2']['url'] == f'{URL}/exome/mito/mitoreport-CPG2/index.html'
    assert reports['CPG2']['participant'] == 'P2'


def test_a_report_outside_the_web_bucket_fails(tmp_path):
    tsv = reports_tsv(tmp_path, [('CPG1', 'P1', 'gs://cpg-other-main-web/mito/mitoreport-CPG1/index.html')])
    with pytest.raises(ValueError, match='CPG1: report gs://cpg-other-main-web/'):
        read_reports(tsv, PREFIX, URL)


def test_page_has_the_title_and_a_row_per_report_escaped():
    reports = {
        'CPG1': {'participant': 'P<1>', 'url': f'{URL}/mito/mitoreport-CPG1/index.html', 'timestamp': '2026-12-01'},
    }
    page = render('ds', reports, TEMPLATE)
    assert 'MitoReport index for ds' in page
    assert f'href="{URL}/mito/mitoreport-CPG1/index.html"' in page
    assert 'P&lt;1&gt; (CPG1)' in page
    assert '<td>2026-12-01</td>' in page
    assert all(line.strip() for line in page.splitlines())


def test_timestamps_come_from_the_report_files(tmp_path):
    report = touch(tmp_path / 'web' / 'index.html')
    reports = {'CPG1': {'path': report}, 'CPG2': {'path': str(tmp_path / 'missing.html')}}
    add_timestamps(reports)
    assert len(reports['CPG1']['timestamp']) == 10
    assert reports['CPG2']['timestamp'] == ''
