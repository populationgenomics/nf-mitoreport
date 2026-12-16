#!/usr/bin/env python3

"""
Render a dataset's MitoReport index page: a link to the MitoReport of each SG behind one SG hash.

Ported from cpg-flow-mito's scripts/build_index.py, with its template and title. The reports come from the run, not
from Metamist: a TSV of sg_id, participant and the report's web-bucket path. Each link is that path with the
dataset's web-bucket prefix replaced by the URL the bucket is served at. Each report's date is its file's
modification time, read at render time, or blank if it can't be read.

    build_index.py --dataset ds --reports reports.tsv --template mito_index.html.jinja \\
        --web-prefix gs://cpg-ds-main-web --web-url https://main-web.populationgenomics.org.au/ds \\
        --output genome_index.html
"""

import csv
import logging
from argparse import ArgumentParser
from datetime import UTC, datetime
from pathlib import Path

import jinja2
from cpg_utils import to_path

logger = logging.getLogger(__name__)


def read_reports(path: Path, web_prefix: str, web_url: str) -> dict[str, dict[str, str]]:
    """{sg_id: {participant, url, path}}, sorted by SG ID, from the reports TSV."""
    with path.open() as handle:
        rows = sorted(csv.DictReader(handle, delimiter='\t'), key=lambda row: row['sg_id'])
    reports = {}
    for row in rows:
        if not row['path'].startswith(web_prefix):
            raise ValueError(f'{row["sg_id"]}: report {row["path"]} is not under {web_prefix}')
        reports[row['sg_id']] = {
            'participant': row['participant'],
            'url': web_url.rstrip('/') + row['path'].removeprefix(web_prefix.rstrip('/')),
            'path': row['path'],
        }
    return reports


def add_timestamps(reports: dict[str, dict[str, str]]) -> None:
    """Each report's modification date, as yyyy-mm-dd, or '' if it can't be read."""
    for sg_id, report in reports.items():
        try:
            mtime = to_path(report['path']).stat().st_mtime
            report['timestamp'] = datetime.fromtimestamp(mtime, tz=UTC).strftime('%Y-%m-%d')
        except (OSError, TypeError):
            logger.warning(f'Could not stat report for {sg_id}, omitting timestamp')
            report['timestamp'] = ''


def render(dataset: str, reports: dict[str, dict[str, str]], template: Path) -> str:
    env = jinja2.Environment(loader=jinja2.FileSystemLoader(template.parent), autoescape=True)
    content = env.get_template(template.name).render(title=f'MitoReport index for {dataset}', reports=reports)
    return '\n'.join(line for line in content.split('\n') if line.strip())


def main() -> None:
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--dataset', required=True)
    parser.add_argument('--reports', type=Path, required=True, help='TSV of sg_id, participant, path')
    parser.add_argument('--template', type=Path, required=True)
    parser.add_argument('--web-prefix', required=True, help="the dataset's web bucket root, e.g. gs://cpg-ds-main-web")
    parser.add_argument('--web-url', required=True, help='the URL the web bucket root is served at')
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()

    reports = read_reports(args.reports, args.web_prefix, args.web_url)
    add_timestamps(reports)
    args.output.write_text(render(args.dataset, reports, args.template))
    logger.info(f'Wrote the index of {len(reports)} MitoReports for {args.dataset} to {args.output}')


if __name__ == '__main__':
    logging.basicConfig(level=logging.INFO, format='%(levelname)s %(message)s')
    main()
