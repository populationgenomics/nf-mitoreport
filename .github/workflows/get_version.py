"""
Print the next image tag as a GitHub Actions matrix: {"include": [{"name": ..., "tag": "<VERSION>-<n>"}]}.

VERSION is read from the Dockerfile's `ENV VERSION=` line, and n is one more than the highest suffix already pushed for
it, in the images or images-archive registry. Adapted from cpg-flow-mito's.
"""

import json
import logging
import os
import re
import subprocess
import sys
from pathlib import Path

IMAGE_NAME = 'nf-mitoreport'
REGISTRIES = [
    os.environ.get('GCP_BASE_IMAGE', 'australia-southeast1-docker.pkg.dev/cpg-common/images'),
    os.environ.get('GCP_BASE_ARCHIVE_IMAGE', 'australia-southeast1-docker.pkg.dev/cpg-common/images-archive'),
]


def dockerfile_version(path: Path) -> str:
    match = re.search(r'^\s*ENV\s+VERSION\s*=\s*(\S+)', path.read_text(), re.MULTILINE)
    if match is None:
        raise ValueError(f'{path} needs a version, as a line "ENV VERSION=x.y.z"')
    return match.group(1)


def existing_tags(image: str) -> list[str]:
    cmd = ['gcloud', 'container', 'images', 'list-tags', image, '--format=json']
    try:
        result = subprocess.run(cmd, capture_output=True, text=True, check=True)  # noqa: S603
    except subprocess.CalledProcessError:
        logging.error(f'Failed to list tags for {image}')
        return []
    return [tag for entry in json.loads(result.stdout) for tag in entry.get('tags', [])]


def next_tag(version: str, tags: list[str]) -> str:
    pattern = re.compile(rf'^{re.escape(version)}-(\d+)$')
    suffixes = [int(match.group(1)) for tag in tags if (match := pattern.match(tag))]
    return f'{version}-{max(suffixes, default=0) + 1}'


def main():
    logging.basicConfig(level=logging.ERROR)
    version = dockerfile_version(Path('Dockerfile'))
    tags = [tag for registry in REGISTRIES for tag in existing_tags(f'{registry}/{IMAGE_NAME}')]
    matrix = json.dumps({'include': [{'name': IMAGE_NAME, 'tag': next_tag(version, tags)}]}, separators=(',', ':'))
    print(matrix, file=sys.stderr)
    print(matrix, end='')


if __name__ == '__main__':
    main()
