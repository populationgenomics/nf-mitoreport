"""
The pipeline's version is written in three places, which have to move together: pyproject.toml, the Dockerfile's
`ENV VERSION` (the image tag's version, .github/workflows/get_version.py) and nextflow.config's default
cpg_container. The image's Python must also match .python-version. Also covers how get_version.py picks the next tag.
"""

import importlib.util
import re
import tomllib
from pathlib import Path

ROOT = Path(__file__).parent.parent


def project_version() -> str:
    return tomllib.loads((ROOT / 'pyproject.toml').read_text())['project']['version']


def load_get_version():
    spec = importlib.util.spec_from_file_location('get_version', ROOT / '.github' / 'workflows' / 'get_version.py')
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_dockerfile_version_is_project_version():
    assert load_get_version().dockerfile_version(ROOT / 'Dockerfile') == project_version()


def test_image_python_is_python_version():
    """The image runs the Python the tests run on, so it gets the same packages from uv.lock."""
    match = re.search(r'^FROM python:(\S+?)-', (ROOT / 'Dockerfile').read_text(), re.MULTILINE)
    assert match, 'no python base image in the Dockerfile'
    assert match.group(1) == (ROOT / '.python-version').read_text().strip()


def test_default_cpg_container_is_this_version():
    match = re.search(r"^\s*cpg_container\s*=\s*'([^']+)'", (ROOT / 'nextflow.config').read_text(), re.MULTILINE)
    assert match, 'no cpg_container default in nextflow.config'
    image, tag = match.group(1).rsplit(':', 1)
    assert image == 'australia-southeast1-docker.pkg.dev/cpg-common/images/nf-mitoreport'
    assert re.fullmatch(rf'{re.escape(project_version())}-\d+', tag)


def test_next_tag():
    next_tag = load_get_version().next_tag
    assert next_tag('0.1.0', []) == '0.1.0-1'
    # only this version's numbered tags count
    assert next_tag('0.1.0', ['0.1.0-1', '0.1.0-3', '0.1.1-7', '0.1.0', 'latest', '10.1.0-9']) == '0.1.0-4'
