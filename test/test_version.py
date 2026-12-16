"""
[project].version in pyproject.toml is the single source of truth, bumped with `uv version --bump <part>`.
nextflow.config can't read it, so its container tag is the one hand-edited copy - this catches a bump that missed it.
"""

import re
import tomllib
from pathlib import Path

from talos.version import __version__

ROOT = Path(__file__).parent.parent


def test_installed_version_matches_pyproject():
    with (ROOT / 'pyproject.toml').open('rb') as handle:
        assert __version__ == tomllib.load(handle)['project']['version']


def test_nextflow_container_tag_matches_version():
    match = re.search(r"^\s*container\s*=\s*'talos:([^']+)'", (ROOT / 'nextflow.config').read_text(), re.MULTILINE)
    assert match, 'no talos container line found in nextflow.config'
    assert match.group(1) == __version__
