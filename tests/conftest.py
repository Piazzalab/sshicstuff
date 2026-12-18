"""Shared fixtures: the synthetic sample of sample_data.py, built once per test run."""

import shutil
from pathlib import Path

import pytest

from sample_data import Sample, build_sample


@pytest.fixture(scope="session")
def sample(tmp_path_factory) -> Sample:
    """The synthetic sample. Read-only: copy the cool (see `cool_copy`) before balancing it."""
    return build_sample(tmp_path_factory.mktemp("inputs"))


@pytest.fixture
def cool_copy(sample, tmp_path) -> Path:
    """A private copy of the sample cool, for the steps that write into it (ICE balancing)."""
    return Path(shutil.copy(sample.cool, tmp_path / "sample.cool"))
