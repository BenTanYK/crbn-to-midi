import pathlib
from collections.abc import Iterator

import pytest


@pytest.fixture
def tmp_cwd(tmp_path, monkeypatch) -> Iterator[pathlib.Path]:
    monkeypatch.chdir(tmp_path)
    yield tmp_path


@pytest.fixture()
def test_data_dir() -> pathlib.Path:
    return pathlib.Path(__file__).parent / "data"
