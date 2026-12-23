"""Settings and sample files for all tests."""

from pathlib import Path

import matplotlib
import matplotlib.pyplot as plt
import pytest

matplotlib.use("Agg")

DATA = Path(__file__).resolve().parent.parent / "docs" / "data"


@pytest.fixture
def load():
    """Return a function that reads a sample file."""

    def _load(reader, name):
        run = reader()
        run.init_from_file(DATA / name)
        return run

    return _load


@pytest.fixture
def data():
    """Return the folder with the sample files."""
    return DATA


@pytest.fixture(autouse=True)
def close_figures():
    """Close every figure after each test."""
    yield
    plt.close("all")
