"""Tests of the code shared by all readers."""

from io import StringIO

import matplotlib.pyplot as plt
import numpy as np
import pytest

from mcmlpy import MCML, MCMLV1, MCMLV2, MCSub, read_N_floats, read_next_line, skip_to_line_after

READERS = [MCMLV1, MCMLV2, MCSub]


def test_read_next_line():
    """Comments, blank lines, and extra spaces are skipped, and the end of the file is an error."""
    file = StringIO("# comment\n\n  a \t b   # more\nc")
    assert read_next_line(file) == "a b"
    assert read_next_line(file) == "c"
    with pytest.raises(ValueError, match="end of file"):
        read_next_line(file)


def test_read_N_floats():
    """Numbers may be on several lines."""
    file = StringIO("1 2\n3 # comment\n\n4\n5")
    assert read_N_floats(file, 4).tolist() == [1, 2, 3, 4]
    with pytest.raises(ValueError, match="end of file"):
        read_N_floats(file, 2)


def test_skip_to_line_after():
    """Only whole words outside comments match."""
    text = "# Rd_r\nRd_ra x\nRd_r list\nfirst\nRd_r # again\nsecond\n"
    file = StringIO(text)
    assert skip_to_line_after(file, "Rd_r")
    assert file.readline() == "first\n"
    assert skip_to_line_after(file, "Rd_r", occurrence=2)
    assert file.readline() == "second\n"
    assert not skip_to_line_after(file, "Rd_r", occurrence=3)


def test_bin_centers():
    """The first radial bin is a disk centered at 0, and the last bins are left out."""
    run = MCML()
    run.set_grid(ndz=4, ndr=5, dz_cm=0.1, dr_cm=0.2)
    assert run.z == pytest.approx([0.5, 1.5, 2.5])
    assert run.r == pytest.approx([0, 3, 5, 7])


def test_one_bin():
    """A single bin is kept."""
    run = MCML()
    run.set_grid(ndz=1, ndr=1, dz_cm=0.1, dr_cm=0.2)
    assert run.z == pytest.approx([0.5])
    assert run.r == pytest.approx([0])


def test_base_class(data):
    """The base class describes and plots nothing, and cannot read a file."""
    run = MCML()
    assert "photons       = 0" in str(run)
    run.add_plot_text()
    with pytest.raises(NotImplementedError):
        run.init_from_file(data / "sample2.mco")


@pytest.mark.parametrize("reader", READERS)
def test_empty(reader, capsys):
    """An object without data can be printed, and plots only give a message."""
    run = reader()
    assert "photons" in str(run)
    assert len(run.fluence()) == 0
    for plot in (run.plot_reflectance, run.plot_transmittance, run.plot_fluence, run.plot_1D_z_fluence):
        plot()
        assert "No valid" in capsys.readouterr().out
    assert not plt.get_fignums()


@pytest.mark.parametrize("reader", READERS)
def test_missing_file(reader):
    """A missing file is an error."""
    with pytest.raises(FileNotFoundError):
        reader().init_from_file("no-such-file.mco")


@pytest.mark.parametrize("reader, name", [(MCMLV1, "sample2.mco"), (MCMLV2, "mc-lost-v1-1.mco")])
def test_wrong_version(reader, name, load):
    """The wrong version of a file is an error."""
    with pytest.raises(ValueError, match="does not start with"):
        load(reader, name)


def test_mcsub_wrong_format(load):
    """A file from another program is an error."""
    with pytest.raises(ValueError, match="MCSub cannot read"):
        load(MCSub, "sample2.mco")


@pytest.mark.parametrize("reader, name", [(MCMLV1, "angles-v1.mco"), (MCMLV2, "sample2.mco"), (MCSub, "mcOUT1.dat")])
@pytest.mark.parametrize("fraction", [0.02, 0.3, 0.7])
def test_truncated_file(reader, name, fraction, data, tmp_path):
    """A file that ends in the middle of its data is an error, and leaves no partial data."""
    text = (data / name).read_text(encoding="utf-8")
    path = tmp_path / name
    path.write_text(text[: int(fraction * len(text))], encoding="utf-8")
    run = reader()
    with pytest.raises(ValueError, match="cannot read"):
        run.init_from_file(path)
    assert run.photons == 0
    assert len(run.r) == 0


@pytest.mark.parametrize(
    "reader, name, section",
    [
        (MCMLV1, "angles-v1.mco", "InParm"),
        (MCMLV1, "angles-v1.mco", "RAT"),
        (MCMLV2, "sample2.mco", "mcmli2.0"),
        (MCMLV2, "sample2.mco", "RAT"),
    ],
)
def test_missing_section(reader, name, section, data, tmp_path):
    """Files need the input parameters and the totals."""
    lines = (data / name).read_text(encoding="utf-8").splitlines(keepends=True)
    path = tmp_path / name
    path.write_text("".join(x for x in lines if not x.startswith(section)), encoding="utf-8")
    with pytest.raises(ValueError, match=f"no {section} section"):
        reader().init_from_file(path)


def test_plot_reflectance(load):
    """The plot is symmetric, with one point at the center."""
    run = load(MCMLV2, "sample2.mco")
    run.plot_reflectance()
    x, y = plt.gca().lines[0].get_data()
    assert len(x) == 2 * len(run.r) - 1
    assert np.count_nonzero(x == 0) == 1
    assert np.all(np.diff(x) > 0)
    assert y[x == 0] == run.Rdr[0]
    assert y == pytest.approx(y[::-1])


def test_plot_fluence_edges(load):
    """The image ends at the edges of the bins, and layers without absorption are masked."""
    run = load(MCMLV1, "mc-lost-v1-3.mco")
    run.plot_fluence()
    axes = plt.gcf().axes
    image = axes[0].images[0]
    assert image.get_extent() == pytest.approx([-20, 20, 4.8, 0])
    assert image.get_array().mask[:5].all()  # glass
    assert not image.get_array().mask[5, 990:1010].any()
    label = axes[1].yaxis.get_major_formatter()
    assert label(-3, 0) == "$10^{-3}$"


def test_plot_fluence_one_column(load):
    """One column is plotted against depth."""
    run = load(MCMLV2, "sample2.mco")
    run.r = run.r[:1]
    run.Arz = run.Arz[:, :1]
    run.plot_fluence()
    x, y = plt.gca().lines[0].get_data()
    assert x == pytest.approx(run.z)
    assert y == pytest.approx(run.fluence()[:, 0])


def test_plot_fluence_one_row(load, capsys):
    """One row cannot be shown as an image."""
    load(MCMLV1, "mc-lost-v1-1.mco").plot_fluence()
    assert "only has one row" in capsys.readouterr().out
