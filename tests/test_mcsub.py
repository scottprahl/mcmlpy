"""Tests of reading files from mcsub."""

import matplotlib.pyplot as plt
import numpy as np
import pytest

from mcmlpy import MCSub


def test_read_file(load):
    """Everything is converted to mm."""
    run = load(MCSub, "mcOUT1.dat")
    assert run.photons == 1000000
    assert (run.mu_a[0], run.mu_s[0], run.g[0], run.n[0], run.n_above) == (5, 0.0001, 0, 1.5, 1)
    assert (run.mcflag, run.beam_radius) == (0, 2)
    assert (run.ndr, run.ndz, run.dr, run.dz) == pytest.approx((21, 101, 0.25, 0.05))
    assert (run.Ru, run.absorbed, run.Rd) == (0.04, 0.959999, 1.038139e-06)
    assert run.r[:3] == pytest.approx([0, 0.375, 0.625])
    assert run.z[:3] == pytest.approx([0.025, 0.075, 0.125])
    assert len(run.r) == len(run.Rdr) == 20
    assert run.Rdr[0] == pytest.approx(8.311619891528e-08)
    assert run.fluence().shape == (100, 20)
    assert run.fluence()[1, 0] == pytest.approx(0.05164979)


def test_absorbed(load):
    """The fluence rate times the absorption adds up to the absorbed light."""
    run = load(MCSub, "mcOUT1.dat")
    areas = np.pi * np.diff((np.arange(21) * run.dr) ** 2)
    assert (run.fluence() * areas).sum() * run.dz * run.mu_a[0] == pytest.approx(run.absorbed, rel=1e-4)


def test_wrong_size(data, tmp_path):
    """The table must have the number of rows in the header."""
    lines = (data / "mcOUT1.dat").read_text(encoding="utf-8").splitlines(keepends=True)
    path = tmp_path / "short.dat"
    path.write_text("".join(lines[:-3]), encoding="utf-8")
    with pytest.raises(ValueError, match="expected 101 depths"):
        MCSub().init_from_file(path)


def test_known_values():
    """An object can be made from known values."""
    run = MCSub(mu_a=0.1, rbins=3, zbins=2, dr=1, dz=2, refl=[3, 2], fluence=[[5, 4]], r_specular=0.1, escaping=0.2)
    assert run.r == pytest.approx([0, 1.5])
    assert run.z == pytest.approx([1])
    assert run.Rt == pytest.approx(0.3)
    assert run.fluence().tolist() == [[5, 4]]
    run = MCSub(fluence=[[5, 4]], refl=[1, 2], z=[7], r=[8, 9])
    assert (run.z.tolist(), run.r.tolist()) == ([7], [8, 9])


@pytest.mark.parametrize("mcflag, text", [(0, "flat top"), (1, "Gaussian 1/e²   focus"), (2, "isotropic source")])
def test_print(mcflag, text):
    """The type of beam is described."""
    assert text in str(MCSub(mcflag=mcflag))


def test_plots(load):
    """The properties are on every plot."""
    run = load(MCSub, "mcOUT1.dat")
    for plot in (run.plot_reflectance, run.plot_fluence, run.plot_1D_z_fluence):
        plot()
        assert sum(len(ax.texts) for ax in plt.gcf().axes) == 5
