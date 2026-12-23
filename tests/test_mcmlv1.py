"""Tests of reading files from version 1 of MCML."""

from io import StringIO

import matplotlib.pyplot as plt
import numpy as np
import pytest

from mcmlpy import MCMLV1

LAYERS = """
3					# Number of layers
#n	mua	mus	g	d	# One line for each layer
1					# n for medium above
1.5	0	0	0	0.1	# layer 1
1.4	0.1	9.9	0	1	# layer 2
1.5	0	0	0	0.1	# layer 3
1.2					# n for medium below
"""


def ring_areas(run):
    """Area of each radial bin."""
    return np.pi * np.diff((np.arange(len(run.r) + 1) * run.dr) ** 2)


def test_read_layers():
    """Layers are converted to mm."""
    run = MCMLV1()
    run.read_layers(StringIO(LAYERS))
    assert run.num_layers == 3
    assert (run.n_above, run.n_below) == (1, 1.2)
    assert run.n.tolist() == [1.5, 1.4, 1.5]
    assert run.mu_a == pytest.approx([0, 0.01, 0])
    assert run.mu_s == pytest.approx([0, 0.99, 0])
    assert run.g.tolist() == [0, 0, 0]
    assert run.d == pytest.approx([1, 10, 1])


def test_header(load):
    """Totals and the size of the grid match the file."""
    run = load(MCMLV1, "mc-lost-v1-3.mco")
    assert run.photons == 5000000
    assert (run.ndz, run.ndr, run.nda) == (25, 1001, 1)
    assert (run.dz, run.dr) == pytest.approx((0.2, 0.02))
    assert (run.Rsp, run.Ru, run.Rd) == (0.0410959, 0.0410959, 0.58234)
    assert (run.absorbed, run.Td, run.Tu) == (0.274973, 0.10159, 0)
    assert run.Rt == pytest.approx(0.6234359)
    assert run.Tt == 0.10159


def test_shapes(load):
    """All arrays match r and z."""
    run = load(MCMLV1, "angles-v1.mco")
    assert (len(run.r), len(run.z)) == (29, 19)
    assert (run.Rdr.shape, run.Ttr.shape, run.Az.shape) == ((29,), (29,), (19,))
    assert (run.Rda.shape, run.Tta.shape) == ((6,), (6,))
    assert (run.Rdra.shape, run.Ttra.shape) == ((6, 29), (6, 29))
    assert run.Arz.shape == (19, 29)


def test_arrays_are_consistent(load):
    """The two-dimensional arrays add up to the one-dimensional arrays."""
    run = load(MCMLV1, "angles-v1.mco")
    da = np.pi / 2 / run.nda
    angle = (np.arange(run.nda) + 0.5) * da
    solid_angle = 4 * np.pi * np.sin(angle) * np.sin(da / 2)
    assert (run.Rdra.T * solid_angle * np.cos(angle)).sum(axis=1) == pytest.approx(run.Rdr, rel=1e-4)
    assert (run.Ttra.T * solid_angle * np.cos(angle)).sum(axis=1) == pytest.approx(run.Ttr, rel=1e-4)
    # light absorbed beyond the grid is in Az
    absorbed = (run.Arz * ring_areas(run)).sum(axis=1)
    assert np.all(absorbed <= run.Az * 1.0001)
    assert absorbed[:5] == pytest.approx(run.Az[:5], rel=0.1)


def test_fluence(load):
    """The fluence rate uses the absorption of each layer."""
    run = load(MCMLV1, "angles-v1.mco")
    fluence = run.fluence()
    assert fluence[:5] == pytest.approx(run.Arz[:5] / 0.1)  # 1 mm at 0.1/mm
    assert fluence[5:] == pytest.approx(run.Arz[5:] / 0.02)


def test_fluence_without_absorption(load):
    """The fluence rate in glass is unknown."""
    fluence = load(MCMLV1, "mc-lost-v1-3.mco").fluence()
    assert np.isnan(fluence[:5]).all()
    assert np.isfinite(fluence[5:]).all()


def test_read_twice(load, data):
    """A second file replaces the first."""
    run = load(MCMLV1, "mc-lost-v1-3.mco")
    run.init_from_file(data / "mc-lost-v1-1.mco")
    assert run.num_layers == len(run.n) == 1
    assert len(run.z) == 1
    assert len(run.Az) == 1


def test_no_arrays(data, tmp_path):
    """A file with only the totals can be read."""
    text = (data / "angles-v1.mco").read_text(encoding="utf-8")
    path = tmp_path / "totals.mco"
    path.write_text(text[: text.index("A_l #")], encoding="utf-8")
    run = MCMLV1()
    run.init_from_file(path)
    assert run.Rd > 0
    assert len(run.Rdr) == len(run.Arz) == 0


def test_print_and_plot(load):
    """The description has every layer."""
    run = load(MCMLV1, "mc-lost-v1-3.mco")
    assert "layer 3:\n    n=1.500 mu_a=0.00 mm⁻¹ mu_s=0.00 mm⁻¹ g=0.00 d=1.00 mm\nbelow:" in str(run)
    run.plot_transmittance()
    assert plt.gca().get_ylabel() == "Transmitted Excitance (W/mm²)"
    assert len(plt.gca().texts) == 3
