"""Tests of reading files from version 2 of MCML."""

from io import StringIO

import matplotlib.pyplot as plt
import numpy as np
import pytest

from mcmlpy import MCMLV2

LAYERS = """# Specify media
#	name		n	mua	mus	g
	air 		1	0	0	0
	water 		1.33	0	0	0
	tissue_1 	1.37	1	100	0.9
	tissue_2 	1.37	1	10	0
	tissue_3 	1.37	2	10	0.7
end #of media

# Specify data for run 1
sample2.mco 	A			# output file name, format.

# 	medium 		thickness
	air
	tissue_1 	0.1
	tissue_2 	0.1
	tissue_3 	0.2
	water
end #of layers
"""


def test_read_layers():
    """Layers are converted to mm."""
    run = MCMLV2()
    run.read_layers(StringIO(LAYERS))
    assert run.num_layers == 5
    assert run.layer_name == ["air", "tissue_1", "tissue_2", "tissue_3", "water"]
    assert run.d == pytest.approx([np.inf, 1, 1, 2, np.inf])
    assert run.mu_a == pytest.approx([0, 0.1, 0.1, 0.2, 0])
    assert run.mu_s == pytest.approx([0, 10, 1, 1, 0])
    assert run.g.tolist() == [0, 0.9, 0, 0.7, 0]
    assert run.n.tolist() == [1, 1.37, 1.37, 1.37, 1.33]
    assert (run.n_above, run.n_below) == (1, 1.33)


def test_header(load):
    """Totals and the size of the grid match the file."""
    run = load(MCMLV2, "mc-lost-v2-3.mco")
    assert run.photons == 5000000
    assert (run.source_type, run.source_depth) == ("pencil", 0)
    assert (run.ndz, run.ndr, run.nda) == (1, 1001, 1)
    assert (run.dz, run.dr, run.dt) == pytest.approx((0.2, 0.02, 0.1))
    assert (run.Rsp, run.Ru, run.Rd) == (0.04, 0.0410892, 0.581657)
    assert (run.absorbed, run.Tu, run.Td) == (0.275055, 4.2432e-05, 0.102157)
    # reflection includes the specular reflection once
    assert run.Rt + run.Tt + run.absorbed == pytest.approx(1, abs=2e-6)


def test_values_and_shapes(load):
    """Values are converted to mm, and all arrays match r and z."""
    run = load(MCMLV2, "sample2.mco")
    assert (len(run.r), len(run.z)) == (49, 39)
    assert run.Arz.shape == (39, 49)
    assert run.Arz[:3, 0] == pytest.approx([1.335, 2.3344, 2.2336])  # the file has depth varying first
    assert run.Abz[:2] == pytest.approx([0.061293, 0.022372])
    assert (len(run.Rdr), len(run.Ttr), len(run.Tdr)) == (49, 49, 49)


def test_fluence(load):
    """The fluence rate uses the absorption of each layer, and has the unscattered light at the center."""
    run = load(MCMLV2, "sample2.mco")
    fluence = run.fluence()
    assert fluence[:20, 1:] == pytest.approx(run.Arz[:20, 1:] / 0.1)
    assert fluence[20:, 1:] == pytest.approx(run.Arz[20:, 1:] / 0.2)
    assert fluence[0, 0] == pytest.approx((1.335 + 0.061293 / (np.pi * 0.1**2)) / 0.1)
    assert run.Arz[0, 0] == pytest.approx(1.335)  # not changed


def test_angles(load, data):
    """Arrays of angles have a row for each angle, and agree with the totals."""
    run = load(MCMLV2, "angles-v2-ra.mco")
    assert run.Rdra.shape == run.Tdra.shape == run.Ttra.shape == (6, 29)
    text = (data / "angles-v2-ra.mco").read_text(encoding="utf-8")
    first_row = [float(x) for x in text.split("\nRd_ra\n")[1].split()[:6]]
    assert run.Rdra[:, 0] == pytest.approx([x / 100 for x in first_row])
    run = load(MCMLV2, "angles-v2-a.mco")
    assert (len(run.Az), len(run.Rda), len(run.Tda), len(run.Tta)) == (19, 6, 6, 6)
    da = np.pi / 2 / run.nda
    angle = (np.arange(run.nda) + 0.5) * da
    solid_angle = 4 * np.pi * np.sin(angle) * np.sin(da / 2)
    assert (run.Rda * solid_angle * np.cos(angle)).sum() == pytest.approx(run.Rd, rel=0.01)
    assert (run.Tda * solid_angle * np.cos(angle)).sum() == pytest.approx(run.Td, rel=0.01)


def test_print_and_plot(load):
    """The description has every layer."""
    run = load(MCMLV2, "mc-lost-v2-3.mco")
    text = str(run)
    assert "photons       = 5000000" in text
    assert "layer 1: air\n    n=1.000 µa=0.00mm⁻¹ µs=0.00mm⁻¹ g=0.00 d=infinite\n" in text
    assert "layer 3: polyurethane\n    n=1.400 µa=0.01mm⁻¹ µs=0.99mm⁻¹ g=0.00 d=10.00mm\n" in text
    run.plot_transmittance()
    assert len(plt.gca().texts) == 5
