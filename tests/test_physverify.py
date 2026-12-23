"""Physics checks of mcmlpy against formulas and against the program conv, not against stored mcmlpy output.

* Order of accuracy: MCML records averages over bins.  A file is written with the exact averages of a
  known function, and what mcmlpy reads must approach that function at `r` and `z` as h^2.  Positions
  at the edge of the bins, or wrong units, fail.
* Beer-Lambert law: transmission, absorption, and fluence rate without scattering.
* Fresnel reflection at normal incidence, with all the reflections inside a glass slide.
* conv, a separate program that convolves MCML results with a flat beam.

A Monte Carlo result p from N photons has a standard error of at most sqrt(p (1-p) / N).
"""

import numpy as np
import pytest

from mcmlpy import MCMLV1, MCMLV2, MCSub

physverify = pytest.importorskip("physverify")

SIGMAS = 4


def standard_error(p, photons):
    """Largest standard error of a fraction of the photons."""
    return np.sqrt(p * (1 - p) / photons)


def fresnel(n_1, n_2):
    """Reflection at normal incidence."""
    return ((n_1 - n_2) / (n_1 + n_2)) ** 2


def write_v1(path, bins, mu_a_cm=2.0, size_cm=1.0):
    """
    Write a file with exact bin averages of exp(-r^2) exp(-mu_a z), with r and z in cm.

    The fluence rate in W/cm^2 is that function, and the reflectance in 1/cm^2 is exp(-r^2).
    There is one more bin in each direction, because mcmlpy leaves out the last.
    """
    h = size_cm / bins
    edges = np.arange(bins + 2) * h
    radial = -np.diff(np.exp(-(edges**2))) / np.diff(edges**2)
    axial = -np.diff(np.exp(-mu_a_cm * edges)) / (mu_a_cm * h)
    absorbed = mu_a_cm * np.outer(radial, axial)
    numbers = "\n".join
    path.write_text(
        f"A1\nInParm\nexact.mco A\n1000\n{h!r} {h!r}\n{bins + 1} {bins + 1} 1\n1\n1.0\n"
        f"1.0 {mu_a_cm} 0 0 10\n1.0\nRAT\n0\n0\n0\n0\n"
        "Rd_r\n" + numbers(repr(float(x)) for x in radial) + "\n"
        "A_rz\n" + numbers(repr(float(x)) for x in absorbed.ravel()) + "\n",
        encoding="utf-8",
    )


@pytest.mark.parametrize("quantity", ["reflectance", "fluence"])
def test_order_of_bin_positions(quantity, tmp_path):
    """Values read at r and z approach the exact function as h^2."""
    steps, errors = [], []
    for bins in (8, 16, 32, 64):
        path = tmp_path / f"{bins}.mco"
        write_v1(path, bins)
        run = MCMLV1()
        run.init_from_file(path)
        r, z = run.r / 10, run.z / 10  # cm
        if quantity == "reflectance":
            read, exact = run.Rdr, np.exp(-(r**2))
        else:
            read, exact = run.fluence(), np.outer(np.exp(-2 * z), np.exp(-(r**2)))
        steps.append(run.dr)
        errors.append(np.abs(100 * read - exact).max())  # mm^-2 to cm^-2
    result = physverify.check_order(steps, errors, 2)
    assert result.status == "PASS", result.message


@pytest.mark.parametrize("reader, name", [(MCMLV1, "mc-lost-v1-0.mco"), (MCMLV2, "mc-lost-v2-0.mco")])
def test_beer_lambert_totals(reader, name, load):
    """A sample that only absorbs transmits exp(-mu_a d)."""
    run = load(reader, name)
    expected = np.exp(-run.mu_a.max() * run.d[np.isfinite(run.d)].sum())
    error = SIGMAS * standard_error(expected, run.photons)
    assert run.Tt == pytest.approx(expected, abs=error)
    assert run.absorbed == pytest.approx(1 - expected, abs=error)
    assert run.Rt == 0


def test_unscattered_absorption(load):
    """Unscattered light in version 2 is absorbed as mu_a (1-R) exp(-mu_t z)."""
    run = load(MCMLV2, "sample2.mco")
    mu_a, mu_t = run.mu_a[1], run.mu_a[1] + run.mu_s[1]
    edges = np.arange(5) * run.dz  # in the first layer
    interacting = -(1 - fresnel(1, 1.37)) * np.diff(np.exp(-mu_t * edges))
    error = SIGMAS * mu_a / mu_t * standard_error(interacting, run.photons) / run.dz
    assert np.all(np.abs(run.Abz[:4] - mu_a / mu_t * interacting / run.dz) < error)


def test_mcsub_fluence(load):
    """The fluence rate in a flat beam without scattering is E_0 (1-R) exp(-mu_a z)."""
    run = load(MCSub, "mcOUT1.dat")
    inside = run.r + run.dr / 2 < run.beam_radius * 0.999
    mu_a = run.mu_a[0]
    edges = np.arange(21) * run.dz
    absorbed = -(1 - fresnel(1, run.n[0])) * np.diff(np.exp(-mu_a * edges))
    # average over the bins of the beam
    ring = np.pi * np.diff((np.arange(len(run.r) + 1) * run.dr) ** 2)[: inside.sum() + 1]
    fluence = (run.fluence()[:20, : inside.sum() + 1] * ring).sum(axis=1) / ring.sum()
    error = SIGMAS * standard_error(absorbed, run.photons)
    beam = np.pi * run.beam_radius**2
    assert ring.sum() == pytest.approx(beam)
    assert np.all(np.abs(fluence * beam * mu_a * run.dz - absorbed) < error)


@pytest.mark.parametrize("reader, name", [(MCMLV1, "mc-lost-v1-2.mco"), (MCMLV2, "mc-lost-v2-2.mco")])
def test_fresnel(reader, name, load):
    """Specular reflection from an index of 1.4."""
    assert load(reader, name).Rsp == pytest.approx(fresnel(1, 1.4), rel=1e-5)


def test_fresnel_slide(load):
    """Version 1 adds every reflection inside the glass slide on top."""
    r_1, r_2 = fresnel(1, 1.5), fresnel(1.5, 1.4)
    expected = r_1 + (1 - r_1) ** 2 * r_2 / (1 - r_1 * r_2)
    assert load(MCMLV1, "mc-lost-v1-3.mco").Rsp == pytest.approx(expected, rel=1e-5)


@pytest.mark.parametrize("reader, name", [(MCMLV1, "mc-lost-v1-3.mco"), (MCMLV2, "mc-lost-v2-3.mco")])
def test_energy(reader, name, load):
    """All the light is reflected, transmitted, or absorbed."""
    run = load(reader, name)
    assert run.Rt + run.Tt + run.absorbed == pytest.approx(1, abs=2e-6)


@pytest.mark.parametrize("i", [1, 2, 3])
def test_conv(i, load, data):
    """A flat beam gives at its center what a point beam gives, averaged over the area of the beam."""
    run = load(MCMLV2, f"mc-lost-v2-{i}.mco")
    r_cm, conv = np.genfromtxt(data / f"mc-lost-v2-{i}.Rdrc").T
    beam_bins = round(1.5 / run.dr)
    rings = np.pi * np.diff((np.arange(beam_bins + 1) * run.dr) ** 2)
    center = (run.Rdr[:beam_bins] * rings).sum() / rings.sum()
    assert r_cm[0] * 10 == pytest.approx(run.dr / 2)
    assert conv[0] / 100 == pytest.approx(center, rel=0.01)
