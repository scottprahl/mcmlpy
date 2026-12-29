.. |test-badge| image:: https://github.com/scottprahl/mcmlpy/actions/workflows/test.yaml/badge.svg
   :target: https://github.com/scottprahl/mcmlpy/actions/workflows/test.yaml
   :alt: Testing

.. |coverage-badge| image:: https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/scottprahl/mcmlpy/main/.github/coverage.json
   :target: https://github.com/scottprahl/mcmlpy/blob/main/.github/coverage.json
   :alt: Coverage

.. |pypi-badge| image:: https://img.shields.io/pypi/v/mcmlpy?color=4c1
   :target: https://pypi.org/project/mcmlpy/
   :alt: PyPI

.. |pyversions-badge| image:: https://img.shields.io/pypi/pyversions/mcmlpy?color=4c1
   :target: https://pypi.org/project/mcmlpy/
   :alt: Python versions

.. |conda-badge| image:: https://img.shields.io/conda/vn/conda-forge/mcmlpy?label=conda&color=4c1
   :target: https://github.com/conda-forge/mcmlpy-feedstock
   :alt: Conda

.. |downloads-badge| image:: https://img.shields.io/pypi/dm/mcmlpy?color=4c1
   :target: https://pypi.org/project/mcmlpy/
   :alt: Downloads

.. |license-badge| image:: https://img.shields.io/github/license/scottprahl/mcmlpy?color=4c1
   :target: https://github.com/scottprahl/mcmlpy/blob/main/LICENSE.txt
   :alt: License

.. |readthedocs-badge| image:: https://readthedocs.org/projects/mcmlpy/badge
   :target: https://mcmlpy.readthedocs.io
   :alt: Docs

.. |doi-badge| image:: https://img.shields.io/badge/DOI-not%20assigned-4c1
   :target: https://github.com/scottprahl/mcmlpy/blob/main/CITATION.cff
   :alt: DOI

.. |lite-badge| image:: https://img.shields.io/badge/try-JupyterLite-4c1.svg
   :target: https://scottprahl.github.io/mcmlpy/
   :alt: Try JupyterLite


mcmlpy
======

=================  =====================================================================
**Testing**        |test-badge| |coverage-badge|
**Package**        |pypi-badge| |conda-badge| |pyversions-badge| |downloads-badge|
**Documentation**  |readthedocs-badge| |doi-badge| |license-badge|
**Explore**        |lite-badge|
=================  =====================================================================

``mcmlpy`` reads and plots the output files of three Monte Carlo programs for light transport
in tissue and other scattering materials:

* ``MCMLV1`` reads ``.mco`` files from version 1 of `MCML <https://github.com/scottprahl/mcml>`_
* ``MCMLV2`` reads ``.mco`` files from version 2 of MCML
* ``MCSub`` reads files from ``mcsub``

The programs use centimeters.  Everything is converted to millimeters when it is read.

Usage
-----

Plot the fluence rate in a sample with three layers.  This file is in ``docs/data``:

.. code-block:: python

    import matplotlib.pyplot as plt
    from mcmlpy import MCMLV2

    run = MCMLV2()
    run.init_from_file("docs/data/sample2.mco")
    run.plot_fluence(min_val=1e-4)
    plt.show()

.. image:: docs/images/fluence.png
   :alt: Fluence rate in a sample with three layers

The reflectance, transmittance, and absorption are attributes:

.. code-block:: python

    print(run)                       # summary of the sample and the results
    print(run.Rt, run.Tt)            # total reflectance and transmittance
    radius, reflected = run.r, run.Rdr      # mm and 1/mm²
    depth, fluence = run.z, run.fluence()   # mm and W/mm² for 1W of incident light

The first radial bin is a disk with its center at 0.  The others are rings, so their centers
are at 1.5, 2.5, 3.5, ... times the bin size ``dr``.  Depths are at the center of each layer
of bins: 0.5, 1.5, 2.5, ... times ``dz``.

For more examples, see <https://mcmlpy.readthedocs.io>

Installation
------------

.. code-block:: bash

    pip install mcmlpy

Citation
--------

If you use ``mcmlpy`` in academic, instructional, or applied technical work, please cite:

Prahl, S. (2026). *mcmlpy: Read and plot output files from the MCML and mcsub Monte Carlo programs* (Version 0.5.0) [Computer software]. https://github.com/scottprahl/mcmlpy

BibTeX
~~~~~~

.. code-block:: bibtex

   @software{mcmlpy_prahl_2026,
     author    = {Scott Prahl},
     title     = {mcmlpy: Read and plot output files from the MCML and mcsub Monte Carlo programs},
     year      = {2026},
     version   = {0.5.0},
     url       = {https://github.com/scottprahl/mcmlpy}
   }

License
-------

``mcmlpy`` is licensed under the terms of the MIT license.
