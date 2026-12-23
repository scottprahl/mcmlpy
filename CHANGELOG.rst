Changelog
=========

0.5.0 (unreleased)
------------------
First release on PyPI.  Changes from the code on GitHub since 2024:

* ``plot_fluence()`` and ``plot_1D_z_fluence()`` show the fluence rate for MCML files, not the absorbed light
* add ``fluence()``, the fluence rate for each depth and radius
* ``r`` and ``z`` are the centers of the bins, and the first ``r`` is 0 because that bin is a disk
* ``Arz``, ``Rdra``, and ``Ttra`` leave out the last bins, like the other arrays, so they match ``r`` and ``z``
* ``Ttra`` and ``Tdra`` have a row for each angle and a column for each radius, like ``Rdra``
* ``Arz`` keeps zeros instead of replacing them with a small number
* a file that is missing, unrecognized, or cut off in the middle of its data raises an error instead of printing a message
* ``MCMLV2`` reads the number of photons, which was always 0
* ``MCMLV2`` reads the absorption of unscattered light as ``Abz``, and includes it in the fluence rate
* ``MCMLV2`` puts transmission in ``Ttr``, ``Tta``, and ``Ttra`` too, so ``plot_transmittance()`` works
* ``source_depth`` is in mm
* fix ``plot_1D_z_fluence()``, which always failed
* fix ``print()`` of an empty ``MCMLV2``
* fix extra layers when a second file is read into the same ``MCMLV1``
* fix an endless loop when a version 2 file is incomplete
* keep the values when there is only one bin, for example ``Az`` for a single depth
* ``plot_fluence()`` no longer calls ``plt.show()``, like the other plots
* remove ``read_float()``
* require Python 3.11 or later
* add documentation, JupyterLite, and tests of every line
