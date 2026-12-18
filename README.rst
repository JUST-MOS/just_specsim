JUST spectral simulations
=========================

`简体中文 <README_zh.rst>`__

Simulate a galaxy spectrum for the Jiaotong University Spectroscopic Telescope (JUST), or investigate how often Redrock recovers a reference redshift at a given exposure time.

Choose a workflow
-----------------

* `Generate one mock observation <doc/guide.rst>`__. Select a DESI Bright Galaxy Survey (BGS) template by rest-frame absolute magnitude and colour. Use JUST ETC to add the instrument response and noise and export a Redrock-compatible FITS file.
* `Generate a catalog and attach fit results <doc/api.rst>`__. Pin the template file and checksum, set the total DECam r magnitude and derive random seeds by target ID. Keep failed simulations and missing fits in the parent sample.
* `Reproduce the Lenghu BGS study <research/lenghu_bgs/README.md>`__. Simulate FastSpecFit models of DESI EDR galaxies under two model skies and fit their redshifts. The full pilot needs the group archive on Gravity.
* `Explore the results <research/lenghu_bgs/results/README.md>`__. The public tables contain the individual outcomes, recovery curves and exposure thresholds for both fiber models.

Install the package
-------------------

Clone the repository in an isolated Python 3.10 or later environment and install the package.

.. code-block:: sh

    git clone https://github.com/JUST-MOS/just_specsim.git
    cd just_specsim
    python -m pip install -e .

See the `0.2.0 changes <doc/changes.rst>`__ for the new BGS catalog, default zenith angle and compatibility with JUST ETC v1.2.1. The BGS template library is downloaded separately.

To run the source tests, install ``python -m pip install -e ".[test]"`` and run ``python -m pytest py/just_specsim/test research/lenghu_bgs/test_workflow.py``. After installing JUST ETC v1.2.1, run ``python -m pytest example/test_etc_bridge.py``.

Quick start: verify the published tables
----------------------------------------

From the repository root, recompute the recovery statistics using the bundled tables.

.. code-block:: sh

    python -m pip install numpy scipy pandas
    python research/lenghu_bgs/verify_results.py

A successful check reports 52 curves and eight thresholds. For spectrum generation, follow the installation and template setup in the user guide above.

License
-------

`BSD-3-Clause <LICENSE.rst>`__ applies to the project. The bundled Tractor DR9.4 reference code carries its own `GPLv2 <research/lenghu_bgs/frozen_code/high_sersic_legacy_20261121/reference/tractor_dr9_4/LICENSE>`__.
