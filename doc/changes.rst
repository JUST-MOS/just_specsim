Project history
===============

0.2.0
-----

* Test the installed wheel and the JUST ETC v1.2.1 example on GitHub Actions.
* Stop installing the unused DESI skeleton command ``template_main_script``.
* Pin BGS libraries by file, version labels and SHA-256. Install line data with the package.
* Derive seeds per TARGETID and normalize AB magnitudes on the final grid.
  Keep failed simulations and missing fits in the parent catalog.
* Use JUST ETC v1.2.1 in the single-target example. Preserve invalid model masks
  and record the sky model. The example zenith angle changes from 45° to
  about 33.56°. See the :doc:`guide`.

2026-11-27
----------

Merged the Lenghu BGS research workflow, including a portable simulation and
Redrock driver, archived recovery tables and an independent result verifier.

2026-09-14
----------

Added the single-object JUST ETC example. It takes a BGS template selected
by SpectrumMaker and writes a simulated observation for Redrock.
