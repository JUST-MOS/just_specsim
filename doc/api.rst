BGS spectra and catalogs
========================

:doc:`中文版 <api_zh>` · :doc:`Worked examples <guide>`

Select the basis library
------------------------

.. code-block:: python

    from just_specsim import SpectrumMaker

    maker = SpectrumMaker(template_version="v2.3", header_version="v2.2")
    wave, flux, meta, objmeta = maker(
        z=[0.1, 0.2], Mr=[-21., -20.], color=[0.5, 0.6], seed=1,
        target_ids=[10001, 10002], apparent_magnitude=[19.5, 20.5])

Construct ``SpectrumMaker`` once to reuse the BGS library and nearest-neighbor
tree. Its keyword-only options default to ``None``.

* ``template_dir`` sets the search directory. Otherwise the reader uses
  ``DESI_BASIS_TEMPLATES`` or, in a source checkout, ``example/DESI_templates``
  under the repository root. Use absolute paths when moving between working
  directories.
* ``template_file`` selects an absolute path or a filename within that
  directory. If passing both a directory and a file, the file must be in that
  directory. With multiple matching files, specify a file or filename version.
  The reader never uses modification time to break a tie.
  For a symbolic link, the label comes from the link name and the digest
  identifies the contents of its target.
* ``template_version`` selects or verifies the label in
  ``bgs_templates_<version>.fits``. ``header_version`` separately verifies the
  primary FITS ``VERSION``. The example file has ``v2.3`` in its filename
  and ``v2.2`` in its header, so the reader emits a warning. Each supplied
  value must match its own field.
* ``template_sha256`` verifies the selected file against a 64-digit hexadecimal
  SHA-256 digest. Inspect ``maker.basis.path``, ``.version``, ``.header_version``
  and ``.sha256``. To check these without loading the spectra, call
  ``just_specsim.specio.resolve_basis_template("BGS", ...)`` with the same
  selection options.
* ``wave`` sets a custom, positive, strictly increasing one-dimensional
  observer-frame wavelength grid in Å.

Generate spectra
----------------

.. code-block:: text

    maker(z, Mr, color, seed=1, nocolorcuts=True, saveto=None, *,
          target_ids=None, apparent_magnitude=None, mag_filter="decam2014-r")

Supply scalar values or equal-length 1D arrays for redshift ``z``, absolute
r magnitude ``Mr`` and g−r colour ``color``. The latter two select a nearest
template at reference redshift 0.1. The default skips BGS colour cuts.

* Set ``apparent_magnitude`` to a total AB magnitude or one value per source.
  The code measures and normalizes the final broadened, resampled spectrum in
  the selected ``speclite`` filter. This mode defaults to 3200–11100 Å with
  0.2 Å spacing. The output must span the full filter. In all modes the
  redshifted basis must span the filter and the output grid. Insufficient
  coverage raises ``ValueError``.
* Omit ``apparent_magnitude`` to use the template's native DECam r prior and
  the legacy 3600–10000 Å grid unless ``wave`` is supplied. This mode skips
  the final synthetic photometry correction. Choosing a different filter
  requires an explicit apparent magnitude.
* ``seed`` is a nonnegative integer below 2³². With unique nonnegative int64
  ``target_ids``, ``just_specsim.maker.target_seeds(seed, target_ids)`` derives
  per-object seeds from the root seed and both halves of each ID. Reordering
  or splitting the input preserves the draws for a given target. Omit IDs to
  use zero-based row numbers and legacy ``seed + row``, also below 2³².
  Reordering then changes which draw a target receives.

The return order is ``wave, flux, meta, objmeta``.

* ``wave`` contains shared observed wavelengths in Å. ``flux`` is the total
  observed-frame flux density in 10⁻¹⁷ erg s⁻¹ cm⁻² Å⁻¹, before fiber losses.
  One target gives shape ``(nwave,)`` and multiple targets give ``(nobj, nwave)``.
* ``meta`` and ``objmeta`` are Astropy rows for one target or tables for a batch.
  Both contain ``TARGETID``. Compare the requested ``MR_TRUE`` and ``GR_TRUE``
  with ``MR_MODEL`` and ``GR_MODEL`` in ``meta``. It also records ``TEMPLATEID``,
  ``SEED``, ``NATIVE_R``, ``MAG``, ``MAGFILTER`` and, for explicit magnitudes,
  ``MAGCORR`` (the final multiplicative correction). ``BANDCOV`` flags whether the
  returned grid covers the full filter. It is false on the legacy r grid.
  ``objmeta`` includes
  velocity dispersion and line properties. Flux scaling preserves equivalent
  widths and missing-line flags.

Set ``saveto`` to a directory to write ``spectra.fits`` (WAVELENGTH and 2D FLUX),
``meta.fits`` and ``objmeta.fits``. Existing files with these names are overwritten.

Track a parent catalog and fit outcomes
---------------------------------------

.. code-block:: python

    from just_specsim.catalog import make_catalog, attach_fits

    wave, flux, truth = make_catalog(targets, seed=1, nproc=1,
                                     template_version="v2.3")
    joined = attach_fits(truth, fits)

``make_catalog(targets, *, seed=1, nproc=1, **maker_options)`` expects an
Astropy table with unique nonnegative int64 ``TARGETID``, redshift ``Z_TRUE``,
template coordinates ``MR`` and ``GR``, and total DECam r AB magnitude ``MAG``.
Additional columns, including morphology, pass through unchanged. Fiber
coupling belongs to the ETC. Additional keyword arguments go to the
``SpectrumMaker`` constructor. For ``nproc > 1``, run from a script guarded by
``if __name__ == "__main__":``. Each spawned worker loads its own library.

The returned ``flux`` always has shape ``(ntarget, nwave)`` in input order.
The copied ``truth`` adds ``SEED``, ``TEMPLATEID``, ``STATUS``, ``ERROR``,
``VDISP`` (km/s), ``EWHBETA`` (rest-frame Å) and ``HBETAFLUX`` (erg s⁻¹ cm⁻²).
These names are reserved. Successful rows have ``STATUS="OK"``. Individual
model failures have ``STATUS="FAILED"``, an error message and a NaN spectrum.
Invalid table structure or library configuration stops the call.

``attach_fits(truth, fits)`` takes a table of fit results with unique
``TARGETID`` values. It preserves every truth row in order, masks missing fit
values and prefixes colliding fit columns with ``FIT_``. ``FIT_PRESENT``
indicates a matching fit row even if that fit failed a quality cut. For
end-to-end recovery use all selected parent targets as the denominator.
