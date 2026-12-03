SpectrumMaker API
=================

Import ``SpectrumMaker`` from ``just_specsim``. Construct it once to reuse the template catalogue search tree for successive calls. The BGS generator loads on first use.

.. code-block:: python

    maker(z, Mr, color, seed=1, nocolorcuts=True, saveto=None)

Supply a scalar for each of ``z``, ``Mr`` and ``color``, or three equal-length one-dimensional arrays. ``z`` sets the output redshift. ``Mr`` and ``color`` select the nearest template in the catalogue's r absolute magnitude and g−r colour. The default skips the colour-selection cuts. In a batch the seed for object i is ``seed + i`` (zero-based).

The return order is ``wave, flux, meta, objmeta``.

* ``wave`` is the shared, one-dimensional observer-frame wavelength grid in Å.
* ``flux`` is observed-frame flux density in units of 10⁻¹⁷ erg s⁻¹ cm⁻² Å⁻¹. One object gives shape ``(nwave,)``. Multiple objects give ``(nobj, nwave)``.
* ``meta`` holds template and normalization information. ``objmeta`` holds BGS-specific properties such as velocity dispersion. Each is an Astropy table row for one object and a table for a batch.

Set ``saveto`` to a directory to write ``spectra.fits`` (WAVELENGTH and two-dimensional FLUX), ``meta.fits`` and ``objmeta.fits``. Existing files with these names are overwritten. These files describe the source spectrum before the ETC simulation.
