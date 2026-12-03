Generate a JUST mock spectrum
=============================

:doc:`中文版 <guide_zh>`

Install the package and select a template
-----------------------------------------

Start in the repository root with Python 3.10 or newer in an isolated environment. The package declares no runtime dependencies. Install the scientific stack explicitly.

.. code-block:: sh

    python -m pip install numpy scipy astropy fitsio healpy speclite matplotlib
    python -m pip install -e .

Download ``bgs_templates_v2.3.fits`` from the `DESI DR1 basis-template archive <https://data.desi.lbl.gov/public/dr1/spectro/templates/basis_templates/v3.2/>`__ into ``example/DESI_templates/``. The v3.2 directory is the collection version. The BGS filename has its own version. If several BGS files are present, the reader picks the one with the newest modification time. Record the filename and checksum when comparing runs.

Generate the source spectrum
----------------------------

Launch Python as shown below. The reader resolves both the external templates and the bundled emission-line data relative to the working directory.

.. code-block:: sh

    cd example
    python

.. code-block:: python

    from just_specsim import SpectrumMaker

    maker = SpectrumMaker()
    wave, flux, meta, objmeta = maker(z=0.1, Mr=-21, color=0.5, seed=1)
    print(wave.shape, flux.shape, meta["TEMPLATEID"], meta["MAG"])

The nearest neighbour in the template catalogue supplies the rest-frame r-band luminosity and g−r colour match (bands shifted to z = 0.1). The code redshifts that template and normalizes the spectrum to its catalogue DECam r apparent magnitude. See the :doc:`API reference <api>`.

Simulate an observation
-----------------------

Install the companion ETC in the same environment. Exit Python and run these commands from the example directory.

.. code-block:: sh

    cd ..
    python -m pip install "git+https://github.com/JUST-MOS/just_etc.git"
    python example/simulate_justspecsim_spectrum.py \
      --just-specsim-root . --redshift 0.1 --absolute-magnitude-r -21 \
      --color-gr 0.5 --apparent-magnitude 19.5 --exposure-time 900 \
      --exposures 2 --template-seed 1 --noise-seed 42 --output output/mock.fits

This models two 900 s exposures of a galaxy scaled to r = 19.5 AB. The absolute magnitude selects the spectral shape. The apparent magnitude sets its observed flux level. The wrapper applies a single wavelength-independent flux scale and converts to physical flux density before calling the ETC. Seeing is specified as FWHM at 800 nm in arcsec, zenith angle in degrees, and effective radius in arcsec.

Inspect ``output/mock.fits`` and ``output/mock_spectrum.png``. The FITS file contains FIBERMAP and, for each of B, R and Z, the wavelength, flux, inverse variance and resolution arrays. The FITS primary header records ``SIMTID``, ``SIMMAG``, ``OBSMAG``, ``SIMSEED``, ``RNGSEED``, ``EXPTIME`` and ``NEXP``. These identify the template, flux scaling, random draws and exposure configuration. For a redshift fit and recovery statistics on the FastSpecFit sample, follow the `research workflow <https://github.com/JUST-MOS/just_specsim/blob/main/research/lenghu_bgs/README.md>`__.
