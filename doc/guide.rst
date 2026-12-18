Generate a JUST mock spectrum
=============================

:doc:`中文版 <guide_zh>`

Install the package and select a template
-----------------------------------------

Run the examples from the repository root in an isolated Python 3.10 or newer
environment. The package declares its BGS runtime dependencies.

.. code-block:: sh

    python -m pip install -e .

Download ``bgs_templates_v2.3.fits`` from the
`DESI DR1 basis-template archive <https://data.desi.lbl.gov/public/dr1/spectro/templates/basis_templates/v3.2/>`__
into ``example/DESI_templates/``. The archive release is ``v3.2``. The BGS file
used below has ``v2.3`` in its name and ``VERSION = v2.2`` in the primary FITS
header. The reader warns about this difference. The SHA-256 below identifies
the exact file used in the example. A mismatch with a supplied value stops
the run. Check the input before changing any of these values.

Generate a source and check its brightness
------------------------------------------

.. code-block:: python

    from pathlib import Path
    from just_specsim import SpectrumMaker
    from speclite.filters import load_filter

    basis = Path("example/DESI_templates/bgs_templates_v2.3.fits").resolve()
    options = dict(template_file=basis, template_version="v2.3",
                   header_version="v2.2",
                   template_sha256="7b9382e518abbb71bb18b8d9362067031141bd86d6103ab813bb44fdd94652b1")
    maker = SpectrumMaker(**options)
    wave, flux, meta, objmeta = maker(
        z=0.1, Mr=-21., color=0.5, target_ids=[10001], seed=1,
        apparent_magnitude=19.5)
    print(maker.basis, meta["TEMPLATEID"], meta["SEED"])
    print(load_filter("decam2014-r").get_ab_magnitude(flux * 1e-17, wave))

The nearest template is selected using rest-frame absolute magnitude and
g−r colour in bands shifted to a reference redshift of 0.1. The requested
redshift sets the observed wavelengths. ``apparent_magnitude`` sets the total
AB magnitude of the final broadened, resampled spectrum. The last line should
give 19.5. The default 3200–11100 Å grid covers the full DECam r response.

This spectrum includes no fiber losses. To pass it to JUST ETC, multiply
``flux`` by 10⁻¹⁷ once to obtain erg s⁻¹ cm⁻² Å⁻¹. Use ``wave`` as returned.
For another directory, pass an absolute path. The emission-line files are
bundled with the Python package.

Keep all catalog targets
------------------------

Continue in the same Python session. The fit table here is illustrative.

.. code-block:: python

    from astropy.table import Table
    from just_specsim.catalog import make_catalog, attach_fits

    targets = Table(dict(TARGETID=[10001, 10002], Z_TRUE=[0.1, 0.2],
                         MR=[-21., -20.], GR=[0.5, 0.6], MAG=[19.5, 20.5],
                         R_EFF=[0.7, 0.4]))
    wave, spectra, truth = make_catalog(targets, seed=1, nproc=1, **options)
    fits = Table(dict(TARGETID=[10001], Z=[0.1002], ZWARN=[0]))
    joined = attach_fits(truth, fits)
    print(joined["TARGETID", "SEED", "STATUS", "FIT_PRESENT", "Z"])

The second row has no fit. Its ``Z`` is masked and ``FIT_PRESENT`` is false.
For a recovery fraction over this input sample, count all input targets in
the denominator, including failed simulations and missing fits. A returned
fit still needs quality and redshift checks. The optional ``R_EFF`` column is
copied to the truth table. SpecSim does not use it to modify the source flux.
For multiprocessing and seed rules see the :doc:`API reference <api>`.

Simulate an observation
-----------------------

Install the companion ETC in the same environment. From the repository root,
run two 900 s exposures of the same target.

.. code-block:: sh

    python -m pip install "git+https://github.com/JUST-MOS/just_etc.git@v1.2.1"
    python example/simulate_justspecsim_spectrum.py \
      --just-specsim-root . --target-id 10001 \
      --template-file "$PWD/example/DESI_templates/bgs_templates_v2.3.fits" \
      --template-version v2.3 --header-version v2.2 \
      --template-sha256 7b9382e518abbb71bb18b8d9362067031141bd86d6103ab813bb44fdd94652b1 \
      --redshift 0.1 --absolute-magnitude-r -21 --color-gr 0.5 \
      --apparent-magnitude 19.5 --effective-radius 0.7 --exposure-time 900 --exposures 2 \
      --template-seed 1 --noise-seed 42 --output output/mock.fits

To select by directory, replace ``--template-file`` and its argument with
``--template-dir "$PWD/example/DESI_templates"`` and keep ``--template-version``.
The ETC handles fiber coupling using the observing conditions and source
size. Seeing is the FWHM at 800 nm in arcsec, zenith angle is in degrees,
and effective radius is in arcsec.

The example passes the catalog radius of 0.7 arcsec for target 10001.
The default zenith angle of about 33.56° selects the airmass 1.2 reference sky
in JUST ETC v1.2.1. Pass ``--zenith-angle 45`` for the previous example angle,
which selects the legacy sky. The FITS keyword ``SKYMODEL`` records the sky used.
The ETC masks negative model values. Valid zero flux retains background noise
and positive inverse variance.

Keep the default ``--spectral-model center`` for this example. Only select
``--spectral-model just_lsf`` for inputs without prior instrumental broadening.
The instrumental resolution of the external example library is unverified.
The galaxy's intrinsic velocity dispersion is a separate effect.

Inspect ``output/mock.fits`` and ``output/mock_spectrum.png``. The FITS file
includes FIBERMAP and B, R and Z wavelength, flux, inverse variance and
resolution arrays. The primary header records the following inputs.

* ``BASEFILE``, ``BASEVER``, ``HDRVER`` and ``BASEHASH`` identify the basis file.
  ``SIMTID`` identifies the selected template.
* ``SIMMAG`` is the template's original ``DECAM_R``. ``OBSMAG`` is the requested
  apparent magnitude.
* ``ROOTSEED`` is the supplied template seed. ``SIMSEED`` is derived from it
  and ``TARGETID``. ``RNGSEED`` controls the ETC noise draw.
* ``EXPTIME`` is the duration per exposure in seconds. ``NEXP`` is the number
  of exposures.

For the separate FastSpecFit recovery experiment, follow the
`Lenghu BGS workflow <https://github.com/JUST-MOS/just_specsim/blob/main/research/lenghu_bgs/README.md>`__.
