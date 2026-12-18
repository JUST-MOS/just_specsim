"""Spectrum helper: match (Mr, g-r), then redshift the nearest template."""

import os
import numpy as np
from astropy.io import fits
from scipy.spatial import cKDTree
from speclite.filters import load_filter

# local
from .specio import empty_metatable, read_basis_templates, resolve_basis_template
from .templates import BGS


def save_spectra(outdir, wave, flux, meta, objmeta):
    """Write spectra + metadata into ``outdir``.

    Files:
      spectra.fits  WAVELENGTH + FLUX HDUs
      meta.fits
      objmeta.fits
    """
    os.makedirs(outdir, exist_ok=True)
    flux = np.atleast_2d(np.asarray(flux))
    wave = np.asarray(wave)

    meta.write(os.path.join(outdir, 'meta.fits'), overwrite=True)
    objmeta.write(os.path.join(outdir, 'objmeta.fits'), overwrite=True)

    infile = os.path.join(outdir, 'spectra.fits')
    hdr = fits.Header()
    for key in ("BASEFILE", "BASEVER", "HDRVER", "BASEHASH", "ROOTSEED"):
        if key in meta.meta:
            hdr[key] = meta.meta[key]
    hdr['EXTNAME'] = 'WAVELENGTH'
    hdr['BUNIT'] = 'Angstrom'
    fits.writeto(infile, wave, header=hdr, overwrite=True)
    hdr = fits.Header()
    hdr['EXTNAME'] = 'FLUX'
    hdr['BUNIT'] = '10^-17 erg/(s*cm^2*Angstrom)'
    fits.append(infile, flux, header=hdr)
    return os.path.abspath(outdir)


def _root_seed(seed):
    if (isinstance(seed, (bool, np.bool_)) or not isinstance(seed, (int, np.integer))
            or not 0 <= int(seed) < 2**32):
        raise ValueError("seed must be a 32-bit unsigned integer")
    return int(seed)


def target_seeds(seed, target_ids):
    """Derive RandomState seeds from a root seed and unique nonnegative int64 IDs."""
    seed = _root_seed(seed)
    ids = np.atleast_1d(np.asanyarray(target_ids))
    if (ids.ndim != 1 or ids.dtype.kind not in "iu" or np.ma.is_masked(ids)
            or np.any(ids < 0) or np.any(ids > np.iinfo(np.int64).max)
            or np.unique(ids).size != len(ids)):
        raise ValueError("TARGETID must contain unique nonnegative int64 values")
    # Encode both halves of each ID. A change in order or chunk size does not
    # change the random stream for any one target.
    return np.array([np.random.SeedSequence(
        [seed, int(t) & 0xffffffff, int(t) >> 32]).generate_state(1)[0]
        for t in ids], dtype=np.int64)


def _vector(value, name):
    data = np.atleast_1d(np.ma.asarray(value, dtype=float).filled(np.nan))
    if data.ndim != 1 or not data.size or not np.isfinite(data).all():
        raise ValueError(f"{name} must contain finite, unmasked values")
    return data


def _covers(wave, band, where):
    if wave[0] > band.wavelength[0] or wave[-1] < band.wavelength[-1]:
        raise ValueError(f"{where} wavelengths do not cover {band.name} "
                         f"({band.wavelength[0]:g} to {band.wavelength[-1]:g} Angstrom)")


def _normalize(wave, flux, meta, objmeta, band, mag):
    """Set total AB magnitude on the final broadened, resampled spectrum."""
    measured = band.get_ab_maggies(flux * 1.e-17, wave)
    if not np.all(np.isfinite(measured) & (measured > 0)):
        raise ValueError(f"Invalid integrated flux for {band.name}")
    scale = 10.**(-.4*mag) / measured
    if not np.all(np.isfinite(scale) & (scale > 0)):
        raise ValueError("Invalid apparent_magnitude scale")
    flux *= scale[:, None]
    # Preserve the model's ancillary broad-band estimates and line fluxes
    # on the new flux scale. Equivalent widths and missing-value flags stay put.
    for key in ("FLUX_G", "FLUX_R", "FLUX_Z", "FLUX_W1", "FLUX_W2"):
        meta[key][:] *= scale
    for key in ("HBETAFLUX", "OIIFLUX"):
        good = objmeta[key] >= 0.
        objmeta[key][good] *= scale[good]
    if band.name in ("decam2014-g", "decam2014-r", "decam2014-z"):
        meta["FLUX_" + band.name[-1].upper()][:] = 10.**(.4*(22.5-mag))
    meta["MAG"] = mag
    meta["MAG"].unit = "mag"
    meta["MAGCORR"] = scale


class SpectrumMaker:
    """Match BGS templates in rest-frame (M_r, g-r) at reference z=0.1.

    Select one file via the keyword arguments of resolve_basis_template.
    The external library is fingerprinted and opened once per maker.
    Optional wave gives observed wavelength centers in Angstrom. The default
    for explicit photometry is 3200–11100 Angstrom in steps of 0.2 Angstrom.
    """

    def __init__(self, *, template_dir=None, template_file=None, template_version=None,
                 template_sha256=None, header_version=None, wave=None):
        self.basis = resolve_basis_template(
            "BGS", template_dir=template_dir, template_file=template_file,
            template_version=template_version, template_sha256=template_sha256,
            header_version=header_version)
        flux, basewave, meta = read_basis_templates("BGS", infile=str(self.basis.path))
        # Preserve the library dtype when computing log10(WAVE) in EMSpectrum.
        if (basewave.ndim != 1 or not np.isfinite(basewave).all()
                or len(basewave) < 2 or basewave[0] <= 0. or np.any(np.diff(basewave) <= 0.)
                or not len(meta) or flux.shape != (len(meta), len(basewave))):
            raise ValueError("Inconsistent BGS FLUX, WAVE or METADATA dimensions or ordering")
        self.templateid = np.asarray(meta["TEMPLATEID"])
        if (self.templateid.dtype.kind not in "iu" or len(np.unique(self.templateid)) != len(meta)
                or np.any(self.templateid < 0) or np.any(self.templateid > np.iinfo(np.int64).max)):
            raise ValueError("BGS TEMPLATEID must be unique nonnegative int64 values")
        self.templateid = self.templateid.astype(np.int64)
        mabs = np.asarray(meta["SDSS_UGRIZ_ABSMAG_Z01"])
        self.Mr = mabs[:, 2]
        self.gr = mabs[:, 1] - mabs[:, 2]
        self.decam_r = _vector(meta["DECAM_R"], "DECAM_R")
        self.tree = cKDTree(np.column_stack([self.Mr, self.gr]))
        self._default_grid = wave is None
        self.wave = np.linspace(3200., 11100., 39501) if wave is None else _vector(wave, "wave")
        if self.wave.size < 2 or self.wave[0] <= 0 or np.any(np.diff(self.wave) <= 0.):
            raise ValueError("wave must be positive and strictly increasing")
        self.maker = BGS(wave=self.wave, baseflux=flux, basewave=basewave, basemeta=meta)
        self._legacy = None

    def _bgs(self, legacy):
        if not legacy:
            return self.maker
        if self._legacy is None:
            self._legacy = BGS(baseflux=self.maker.baseflux, basewave=self.maker.basewave,
                               basemeta=self.maker.basemeta)
        return self._legacy

    def __call__(self, z, Mr, color, seed=1, nocolorcuts=True, saveto=None, *,
                 target_ids=None, apparent_magnitude=None, mag_filter="decam2014-r"):
        """Return observed Å, flux in 1e-17 erg/s/cm²/Å and two metadata tables.

        Supply one distinct TARGETID per source for order-independent seeds.
        Without IDs, seeds retain the legacy root-plus-row convention. Explicit
        apparent_magnitude is a total AB magnitude (scalar or one per target).
        Omit it to use the template's native DECam r prior and, by default,
        the legacy 3600–10000 Å grid. Single targets return 1D flux and rows.
        No spatial profile or fiber loss is applied.
        """
        z, Mr, color = (_vector(x, k) for x, k in ((z, "z"), (Mr, "Mr"), (color, "color")))
        n = len(z)
        if not (len(Mr) == len(color) == n):
            raise ValueError("z, Mr, color must have the same length")
        if np.any(z <= -1):
            raise ValueError("z must be greater than -1")
        seed = _root_seed(seed)
        if target_ids is None:
            ids = np.arange(n, dtype=np.int64)
            seeds = ids + seed
            if seeds[-1] >= 2**32:
                raise ValueError("seed + row exceeds uint32 range")
        else:
            seeds = target_seeds(seed, target_ids)
            if len(seeds) != n:
                raise ValueError("TARGETID must have one entry per source")
            ids = np.atleast_1d(target_ids).astype(np.int64)

        _, rows = self.tree.query(np.column_stack([Mr, color]))
        explicit = apparent_magnitude is not None
        if explicit:
            mag = _vector(apparent_magnitude, "apparent_magnitude")
            if mag.size not in (1, n):
                raise ValueError("apparent_magnitude must be scalar or one value per source")
            mag = np.broadcast_to(mag, (n,))
        elif mag_filter != "decam2014-r":
            raise ValueError("Specify apparent_magnitude for a different mag_filter")
        else:
            mag = self.decam_r[rows]
        if len(mag_filter) > 15:
            raise ValueError("mag_filter is too long for the MAGFILTER column")
        band = load_filter(mag_filter)
        bgs = self._bgs(self._default_grid and not explicit)
        if explicit:
            _covers(bgs.wave, band, "Output")
        for redshift in z:
            bounds = bgs.basewave[[0, -1]].astype(float) * (1. + redshift)
            _covers(bounds, band, "Redshifted basis")
            if bounds[0] > bgs.wave[0] or bounds[-1] < bgs.wave[-1]:
                raise ValueError("Redshifted basis does not cover requested output wavelengths")

        inputs = empty_metatable(nmodel=n, objtype="BGS", input_meta=True)
        # BGS indexes arrays by *row*, whereas physical IDs can be sparse.
        inputs["TEMPLATEID"] = rows.astype(np.int64)
        inputs["REDSHIFT"] = z
        inputs["MAG"] = mag
        inputs["MAGFILTER"] = mag_filter
        inputs["SEED"] = seeds
        flux, wave, meta, objmeta = bgs.make_templates(input_meta=inputs, nocolorcuts=nocolorcuts)
        if not np.isfinite(flux).all():
            raise ValueError("BGS returned nonfinite flux")
        if explicit:
            _normalize(wave, flux, meta, objmeta, band, mag)
        for table in (meta, objmeta):
            table["TARGETID"] = ids
            table.meta.update(BASEFILE=self.basis.path.name, BASEVER=self.basis.version,
                              HDRVER=self.basis.header_version or "unknown",
                              BASEHASH=self.basis.sha256, ROOTSEED=seed)
        meta["TEMPLATEID"] = self.templateid[rows]
        meta["MR_TRUE"], meta["GR_TRUE"] = Mr, color
        meta["MR_MODEL"], meta["GR_MODEL"] = self.Mr[rows], self.gr[rows]
        meta["NATIVE_R"] = self.decam_r[rows]
        meta["BANDCOV"] = bool(wave[0] <= band.wavelength[0] and wave[-1] >= band.wavelength[-1])
        if saveto is not None:
            save_spectra(saveto, wave, flux, meta, objmeta)
        if n == 1:
            return wave, flux[0], meta[0], objmeta[0]
        return wave, flux, meta, objmeta
