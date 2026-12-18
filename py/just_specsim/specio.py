from dataclasses import dataclass
from hashlib import sha256
import os
from pathlib import Path
import re
import warnings

import fitsio
from astropy.io import fits
from astropy.table import Table
import numpy as np


@dataclass(frozen=True)
class BasisTemplate:
    """Identity of one DESI basis file, independent of the collection version."""

    path: Path
    version: str
    header_version: str | None
    sha256: str


def _basis_type(objtype):
    name = objtype.lower()
    return "star" if name in ("std", "mws_star") else name


def _basis_path(objtype, template_dir=None, template_file=None, template_version=None):
    """Resolve exactly one conventional filename without using modification times."""
    prefix = _basis_type(objtype) + "_templates_"
    root = template_dir if template_dir is not None else os.getenv("DESI_BASIS_TEMPLATES")
    directory = (Path(root).expanduser() if root else
                 Path(__file__).resolve().parents[2] / "example" / "DESI_templates")
    if template_file is not None:
        path = Path(template_file).expanduser()
        if not path.is_absolute():
            path = directory / path
        if template_dir is not None and path.parent.resolve() != directory.resolve():
            raise ValueError("template_file is outside the supplied template_dir")
        if not path.is_file():
            raise FileNotFoundError(path)
    else:
        candidates = sorted(p for p in directory.glob(prefix + "*.fits") if p.is_file())
        if not candidates:
            raise FileNotFoundError(f"No {objtype} templates found in {directory}")
        if template_version is not None:
            candidates = [p for p in candidates if p.name == f"{prefix}{template_version}.fits"]
            if not candidates:
                raise ValueError(f"No {objtype} template_version={template_version!r} in {directory}")
        if len(candidates) != 1:
            names = ", ".join(p.name for p in candidates)
            raise ValueError(f"Multiple {objtype} templates in {directory}: {names}. "
                             "Specify template_file or template_version.")
        path = candidates[0]
    if not path.name.lower().startswith(prefix) or not path.name.lower().endswith(".fits"):
        raise ValueError(f"Expected a {prefix}<version>.fits filename, got {path.name}")
    version = path.name[len(prefix):-5]
    if not version or (template_version is not None and version != template_version):
        raise ValueError(f"template_version={template_version!r} does not match {path.name}")
    # Record the selected filename, including aliases used for pinned libraries.
    # The hash identifies the file contents even if the path is a symlink.
    return path.parent.resolve(strict=True) / path.name, version


def find_basis_template(objtype, indir=None):
    """Return the absolute filename of the unique basis for this object type."""
    path, _ = _basis_path(objtype, template_dir=indir)
    return str(path)


def resolve_basis_template(objtype, *, template_dir=None, template_file=None,
                           template_version=None, template_sha256=None, header_version=None):
    """Select and fingerprint a DESI basis file without loading its spectra.

    Supply an absolute file or a filename within the template directory. The
    default directory is DESI_BASIS_TEMPLATES, then the checkout's
    example/DESI_templates. With multiple files, select a file or filename
    version explicitly. The SHA-256 and primary VERSION pins verify that
    selection independently. The filename label (e.g. v2.3) can differ from
    the header (e.g. v2.2) and from the DESI collection release.
    """
    path, version = _basis_path(objtype, template_dir, template_file, template_version)
    if template_sha256 is not None and (
            not isinstance(template_sha256, str) or not re.fullmatch(r"[0-9a-fA-F]{64}", template_sha256)):
        raise ValueError("template_sha256 must contain 64 hexadecimal digits")
    header = fits.getheader(path, 0)
    if "OBJTYPE" in header and _basis_type(str(header["OBJTYPE"])) != _basis_type(objtype):
        raise ValueError(f"OBJTYPE={header['OBJTYPE']!r} does not match {objtype!r} in {path}")
    primary = header.get("VERSION")
    if primary is not None:
        primary = str(primary).strip()
    if header_version is not None and primary != header_version:
        raise ValueError(f"header_version={header_version!r} does not match VERSION={primary!r} in {path}")
    digest = sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(8 * 1024 * 1024), b""):
            digest.update(block)
    checksum = digest.hexdigest()
    if template_sha256 is not None and checksum != template_sha256.lower():
        raise ValueError(f"template_sha256 mismatch for {path}: expected {template_sha256}, got {checksum}")
    if primary is not None and primary != version:
        warnings.warn(f"{path.name} has filename version {version} and primary VERSION={primary}",
                      UserWarning, stacklevel=2)
    return BasisTemplate(path, version, primary, checksum)


def _basis_hdu_index(hdus, name, position):
    """Use named HDUs first, retaining unlabelled legacy HDUs in fixed slots."""
    if name in hdus:
        return hdus.index_of(name)
    if position < len(hdus) and not hdus[position].header.get("EXTNAME"):
        return position
    raise KeyError(f"Missing {name} HDU in {hdus.filename()}")


def read_basis_templates(objtype, subtype='', outwave=None, nspec=None,
                         infile=None, onlymeta=False, verbose=False):
    """Return the basis (continuum) templates for a given object type.  Optionally
    returns a randomly selected subset of nspec spectra sampled at
    wavelengths outwave.

    Args:

        objtype (str): object type to read (e.g., ELG, LRG, QSO, STAR, STD, WD,
          MWS_STAR, BGS).
        subtype (str, optional): template subtype, currently only for white
            dwarfs.  The choices are DA and DB and the default is to read both
            types.
        outwave (numpy.array, optional): array of wavelength at which to sample
            the spectra.
        nspec (int, optional): number of templates to return
        infile (str, optional): full path to input template file to read,
            over-riding the contents of the $DESI_BASIS_TEMPLATES environment
            variable.
        onlymeta (Bool, optional): read just the metadata table and return
        verbose: bool
            Be verbose. (Default: False)

    Returns:
        Tuple of (outflux, outwave, meta) where
        outflux is an Array [ntemplate,npix] of flux values [erg/s/cm2/A];
        outwave is an Array [npix] of wavelengths for FLUX [Angstrom];
        meta is a Meta-data table for each object.  The contents of this
        table varies depending on what OBJTYPE has been read.

    Raises:
        ValueError: If template selection is ambiguous.
        IOError: If the basis template file is not found.

    """
    if infile is None:
        infile = find_basis_template(objtype)

    if onlymeta:
        # log.info('Reading {} metadata.'.format(infile))
        print('Reading {} metadata.'.format(infile))

        if objtype.upper() == 'BAL': # non-standard data model
            meta = Table(fitsio.read(infile, ext=1, upper=True,
                                     columns=('BI_CIV','ERR_BI_CIV', 'NCIV_2000', 'VMIN_CIV_2000',
                                          'VMAX_CIV_2000', 'POSMIN_CIV_2000','FMIN_CIV_2000',
                                          'AI_CIV', 'ERR_AI_CIV','NCIV_450', 'VMIN_CIV_450',
                                          'VMAX_CIV_450', 'POSMIN_CIV_450', 'FMIN_CIV_450')))
        else:
            with fits.open(infile) as fx:
                ext = 1 if objtype.upper() == "QSO" else _basis_hdu_index(fx, "METADATA", 1)
            meta = Table(fitsio.read(infile, ext=ext, upper=True))

        if (objtype.upper() == 'WD') and (subtype != ''):
            keep = np.where(meta['WDTYPE'] == subtype.upper())[0]
            if len(keep) == 0:
                # log.warning('Unrecognized white dwarf subtype {}!'.format(subtype))
                print('Unrecognized white dwarf subtype {}!'.format(subtype))
            else:
                meta = meta[keep]

        return meta

    # log.info('Reading {}'.format(infile))
    print('Reading {}'.format(infile))

    if objtype.upper() == 'QSO':
        with fits.open(infile) as fx:
            format_version = _qso_format_version(infile)
            if format_version == 1:
                flux = fx[0].data * 1E-17
                hdr = fx[0].header
                from desispec.io.util import header2wave
                wave = header2wave(hdr)
                meta = Table(fx[1].data)
            elif format_version == 2:
                flux = fx['SDSS_EIGEN'].data.copy()
                wave = fx['SDSS_EIGEN_WAVE'].data.copy()
                meta = Table([np.arange(flux.shape[0]),], names=['PCAVEC',])
            else:
                raise IOError('Unknown QSO basis template format version {}'.format(format_version))
    elif objtype.upper() == 'BAL':
        flux, hdr = fitsio.read(infile, ext=1, columns='TEMP', header=True)
        w1 = hdr['CRVAL1']
        dw = hdr['CDELT1']
        w2 = w1 + dw*flux.shape[1]
        wave = np.arange(w1, w2, dw)

        meta = Table(fitsio.read(infile, ext=1, upper=True,
                                 columns=('BI_CIV','ERR_BI_CIV', 'NCIV_2000', 'VMIN_CIV_2000',
                                          'VMAX_CIV_2000', 'POSMIN_CIV_2000','FMIN_CIV_2000',
                                          'AI_CIV', 'ERR_AI_CIV','NCIV_450', 'VMIN_CIV_450',
                                          'VMAX_CIV_450', 'POSMIN_CIV_450', 'FMIN_CIV_450')))
    else:
        with fits.open(infile) as fx:
            flux = fx[_basis_hdu_index(fx, "FLUX", 0)].data
            meta = Table(fx[_basis_hdu_index(fx, "METADATA", 1)].data)
            wave = fx[_basis_hdu_index(fx, "WAVE", 2)].data

            if 'COLORS' in fx:
                colors = fx['COLORS'].data
                hdr = fx['COLORS'].header
                for ii, col in enumerate(hdr['COLORS'].split(',')):
                    meta[col.upper()] = colors[:, ii].flatten()

            if 'DESI-COLORS' in fx:
                colors = fx['DESI-COLORS'].data
                for col in colors.names:
                    meta[col.upper()] = colors[col]

        #- Check if we have correct version
        if objtype.upper() in ('ELG', 'LRG'):
            if 'BASS_G' not in meta.keys():
                log.error('missing BASS_G from template metadata')
                log.error('Is your DESI_BASIS_TEMPLATES too old? {}'.format(os.getenv('DESI_BASIS_TEMPLATES')))
                log.error('Please update DESI_BASIS_TEMPLATES to v3.0 or later')
                raise IOError('Incompatible basis templates; please update to v3.0 or later')

        if (objtype.upper() == 'WD') and (subtype != ''):
            if 'WDTYPE' not in meta.colnames:
                raise RuntimeError('Please upgrade to basis_templates >=2.3 to get WDTYPE support')

            keep = np.where(meta['WDTYPE'] == subtype.upper())[0]
            if len(keep) == 0:
                log.warning('Unrecognized white dwarf subtype {}!'.format(subtype))
            else:
                meta = meta[keep]
                flux = flux[keep, :]

    # Optionally choose a random subset of spectra. There must be a fast way to
    # do this using fitsio.
    ntemplates = flux.shape[0]
    if nspec is not None:
        these = np.random.choice(np.arange(ntemplates),nspec)
        flux = flux[these,:]
        meta = meta[these]
        ntemplates = nspec
    else:
        nspec = ntemplates

    # Optionally resample the templates at specific wavelengths.  Use
    # multiprocessing to speed this up.
    if outwave is None:
        outflux = flux # Do I really need to copy these variables!
        outwave = wave
    else:
        args = list()
        for jj in range(nspec):
            args.append((outwave, wave, flux[jj,:]))
        import multiprocessing
        ncpu = multiprocessing.cpu_count() // 2   #- avoid hyperthreading
        #- Force 'fork' (see py/desisim/pixsim.py parallel_project for why)
        with multiprocessing.get_context('fork').Pool(ncpu) as P:
            outflux = P.map(_resample_flux, args)
        outflux = np.array(outflux)

    return outflux, outwave, meta


def empty_metatable(nmodel=1, objtype='ELG', subtype='', simqso=False, input_meta=False):
    """Initialize template metadata tables depending on the given object type.

    Parameters
    ----------
    nmodel : :class:`int`
        Number of rows in output table.  Defaults to 1.
    objtype : :class:`str`
        Object type.  Defaults to ELG.
    subtype : :class:`str`
        Subtype for the given object type (e.g., LYA is objtype=QSO).
        Defaults to `.`
    simqso : :class:`bool`
        Initialize a templates.SIMQSO-style objmeta table rather than a
        templates.QSO one.  Defaults to False.
    input_meta : :class:`bool`
        Initialize an input_meta table for use with the various
        desisim.templates classes (see its use in, e.g.,
        desitarget.mock.mockmaker) Defaults to False.

    Returns
    -------
    meta : :class:`astropy.table.Table`
        Metadata table which is agnostic about the object type.
    objmeta : :class:`astropy.table.Table`
        Objtype-specific supplemental metadata table (e.g., containing the [OII]
        flux for ELG targets and surface gravity for stars.

    """
    from astropy.table import Table, Column

    targetid = np.arange(nmodel).astype(np.int64)

    # Objtype-agnostic metadata
    meta = Table()
    if input_meta:
        meta.add_column(Column(name='TEMPLATEID', length=nmodel, dtype='i2', data=np.zeros(nmodel)-1))
        meta.add_column(Column(name='SEED', length=nmodel, dtype='int64', data=np.zeros(nmodel)-1))
        meta.add_column(Column(name='REDSHIFT', length=nmodel, dtype='f8', data=np.zeros(nmodel)))
        meta.add_column(Column(name='MAG', length=nmodel, dtype='f4', data=np.zeros(nmodel)-1, unit='mag')) # normalization magnitude
        meta.add_column(Column(name='MAGFILTER', length=nmodel, dtype='U15')) # normalization filter
        return meta
    else:
        meta.add_column(Column(name='TARGETID', data=targetid))
        meta.add_column(Column(name='OBJTYPE', length=nmodel, dtype='U10'))
        meta.add_column(Column(name='SUBTYPE', length=nmodel, dtype='U10'))
        meta.add_column(Column(name='TEMPLATEID', length=nmodel, dtype='i2', data=np.zeros(nmodel)-1))
        meta.add_column(Column(name='SEED', length=nmodel, dtype='int64', data=np.zeros(nmodel)-1))
        meta.add_column(Column(name='REDSHIFT', length=nmodel, dtype='f8', data=np.zeros(nmodel)))
        meta.add_column(Column(name='MAG', length=nmodel, dtype='f4', data=np.zeros(nmodel)-1, unit='mag')) # normalization magnitude
        meta.add_column(Column(name='MAGFILTER', length=nmodel, dtype='U15')) # normalization filter
        meta.add_column(Column(name='FLUX_G', length=nmodel, dtype='f4', unit='nanomaggies'))
        meta.add_column(Column(name='FLUX_R', length=nmodel, dtype='f4', unit='nanomaggies'))
        meta.add_column(Column(name='FLUX_Z', length=nmodel, dtype='f4', unit='nanomaggies'))
        meta.add_column(Column(name='FLUX_W1', length=nmodel, dtype='f4', unit='nanomaggies'))
        meta.add_column(Column(name='FLUX_W2', length=nmodel, dtype='f4', unit='nanomaggies'))

        meta['OBJTYPE'] = objtype.upper()
        meta['SUBTYPE'] = subtype.upper()

    # Objtype-specific metadata
    objmeta = Table()
    if objtype.upper() == 'ELG' or objtype.upper() == 'LRG' or objtype.upper() == 'BGS':
        objmeta.add_column(Column(name='TARGETID', data=targetid))
        objmeta.add_column(Column(name='OIIFLUX', length=nmodel, dtype='f4',
                                  data=np.zeros(nmodel)-1, unit='erg/(s*cm2)'))
        objmeta.add_column(Column(name='HBETAFLUX', length=nmodel, dtype='f4',
                                  data=np.zeros(nmodel)-1, unit='erg/(s*cm2)'))
        objmeta.add_column(Column(name='EWOII', length=nmodel, dtype='f4',
                                  data=np.zeros(nmodel)-1, unit='Angstrom'))
        objmeta.add_column(Column(name='EWHBETA', length=nmodel, dtype='f4',
                                  data=np.zeros(nmodel)-1, unit='Angstrom'))
        objmeta.add_column(Column(name='D4000', length=nmodel, dtype='f4', data=np.zeros(nmodel)-1))
        objmeta.add_column(Column(name='VDISP', length=nmodel, dtype='f4',
                                  data=np.zeros(nmodel)-1, unit='km/s'))
        objmeta.add_column(Column(name='OIIDOUBLET', length=nmodel, dtype='f4', data=np.zeros(nmodel)-1))
        objmeta.add_column(Column(name='OIIIHBETA', length=nmodel, dtype='f4',
                                  data=np.zeros(nmodel)-1, unit='Dex'))
        objmeta.add_column(Column(name='OIIHBETA', length=nmodel, dtype='f4',
                                  data=np.zeros(nmodel)-1, unit='Dex'))
        objmeta.add_column(Column(name='NIIHBETA', length=nmodel, dtype='f4',
                                  data=np.zeros(nmodel)-1, unit='Dex'))
        objmeta.add_column(Column(name='SIIHBETA', length=nmodel, dtype='f4',
                                  data=np.zeros(nmodel)-1, unit='Dex'))
        objmeta.add_column(Column(name='TRANSIENT_MODEL', length=nmodel, dtype='U20'))
        objmeta.add_column(Column(name='TRANSIENT_TYPE', length=nmodel, dtype='U10'))
        objmeta.add_column(Column(name='TRANSIENT_EPOCH', length=nmodel, dtype='f4',
                                  data=np.zeros(nmodel)-1, unit='day'))
        objmeta.add_column(Column(name='TRANSIENT_RFLUXRATIO', length=nmodel, dtype='f4',
                                  data=np.zeros(nmodel)-1))

    elif objtype.upper() == 'QSO':
        objmeta.add_column(Column(name='TARGETID', data=targetid))
        if simqso:
            objmeta.add_column(Column(name='MABS_1450', length=nmodel, dtype='f4',
                                      data=np.zeros(nmodel)-1, unit='mag'))
            objmeta.add_column(Column(name='SLOPES', length=nmodel, dtype='f4',
                                      data=np.zeros( (nmodel, 5) )-1))
            objmeta.add_column(Column(name='EMLINES', length=nmodel, dtype='f4',
                                      data=np.zeros( (nmodel, 73, 3) )-1))
        else:
            objmeta.add_column(Column(name='PCA_COEFF', length=nmodel, dtype='f4',
                                      data=np.zeros( (nmodel, 4) )))
        objmeta.add_column(Column(name='BAL_TEMPLATEID', length=nmodel, dtype='i2', data=np.zeros(nmodel)-1))
        objmeta.add_column(Column(name='DLA', length=nmodel, dtype=bool))
        #objmeta.add_column(Column(name='METALS', length=nmodel, dtype=bool))

    elif objtype.upper() == 'STAR' or objtype.upper() == 'STD' or objtype.upper() == 'MWS_STAR':
        objmeta.add_column(Column(name='TARGETID', data=targetid))
        objmeta.add_column(Column(name='TEFF', length=nmodel, dtype='f4',
                                  data=np.zeros(nmodel)-1, unit='K'))
        objmeta.add_column(Column(name='LOGG', length=nmodel, dtype='f4',
                                  data=np.zeros(nmodel)-1, unit='m/(s**2)'))
        objmeta.add_column(Column(name='FEH', length=nmodel, dtype='f4',
                                  data=np.zeros(nmodel)-1))

    elif objtype.upper() == 'WD':
        objmeta.add_column(Column(name='TARGETID', data=targetid))
        objmeta.add_column(Column(name='TEFF', length=nmodel, dtype='f4',
                                  data=np.zeros(nmodel)-1, unit='K'))
        objmeta.add_column(Column(name='LOGG', length=nmodel, dtype='f4',
                                  data=np.zeros(nmodel)-1, unit='m/(s**2)'))

    return meta, objmeta
