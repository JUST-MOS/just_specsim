"""Reproducible BGS spectra and fit accounting on a parent target table."""
from concurrent.futures import ProcessPoolExecutor
from itertools import repeat
from pathlib import Path
import multiprocessing as mp

from astropy.table import MaskedColumn, Table
import numpy as np

from speclite.filters import load_filter

from .maker import SpectrumMaker, _covers, target_seeds


_INPUT = ("Z_TRUE", "MR", "GR", "MAG")
_OBJECT = ("VDISP", "EWHBETA", "HBETAFLUX")
_OUTPUT = ("SEED", "TEMPLATEID", "STATUS", "ERROR", *_OBJECT)


def _ids(table):
    if not isinstance(table, Table) or "TARGETID" not in table.colnames:
        raise ValueError("expected an Astropy Table with TARGETID")
    col = table["TARGETID"]
    if (col.ndim != 1 or col.dtype.kind not in "iu" or np.ma.is_masked(col)
            or (len(col) and (int(col.min()) < 0 or int(col.max()) >= 2**63))
            or len(np.unique(col)) != len(col)):
        raise ValueError("TARGETID must contain unique non-negative int64 identifiers")
    return np.asarray(col, dtype=np.int64)


def _block(maker, rows, seed):
    wave = np.asarray(maker.wave)
    _covers(wave, load_filter("decam2014-r"), "Output")
    basis = maker.basis
    info = dict(BASEFILE=Path(basis.path).name, BASEVER=str(basis.version), BASEHASH=basis.sha256,
                HDRVER=basis.header_version or "unknown", ROOTSEED=seed, MAGFILT="decam2014-r")
    spectra = np.full((len(rows), len(wave)), np.nan)
    records = []
    for i, (tid, expected_seed, values) in enumerate(rows):
        try:
            if not np.isfinite(values).all():
                raise ValueError("masked or non-finite target parameter")
            z, mr, gr, mag = values
            grid, flux, meta, obj = maker(z, mr, gr, seed=seed, target_ids=[tid],
                                          apparent_magnitude=mag)
            if not np.isfinite(flux).all():
                raise ValueError("non-finite spectrum")
        except (ValueError, ArithmeticError) as exc:
            msg = f"{type(exc).__name__}: {exc}".encode("ascii", "backslashreplace").decode()
            records.append((-1, "FAILED", msg, np.nan, np.nan, np.nan))
            continue
        if (not np.array_equal(grid, wave) or np.shape(flux) != wave.shape
                or meta["SEED"] != expected_seed or meta["TARGETID"] != tid or obj["TARGETID"] != tid):
            raise RuntimeError(f"inconsistent spectrum, identifier or seed for TARGETID={tid}")
        spectra[i] = flux
        records.append((meta["TEMPLATEID"], "OK", "", *(obj[name] for name in _OBJECT)))
    return wave, info, spectra, records


_worker_maker = None


def _worker(options, rows, seed):
    # Spawn creates fresh processes per call. Load lazily so an unreadable
    # template is a normal task exception, never an initializer restart loop.
    global _worker_maker
    if _worker_maker is None:
        _worker_maker = SpectrumMaker(**options)
    return _block(_worker_maker, rows, seed)


def make_catalog(targets, *, seed=1, nproc=1, **maker_options):
    """Generate observer-frame total spectra in the original row order.

    Supply an Astropy Table with unique nonnegative int64 TARGETID, Z_TRUE,
    MR and GR (rest-frame template coordinates), and MAG (DECam r AB).
    Other columns, including morphology, pass through without fiber losses.
    Return wavelength in Angstrom, flux in 1e-17 erg/s/cm²/Angstrom with
    shape (ntarget, nwave), and an annotated copy of the input table.
    Invalid individual models retain a FAILED row with an error and NaN flux.
    Input schema, template configuration and consistency errors abort the call.
    Use a guarded main entry point when nproc > 1 (spawn).
    """
    ids = _ids(targets)
    for key in _INPUT:
        if key not in targets.colnames or targets[key].ndim != 1 or targets[key].dtype.kind not in "iuf":
            raise ValueError(f"expected numeric column {key}")
    conflicts = set(targets.colnames).intersection(_OUTPUT)
    if conflicts:
        raise ValueError(f"reserved output columns already present: {sorted(conflicts)}")
    if not isinstance(seed, (int, np.integer)) or isinstance(seed, bool) or not 0 <= int(seed) < 2**32:
        raise ValueError("seed must be an unsigned 32-bit integer")
    if not isinstance(nproc, (int, np.integer)) or isinstance(nproc, bool) or nproc < 1:
        raise ValueError("nproc must be a positive integer")
    seed = int(seed)
    seeds = target_seeds(seed, ids)
    values = np.column_stack([np.ma.asarray(targets[k], dtype=float).filled(np.nan) for k in _INPUT])
    rows = list(zip(ids, seeds, values))
    nworker = min(int(nproc), len(rows))
    if nworker <= 1:
        blocks = [_block(SpectrumMaker(**maker_options), rows, seed)]
    else:
        parts = [rows[i*len(rows)//nworker:(i+1)*len(rows)//nworker] for i in range(nworker)]
        with ProcessPoolExecutor(nworker, mp_context=mp.get_context("spawn")) as pool:
            blocks = list(pool.map(_worker, repeat(maker_options), parts, repeat(seed)))
    wave, info, spectra, records = blocks[0]
    if len(blocks) > 1:
        for grid, config, _, entries in blocks[1:]:
            if not np.array_equal(grid, wave) or config != info:
                raise RuntimeError("workers disagree on the template library or wavelength grid")
            records.extend(entries)
        spectra = np.vstack([block[2] for block in blocks])
    truth = targets.copy()
    truth.meta.update(info)
    truth["SEED"] = seeds
    for j, (name, dtype) in enumerate(zip(_OUTPUT[1:], (np.int64, str, str, float, float, float))):
        truth[name] = np.array([row[j] for row in records], dtype=dtype)
    truth["VDISP"].unit = "km/s"
    truth["EWHBETA"].unit = "Angstrom"
    truth["HBETAFLUX"].unit = "erg/(s cm2)"
    return wave, spectra, truth


def attach_fits(truth, fits):
    """Left-join unique fit rows by TARGETID, preserving order and masks.

    FIT_PRESENT means a row was returned, irrespective of fit quality. Missing
    fits leave masked values. Name collisions use a FIT_ prefix.
    """
    ids, fit_ids = _ids(truth), _ids(fits)
    if "FIT_PRESENT" in truth.colnames or "FIT_PRESENT" in fits.colnames:
        raise ValueError("FIT_PRESENT is reserved")
    lookup = {tid: i for i, tid in enumerate(fit_ids)}
    index = np.array([lookup.get(tid, -1) for tid in ids], dtype=int)
    present = index >= 0
    result = truth.copy()
    result["FIT_PRESENT"] = present
    for col in fits.itercols():
        if col.name == "TARGETID":
            continue
        key = "FIT_" + col.name if col.name in truth.colnames else col.name
        if key in result.colnames:
            raise ValueError(f"ambiguous fit column {key}")
        values = MaskedColumn(name=key, dtype=col.dtype, unit=col.unit, length=len(ids),
                              shape=col.shape[1:], mask=True)
        values[present] = col[index[present]]
        result.add_column(values)
    return result
