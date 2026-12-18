"""End-to-end BGS tests using small artificial continua and real line tables."""
import hashlib

import numpy as np
import pytest
from astropy.io import fits
from astropy.table import Table
from speclite.filters import load_filter

from just_specsim import SpectrumMaker


@pytest.fixture
def basis(tmp_path):
    # Do not assume a physical TEMPLATEID is the zero-based row number.
    path = tmp_path / "bgs_templates_v1.fits"
    wave = np.geomspace(500., 60000., 24000)
    flux = 1.e-17 * np.array([(wave/5500.)**s for s in [-.6, .25]])
    meta = Table(dict(TEMPLATEID=[70001, 8], DECAM_R=[18., 19.],
                      SDSS_UGRIZ_ABSMAG_Z01=[[0., -20.3, -21., 0., 0.],
                                            [0., -19.6, -20., 0., 0.]],
                      D4000=[1.2, 1.6], HBETA_LIMIT=[0, 0], HBETA_CONTINUUM=[1.e-17]*2))
    primary = fits.PrimaryHDU(flux)
    primary.header.update(EXTNAME="FLUX", VERSION="v0")
    fits.HDUList([primary, fits.BinTableHDU(meta, name="METADATA"),
                  fits.ImageHDU(wave, name="WAVE")]).writeto(path)
    return path


def test_template_and_line_data_independent_of_cwd(basis, monkeypatch, tmp_path):
    digest = hashlib.sha256(basis.read_bytes()).hexdigest()
    maker = SpectrumMaker(template_dir=basis.parent, template_version="v1",
                          template_sha256=digest, header_version="v0")
    other = tmp_path / "other"
    other.mkdir()
    monkeypatch.chdir(other)
    wave, flux, meta, obj = maker(.1, -21., .7, seed=1, saveto=other)
    assert len(wave) == len(flux) == 32001
    np.testing.assert_allclose(wave[[0, -1]], [3600., 10000.])
    assert meta["MAG"] == 18. and meta["TEMPLATEID"] == 70001
    assert meta["SEED"] == 1 and obj["TARGETID"] == meta["TARGETID"] == 0
    assert not meta["BANDCOV"]
    assert meta["MAGFILTER"] == "decam2014-r"
    saved = Table.read(other / "meta.fits")
    assert saved.meta["BASEHASH"] == digest
    assert saved.meta["BASEVER"] == "v1" and saved.meta["HDRVER"] == "v0"
    assert saved["TEMPLATEID"][0] == 70001
    assert fits.getheader(other / "spectra.fits")["BASEHASH"] == digest
    assert np.isfinite(flux).all() and np.all(flux > 0)


def test_target_seeds_follow_ids_and_explicit_magnitude(basis):
    maker = SpectrumMaker(template_file=basis, header_version="v0")
    args = np.array([[.1, -21., .7], [.25, -20., .4]])
    ids = np.array([2**46+1, 1])
    mags = np.array([20.5, 21.])
    w, f, m, o = maker(*args.T, target_ids=ids, apparent_magnitude=mags, seed=17)
    _, g, n, p = maker(*args[::-1].T, target_ids=ids[::-1],
                       apparent_magnitude=mags[::-1], seed=17)
    assert m["BANDCOV"].all()
    np.testing.assert_array_equal(m["TARGETID"], ids)
    np.testing.assert_array_equal(o["TARGETID"], ids)
    np.testing.assert_array_equal(m["TEMPLATEID"], [70001, 8])
    np.testing.assert_array_equal(m["SEED"], n["SEED"][::-1])
    assert m["SEED"][0] != m["SEED"][1]
    np.testing.assert_array_equal(f, g[::-1])
    np.testing.assert_array_equal(o["VDISP"], p["VDISP"][::-1])
    filt = load_filter("decam2014-r")
    np.testing.assert_allclose(filt.get_ab_magnitude(f * 1e-17, w), mags, atol=1e-9, rtol=0.)
    _, faint, row, lines = maker(*args[0], seed=17, target_ids=ids[:1], apparent_magnitude=21.5)
    np.testing.assert_allclose(faint, f[0]*10**(-.4), rtol=1e-10, atol=0.)
    assert lines["EWHBETA"] == o["EWHBETA"][0] > 0
    assert lines["HBETAFLUX"] / o["HBETAFLUX"][0] == pytest.approx(10**(-.4))
    assert row["FLUX_R"] == pytest.approx(10**((22.5-21.5)/2.5))
    assert row["NATIVE_R"] == 18. and row["MAG"] == 21.5
    assert row["MR_TRUE"] == -21. and row["GR_TRUE"] == .7


def test_no_silent_filter_extrapolation(basis):
    with pytest.raises(ValueError, match="decam2014-r"):
        SpectrumMaker(template_file=basis, header_version="v0", wave=np.arange(4000., 9000.))(
            .1, -21., .7, apparent_magnitude=21.)
    maker = SpectrumMaker(template_file=basis, header_version="v0")
    with pytest.raises(ValueError, match="decam2014-r"):
        maker(6., -21., .7, apparent_magnitude=21.)


def test_invalid_targets_and_seed_are_rejected(basis):
    maker = SpectrumMaker(template_file=basis, header_version="v0")
    for ids in ([1, 1], [1.1, 2.], [1], [-1, 2], [1, 2**63]):
        with pytest.raises(ValueError, match="TARGETID"):
            maker([.1, .2], [-21., -20.], [.7, .4], target_ids=ids)
    for seed in (-1, 1.1, True, 2**32):
        with pytest.raises(ValueError, match="seed"):
            maker(.1, -21., .7, seed=seed)
    for mag in (np.nan, [1., 2.]):
        with pytest.raises(ValueError, match="apparent_magnitude"):
            maker(.1, -21., .7, apparent_magnitude=mag)


def test_bad_basis_identity_rejected(basis):
    with fits.open(basis, mode="update") as hdus:
        hdus["METADATA"].data["TEMPLATEID"][:] = 1
    with pytest.raises(ValueError, match="TEMPLATEID"):
        SpectrumMaker(template_file=basis, header_version="v0")


def test_native_grid_precision_is_preserved_for_line_model(basis):
    # The line engine uses log10(basewave). A silent float32->float64 change
    # there alters the line profiles even at the same wavelength centers.
    with fits.open(basis, mode="update") as hdus:
        hdus["WAVE"].data = hdus["WAVE"].data.astype(np.float32)
    maker = SpectrumMaker(template_file=basis, header_version="v0")
    assert maker.maker.basewave.dtype.itemsize == 4


def test_requested_filter_must_be_covered_and_named(basis):
    maker = SpectrumMaker(template_file=basis, header_version="v0")
    w, f, m, _ = maker(.2, -21., .7, mag_filter="decam2014-g", apparent_magnitude=21.)
    assert m["MAGFILTER"] == "decam2014-g"
    assert load_filter("decam2014-g").get_ab_magnitude(f*1e-17, w) == pytest.approx(21.)
    with pytest.raises(ValueError, match="wise2010-W1"):
        maker(.2, -21., .7, mag_filter="wise2010-W1", apparent_magnitude=21.)


def test_parallel_catalog_order_and_missing_data(basis):
    from just_specsim.catalog import make_catalog

    sources = Table(dict(TARGETID=[8, 42, 10], Z_TRUE=[.1, .2, .3], MR=[-21., -20., -21.],
                         GR=[.7, .4, .7], MAG=[21., 20., np.nan]))
    options = dict(template_file=basis, header_version="v0", seed=17)
    w, f, a = make_catalog(sources, nproc=1, **options)
    x, g, b = make_catalog(sources[::-1], nproc=2, **options)
    np.testing.assert_array_equal(w, x)
    np.testing.assert_array_equal(f, g[::-1])
    assert a.meta == b.meta and a.meta["BASEFILE"] == basis.name
    for key in a.colnames:
        np.testing.assert_array_equal(a[key], b[key][::-1])
    assert list(a["STATUS"]) == ["OK", "OK", "FAILED"]


def test_catalog_rejects_incomplete_shared_grid(basis):
    from just_specsim.catalog import make_catalog

    targets = Table(dict(TARGETID=[11], Z_TRUE=[.1], MR=[-21.], GR=[.7], MAG=[20.]))
    with pytest.raises(ValueError, match="Output.*decam2014-r"):
        make_catalog(targets, wave=np.arange(4000., 9000.), template_file=basis)


def test_catalog_missing_version_matches_single_source(basis):
    from just_specsim.catalog import make_catalog

    with fits.open(basis, mode="update") as hdus:
        del hdus[0].header["VERSION"]
    targets = Table(dict(TARGETID=[11], Z_TRUE=[.1], MR=[-21.], GR=[.7], MAG=[20.]))
    _, _, truth = make_catalog(targets, template_file=basis)
    _, _, meta, _ = SpectrumMaker(template_file=basis)(.1, -21., .7, apparent_magnitude=20.)
    assert truth.meta["HDRVER"] == meta.meta["HDRVER"] == "unknown"
