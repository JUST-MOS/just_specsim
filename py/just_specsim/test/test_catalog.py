"""Catalog behavior without installing the external BGS template library."""
from types import SimpleNamespace

from astropy.table import MaskedColumn, Table
import numpy as np
import pytest

from just_specsim import catalog


class TinyMaker:
    def __init__(self, *, template_file):
        self.wave = np.array([3200., 6200., 11100.])
        self.basis = SimpleNamespace(path=template_file, sha256="a"*64,
                                     version="2.3", header_version="2.3")

    def __call__(self, z, Mr, color, *, seed, target_ids, apparent_magnitude):
        if color < 0:
            raise ValueError("test template failure")
        tid = target_ids[0]
        val = catalog.target_seeds(seed, target_ids)[0]
        meta = Table(dict(TARGETID=[tid], SEED=[val], TEMPLATEID=[42]))
        obj = Table(dict(TARGETID=[tid], VDISP=[121.], EWHBETA=[5.], HBETAFLUX=[2e-17]))
        flux = np.array([z, Mr+25, color]) * 10**(-.4*(apparent_magnitude-20))
        return self.wave, flux, meta[0], obj[0]


@pytest.fixture
def targets(monkeypatch):
    monkeypatch.setattr(catalog, "SpectrumMaker", TinyMaker)
    t = Table(dict(TARGETID=[2**54+7, 6, 11], Z_TRUE=[.1, .2, .3], MR=[-19., -20., -21.],
                   GR=[.8, -.1, .6], MAG=[20., 19., 21.], R_EFF=[.4, .6, .8]))
    t["R_EFF"].unit = "arcsec"
    return t


def run(t, **kwargs):
    return catalog.make_catalog(t, template_file="toy.fits", **kwargs)


def test_catalog_failure_and_fits_roundtrip(targets, tmp_path):
    wave, flux, truth = run(targets, seed=13)
    np.testing.assert_array_equal(wave, TinyMaker(template_file="toy.fits").wave)
    assert flux.shape == (3, 3)
    np.testing.assert_allclose(flux[0], [.1, 6., .8])
    assert np.isnan(flux[1]).all()
    np.testing.assert_allclose(flux[2], np.array([.3, 4., .6]) * 10**(-.4))
    assert "STATUS" not in targets.colnames
    path = tmp_path / "truth.fits"
    truth.write(path)
    recovered = Table.read(path, character_as_bytes=False)
    for key in targets.colnames:
        np.testing.assert_array_equal(recovered[key], targets[key])
    assert recovered["R_EFF"].unit == targets["R_EFF"].unit
    assert recovered["STATUS"].tolist() == ["OK", "FAILED", "OK"]
    assert "test template failure" in recovered["ERROR"][1]
    assert recovered["TEMPLATEID"][2] == 42
    assert recovered["VDISP"][0] == 121. and recovered["EWHBETA"][0] == 5.
    assert recovered["HBETAFLUX"][0] == 2e-17
    assert recovered.meta["BASEHASH"] == "a"*64 and recovered.meta["ROOTSEED"] == 13
    np.testing.assert_array_equal(recovered["SEED"], catalog.target_seeds(13, targets["TARGETID"]))


def test_permutation_singleton_and_masked_input(targets):
    _, flux, truth = run(targets, seed=123)
    order = [2, 0, 1]
    _, shuffled, meta = run(targets[order], seed=123)
    np.testing.assert_array_equal(shuffled, flux[order])
    np.testing.assert_array_equal(meta["SEED"], truth["SEED"][order])
    _, one, single = run(targets[[2]], seed=123)
    np.testing.assert_array_equal(one, flux[[2]])
    assert single["SEED"][0] == truth["SEED"][2]
    targets["MAG"] = MaskedColumn(targets["MAG"], mask=[True, False, False])
    _, values, t = run(targets)
    assert np.isnan(values[0]).all() and t["STATUS"][0] == "FAILED"
    assert t["MAG"].mask[0] and t["STATUS"][2] == "OK"


def test_left_join_preserves_failed_and_unfitted_targets(targets, tmp_path):
    _, _, truth = run(targets)
    fits = Table(dict(TARGETID=[11, 2**54+7, 44], Z=[.3, .1, .4], MAG=[23., 20., 19.]))
    fits["ZWARN"] = MaskedColumn([0, 4, 1], mask=[True, False, False])
    result = catalog.attach_fits(truth, fits)
    np.testing.assert_array_equal(result["TARGETID"], truth["TARGETID"])
    np.testing.assert_array_equal(result["MAG"], targets["MAG"])
    assert result["FIT_PRESENT"].tolist() == [True, False, True]
    assert result["STATUS"][1] == "FAILED" and result["FIT_MAG"][2] == 23.
    assert result["Z"].mask.tolist() == [False, True, False]
    assert result["ZWARN"].mask.tolist() == [False, True, True]
    assert result["Z"][0] == .1 and result["Z"][2] == .3
    result.write(tmp_path / "joined.fits")
    read = Table.read(tmp_path / "joined.fits")
    assert read["Z"].mask.tolist() == [False, True, False]
    empty = catalog.attach_fits(truth, fits[:0])
    assert not empty["FIT_PRESENT"].any() and empty["Z"].mask.all()
    assert "FIT_PRESENT" not in truth.colnames
    with pytest.raises(ValueError, match="TARGETID"):
        catalog.attach_fits(truth, fits[[0, 0]])
    with pytest.raises(ValueError, match="TARGETID"):
        catalog.attach_fits(truth[[0, 0]], fits)


@pytest.mark.parametrize("ids", [[1, 1, 2], [-1, 2, 3], [1., 2., 3.],
                                 np.array([1, 2, 2**63], dtype=np.uint64),
                                 MaskedColumn([1, 2, 3], mask=[False, True, False])])
def test_reject_unsafe_targetid(targets, ids):
    targets["TARGETID"] = ids
    with pytest.raises(ValueError, match="TARGETID"):
        run(targets)


@pytest.mark.parametrize("options", [dict(seed=-1), dict(seed=2**32), dict(nproc=0),
                                     dict(nproc=True), dict(seed=1.5)])
def test_catalog_rejects_invalid_controls(targets, options):
    with pytest.raises(ValueError):
        run(targets, **options)
