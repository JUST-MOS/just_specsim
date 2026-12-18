"""Optional integration tests using a synthetic source and the actual JUST ETC."""
from pathlib import Path
from types import SimpleNamespace
import sys

from astropy.io import fits
import numpy as np
import pytest

pytest.importorskip("just_etc")
from just_etc.lenghu_sky import ZENITH_DEG
from just_specsim import maker
import simulate_justspecsim_spectrum as bridge


class SyntheticSource:
    """One signed model with a true blank interval and a separate invalid interval."""

    def __init__(self, **kwargs):
        self.basis = SimpleNamespace(path=Path("bgs_templates_demo.fits"), version="demo",
                                     header_version="v1", sha256="a" * 64)

    def __call__(self, *, target_ids, apparent_magnitude, **kwargs):
        wave = np.arange(3200., 11101.)
        flux = np.ones_like(wave)
        flux[(wave >= 4100) & (wave < 4400)] = -1.
        flux[(wave >= 4900) & (wave < 5200)] = 0.
        meta = dict(NATIVE_R=18., MAG=apparent_magnitude, SEED=11, TEMPLATEID=30007,
                    BANDCOV=True, MAGCORR=1.)
        return wave, flux, meta, dict(VDISP=100.)


def test_cli_defaults_and_lsf_selection(monkeypatch):
    monkeypatch.setattr(sys, "argv", ["bridge"])
    assert bridge._parse_args().zenith_angle == pytest.approx(ZENITH_DEG)
    assert bridge._parse_args().spectral_model == "center"
    monkeypatch.setattr(sys, "argv", ["bridge", "--spectral-model", "just_lsf"])
    assert bridge._parse_args().spectral_model == "just_lsf"


def test_preserve_negative_model_values():
    with pytest.warns(RuntimeWarning, match="negative"):
        _, result = bridge._validate_specsim_spectrum([4100., 4200., 4300.], [-1., 0., 1.])
    np.testing.assert_array_equal(result, [-1., 0., 1.])


@pytest.mark.parametrize("mode", ["center", "just_lsf"])
def test_redrock_weights_and_provenance(mode, monkeypatch, tmp_path):
    monkeypatch.setattr(maker, "SpectrumMaker", SyntheticSource)
    monkeypatch.setattr(bridge, "_plot_simulated_spectrum", lambda *a, **kw: tmp_path / "plot.png")
    tid = 2**54 + 7
    with pytest.warns(RuntimeWarning, match="negative"):
        product = bridge.simulate_justspecsim_spectrum(
            target_id=tid, calc_mode="fast", spectral_model=mode, output=tmp_path / "output.fits")
    with fits.open(product, checksum=True) as h:
        assert all(ext.verify_checksum() == 1 and ext.verify_datasum() == 1 for ext in h)
        assert h["FIBERMAP"].data["TARGETID"][0] == tid
        assert h[0].header["SKYMODEL"] == "lenghu-dark"
        assert h[0].header["BASEHASH"] == "a" * 64
        assert h[0].header["SIMTID"] == 30007
        if mode == "just_lsf":
            assert h[0].header["SPECMOD"] == mode
            assert h["B_RESOLUTION"].data.shape[1] == 33
        wave = h["B_WAVELENGTH"].data
        weights = h["B_IVAR"].data[0]
        bad = (wave > 4200) & (wave < 4300)
        blank = (wave > 5000) & (wave < 5100)
        assert bad.any() and np.all(weights[bad] == 0)
        assert blank.any() and np.all(weights[blank] > 0)
