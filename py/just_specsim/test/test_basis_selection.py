"""Small real FITS files for DESI basis selection and identity checks."""

from dataclasses import FrozenInstanceError
from hashlib import sha256
import os
from pathlib import Path

from astropy.io import fits
from astropy.table import Table
import numpy as np
import pytest

from just_specsim import specio


def basis(directory, label="v2.3", version="v2.3", *, named=True, objtype="BGS"):
    directory.mkdir(parents=True, exist_ok=True)
    path = directory / f"bgs_templates_{label}.fits"
    flux = fits.PrimaryHDU(np.array([[1., 2., 3.]]))
    flux.header["OBJTYPE"] = objtype
    if version is not None:
        flux.header["VERSION"] = version
    meta = fits.BinTableHDU(Table({"TEMPLATEID": [42]}))
    wave = fits.ImageHDU(np.array([4200., 4201., 4202.]))
    if named:
        flux.header["EXTNAME"], meta.name, wave.name = "FLUX", "METADATA", "WAVE"
    fits.HDUList([flux, meta, wave]).writeto(path)
    return path


def test_ambiguous_directory_never_uses_mtime(tmp_path):
    old = basis(tmp_path, label="v2.1", version="v2.1")
    new = basis(tmp_path)
    for path in (old, new):
        os.utime(path, (0, 0))
        with pytest.raises(ValueError, match="template_version"):
            specio.find_basis_template("BGS", indir=tmp_path)
    selected = specio.resolve_basis_template("BGS", template_dir=tmp_path, template_version="v2.1")
    assert selected.path == old.resolve()
    assert specio.resolve_basis_template("bgs", template_dir=tmp_path, template_file=new.name).path == new


def test_template_location_does_not_follow_cwd(tmp_path, monkeypatch):
    source = tmp_path / "source"
    templates = source / "example" / "DESI_templates"
    expected = basis(templates)
    env = basis(tmp_path / "configured")
    decoy = basis(tmp_path / "other" / "DESI_templates")
    monkeypatch.setattr(specio, "__file__", str(source / "py" / "just_specsim" / "specio.py"))
    for directory in (source, decoy.parent.parent):
        monkeypatch.chdir(directory)
        monkeypatch.delenv("DESI_BASIS_TEMPLATES", raising=False)
        assert specio.find_basis_template("BGS") == str(expected)
        monkeypatch.setenv("DESI_BASIS_TEMPLATES", str(env.parent))
        assert specio.find_basis_template("bgs") == str(env)
        assert specio.resolve_basis_template("BGS", template_dir=templates).path == expected
        assert specio.resolve_basis_template("BGS", template_file=expected).path == expected


def test_file_version_is_distinct_from_fits_version(tmp_path):
    path = basis(tmp_path, version="v2.2")
    digest = sha256(path.read_bytes()).hexdigest()
    with pytest.warns(UserWarning, match="VERSION"):
        info = specio.resolve_basis_template("BGS", template_file=path, template_version="v2.3",
                                            header_version="v2.2", template_sha256=digest.upper())
    assert isinstance(info.path, Path) and info.path == path.resolve()
    assert (info.version, info.header_version, info.sha256) == ("v2.3", "v2.2", digest)
    with pytest.raises(FrozenInstanceError):
        info.version = "v2.2"


@pytest.mark.parametrize("key,bad", [("template_version", "v9.9"), ("header_version", "v9.9"),
                                     ("template_sha256", "f" * 64), ("template_sha256", "23"),
                                     ("template_sha256", 23)])
def test_pin_mismatch_is_an_error(tmp_path, key, bad):
    path = basis(tmp_path)
    with pytest.raises(ValueError, match=key):
        specio.resolve_basis_template("BGS", template_file=path, **{key: bad})


def test_missing_version_and_incompatible_type(tmp_path):
    path = basis(tmp_path, version=None)
    assert specio.resolve_basis_template("BGS", template_file=path).header_version is None
    with pytest.raises(ValueError, match="header_version"):
        specio.resolve_basis_template("BGS", template_file=path, header_version="v2.3")
    wrong = basis(tmp_path / "wrong", objtype="LRG")
    with pytest.raises(ValueError, match="OBJTYPE"):
        specio.resolve_basis_template("BGS", template_file=wrong)


@pytest.mark.parametrize("named", [True, False])
def test_read_explicit_path_for_named_and_legacy_hdus(tmp_path, named):
    path = basis(tmp_path, named=named)
    flux, wave, meta = specio.read_basis_templates("BGS", infile=path)
    np.testing.assert_array_equal(flux, [[1., 2., 3.]])
    np.testing.assert_array_equal(wave, [4200., 4201., 4202.])
    assert meta["TEMPLATEID"][0] == 42
    assert specio.read_basis_templates("BGS", onlymeta=True, infile=path)["TEMPLATEID"][0] == 42


def test_malformed_named_file_does_not_fall_back_to_positional_data(tmp_path):
    path = basis(tmp_path)
    with fits.open(path, mode="update") as hdus:
        hdus[2].name = "ERROR"
    with pytest.raises((KeyError, ValueError), match="WAVE"):
        specio.read_basis_templates("BGS", infile=path)


def test_unlabelled_primary_and_reordered_named_metadata(tmp_path):
    path = basis(tmp_path)
    with fits.open(path, mode="update") as hdus:
        del hdus[0].header["EXTNAME"]
        hdus.insert(1, fits.BinTableHDU(Table({"TEMPLATEID": [-1]}), name="OTHER"))
    assert specio.read_basis_templates("BGS", infile=path, onlymeta=True)["TEMPLATEID"][0] == 42
    flux, wave, meta = specio.read_basis_templates("BGS", infile=path)
    np.testing.assert_array_equal(flux, [[1., 2., 3.]])
    np.testing.assert_array_equal(wave, [4200., 4201., 4202.])
    assert meta["TEMPLATEID"][0] == 42


def test_symlink_file_label_matches_provenance(tmp_path):
    real = basis(tmp_path / "archive")
    link = tmp_path / "bgs_templates_current.fits"
    link.symlink_to(real)
    with pytest.warns(UserWarning, match="VERSION"):
        info = specio.resolve_basis_template("BGS", template_file=link, template_version="current")
    assert info.path.name == link.name
    assert info.path.samefile(real)
    assert info.sha256 == sha256(real.read_bytes()).hexdigest()
