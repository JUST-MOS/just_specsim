"""Check a wheel installed outside the checkout before releasing it."""
import sys
from importlib.metadata import distribution
from pathlib import Path
from runpy import run_path
from zipfile import ZipFile

import just_specsim
from just_specsim.templates import EMSpectrum


def check_install(wheel, tag=None):
    source = Path(__file__).resolve().parents[2] / "py" / "just_specsim"
    package = Path(just_specsim.__file__).resolve().parent
    dist = distribution("just_specsim")
    expected = run_path(str(source / "_version.py"))["__version__"]
    if package != Path(dist.locate_file("just_specsim")).resolve() or package == source:
        raise RuntimeError(f"Expected the installed wheel, got {package}")
    if dist.version != expected or just_specsim.__version__ != expected:
        raise RuntimeError(f"Version mismatch with source {expected}")
    if tag is not None and tag != f"v{expected}":
        raise ValueError(f"Tag {tag} does not match v{expected}")
    with ZipFile(wheel) as archive:
        if any(f.endswith("/scripts/template_main_script") for f in archive.namelist()):
            raise RuntimeError("The DESI skeleton script must not be installed")
    for name in ("forbidden_lines.ecsv", "forbidden_mogs.fits", "recombination_lines.ecsv"):
        if (source / "data" / name).read_bytes() != (package / "data" / name).read_bytes():
            raise RuntimeError(f"Packaged line data differ for {name}")
    EMSpectrum()
    print(f"Verified just_specsim {expected} at {package}")


if __name__ == "__main__":
    check_install(*sys.argv[1:])
