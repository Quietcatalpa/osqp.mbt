"""Check the exact archive produced by moon package before shipping it."""
from hashlib import sha256
from pathlib import Path
import sys
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parents[1]
DATA = "testdata/maros_meszaros/"
PROBLEMS = ("HS21", "HS35", "HS35MOD", "HS51", "HS52", "HS268", "QPTEST")
# GTSAM LICENSE.BSD, normalized to LF.
BSD_SHA256 = "2ad6e7b1241dbc16dcdcd7d3317abb0702b61b8cacf0a7d4bd8a4e92eee44925"


def check(archive):
    required = ["LICENSE", "NOTICE", "THIRD_PARTY_LICENSES/AMD-BSD-3-Clause.txt",
                "THIRD_PARTY_LICENSES/OSQP-Apache-2.0.md",
                DATA + "SOURCE.md", DATA + "LICENSE.BSD"]
    required.extend(DATA + name + ".QPS" for name in PROBLEMS)
    with ZipFile(archive) as package:
        for path in required:
            if package.namelist().count(path) != 1:
                raise SystemExit(f"Missing or duplicate archive entry: {path}")
            content = package.read(path)
            if not content or content != (ROOT / path).read_bytes():
                raise SystemExit(f"Empty or modified archive entry: {path}")
        license_text = package.read(DATA + "LICENSE.BSD").replace(b"\r\n", b"\n")
        if sha256(license_text).hexdigest() != BSD_SHA256:
            raise SystemExit("Check the full GTSAM BSD notice against upstream")
    print("PASS  Packaged licenses, notices and seven GTSAM QPS inputs")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit("Usage: python scripts/check_package.py <package.zip>")
    check(sys.argv[1])
