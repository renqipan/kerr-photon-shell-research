"""Build the deterministic manuscript replay archive from the explicit file list."""

import argparse
from hashlib import sha256
import json
from pathlib import Path, PurePosixPath
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
VERSION = json.loads((HERE / "settings.json").read_text())["supplement_version"]
ARCHIVE = HERE / f"kerr-prd-reproduction-v{VERSION}.zip"


def build(output):
    names = (HERE / "FILES").read_text().splitlines()
    if sorted(set(names)) != names:
        raise ValueError("FILES must contain sorted, unique repository paths")

    hashes = {}
    output.parent.mkdir(parents=True, exist_ok=True)
    with ZipFile(output, "w", compression=ZIP_DEFLATED, compresslevel=9) as archive:
        for name in names:
            member = PurePosixPath(name)
            if member.is_absolute() or ".." in member.parts:
                raise ValueError(f"Invalid archive path {name}")
            data = (ROOT / name).read_bytes()
            hashes[name] = sha256(data).hexdigest()
            archive.writestr(ZipInfo(name), data, compress_type=ZIP_DEFLATED, compresslevel=9)
        archive.writestr(ZipInfo("manifest.json"), json.dumps(hashes, indent=2) + "\n")
    checksum = output.with_name(output.name + ".sha256")
    digest = sha256(output.read_bytes()).hexdigest()
    checksum.write_text(f"{digest}  {output.name}\n")
    print(f"{len(hashes)} files in {output}\nSHA-256 {digest}  ({checksum.name})")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ARCHIVE)
    build(parser.parse_args().output)
