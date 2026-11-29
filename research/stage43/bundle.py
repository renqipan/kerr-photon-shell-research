"""Build the portable author-review archive from an explicit set of research inputs."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
INPUTS = (
    "stage9/results/expanded_areas.csv",
    "stage11/results/validation.json",
    "stage11/results/main_017_b16384.json",
    "stage11/results/outside/outside_017_b16384.json",
    "stage11/results/tails/tail_017_p256.json",
    "stage19/results/full_cap_budget.json",
    "stage21/results/growing_tail.json",
    "stage28/results/case_precision.json",
    "stage28/results/source.json",
    "stage31/model.py",
    "stage31/finite.py",
    "stage32/observables.py",
    "stage34/reference.py",
    "stage34/reproduce.py",
    "stage34/results/geometry.json",
    "stage38/figure_package/figures.py",
    "stage38/figure_package/data_manifest.json",
    "stage39/certificate.py",
    "stage39/results/finite_certificate.json",
    "stage39/finite_error.md",
    "stage40/reproduce.py",
    "stage41/replay_flash.py",
    "stage42/replay.py",
    "stage42/figures/02-screen-collapse.pdf",
    "stage42/figures/05-source-selection.pdf",
)


def package(output):
    research = ROOT/"research"
    files = [research/name for name in INPUTS]
    files.extend((research/"stage38/figure_package/data").glob("*"))
    for pattern in ("*.md","*.py","requirements.txt","results/*.json","figures/*.pdf"):
        files.extend(HERE.glob(pattern))
    manifest = {}
    output.parent.mkdir(parents=True,exist_ok=True)
    with ZipFile(output,"w",compression=ZIP_DEFLATED,compresslevel=9) as archive:
        for file in sorted(set(files)):
            name = file.relative_to(ROOT).as_posix()
            content = file.read_bytes()
            manifest[name] = sha256(content).hexdigest()
            archive.writestr(ZipInfo(name),content,compress_type=ZIP_DEFLATED)
        archive.writestr(ZipInfo("manifest.json"),json.dumps(manifest,indent=2)+"\n")
    print(f"{len(manifest)} files in {output}")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    package(parser.parse_args().output)
