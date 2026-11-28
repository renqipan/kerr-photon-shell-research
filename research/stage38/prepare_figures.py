"""Extract the self-contained manuscript plotting input snapshot."""
import csv
import hashlib
import json
from pathlib import Path
import shutil

HERE = Path(__file__).resolve().parent
RESEARCH = HERE.parent
OUT = HERE/"figure_package"
DATA = OUT/"data"


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path):
    return json.loads((RESEARCH/path).read_text())


def rows(name, source, records, columns, manifest):
    path = DATA/name
    with path.open("w",newline="") as stream:
        writer = csv.DictWriter(stream,columns,lineterminator="\n",extrasaction="ignore")
        writer.writeheader()
        writer.writerows(records)
    manifest[f"data/{name}"] = dict(sha256=digest(path),source=f"research/{source}",
                                    source_sha256=digest(RESEARCH/source),rows=len(records))


def run():
    manifest = {}
    source = "stage34/results/geometry.json"
    records = [r for r in read(source)["geometry"] if r["family"] in ("critical","ordinary")]
    rows("screen_areas.csv",source,records,
         ["family","kappa","b","n","s","area","relative_refinement","leading","corrected","strong_deflection"],manifest)
    source = "stage31/results/model_grid.csv"
    copied = DATA/"crossover.csv"
    shutil.copyfile(RESEARCH/source,copied)
    manifest["data/crossover.csv"] = dict(sha256=digest(copied),source=f"research/{source}",
                                       source_sha256=digest(RESEARCH/source),rows=len(copied.read_text().splitlines())-1)
    source = "stage32/results/observables.json"
    lapses = read(source)
    rows("lapses.csv",source,lapses["exact_events"],
         ["n","b","nu","sign","Z","scaled_fractional_order","k_phi","k_time_over_M","b_gap_over_M","gap_limit"],manifest)
    rows("equatorial.csv",source,lapses["equatorial"],
         ["kappa","k_phi","model_k_phi","gap_minus_log"],manifest)
    source = "stage33/results/occupations.json"
    occ = read(source)
    payload = dict(limit_caps=occ["limit"]["caps"],limit_bands=occ["limit"]["equatorial_bands"],
                   finite=[{k:r[k] for k in ("b","n","Xmax","label_nodes","width_nodes","cap_fractions","band_fractions")}
                           for r in (occ["finite"][-2],occ["finite"][-1])],
                   benchmark_certificate=occ["benchmark_certificate"])
    path = DATA/"source.json"
    path.write_text(json.dumps(payload,indent=2)+"\n")
    manifest["data/source.json"] = dict(sha256=digest(path),source=f"research/{source}",source_sha256=digest(RESEARCH/source))
    source = "stage37/results/negative_overlap.json"
    rows("negative_overlap.csv",source,read(source)["rows"],
         ["case","b","n","L","tau","log_ratio_model","log_ratio_finite_edge_factors","predicted_log_ratio","area_refinement"],manifest)
    (OUT/"data_manifest.json").write_text(json.dumps(dict(schema=1,files=manifest),indent=2)+"\n")


if __name__=="__main__":
    run()
