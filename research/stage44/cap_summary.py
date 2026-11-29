"""Assemble the new cap atlas with the prior positive tail and area budgets."""
import argparse
import hashlib
import json
from fractions import Fraction
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"stage28"))
from stage28_common import S11, S19, arb, load, dump
from assemble_source import previous_bounds, restrict

OUT = HERE/"results"


def enclosure(lower,upper):
    assert lower<=upper
    return dict(lower=str(lower.lower()),upper=str(upper.upper()))


def calculate(path,cut):
    data = path.read_bytes()
    rows = [json.loads(line) for line in data.splitlines()]
    active = [row for row in rows if Fraction(row["Z"][1])<=cut]
    for sign in (-1,1):
        labels = sorted(tuple(map(Fraction,row["Z"])) for row in active if row["sign"]==sign)
        assert labels[0][0]==0 and labels[-1][1]==cut
        assert all(a<b for a,b in labels)
        assert all(h==l for (_,h),(l,_) in zip(labels,labels[1:]))
    L=U=arb(0)
    for row in active:
        l = sum(arb(p["lower"]).lower() for p in row["patches"]).lower()
        u = sum(arb(p["upper"]).upper() for p in row["patches"]).upper()
        assert abs(l-arb(row["lower"])).upper() < arb("1e-45")
        assert abs(u-arb(row["upper"])).upper() < arb("1e-45")
        L+=l
        U+=u
    direct = enclosure(L,U)
    tlo,thi,_ = restrict(previous_bounds(),cut,Fraction(24))
    tlo=max(arb(0),tlo)
    tail = enclosure(tlo,thi)
    complement = load(S19/"results/full_cap_budget.json")
    comp_area = arb(complement["complete_complement_geometry_upper"]).upper()
    phase = {k:arb(v) for k,v in complement["covered"].items()}
    comp_l = max(arb(0),(phase["average_lower"]-phase["cap_error_upper"]).lower())
    comp_u = min(comp_area,(phase["average_upper"]+phase["cap_error_upper"]+
                            arb(complement["remaining_geometry_upper"])).upper())
    L,U = (L+tlo+comp_l).lower(),(U+thi+comp_u).upper()
    geometry = load(S11/"results/validation.json")["critical"]
    Glo = arb(geometry["main_lower"]).lower()
    Ghi = (arb(geometry["main_upper"])+arb("2.997e-16")).upper()
    assert comp_area<arb("2.997e-16")
    flo,fhi = (L/Ghi).lower(),(U/Glo).upper()
    width = ((fhi-flo)/(fhi+flo)).upper()
    ref = max((v for v in load(HERE.parent/"stage34/results/caps.json") if v["case"]=="critical"),
              key=lambda r:r["label_nodes_per_panel"])
    assert flo<arb(ref["cap_fraction"])<fhi
    return dict(kappa="0.001", n=20, nu=0, cap_radius="0.4", source_radius=10, observer_radius=30,
                cut=str(cut), strips=len(active), patches=sum(len(row["patches"]) for row in active),
                leaves=sum(p["leaves"] for row in active for p in row["patches"]),
                atlas_sha256=hashlib.sha256(data).hexdigest(),
                direct=direct, main_tail=tail, complement=enclosure(comp_l,comp_u),
                sky_area=enclosure(Glo,Ghi), cap_area=enclosure(L,U),
                cap_fraction=enclosure(flo,fhi), relative_halfwidth_upper=str(width),
                meets_ten_percent=bool(width<arb(".1")),
                independent_ray_fraction=ref["cap_fraction"])


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--atlas",type=Path,default=OUT/"cap_atlas.jsonl")
    ap.add_argument("--cut",type=Fraction,default=Fraction(8))
    ap.add_argument("--output",type=Path,default=OUT/"cap_certificate.json")
    args=ap.parse_args()
    result=calculate(args.atlas,args.cut)
    dump(args.output,result)
    print(json.dumps(result,indent=2))
