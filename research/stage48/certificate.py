"""Compile the integer classifier, verify the partitions, and combine Arb areas."""
import argparse
from fractions import Fraction
import gzip
from hashlib import sha256
from itertools import chain
import json
from pathlib import Path
import subprocess
import sys
import tempfile
from time import sleep

from atlas import HERE, S, DEGREE, ANGULAR, arb, ctx, DENSITY_SCALE
sys.path.insert(0,str(HERE.parents[1]))
from reproducibility.check_coverage import GEOMETRY, check_strips, check_tail, read_cells, number

Q = 1 << 24


def load_strip(directory,i,sign):
    raw = gzip.decompress((directory/f"atlas_{i:02d}_{sign}.json.gz").read_bytes())
    data = json.loads(raw)
    assert data["Z"] == [i/8,(i+1)/8] and data["sign"] == sign
    assert data["scale"] == S and data["degree"] == DEGREE and data["angular"] == ANGULAR
    assert data["pi"] == [int((S*arb.pi()).lower().floor().fmpz()),
                          int((S*arb.pi()).upper().ceil().fmpz())]
    return data,sha256(json.dumps(data,sort_keys=True,separators=(',',':')).encode()).hexdigest()


def encode(p, depth, pi):
    assert len(p["coeff"])==len(p["errors"])==3
    assert all(len(t)==DEGREE**2 for t in p["coeff"])
    assert len(p["angles"])==ANGULAR+1 and all(len(t)==4 for t in p["angles"])
    stream = chain([depth],pi,p["errors"],*p["coeff"],*p["angles"])
    values = list(stream)
    assert all(type(x)==int and abs(x)<(1<<60) for x in values)
    return " ".join(map(str,values))


def strip(exe, directory, i, sign, depth):
    data,digest = load_strip(directory,i,sign)
    pieces = data["patches"]
    payload = [str(len(pieces))]+[encode(p,depth,data["pi"]) for p in pieces]
    result = subprocess.run([str(exe)],input="\n".join(payload)+"\n",
                            stdout=subprocess.PIPE,text=True,check=True)
    output = []
    for line,p in zip(result.stdout.splitlines(),pieces,strict=True):
        low,high,count,partial,wide = map(int,line.split())
        assert 0<=low<=high and 0<=wide<=partial<=count
        z,dz,v,dv,sh = map(arb,p["coordinates"])
        factor = arb(p["factor"])
        assert dz>0 and dv>0 and factor>0 and factor.overlaps(dz*dv/DENSITY_SCALE)
        unit = 4*factor/(S*Q*(1<<depth))
        lower,upper = (unit*low).lower(),(unit*high).upper()
        output.append(dict(lower=str(lower),upper=str(upper),leaves=count,partial=partial,
                           wide=wide,units=[low,high],factor=p["factor"],coordinates=p["coordinates"]))
    lower = sum(arb(p["lower"]).lower() for p in output).lower()
    upper = sum(arb(p["upper"]).upper() for p in output).upper()
    return dict(Z=data["Z"],sign=sign,depth=depth,atlas_sha256=digest,patches=output,
                lower=str(lower),upper=str(upper))


def bounds(left,right):
    assert 0<=left.lower() and left.lower()<=right.upper()
    return dict(lower=str(left.lower()),upper=str(right.upper()))


def assemble(path):
    """The only inherited inputs are geometric covers, not cap classifications."""
    ctx.prec=264
    data = path.read_bytes()
    rows=[json.loads(r) for r in data.splitlines()]
    count=len(rows)//2
    assert 0<count<=192 and len(rows)==2*count
    cut = Fraction(count,8)
    direct_lo=direct_hi=arb(0)
    for j,r in enumerate(rows):
        assert r["Z"] == [(j//2)/8,(j//2+1)/8] and r["sign"]==(-1,1)[j%2]
        assert 0<=r["depth"]<=22 and r["patches"]
        for p in r["patches"]:
            l,h=p["units"]
            assert 0<=l<=h
            unit=4*arb(p["factor"])/(S*Q*(1<<r["depth"]))
            assert unit>0
            # Rebuild from the integers directly. Printed bounds are diagnostics.
            assert arb(p["lower"]).lower()<=(unit*l).upper()
            assert arb(p["upper"]).upper()>=(unit*h).lower()
            direct_lo += (unit*l).lower()
            direct_hi += (unit*h).upper()
    strips, exclusions = check_strips()
    tail_cells, outer = check_tail()
    rem=sky_lo=sky_hi=arb(0)
    charged=0
    for cell in read_cells(GEOMETRY/"main_017_b16384_strips.jsonl.gz"):
        low=arb(cell["area_lower"]).lower()
        high=arb(cell["area_upper"]).upper()
        assert 0<=low<=high
        sky_lo+=low
        sky_hi+=high
        if number(cell,"high_hex")>cut:
            rem+=high
            charged+=1
    sky_hi += arb(outer).upper()
    cap_lo=direct_lo.lower()
    cap_hi=(direct_hi+rem+arb(outer).upper()).upper()
    assert 0<cap_lo<cap_hi<sky_lo<sky_hi
    flo=(cap_lo/sky_hi).lower()
    fhi=(cap_hi/sky_lo).upper()
    delta=((fhi-flo)/(fhi+flo)).upper()
    geometry_files=["main_017_b16384_strips.jsonl.gz","outside/outside_017_b16384_boxes.jsonl.gz",
                    "tails/tail_017_p256_boxes.jsonl.gz","tails/tail_017_p256.json","main_017_b16384.json"]
    return dict(kappa="0.001",n=20,nu=0,cap_radius="0.4",source_radius=10,observer_radius=30,
                cut=str(cut),strips=len(rows),patches=sum(len(r["patches"]) for r in rows),
                leaves=sum(p["leaves"] for r in rows for p in r["patches"]),
                patch_sha256=sha256(data).hexdigest(),
                geometric_sha256={name:sha256((GEOMETRY/name).read_bytes()).hexdigest() for name in geometry_files},
                geometric_strips=strips,strict_exclusions=exclusions,outer_boxes=tail_cells,
                charged_strips=charged,direct=bounds(direct_lo,direct_hi),
                main_tail=bounds(arb(0),rem),outside=bounds(arb(0),arb(outer)),
                sky_area=bounds(sky_lo,sky_hi),cap_area=bounds(cap_lo,cap_hi),
                cap_fraction=bounds(flo,fhi),relative_halfwidth_upper=str(delta))


def summarize(path,depth):
    rows=[json.loads(r) for r in path.read_text().splitlines()]
    assert rows and all(r["depth"]==depth for r in rows)
    result=assemble(path)
    result.update(depth=depth,angle_steps=ANGULAR,grid_scale=S,clip_scale=Q,
                  partial=sum(p["partial"] for r in rows for p in r["patches"]),
                  wide=sum(p["wide"] for r in rows for p in r["patches"]))
    return result


def run(args):
    path=args.output/"patches.jsonl"
    report=args.output/"certificate.json"
    if args.check_ledger:
        result=summarize(path,args.depth)
        assert len(path.read_text().splitlines())==args.stop*2
        assert result==json.loads(report.read_text()),"Area ledger mismatch"
        print("Verified stored patch sums, geometric cover and area bounds.")
        return
    if args.directory is None:
        raise ValueError("Supply the atlas directory or use --check-ledger")
    ctx.prec=192
    args.output.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory() as temp:
        exe = Path(temp)/"classifier"
        flags=(["-O2","-fsanitize=undefined","-fno-sanitize-recover=all"]
               if args.sanitize else ["-O3"])
        subprocess.run([args.cxx,"-std=c++17",*flags,"-ftrapv",str(HERE/"classify.cpp"),
                        "-o",str(exe)],check=True)
        with path.open("w") as f:
            for i in range(args.stop):
                for sign in (-1,1):
                    if args.wait:
                        for _ in range(300):
                            if (args.directory/f"atlas_{i:02d}_{sign}.json.gz").exists():
                                break
                            sleep(1)
                    row = strip(exe,args.directory,i,sign,args.depth)
                    f.write(json.dumps(row,separators=(',',':'))+"\n")
                    print(i, sign, row["lower"], row["upper"],flush=True)
    if args.stop>=64:
        result = summarize(path,args.depth)
        report.write_text(json.dumps(result,indent=2)+"\n")
        print(json.dumps(result,indent=2))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('directory',type=Path,nargs='?')
    parser.add_argument('--output',type=Path,default=HERE/"results")
    parser.add_argument('--stop',type=int,default=88)
    parser.add_argument('--depth',type=int,default=18)
    parser.add_argument('--check-ledger',action='store_true',
                        help='Recompute geometric coverage and aggregate stored integer patch bounds.')
    parser.add_argument('--sanitize',action='store_true',
                        help='Replay at -O2 with the undefined behavior sanitizer enabled.')
    parser.add_argument('--wait',action='store_true',help='Wait for the atlas writer if running concurrently.')
    parser.add_argument('--cxx',default='c++')
    if not __debug__:
        raise RuntimeError('Run with Python assertions enabled')
    run(parser.parse_args())
