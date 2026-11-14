"""Stage 12 bootstrap; historical result directories are read-only inputs."""
from pathlib import Path
import sys,json,gzip,hashlib,os
sys.path[:]=[p for p in sys.path if Path(p).name!='vendor']
os.environ.setdefault('MPLCONFIGDIR',str(Path(__file__).resolve().parents[2]/'.cache/matplotlib'))
# Historical scripts prepend a local CPython-3.12 vendor directory. Load
# this environment's compiled packages before entering that import chain.
import numpy,scipy.special,scipy.integrate,scipy.optimize,mpmath,matplotlib,flint
HERE=Path(__file__).resolve().parent
PREV=HERE.parent/'stage11'
sys.path.insert(0,str(PREV))
from fold_geometry import B,arb
OUT=HERE/'results'
OUT.mkdir(exist_ok=True)

def load(path):return json.loads(path.read_text())
def rows(path):
    with gzip.open(path,'rt') as stream:return [json.loads(line) for line in stream]
def dump(path,value):path.write_text(json.dumps(value,indent=2)+'\n')
def number(value):return float(arb(value).mid())
def digest(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def encode(value):
    return [[str(int(m)),int(e)] for m,e in [value.mid().man_exp(),value.rad().man_exp()]]
def decode(value):
    mid=tuple(map(int,value[0]));r,e=map(int,value[1]);target=arb((r,e))
    result=arb(mid,(r,e))
    if result.rad()!=target:
        # Arb's public constructor can enlarge an already representable
        # 30-bit magnitude by one ulp. Approach the saved magnitude from
        # below, then REQUIRE exact equality to the original radius. This
        # restores the stored ball; it does not shrink its certified radius.
        result=arb(mid,((r<<16)-1,e-16))
    assert result.rad()==target and result.mid()==arb(mid)
    return result
