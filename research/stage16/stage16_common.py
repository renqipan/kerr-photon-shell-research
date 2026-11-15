"""Stage16: immutable earlier inputs and an isolated arithmetic environment."""
from pathlib import Path
import sys,json,gzip,hashlib,os
HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[1];OUT=HERE/'results';OUT.mkdir(exist_ok=True)
os.environ.setdefault('MPLCONFIGDIR',str(ROOT/'.cache/matplotlib'))
sys.path.insert(0,str(HERE.parent/'stage15'))
from stage15_common import B,arb,encode,decode,rows,number,digest
S15=HERE.parent/'stage15';S14=HERE.parent/'stage14';S13=HERE.parent/'stage13';S12=HERE.parent/'stage12';S11=HERE.parent/'stage11'
# Historical bootstraps prepend their own directories. Restore this stage
# first so an identically named driver never resolves to an earlier stage.
sys.path.insert(0,str(HERE))
def load(path):
    path=Path(path)
    if path.exists():return json.loads(path.read_text())
    with gzip.open(path.with_suffix(path.suffix+'.gz'),'rt') as f:return json.load(f)
def dump(path,value):Path(path).write_text(json.dumps(value,indent=2)+'\n')
def positive_product(a,b):
    vals=[x*y for x in [a.lower(),a.upper()] for y in [b.lower(),b.upper()]]
    return B.interval(min(z.lower() for z in vals),max(z.upper() for z in vals))
