"""Stage18 outputs and immutable earlier inputs."""
from pathlib import Path
import sys,json,gzip,hashlib,os
HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[1];OUT=HERE/'results';OUT.mkdir(exist_ok=True)
sys.path.insert(0,str(HERE.parent/'stage17'))
from stage17_common import B,arb,encode,decode,rows,number,digest,positive_product,metadata_files
S17=HERE.parent/'stage17';S16=HERE.parent/'stage16';S15=HERE.parent/'stage15';S14=HERE.parent/'stage14';S13=HERE.parent/'stage13';S12=HERE.parent/'stage12';S11=HERE.parent/'stage11'
sys.path.insert(0,str(HERE))
def load(path):
    path=Path(path)
    if path.exists():return json.loads(path.read_text())
    with gzip.open(path.with_suffix(path.suffix+'.gz'),'rt') as f:return json.load(f)
def dump(path,value):Path(path).write_text(json.dumps(value,indent=2)+'\n')
