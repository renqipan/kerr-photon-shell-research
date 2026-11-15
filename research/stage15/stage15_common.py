"""Isolated stage-15 outputs and immutable earlier research inputs."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'stage12'))
from common import *
STAGE12=HERE;STAGE13=HERE.parent/'stage13';STAGE14=HERE.parent/'stage14'
sys.path.insert(0,str(STAGE14))
HERE=Path(__file__).resolve().parent
OUT=HERE/'results'
OUT.mkdir(exist_ok=True)

def load(path):
    """Read a JSON archive, including losslessly packed large grid cases."""
    path=Path(path)
    if path.exists():return json.loads(path.read_text())
    packed=path.with_suffix(path.suffix+'.gz')
    with gzip.open(packed,'rt') as stream:return json.load(stream)
