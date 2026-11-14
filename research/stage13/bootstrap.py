"""Read-only stage-12 inputs, with a separate stage-13 output directory."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'stage12'))
from common import *
STAGE12=HERE
HERE=Path(__file__).resolve().parent
OUT=HERE/'results'
OUT.mkdir(exist_ok=True)
