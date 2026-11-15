"""Immutable earlier archives with isolated stage-14 outputs."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'stage12'))
from common import *
STAGE12=HERE
STAGE13=HERE.parent/'stage13'
HERE=Path(__file__).resolve().parent
OUT=HERE/'results'
OUT.mkdir(exist_ok=True)
