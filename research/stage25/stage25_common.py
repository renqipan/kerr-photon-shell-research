"""Read prior certificates and keep stage 25 output local."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
S24 = HERE.parent / 'stage24'
sys.path.insert(0, str(S24))
from stage24_common import B, arb, encode, decode, rows, number, digest, load, dump, ROOT, S23, S22, S21, S20, S19, S18, S17, S16, S15, S12, S11

sys.path.insert(0, str(HERE))
OUT = HERE / 'results'
OUT.mkdir(exist_ok=True)
