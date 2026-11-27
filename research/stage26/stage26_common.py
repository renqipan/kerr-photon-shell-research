"""Stage 26 with immutable earlier certificates."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
S25 = HERE.parent / 'stage25'
sys.path.insert(0, str(S25))
from stage25_common import B, arb, encode, decode, rows, number, digest, load, dump, ROOT, S24, S23, S22, S21, S20, S19, S18, S17, S16, S15, S12, S11

sys.path.insert(0, str(HERE))
OUT = HERE / 'results'
OUT.mkdir(exist_ok=True)
