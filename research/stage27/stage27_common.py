"""Keep the new certificates separate from their immutable stage 26 inputs."""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
S26 = HERE.parent / 'stage26'
sys.path.insert(0,str(S26))
from stage26_common import B, ROOT, S11, S16, S18, S19, S20, S21, S22, S24, S25, arb, decode, digest, dump, encode, load, number, rows
sys.path.insert(0,str(HERE))
OUT = HERE/'results'
