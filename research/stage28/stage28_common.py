"""Use the preceding certificates as immutable research inputs."""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
S27 = HERE.parent/'stage27'
sys.path.insert(0,str(S27))
from stage27_common import B, ROOT, S11, S16, S18, S19, S20, S21, S22, S24, S25, S26, arb, decode, digest, dump, encode, load, number, rows
sys.path.insert(0,str(HERE))
OUT = HERE/'results'
