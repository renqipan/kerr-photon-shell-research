"""Stage23 outputs and immutable earlier certificates."""
from pathlib import Path
import sys,json,gzip,hashlib
HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[1];OUT=HERE/'results';OUT.mkdir(exist_ok=True)
sys.path.insert(0,str(HERE.parent/'stage22'))
from stage22_common import B,arb,encode,decode,rows,number,digest,positive_product,metadata_files,load,dump,module,S21,S20,S19,S18,S17,S16,S15,S14,S13,S12,S11
S22=HERE.parent/'stage22'
sys.path.insert(0,str(HERE))
