"""Stage24 outputs with immutable prior research inputs."""
from pathlib import Path
import sys,json,gzip,hashlib
HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[1];OUT=HERE/'results';OUT.mkdir(exist_ok=True)
sys.path.insert(0,str(HERE.parent/'stage23'))
from stage23_common import B,arb,encode,decode,rows,number,digest,positive_product,metadata_files,load,dump,module,S22,S21,S20,S19,S18,S17,S16,S15,S14,S13,S12,S11
S23=HERE.parent/'stage23'
sys.path.insert(0,str(HERE))
