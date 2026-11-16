"""Stage20 outputs and immutable research inputs."""
from pathlib import Path
import sys,json,gzip,hashlib
HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[1];OUT=HERE/'results';OUT.mkdir(exist_ok=True)
sys.path.insert(0,str(HERE.parent/'stage19'))
from stage19_common import B,arb,encode,decode,rows,number,digest,positive_product,metadata_files,load,dump,module,S18,S17,S16,S15,S14,S13,S12,S11
S19=HERE.parent/'stage19'
sys.path.insert(0,str(HERE))
