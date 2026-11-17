"""Stage22 outputs; historical stages are immutable inputs."""
from pathlib import Path
import sys,json,gzip,hashlib
HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[1];OUT=HERE/'results';OUT.mkdir(exist_ok=True)
sys.path.insert(0,str(HERE.parent/'stage21'))
from stage21_common import B,arb,encode,decode,rows,number,digest,positive_product,metadata_files,load,dump,module,S20,S19,S18,S17,S16,S15,S14,S13,S12,S11
S21=HERE.parent/'stage21'
sys.path.insert(0,str(HERE))
