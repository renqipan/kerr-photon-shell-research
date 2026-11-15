"""Stage19 outputs; earlier research stages are immutable inputs."""
from pathlib import Path
import sys,json,gzip,hashlib
HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[1];OUT=HERE/'results';OUT.mkdir(exist_ok=True)
sys.path.insert(0,str(HERE.parent/'stage18'))
from stage18_common import B,arb,encode,decode,rows,number,digest,positive_product,metadata_files,load,dump,S17,S16,S15,S14,S13,S12,S11
S18=HERE.parent/'stage18'
sys.path.insert(0,str(HERE))


def module(name,path):
    import importlib.util
    spec=importlib.util.spec_from_file_location(name,path);value=importlib.util.module_from_spec(spec);spec.loader.exec_module(value);return value
