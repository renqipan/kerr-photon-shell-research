"""Resume stage24 BV, with extra phase resolution at polar cap edges."""
from stage25_common import *
import importlib.util
import shutil


def load_kernel(name):
    spec=importlib.util.spec_from_file_location('stage25_'+name,S24/(name+'.py'))
    mod=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    mod.OUT=OUT
    return mod


if __name__=='__main__':
    original=S24/'results'
    # Reset to the immutable checkpoint so repeated invocations reproduce
    # the same set of extra subdivisions.
    for name in ['main_bv.json','bv_cells.jsonl.gz','bv_new_cells.jsonl.gz']:
        shutil.copyfile(original/name,OUT/name)
    load_kernel('refine_bv').run(128,resume=True)
    load_kernel('budgets').cap()
