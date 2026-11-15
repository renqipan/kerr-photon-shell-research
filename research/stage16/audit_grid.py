"""Replay every new necessary-width exclusion, including packed cases."""
from stage16_common import *
import importlib.util

if __name__=='__main__':
    spec=importlib.util.spec_from_file_location('stage16_tube_audit',S12/'audit_results.py')
    module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
    module.OUT=OUT/'grid';module.load=load
    module.audit(tubes_only=True)
