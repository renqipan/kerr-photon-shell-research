"""Independent finite-ray checks into stage 14, without changing older data."""
from bootstrap import *
import importlib.util
if __name__=='__main__':
    spec=importlib.util.spec_from_file_location('stage14_physical_checks',PREV.parent/'stage10/validate_physics.py')
    module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module);module.OUT=OUT;module.main()
