"""Independent MP80/scalar checks in the actual stage-12 environment."""
from common import *
import importlib.util

if __name__=='__main__':
    spec=importlib.util.spec_from_file_location('stage11_kernel_checks',PREV/'validate_kernels.py')
    module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
    module.OUT=OUT
    module.main()
