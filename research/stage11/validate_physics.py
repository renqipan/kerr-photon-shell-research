"""Repeat independent ODE/Hamilton checks into the stage11 archive."""
from pathlib import Path
import sys,importlib.util
HERE=Path(__file__).resolve().parent


def main():
    source=HERE.parents[0]/'stage10/validate_physics.py'
    spec=importlib.util.spec_from_file_location('stage10_physical_checks',source)
    module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
    module.OUT=HERE/'results';module.main()


if __name__=='__main__':main()
