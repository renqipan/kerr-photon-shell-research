"""Recompute stage19 only, retaining immutable earlier certificates."""
from stage19_common import *
import subprocess,argparse


def call(name,*args):subprocess.run([sys.executable,str(HERE/name),*args],check=True)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--full',action='store_true');p.add_argument('--audit',action='store_true');a=p.parse_args()
    if a.full:
        call('refine_main.py');call('refine_main.py','--refine-failures');call('phase_weights.py')
        call('complement_ledger.py')
        for band in ['bridge','outer','turning']:call('phase_tiles.py','--band',band)
        call('ordinary_completeness.py');call('outer_chart.py');call('outer_chart.py','--completeness')
        call('recover_grid.py')
    call('critical_constants.py');call('leading_lower.py');call('angular_screen_constants.py');call('validate_prefactors.py');call('validate_critical.py');call('validate_outer.py');call('validate_majorants.py')
    call('period_completion.py');call('main_budget.py');call('complement_ledger.py');call('chart_transport.py');call('budgets.py')
    call('verify_gap_grid.py')
    for i in [5,38]:call('physical_cases.py','--case',str(i))
    call('audit.py');call('finalize.py')
