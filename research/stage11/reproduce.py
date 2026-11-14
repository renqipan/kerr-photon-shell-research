"""Recompute complete science, or audit the retained archive."""
from pathlib import Path
import subprocess,sys,argparse,json
HERE=Path(__file__).resolve().parent;OUT=HERE/'results';REPO=HERE.parents[1]


def run(script,log,*args):
    print('Running',script,*args,flush=True)
    with (OUT/log).open('w') as f:subprocess.run([sys.executable,str(HERE/script),*map(str,args)],cwd=REPO,stdout=f,stderr=subprocess.STDOUT,check=True)


def main():
    p=argparse.ArgumentParser();g=p.add_mutually_exclusive_group(required=True);g.add_argument('--audit',action='store_true');g.add_argument('--full',action='store_true');args=p.parse_args()
    if args.full:
        for k,low,high in [('.001','.002','.75'),('1e-5','.00002','.04'),('1e-7','.0000002','.04')]:
            run('time_monotonicity.py',f'time_core_{k}_execution.txt','--kappa',k,'--low',low,'--high',high)
            run('time_monotonicity.py',f'time_wide_{k}_execution.txt','--kappa',k,'--low',str(float(k)*1.15),'--high','3.000001','--prefix','time_monotonicity_wide','--quality','2','--initial','512')
        run('event_charts.py','main_grid_execution.txt','--indices',*range(103),'--bins','1024','--workers','3')
        run('event_charts.py','critical_chart_execution.txt','--indices','17','--bins','16384','--workers','1')
        run('outside_strips.py','full_grid_bounds_execution.txt','--indices',*range(103),'--bins','1024','--depth','4','--workers','3')
        run('outside_strips.py','critical_outside_execution.txt','--indices','17','--bins','16384','--depth','4','--workers','1')
        run('project_grid.py','project_grid_execution.txt','--workers','3')
        run('tail_budgets.py','tail_grid_execution.txt','--indices',*range(103),'--parts','128','--fast','--workers','3')
        run('tail_budgets.py','tail_pilot_execution.txt','--indices','0','17','102','--parts','256','--workers','1')
        run('refine_omissions.py','omission_refinement_execution.txt','--leaves','64000','--workers','3')
        run('validate_kernels.py','kernel_validation_execution.txt')
        run('validate_tiny_widths.py','tiny_width_validation_execution.txt')
        run('event_charts.py','sharp_high_order_execution.txt','--indices',*range(89,93),*range(96,103),'--bins','1024','--sharp','--workers','2')
        run('outside_strips.py','sharp_outside_execution.txt','--indices',*range(89,93),*range(96,100),'--bins','1024','--depth','4','--workers','2','--variant','_sharp')
        run('project_grid.py','project_sharp_execution.txt','--indices',*range(89,93),*range(96,100),'--variant','_sharp','--workers','2')
        run('refine_collars.py','collar_execution.txt')
        run('validate_physics.py','physics_validation_execution.txt')
        run('bv_integral.py','bv_global_execution.txt','--selected-tiles',*range(8),'--max-cells','1800','--absolute-width','1e-11','--workers','3')
        run('bv_integral.py','bv_coarse_execution.txt','--selected-tiles',8,9,10,11,12,13,15,'--max-cells','600','--absolute-width','3e-11','--tag','_coarse','--workers','3')
        run('bv_integral.py','bv_refinement_execution.txt','--selected-tiles',*range(8,13),'--max-cells','1600','--absolute-width','1e-11','--tag','_refined','--resume-from','_coarse','--workers','2')
        run('bv_integral.py','bv_tail_execution.txt','--selected-tiles',14,16,*range(17,32),'--max-cells','600','--absolute-width','3e-11','--tag','_fast','--radial-tolerance','.02','--radial-evaluations','500','--radial-second-absolute-tolerance','.0001','--initial-label-width','.375','--initial-t-width','.0625','--workers','3')
        subprocess.run([sys.executable,str(HERE/'finalize.py')],cwd=REPO,check=True)
    from audit_results import audit
    print(json.dumps(audit(),indent=2),flush=True)


if __name__=='__main__':main()
