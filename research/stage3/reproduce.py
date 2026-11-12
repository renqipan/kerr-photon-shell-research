"""Run every stage-three calculation, retaining full output and exit status."""
from pathlib import Path
from datetime import datetime,timezone
import subprocess,sys,json,time
ROOT=Path(__file__).resolve().parent;OUT=ROOT/'results';OUT.mkdir(exist_ok=True)


def main():
    jobs=[['run_stage3.py',part] for part in
          ['checks','regions','remainders','cutoff','finite_spin','screens','ode_audit']]
    jobs += [[f] for f in ['turning_regions.py','high_precision.py','remainder_bounds.py']]
    jobs += [['run_stage3.py','plots']]
    records=[]
    with (OUT/'execution.txt').open('w') as log:
        for job in jobs:
            print('Running',' '.join(job),flush=True)
            start=time.monotonic();stamp=datetime.now(timezone.utc).isoformat()
            log.write('\nCOMMAND: '+' '.join(job)+'\n');log.flush()
            result=subprocess.run([sys.executable,str(ROOT/job[0]),*job[1:]],cwd=ROOT.parents[1],
                                  stdout=log,stderr=subprocess.STDOUT)
            records.append(dict(command=job,start_utc=stamp,elapsed_seconds=time.monotonic()-start,
                                returncode=result.returncode))
            (OUT/'run_results.json').write_text(json.dumps(records,indent=2)+'\n')
            if result.returncode:
                raise RuntimeError('Calculation failed; inspect results/execution.txt: '+' '.join(job))
    subprocess.run([sys.executable,str(ROOT/'finalize.py')],cwd=ROOT.parents[1],check=True)


if __name__=='__main__':main()
