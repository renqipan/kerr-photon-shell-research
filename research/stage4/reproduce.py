"""Full generation or explicit revalidation of existing stage-four data."""
from pathlib import Path
import subprocess,sys,csv,json,argparse,time
from datetime import datetime,timezone
ROOT=Path(__file__).resolve().parent;OUT=ROOT/'results';OUT.mkdir(exist_ok=True)


def main(verify_only=False):
    generate=[['run_joint.py'],['turning_cutoffs.py'],['screen_area.py','--powers','18','20'],
              ['refine_area.py'],['area_diagnostics.py']]
    validate=[['compact_samples.py'],['validate_joint.py'],['validate_screen.py'],
              ['validate_area_endpoints.py'],['finalize.py'],['plot_results.py']]
    jobs=([] if verify_only else generate)+validate
    records=[]
    logname='verification_execution.txt' if verify_only else 'generation_execution.txt'
    with (OUT/logname).open('w') as log:
        for job in jobs:
            print('Running',' '.join(job),flush=True)
            log.write('\nCOMMAND: '+' '.join(job)+'\n');log.flush()
            start=time.monotonic();stamp=datetime.now(timezone.utc).isoformat()
            result=subprocess.run([sys.executable,str(ROOT/job[0]),*job[1:]],cwd=ROOT.parents[1],
                stdout=log,stderr=subprocess.STDOUT)
            records.append(dict(command=job,started_utc=stamp,seconds=time.monotonic()-start,returncode=result.returncode))
            (OUT/'run_results.json').write_text(json.dumps(dict(mode='verification_of_existing_generated_data' if verify_only else 'full_generation',
                jobs=records),indent=2)+'\n')
            if result.returncode:raise RuntimeError('See '+logname+': '+' '.join(job))
    subprocess.run([sys.executable,str(ROOT/'finalize.py')],cwd=ROOT.parents[1],check=True)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify-only',action='store_true')
    main(p.parse_args().verify_only)
