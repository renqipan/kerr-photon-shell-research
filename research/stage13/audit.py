"""Complete label coverage, root-certificate replay, exact balls and positive sums."""
from bootstrap import *
from fractions import Fraction as F
from midpoint_density import evaluate
from event_charts import Scene
import csv

def close(a,b):
    a,b=arb(a),arb(b);assert abs(a-b).upper()<max(abs(a).upper(),abs(b).upper(),arb('1e-100'))*arb(2)**-90

def main():
    result=load(OUT/'midpoint_density.json');records=rows(OUT/'midpoint_density_cells.jsonl.gz')
    original={(r['tile'],r['path']):r for r in rows(STAGE12/'results/cap_refined_s512_cells.jsonl.gz') if r['kind']=='mid'}
    assert len(records)==len(original)==3072;seen=set();positions={-1:F(0),1:F(0)};replays=0
    scene=Scene(list(csv.DictReader((PREV.parent/'stage9/results/expanded_areas.csv').open()))[17])
    for r in sorted(records,key=lambda r:(r['sign'],F(float.fromhex(r['y_low_hex'])))):
        key=r['tile'],r['path'];assert key not in seen and key in original;seen.add(key)
        a,b=[F(float.fromhex(r[k])) for k in ['y_low_hex','y_high_hex']];assert a==positions[r['sign']] and b>a;positions[r['sign']]=b
        o=original[key];cert=o['root_certificate']
        required=(arb(cert['residual'])+arb(cert['M'])*(arb(cert['u_cert_high'])-arb(cert['u_cert_low']))/2)/arb(cert['mw'])
        assert required.upper()<arb(cert['trial_radius']).lower() and arb(cert['mw'])>0
        if r['status']=='new_time_derivative':
            w=r['witness'];assert decode(w['event_derivative_exact'])<0 and decode(w['density_exact'])>0
            length=arb((b-a).numerator)/(b-a).denominator
            amount=decode(w['density_exact'])*24*length
            close(amount.lower(),r['new_lower']);close(amount.upper(),r['new_upper'])
            close(max(arb(r['old_lower']).lower(),arb(r['new_lower']).lower()),r['lower'])
            close(min(arb(r['old_upper']).upper(),arb(r['new_upper']).upper()),r['upper'])
            if replays<16 and len(seen)%191==1:
                new,_=evaluate(scene,o);assert new.overlaps(B.interval(arb(r['new_lower']),arb(r['new_upper'])));replays+=1
        else:assert r['status'] in ['retained_failure','inherited']
        assert arb(r['lower']).lower()>=0 and arb(r['upper']).upper()>=arb(r['lower']).lower()
    assert all(v==1 for v in positions.values())
    close(sum((arb(r['lower']) for r in records),arb(0)),result['midpoint_lower'])
    close(sum((arb(r['upper']) for r in records),arb(0)),result['midpoint_upper'])
    for p,h in result['input_sha256'].items():assert digest(HERE.parent/p)==h
    assert load(OUT/'density_validation.json')['all_passed']
    dump(OUT/'audit.json',dict(all_passed=True,complete_midpoint_leaves=len(records),time_derivative_replay_leaves=replays,independent_scalar_diagnostics=12,
        limitation='Reuses validated historical root rectangles; does not re-integrate every retained time-derivative kernel or certify E_mid.'))

if __name__=='__main__':main()
