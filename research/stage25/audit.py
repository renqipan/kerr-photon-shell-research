"""Verify this round's reported scopes and archived input/output consistency."""
from stage25_common import *
from collections import Counter
from re import findall
import platform


def run():
    results=OUT
    f=load(results/'finite_audit.json')
    g=load(results/'geometric_window.json')
    s=load(results/'source_window.json')
    direct=load(results/'direct_cap.json')
    low=load(results/'low_order_patches.json')
    stage24=load(S24/'results/artifact_manifest.json')
    for path,sha in stage24['sha256'].items():
        assert digest(S24/path)==sha,path
    assert f['all_passed'] and f['direct_beats_local_symmetric_width_floor']
    assert len(direct['records'])==685 and f['direct_phase_leaves']==685
    assert load(results/'phase_validation.json')['point_checks']==12
    for r in s['records']:
        assert decode(r['relative_at_threshold_upper_exact'])<arb(r['target'])
    for r in g['records']:
        assert decode(r['error_upper_exact'])<arb(r['target'])
    mono=load(S11/'results/time_monotonicity_wide_k0.001.json')
    assert mono['certified']
    for r in low['cases']:
        assert arb(r['patch_area_lower'])>0 and arb(r['patch_area_upper'])>arb(r['patch_area_lower'])
        assert len(r['tiles'])==32
        assert all(a['hi_exact']==b['lo_exact'] for a,b in zip(r['tiles'],r['tiles'][1:]))
        for i,tile in enumerate(r['tiles']):
            a,b=arb('.8'),arb('.85')
            assert tile['lo_exact']==encode(a+(b-a)*i/32)
            assert tile['hi_exact']==encode(a+(b-a)*(i+1)/32)
            proof=tile['complete_necessary_slab']
            x=decode(proof['full_x_exact'])
            assert x.lower()>arb(mono['x_low']).upper() and x.upper()<arb(mono['x_high']).lower()
            assert B.parameters(arb('.001'),x,arb(0))[2]>0
            assert decode(proof['low_width_N_lower_exact'])>8
            assert decode(proof['high_width_N_upper_exact'])<6
            assert all(decode(v['negative_event_slope_lower_exact'])>0 for v in proof['slopes'])
    for p in [ROOT/'README.md',*HERE.glob('*.md')]:
        lines=p.read_text().splitlines()
        fences=[i for i,l in enumerate(lines) if l.strip()=='$$']
        assert len(fences)%2==0,p
        for start,end in zip(fences[::2],fences[1::2]):
            assert (start==0 or not lines[start-1].strip()) and (end==len(lines)-1 or not lines[end+1].strip()),p
        for url in findall(r'\]\(([^)]+)\)',p.read_text()):
            if '://' not in url and not url.startswith('#'):
                assert (p.parent/url.split('#')[0]).exists(),(p,url)
    dump(results/'audit.json',dict(all_passed=True,
        historical_stage24_hashes=len(stage24['sha256']),
        phase_formula_point_checks=12,finite_budget=f,
        direct_leaf_status_counts=Counter(r['status'] for r in direct['records']),
        new_complete_full_shell_cases=0,new_complete_complement_patches=[0,1],
        scope='Internal kernel diagnostics, complete phase partitions, saved finite budget assembly and certificate scope checks. External review is deferred.',
        external_review_performed=False,python=platform.python_version()))
    dump(results/'artifact_manifest.json',dict(stage=25,
        sha256={str(p.relative_to(HERE)):digest(p) for p in sorted(HERE.rglob('*'))
                if p.is_file() and '__pycache__' not in p.parts and p.name!='artifact_manifest.json'},
        stage24_manifest_sha256=digest(S24/'results/artifact_manifest.json'),
        root_README_sha256=digest(ROOT/'README.md')))


if __name__=='__main__':
    run()
