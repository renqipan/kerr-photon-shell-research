"""Replay the joint moments, finite classifications, and case assembly."""
from fractions import Fraction
import re

from stage28_common import *
from cases import case_data, partition
from source import calculate as full_source
from wider_strips import STRIPS, LABEL_PARTS, classify, assemble


def finite_atlas():
    assert arb(load(S11/'results/bv_window_017.json')['quarter_support_margin'])>0
    leaf_total=anchor_total=0
    for i,span in enumerate(STRIPS):
        meta=load(OUT/f'wide_{i}.json')
        path=OUT/f'wide_{i}.jsonl.gz'
        assert meta['sha256']==digest(path) and list(span)==meta['Z']
        a,b=map(arb,span)
        starts=[a+(b-a)*k/LABEL_PARTS for k in range(LABEL_PARTS+1)]
        atlas=rows(path)
        assert len(atlas)==LABEL_PARTS
        total=[]
        for j,p in enumerate(atlas):
            low,high=map(decode,(p['a'],p['b']))
            assert (low,high)==(starts[j],starts[j+1])
            for sign in (-1,1):
                items=[r for r in p['records'] if r['sign']==sign]
                limits=[(Fraction(r['j'],2**r['depth']),Fraction(r['j']+1,2**r['depth'])) for r in items]
                assert limits[0][0]==0 and limits[-1][1]==1
                assert all(c[1]==d[0] for c,d in zip(limits,limits[1:]))
                for (c0,d0),row in zip(limits,items,strict=True):
                    if row['status']=='support':
                        assert d0<=Fraction(1,4) or c0>=Fraction(3,4)
                        continue
                    if row['status']=='latitude':
                        assert decode(row['beta_exact']).is_zero()
                        continue
                    assert row['status']=='phase'
                    assert decode(row['ev'])<0 and decode(row['dt'])>0 and decode(row['mass'])>0
                    c,d=[arb(t.numerator)/t.denominator for t in (c0,d0)]
                    mid=(low+high)/2
                    dz,dt=map(decode,(row['dz'],row['dt']))
                    memo={k:decode(z) for k,z in row['latitudes'].items()}
                    assert len(row['anchors'])==2
                    for (s,t),p0 in zip(((low,mid),(mid,high)),row['anchors'],strict=True):
                        check=classify(s,t,c,d,decode(p0['value']),dz,dt,(s+t)/2,(c+d)/2,
                                       lambda a,b:memo[f'{a}:{b}'])
                        assert check==p0['stats']
                leaf_total+=len(items)
            total.append(assemble(p))
        assert arb(meta['lower']).overlaps(sum(x[0] for x in total).lower())
        assert arb(meta['upper']).overlaps(sum(x[1] for x in total).upper())
        n=sum(x[2] for x in total)
        assert n==meta['anchors']
        anchor_total+=n
    return leaf_total,anchor_total


def verify():
    prev=load(S27/'results/artifact_manifest.json')
    assert all(digest(S27/k)==v for k,v in prev['sha256'].items())
    cert=load(OUT/'ratio_moments.json')
    n=cert['parts']
    assert [(r['i'],r['j']) for r in cert['records']]==[(i,j) for i in range(n) for j in range(i,n)]
    for axis,guard in enumerate(['1.490','3.831']):
        assert decode(cert['log_absolute_uppers'][axis])<arb(guard)
    proof=load(OUT/'joint_window.json')
    assert proof['all_passed'] and proof['model_ratio_upper']==cert['log_absolute_uppers']
    for rows0 in [proof['rows'],proof['joint_only']]:
        for r in rows0:
            assert decode(r['error_upper_exact'])<arb(r['target'])
            assert decode(r['previous_improvement_exact'])>1
    assert decode(proof['rows'][1]['previous_improvement_exact'])>14
    dat=case_data()
    assert dat==load(OUT/'case_precision.json') and len(dat['case_precision'])==103
    assert len(dat['full_shell_cases'])==13
    assert arb(dat['inner_085']['inner_lower'])>arb('2.48e-6')
    assert arb(dat['inner_085']['inner_upper'])<arb('3.84e-6')
    leaves,anchors=finite_atlas()
    source=full_source()
    assert source==load(OUT/'source.json')
    assert Fraction(source['new_native_label_width'])==Fraction(1,8)
    assert anchors==source['anchors']<source['reference_stage27_additional_anchors']
    diagnostic=load(OUT/'checks.json')
    assert len(diagnostic['finite'])==len(diagnostic['model'])==6
    for r in diagnostic['finite']:
        assert arb(r['width_ratio_Z'])<arb('.38') and arb(r['width_ratio_t'])<arb('.5')
    for path in [ROOT/'README.md',*HERE.glob('*.md')]:
        text=path.read_text()
        contents=text.splitlines()
        delimiters=[i for i,t in enumerate(contents) if t.strip()=='$$']
        assert len(delimiters)%2==0
        for a,b in zip(delimiters[::2],delimiters[1::2]):
            assert (a==0 or not contents[a-1].strip()) and (b+1==len(contents) or not contents[b+1].strip()),path
        for link in re.findall(r'\]\(([^)]+)\)',text):
            p=path.parent/link.split('#')[0]
            if '://' not in link and not link.startswith('#') and p.name not in {'audit.json','artifact_manifest.json'}:
                assert p.exists(),(path,link)
    return dict(all_passed=True,prior_hashes=len(prev['sha256']),normalized_model_cells=len(cert['records']),
                finite_phase_leaves=leaves,azimuth_anchors=anchors,case_count=103,full_shell_cases=dat['full_shell_cases'],
                independent_model_checks=6,independent_finite_cell_checks=6)


if __name__=='__main__':
    dump(OUT/'audit.json',verify())
    dump(OUT/'artifact_manifest.json',dict(stage=28,root_readme_sha256=digest(ROOT/'README.md'),
        stage27_manifest_sha256=digest(S27/'results/artifact_manifest.json'),
        sha256={str(p.relative_to(HERE)):digest(p) for p in sorted(HERE.rglob('*'))
                if p.is_file() and '__pycache__' not in p.parts and p.name!='artifact_manifest.json'}))
