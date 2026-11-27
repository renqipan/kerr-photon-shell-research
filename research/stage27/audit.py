"""Replay interval classifications and the finite/asymptotic assemblers."""
from fractions import Fraction
import re

from stage27_common import *
from direct_strips import STRIPS, LABEL_PARTS, SUBPARTS, classify_tiles, summary
from reanchor import classify, integrate
from case_ledger import assemble as assemble_cases
from assemble_source import calculate as assemble_source
from midpoint import groups, slab_bound


def midpoint_extensions():
    total=0
    for case in (7,8):
        data=load(OUT/f'extension_{case:03d}.json')
        for kind,m in data.items():
            path=OUT/f'extension_{case:03d}_{kind}.jsonl.gz'
            assert m['complete'] and not m['failures'] and m['sha256']==digest(path)
            records=rows(path)
            assert len(records)==m['leaves']
            a,b=map(decode,m['interval'])
            cursor=0
            def visit(lo,hi,depth):
                nonlocal cursor
                current=records[cursor]
                if current['a']==encode(lo) and current['b']==encode(hi):
                    cursor+=1
                    return
                assert depth<5
                mid=(lo+hi)/2
                visit(lo,mid,depth+1)
                visit(mid,hi,depth+1)
            for i in range(32):
                visit(a+(b-a)*i/32,a+(b-a)*(i+1)/32,0)
            assert cursor==len(records)
            upper=arb(0)
            for tile in records:
                span=decode(tile['b'])-decode(tile['a'])
                if tile.get('main_only'):
                    assert kind=='inner' and not tile['records']
                    continue
                assert sorted(v['sign'] for v in tile['records'])==[-1,1]
                for sign in tile['records']:
                    for block in groups(sign):
                        upper+=span*max(slab_bound(v) for v in block)
            assert arb(m['upper']).overlaps(upper.upper())
            total+=len(records)
    return total


def source_atlases():
    reanchored=0
    original_leaves=0
    cap=arb('.4').cos()
    support=load(S11/'results/bv_window_017.json')
    assert arb(support['quarter_support_margin'])>0
    for kind in ('direct','narrow'):
        for i in range(len(STRIPS)):
            path=OUT/f'{kind}_{i}.jsonl.gz'
            atlas=rows(path)
            m=load(OUT/f'{kind}_{i}.json')
            assert m['atlas_sha256']==digest(path)
            L,H=map(arb,m['Z'])
            assert len(atlas)==LABEL_PARTS
            totals=[]
            for index,piece in enumerate(atlas):
                a,b=map(decode,(piece['left'],piece['right']))
                assert a==L+(H-L)*index/LABEL_PARTS and b==L+(H-L)*(index+1)/LABEL_PARTS
                zedges=[a+(b-a)*i/SUBPARTS for i in range(SUBPARTS+1)]
                for sign in (-1,1):
                    cells=[r for r in piece['records'] if r['sign']==sign]
                    edges=[(Fraction(r['j'],2**r['depth']),Fraction(r['j']+1,2**r['depth'])) for r in cells]
                    assert edges[0][0]==0 and edges[-1][1]==1 and all(l[1]==r[0] for l,r in zip(edges,edges[1:]))
                    for r,(lo,hi) in zip(cells,edges,strict=True):
                        status=r['status']
                        if status=='inactive':
                            continue
                        dot=decode(r['dot_exact'])
                        if status=='inside':
                            assert dot>cap and decode(r['mass_exact'])>0
                        elif status=='outside':
                            assert dot<cap
                        else:
                            assert status=='partition' and decode(r['mass_exact'])>0
                            assert decode(r['ev_exact'])<0
                            l,h=[arb(z.numerator)/z.denominator for z in (lo,hi)]
                            te=[l+(h-l)*j/SUBPARTS for j in range(SUBPARTS+1)]
                            angles=list(map(decode,r['latitude_exact']))
                            anchor,sz,st=map(decode,(r['anchor_exact'],r['slope_Z_exact'],r['slope_t_exact']))
                            assert st>0
                            assert classify_tiles(zedges,te,anchor,sz,st,angles,cap,dot)==r['tokens']
                totals.append(summary(piece['records'])[:2])
                original_leaves+=len(piece['records'])
            assert arb(m['lower']).overlaps(sum(l for l,_ in totals).lower())
            assert arb(m['upper']).overlaps(sum(u for _,u in totals).upper())
            if kind=='direct':
                continue
            path2=OUT/f'reanchor_{i}.jsonl.gz'
            meta=load(OUT/f'reanchor_{i}.json')
            assert meta['input_sha256']==digest(path) and meta['output_sha256']==digest(path2)
            for piece,record in zip(atlas,rows(path2),strict=True):
                a,b=map(decode,(piece['left'],piece['right']))
                parent={(r['sign'],r['j'],r['depth']):r for r in piece['records']}
                keys=set()
                for r in record['new']:
                    key=r['sign'],r['j'],r['depth']
                    assert key not in keys
                    keys.add(key)
                    anchors={(iz,it):decode(z) for iz,it,z,_ in r['anchors']}
                    assert classify(parent[key],a,b,anchors)==r['extra']
                    reanchored+=len(anchors)
                lo,hi=integrate(piece,record['new'])
                assert arb(record['lower']).overlaps(lo) and arb(record['upper']).overlaps(hi)
    return original_leaves,reanchored


def verify():
    previous=load(S26/'results/artifact_manifest.json')
    for name,sha in previous['sha256'].items():
        assert digest(S26/name)==sha,name
    atlas_leaves,anchors=source_atlases()
    complement_leaves=midpoint_extensions()
    assert assemble_source()==load(OUT/'source_comparison.json')
    case=assemble_cases()
    assert case==load(OUT/'case_precision.json') and len(case['case_precision'])==103
    diagnostics=load(OUT/'numerical_checks.json')
    assert diagnostics['all_passed'] and len(diagnostics['points'])==6
    assert len(diagnostics['finite_anchor_checks'])==8
    proof=load(OUT/'relative_speed.json')
    assert proof['all_passed']
    for group in proof['results'].values():
        for r in group:
            assert decode(r['error_upper_exact'])<arb(r['target'])
    source=proof['results']['cap'][1]
    assert decode(source['improvement_exact'])>4
    for doc in [ROOT/'README.md',*HERE.glob('*.md')]:
        content=doc.read_text()
        dex=[i for i,s in enumerate(content.splitlines()) if s.strip()=='$$']
        assert len(dex)%2==0
        ls=content.splitlines()
        for a,b in zip(dex[::2],dex[1::2]):
            assert (a==0 or not ls[a-1].strip()) and (b==len(ls)-1 or not ls[b+1].strip()),doc
        for target in re.findall(r'\]\(([^)]+)\)',content):
            local=doc.parent/target.split('#')[0]
            if '://' not in target and not target.startswith('#') and local.name not in {'audit.json','artifact_manifest.json'}:
                assert local.exists(),(doc,target)
    return dict(all_passed=True,prior_hashes=len(previous['sha256']),original_phase_leaves=atlas_leaves,
                additional_phase_anchors=anchors,finite_cases=103,complete_cases=case['full_shell_cases'],
                extension_label_leaves=complement_leaves,independent_fixed_fold_diagnostics=len(diagnostics['points']),
                independent_finite_anchor_checks=len(diagnostics['finite_anchor_checks']))


if __name__=='__main__':
    dump(OUT/'audit.json',verify())
    dump(OUT/'artifact_manifest.json',dict(stage=27,root_readme_sha256=digest(ROOT/'README.md'),
        stage26_manifest_sha256=digest(S26/'results/artifact_manifest.json'),
        sha256={str(p.relative_to(HERE)):digest(p) for p in sorted(HERE.rglob('*'))
                if p.is_file() and '__pycache__' not in p.parts and p.name!='artifact_manifest.json'}))
