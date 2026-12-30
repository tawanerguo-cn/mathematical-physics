"""Verify coverage and assemble ordinary 11 pentagons, excluding k!=0 rows."""
from collections import defaultdict
from pathlib import Path
from hashlib import sha256
import json
import sympy as s
from v20rmv_pen import inventory,results

def get(i):
    legacy=results/f'v20rmv_pen_int_{i:02}.json'
    current=results/f'v20r01pent_{i:02}.json'
    if i in(0,3):
        x=json.loads(legacy.read_text(encoding='utf8'))
        if current.exists():
            y=json.loads(current.read_text(encoding='utf8'))
            for c,V in y['b'].items():
                assert V==x['b'][c]
        return legacy,x
    if not current.is_file():return None,None
    return current,json.loads(current.read_text(encoding='utf8'))

def summarize(write=True):
    rows=[r for r in inventory()if not r['k']]
    assert len(rows)==27
    out=defaultdict(lambda:s.S.Zero)
    coverage=[];waiting=[]
    for r in rows:
        path,data=get(r['id'])
        missing=sorted(set(r['counts'])-set(data['b']if data else ()))
        if missing:
            waiting.append([r['id'],missing]);continue
        assert set(r['counts'])==set(data['b'])
        assert data['id']==r['id'] and all(not t['bad']for t in data['runs'])
        counts=[c for t in data['runs']for c in t['counts']]
        assert sorted(counts)==sorted(data['b'])
        for c,V in data['b'].items():
            for j,p in V.items():
                assert int(j)<=0
                out[c,int(j)]+=s.sympify(p)
        coverage.append(dict(id=r['id'],file=path.name,det=r['det'],neg=r['neg'],Z=r['Z'],
                             counts=r['counts'],sha256=sha256(path.read_bytes()).hexdigest()))
    print('coverage',len(coverage),'missing',waiting,flush=True)
    if waiting:
        if write:raise ValueError(waiting)
        return
    terms=[[c,0,0,k,str(z)]for (c,k),v in sorted(out.items())if (z:=s.expand(v))]
    summary=dict(scope='RV 11 bare ordinary pentagons, k=0 in v20rmv_pen.inventory(), n=0 only. Strip z^(3b), b=-epsilon. Born normalized dz, no UV.',
        groups=coverage,terms=terms,keys=['color','n','delta_power','b_power','coefficient'])
    print(terms,flush=True)
    if write:
        (results/'v20r01pent_sum.json').write_text(json.dumps(summary,indent=1)+'\n',encoding='utf8')
    return summary
if __name__=='__main__':
    import sys
    summarize('--status'not in sys.argv)
