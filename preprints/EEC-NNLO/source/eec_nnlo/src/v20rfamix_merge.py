"""Partitioned K values for the N=1 original (7,13,15^k) groups."""
from v20rfamix_master import coefficients,b,colors,sy
from v20rfamix_base import results,rows
from collections import Counter,defaultdict
from v20rfamix_ang import target
import json
from functools import lru_cache

powers=range(-8,1)
def vec(v):
    d={int(k):sy.sympify(t)for k,t in v.items()}
    assert all(k>=-8 or z==0 for k,z in d.items())
    return {k:z for k,z in d.items()if k in powers and z}
def add(*tabs):
    return vec({k:sy.expand(sum(t.get(k,0) for t in tabs))for k in powers})
def scaled(v,g):
    M=sy.series(g,b,0,9).removeO().expand()
    assert not M.coeff(b,-1)
    return vec({k:sy.expand(sum(z*M.coeff(b,k-j)for j,z in v.items()if j<=k))for k in powers})
def read(path):return json.loads(path.read_text('utf8'))
def series(path):
    d=read(path)
    if isinstance(d['b'],list):
        assert len(d['b'])==len(d['powers']) and set(range(-7,1))<=set(d['powers'])
    return vec(dict(zip(d['powers'],d['b'])))if isinstance(d['b'],list)else vec(d['b'])
def exceptional(c):
    g=coefficients(1,c)
    out={}
    for label,file in [('Istar','v20endFAstar'),('U','v20edgeU'),('Z','v20edgeZ')]:
        path=results/(file+'.json')
        if label=='Z':
            m=read(path)
            data=vec(dict(zip(m['powers'],m['exact'])))
        else:data=series(path)
        out[label]=scaled(data,g[label])
    return out

def high(c):
    H=exceptional(c)
    H['gaussian']=series(target/f'v20endFAcore_62_{c}.json')
    for t in range(4):
        if t==3:
            test=read(results/'v20rfamix_ratio.json')[str(c)]
            if c==4:
                assert test['terms']==0
                H['angle3']={}
                continue
            i=0
            factor=sy.sympify(test['ratio'])
        else:i=c;factor=1
        H['angle'+str(t)]=scaled(series(target/f'v20endFApoleexact_763_{t}_{i}.json'),factor)
    H['W']=series(results/f'v20rfamix_W_{c}.json')
    H['log']=series(target/f'v20endFApoleexact_781_1_{c}.json')
    assert all(j>=-2 for j in add(H['W'],H['log']))
    return H
@lru_cache(None)
def low(tag):
    A=read(results/f'v20rfnative_1_{tag}.json')
    B=read(results/'v20rfseven_mix.json')[tag]
    C=read(results/'v20rfthirteen_summary.json')['tables'][tag]
    assert A['tag']==tag and A['I']==[7,13] and A['N']==1
    assert B['source']==tag and B['N']==1
    assert C['complete']
    expected=defaultdict(Counter)
    for I,J,l,V in rows(tag,False):
        if len(I)==2:expected[I].update(str(v[0])for v in V)
    assert expected[7,13]=={c:t['count']for c,t in A['values'].items()}
    assert expected[7,15]==B['counts']
    assert expected[13,15]=={c:t['rows']for c,t in C['by_color'].items()}
    return A['values'],B,C['by_color']
def descendants(c):
    h=str(c)
    out={}
    for tag in ('direct','S','J'):
        A,B,C=low(tag)
        a=A.get(h,{})
        assert not add(vec(a.get('rho_pole',{})),vec(B['rho_minus1'].get(h,{})))
        out[tag+'-7,13']=vec(a.get('b',{}))
        out[tag+'-7,15']=vec(B['b'].get(h,{}))
        out[tag+'-13,15']=vec(C.get(h,{}).get('b',{}))
    return out

def assemble(c,complete=True):
    H=high(c)
    D=descendants(c)if complete else {}
    V=add(*H.values(),*D.values())
    if c==4 and complete and (results/'v20rfamix_provisional4.json').exists():
        assert V==series(results/'v20rfamix_provisional4.json')
    print('N=1',c,{k:float(q.evalf(12))for k,q in V.items()},flush=True)
    return dict(high=H,descendants=D,b=V)
def save_high(c):
    t=assemble(c,False)
    (results/f'v20rfamix_high{c}.json').write_text(json.dumps(t,indent=1,default=str)+'\n',encoding='utf8')
    return t
def save_color(c):
    t=dict(N=1,color=c,complete=True,**assemble(c))
    (results/f'v20rfamix_color{c}.json').write_text(json.dumps(t,indent=1,default=str)+'\n',encoding='utf8')
    return t
def run():
    from hashlib import sha256
    from v20input import colors as names
    data={c:assemble(c)for c in colors}
    take=list(range(-7,1))
    for c,t in data.items():
        assert set(t['b'])<=set(take)
        t['b']={j:t['b'].get(j,sy.S.Zero)for j in take}
        t['spectrum_b']={j:v/16 for j,v in t['b'].items()}
    paths=(['v20rfour_rows.jsonl.gz','v20endFAstar.json','v20edgeU.json','v20edgeZ.json',
            'v20rfseven_mix.json','v20rfthirteen_summary.json','v20rfamix_ratio.json']+
           [f'v20rfnative_1_{t}.json'for t in ('direct','S','J')]+
           [f'v20rfamix_{t}.jsonl.gz'for t in ('direct','S','J','plain','special')])
    out=dict(N=1,I=[[7,13,15],[7,13,15,15]],powers=take,complete=True,
        colors={c:names[c]for c in colors},
        scope='b is the K coefficient in b=-epsilon. spectrum_b is K/16. Includes all direct, S and J descendants.',
        sha256={p:sha256((results/p).read_bytes()).hexdigest()for p in paths},values=data)
    (results/'v20rfamix.json').write_text(json.dumps(out,indent=1,default=str)+'\n',encoding='utf8')
if __name__=='__main__':
    import sys
    if '--full'in sys.argv:
        for c in map(int,sys.argv[2:]):save_color(c)
    elif len(sys.argv)>1:
        for c in map(int,sys.argv[1:]):save_high(c)
    else:run()
