"""Proof ledger for successive rational integrations of all k=ell=0 charts."""
from v20r00_chart import *
from v20input import results
import json

def audit(N,E,piv,path):
    D,mon,J=setup(N,E,piv)
    assert sorted(path)==list(range(len(N)+2))
    assert pos(D)
    K=frozenset(k for k in D if len(k)>1)
    steps=[]
    for i,j in enumerate(path):
        current=sorted(f for f in K if deg(f)[j])
        assert all(deg(k)[j]==1 for k in current)
        roots=[split(f,j)for f in current]
        sig=flags(roots,path[i+1:])
        tags={q for layer in sig for r,q in layer}
        if i<len(path)-1:assert tags=={1}
        else:assert tags in ({1},{-1,1},{1,2},{1,Q(1,2)},{1,2,-1})
        steps.append(dict(axis=j,polys=[str(pp(k))for k in current],positive=pos(current),
            flags=[[(i,str(c))for i,c in layer]for layer in sig]))
        K=reduce1(K,j)
    assert not K
    return steps

def atlas():
    rows=[];complete=0;hist=Counter()
    for i,((N,E),v)in enumerate(groups().items()):
        plan=best(N,E)
        steps=[]
        if plan:
            steps=audit(N,E,*plan[-2:])
            complete+=len(v)
            hist['standard'if len(steps[-1]['polys'])==1 else 'alternating'if len(steps[-1]['polys'])==2 else 'rational_gpl']+=len(v)
        r=dict(group=i,N=N,E=E,ids=v,plan=plan,steps=steps)
        rows.append(r)
        print(i,len(v),plan,all(s0['positive']for s0 in steps[:-1]),flush=True)
    out=dict(scope='Linear elimination plans. Does not assert numerical or symbolic summation.',covered=complete,classes=hist,groups=rows)
    (results/'v20r00_atlas.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
    print(complete,hist)
if __name__=='__main__':atlas()
