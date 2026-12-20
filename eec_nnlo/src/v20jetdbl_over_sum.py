"""Assemble Gram-reduced pieces in b = -epsilon before the final physical sum."""
import json
from collections import defaultdict
import sympy as q
from v20jetdbl_over import b,alpha,B,results,read

def load(name):
    return json.loads((results/f'v20jetdbl_over_{name}.json').read_text(encoding='utf8'))
def combine(*args):
    T=defaultdict(int)
    for H in args:
        for k,v in H.items():T[int(k)]+=q.sympify(v)
    return {k:q.expand(T[k])for k in sorted(T)if q.expand(T[k])}
def scale(V,fac):
    if not V:return {}
    p=min(V)
    W=q.series(fac,b,0,2-p).removeO().expand()
    return combine({k:sum(W.coeff(b,k-j)*t for j,t in V.items()if j<=k)for k in range(p,2)})
def rest():
    A=load('tree')
    assert len(A)==16 and sum(v['count']for v in A.values())==951
    H=combine(*(q0['b']for q0 in A.values()))
    M=combine(load('mix')['b'])
    return combine(H,M)
def finish(endpoints,master):
    """Inputs are both dictionaries, with the master known up to b^0."""
    return combine(scale(combine(rest(),endpoints),1/B),scale(combine(master),alpha/B))
def verify():
    X=read()
    parts={i:sum(len(v)for (I,p,J),v in X.items()if I==i) for i,_,_ in X}
    H=rest()
    out=dict(scope='FAf, split60(4)[0]. Excludes 405 reduced triple terms and the scalar master. b = -epsilon.',
             counts={str(i):v for i,v in parts.items()},divisor=str(B),master_weight=str(q.factor(alpha/B)),
             b_before_division={k:str(v)for k,v in H.items()},
             b_after_division={k:str(v)for k,v in scale(H,1/B).items()})
    print(out)
    (results/'v20jetdbl_over_subtotal.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
def complete():
    get=lambda name:json.loads((results/(name+'.json')).read_text(encoding='utf8'))
    endpoint=get('v20endFAover')
    master=get('v20edgemaster')
    assert endpoint['records']==405 and q.expand(q.sympify(endpoint['B'])-B)==0
    assert all(str(p)in master['b']for p in range(-3,1))
    Y=finish(endpoint['b'],master['b'])
    decimal=lambda a:{k:str(q.N(v,40))for k,v in sorted(a.items())}
    encode=lambda a:{k:str(v)for k,v in sorted(a.items())}
    ep=lambda a:{k:(-1 if k%2 else 1)*v for k,v in a.items()}
    data=dict(scope='K3q;4 FAf. Exactly the 126 rows of split60(4)[0]. Includes the master and division by B.',
              records=126,b=encode(Y),epsilon=encode(ep(Y)),numeric_b=decimal(Y))
    (results/'v20jetdbl_over.json').write_text(json.dumps(data,indent=1)+'\n',encoding='utf8')
    print(data)
    ref=get('v20endFAcore_sum')
    assert sum(v['omitted']for v in ref['terms'].values())==126
    allV=combine(ref['epsilon'],ep(Y))
    assert not any(v.free_symbols for v in allV.values())
    data=dict(scope='K3q;4 FAf. Groups 60 to 63 inclusive. Combines v20endFAcore_sum and v20jetdbl_over.',
              records=sum(v['source']for v in ref['terms'].values()),b=encode(ep(allV)),epsilon=encode(allV),numeric_b=decimal(ep(allV)))
    (results/'v20jetdbl_over_60_63.json').write_text(json.dumps(data,indent=1)+'\n',encoding='utf8')
    print(data)
if __name__=='__main__':
    verify()
    complete()

