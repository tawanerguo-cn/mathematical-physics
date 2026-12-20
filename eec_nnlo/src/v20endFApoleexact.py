"""Regularized word evaluation on the last positive ray. Labels 2 and 3
are z=1/2 and z=2, respectively, under y=z/(1-z)."""
from v20endFAword import results,json,sy,lru_cache,MZV
from v20jetone_exact import periods,mult
from v20jetdbl_stage import gamma_ratio
from math import factorial

@lru_cache(None)
def alternating():
    return periods(6)

@lru_cache(None)
def mzvs():
    return MZV(8)

@lru_cache(None)
def G012(w):
    # Reflection 1-z sends letter 2 to -1.
    if 2 not in w:return mzvs().G(w)
    return (-1)**len(w)*alternating()(tuple(1-i for i in w[::-1]))

@lru_cache(None)
def evaluate(w):
    if 4 in w:
        assert 2 not in w and 3 not in w,'mixed -1 and 2 letters'
        return alternating()(tuple(-1 if i==4 else i for i in w))
    if 2 not in w:return G012(tuple(2 if i==3 else i for i in w))
    assert 3 not in w,'mixed 1/2 and 2 letters'
    # Split at 1/2. The orientation of the right segment is reversed.
    # Equal interior tangents and unit endpoint tangents in the original z.
    n=len(w)
    S=sy.S.Zero
    for i in range(n+1):
        if any(j!=1 for j in w[:i]):break
        for j in range(n+1-i):
            if any(k!=0 for k in w[n-j:]):break
            x=sy.log(2)**(i+j)*(-1)**j/(factorial(i)*factorial(j))
            for h in range(i,n-j+1):
                t=tuple((2,0,1)[k]for k in w[i:h][::-1])
                u=tuple((0,2,1)[k]for k in w[h:n-j])
                S+=(-1)**(h-i)*x*G012(t)*G012(u)
    return sy.expand(S)

def run(idx,case,color=4):
    table=json.loads((results/f'v20endFAword_{idx}_{case}_{color}.json').read_text(encoding='utf8'))
    Z=mzvs()
    H=[sy.S.Zero]*9
    for i,h,w,c in table:
        H[i]+=sy.Rational(c)*Z.basis[h]*evaluate(tuple(w))
    H=list(map(sy.expand,H))
    pref=mult(gamma_ratio((-2,),(1,),8),[4*(-1)**j for j in range(9)])
    V=mult(pref,H)
    print('value',idx,case,[str(t)[:300] for t in V],flush=True)
    print('num',[str(t.evalf(10))for t in V],flush=True)
    powers=list(range(-7,2))
    data=dict(index=idx,case=case,color=color,powers=powers,b=list(map(str,V)),
              epsilon=[str((-1)**(n%2)*v)for n,v in zip(powers,V)])
    (results/f'v20endFApoleexact_{idx}_{case}_{color}.json').write_text(json.dumps(data,indent=1)+'\n',encoding='utf8')
    return V
if __name__=='__main__':
    import sys
    for idx in map(int,sys.argv[1:]):
        for c in (0,1):run(idx,c)
