"""Closed generating functions of the two highest back-to-back logs of VV."""
from v20backvv import *
from math import factorial
@lru_cache(None)
def polynomials():
    out=defaultdict(lambda:[P(),P()])
    for b,c,w,j,p,f in source():
        r=b+5
        assert len(w)+(0,2,3,4,5,5)[j]<=r
        if w[:1]==(1,) and w[1:]==(0,)*(r-1):
            slot=1;k=r-1
        elif w in [(0,)*r,(0,)*(r-1)]:
            slot=0;k=len(w)
        else:
            assert w[1:]!=(0,)*(r-1)or not w
            continue
        assert not p and not j and not any(f.coeffs()[1::2])
        assert not f.truncate(6)
        t=P(f.right_shift(6).coeffs()[::2])/Q(2**k*factorial(k))
        out[b,c,k][slot]+=(-t/2 if slot else t)
    return dict(out)
@lru_cache(None)
def pref(i):
    # y^i in 1/(1-y)^5 and log(1-y)/(1-y)^5.
    if i<0:return Q(0),Q(0)
    t=Q(comb(i+4,4))
    return t,-t*sum((Q(1,k)for k in range(5,i+5)),Q(0))
def high(n,b,c,k):
    """No fixed truncation. Compute one coefficient from the two polynomials."""
    if k not in (b+4,b+5)or n < -1:raise ValueError('k=b+4 or b+5, n>=-1 required')
    p,q=polynomials().get((b,c,k),(P(),P()))
    return sum((p[i]*pref(n+1-i)[0]+q[i]*pref(n+1-i)[1]for i in range(max(len(p),len(q)))),Q(0))
def run():
    N=192;T=table(N)
    checks=0
    for b in POWERS:
        for c in COLORS:
            for k in (b+4,b+5):
                for n in range(-1,N+1):
                    assert T.get((b,c,k,0),P())[n+1]==high(n,b,c,k)
                    checks+=1
    d=dict(formula='[b^b log^k y] VV_c = (P(y)+Q(y) log(1-y))/(y(1-y)^5), k=b+4,b+5. Ascending powers. Omitted triples are zero.',
      checks=checks,rows=[[*key,list(map(str,p.coeffs())),list(map(str,q.coeffs()))]for key,(p,q)in sorted(polynomials().items())])
    (RES/'v20backvv_high.json').write_text(json.dumps(d,indent=1)+'\n',encoding='utf8')
    print('checks',checks,flush=True)
if __name__=='__main__':run()
