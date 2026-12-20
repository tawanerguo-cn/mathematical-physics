"""Independent numerical evaluation of the weight <=4 radial GPL table."""
from si3spectrum import ROOT,compile,points
from flint import arb,ctx
import json,math
from mpmath import mp
from scipy.special import roots_legendre
from functools import lru_cache
from collections import Counter
@lru_cache(None)
def table():
    return json.loads((ROOT/'results/si3radial.json').read_text())['words']
def gpl(words,c,n):
    def advance(d,h,alpha,work,init=None):
        # Taylor coefficients include the full step size. No trailing zeros.
        q=arb(0)
        vals={():arb(1)}
        rows={():[vals[()]]+[q]*n}
        coeff=[None if b==d else h/(b-d) for b in alpha]
        for w in sorted(work,key=len):
            if not w:continue
            t=rows[w[1:]]
            a=coeff[w[0]]
            f=[init[w] if init else q]
            if a is None:
                assert t[0]==0
                f.extend(t[k]/k for k in range(1,n+1))
            else:
                for k in range(1,n+1):
                    f.append(a*((k-1)*f[k-1]-t[k-1])/k)
            vals[w]=sum(f)
            rows[w]=f
        return vals
    low={w[k:] for w in words for k in range(len(w)+1)}
    up={w[:k][::-1] for w in words for k in range(len(w)+1)}
    assert all(not w or w[-1]!=0 for w in low)
    assert all(not w or w[-1]!=1 for w in up)
    h=arb('.5')
    L=advance(0,h,c,low)
    dist=min(float(b-1) for b in c[2:])
    while float(h)>.5*dist:
        L=advance(1-h,h/2,c,low,L)
        h=h/2
    H=advance(0,h,[1-b for b in c],up)
    return {w:sum((-1)**k*H[w[:k][::-1]]*L[w[k:]] for k in range(len(w)+1)) for w in words}
def radial(z,p,n=104,dps=58):
    ctx.dps=dps
    p,z=map(lambda v:arb(str(v)),(p,z))
    q=(1-p)/(1-z*p)
    m=z*p*q
    c=[arb(0),arb(1),1/m,1/p,1/q,1/(z*p),1/(z*q)]
    logs=dict(p=p.log(),q=q.log(),m=m.log(),c=(1-z).log())
    G=gpl({tuple(w) for w,s,f in table()},c,n)
    @lru_cache(None)
    def mon(i,j):return p**i*z**j
    @lru_cache(None)
    def log(s):return math.prod(logs[l] for l in s)
    def poly(h):return sum(mon(i,j)*a/b for a,b,i,j in h)
    return sum(G[tuple(w)]*log(s)*poly(f)/poly(g) for w,s,(f,g) in table())
def gauss(z,p,n):
    y,w=roots_legendre(n)
    p,z=map(mp.mpf,(p,z)); q=(1-p)/(1-z*p); m=z*p*q
    def trans(a):
        a=(mp.mpf(a)+1)/2
        r=a**5*(126-a*(420-a*(540-a*(315-70*a))))
        J=315*(a*(1-a))**4
        return r,J*r**5*(p*q)**2*(1-m)/(1-z*p)
    t=[trans(l) for l in y]
    vals=points(z,[(p,r) for r,_ in t])
    return mp.fsum(mp.mpf(v)*b*j for v,b,(_,j) in zip(vals,w,t))
def run():
    mp.dps=62
    compile()
    rows=[]
    for z,p in [('.5','.35'),('.4','.2'),('.1','.25'),('.75','.35'),('.95','.6'),('.99','.73')]:
        def value(n,dps):return mp.mpf(radial(z,p,n,dps).mid().str(50,radius=False))
        a,b=value(90,52),value(148,72)
        c,d=gauss(z,p,76),gauss(z,p,120)
        print(z,p,mp.nstr(b,21),mp.nstr(d,21),mp.nstr(b-a,5),mp.nstr(b-d,5),flush=True)
        rows.append(dict(z=z,p=p,G90=str(a),G148=str(b),GL76=str(c),GL120=str(d),diff=str(abs(b-d))))
    (ROOT/'results/si3radialcheck.json').write_text(json.dumps(rows,indent=2)+'\n')
if __name__=='__main__':run()
