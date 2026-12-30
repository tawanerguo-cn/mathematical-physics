"""An independent path for cut 2, reducing the full spherical convolution before u,t."""
from v20rfguard import guard
from v20rfourp_sum import *
import v20jpent_alltwo as spin
from v20rvjet_period import moments
from v20rvjet_aan import Extended
@lru_cache(None)
def shifted(j,f,q,x,y,g):
    L=spin.ang2(j,f,q,x,y,g)
    low=min(v.val()for v in L.values())
    return low,tuple((e,l,power_series(t,-low))for (e,l),t in L.items())
def convolution(c,j,source=None):
    n,G=norm();d=spin.res0(j)[0].rows
    out={}
    if source is None:source=read(2,c,j)
    for (p,x,y,v,f,q,g,nu,eta,A),z in source.items():
        assert not v
        a,L=shifted(j,f,q,x,y,g)
        h,H,e,B=cached_lambda(2,nu,eta,A,g)
        T=combine(G,H)
        # The inverse Gram sign and 1/4 are in ang2. Four powers of b
        # compensate the rational shifts, two more come from the u,t moments.
        m=power_series(n*z*h,4+a-e)
        for q0,l,t in L:
            v0=m*t
            if not v0.length():continue
            h0=add(p,q0)
            for w,k,r0 in B:
                idx=(0,1,5).index(k)*d+l
                addterm(out,(add(h0,w),idx,T),v0*r0)
    return {k:v for k,v in out.items()if v.length()}
def reduce2(eu,X):
    r={};z={}
    for (p,k,G),v in X.items():
        for (i,t),d in eu.reduce(0,p[2:],k).items():
            addterm(r,(add(p[:2],t),i,G),d*v)
    for (p,k,G),v in r.items():
        if not v.length():continue
        for (i,t),d in eu.reduce(1,p,k).items():
            assert not any(t)
            addterm(z,(i,G),d*v)
    return z
def contribution(K,z):
    bins=[[]for _ in range(7)]
    for (i,g),w in z.items():
        for n,c in enumerate(w.coeffs()[:7]):
            if not c:continue
            v=s.Rational(str(c))
            for h in range(7-n):
                bins[n+h].append(v*sum(reg(g)[l]*K[h-l][i]for l in range(h+1)))
    return {n-6:s.expand(s.Add(*x))for n,x in enumerate(bins)}
def main():
    guard(900)
    source=json.loads(target.read_text(encoding='utf8'))
    expected={(t['color'],t['j']):t['b']for t in source['by_chart']if t['i']==2}
    rows=[];st=time.monotonic()
    for j in (0,2,1):
        U,T,ini=spin.provider2(j)
        K=moments(*T,moments(U[0],U[1],ini))
        eu=Extended(U,T)
        for c in colors:
            L=convolution(c,j);R0=reduce2(eu,L);z=contribution(K,R0)
            diff=[s.expand(z[k]-s.sympify(expected[c,j][str(k)]))for k in z]
            print(j,c,len(L),len(R0),diff,round(time.monotonic()-st,2),flush=True)
            assert not any(diff)
            rows.append(dict(j=j,color=c,monomials=len(L),exact=True))
    save(results/'v20rfourp_spin.json',dict(input_sha256=digest(srcfile),reference_sha256=digest(target),
        method='cut 2, Laplacian and w integration by parts, independent angular moments in {0,1}',
        powers=list(range(-6,1)),by_chart=rows))
if __name__=='__main__':main()
