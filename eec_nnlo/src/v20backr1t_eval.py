"""Laurent coefficients in b followed by an exact projection to negative chi powers."""
from v20rfseven_guard import install,usage
if __name__=='__main__':install(885)
from v20backr1t_beta import *
from v20rvjet_rat import P,reg,norm,combine
import sympy as sp
from math import factorial
from functools import cache
from fractions import Fraction

common=combine(norm()[1],tuple((-1)**n+2-2**n for n in range(2,7)))
chi=sp.Symbol('chi')
def addto(D,key,v):
    if v:D[key]=D.get(key,0)+v
def poly(r,lo,hi):
    if not r:return P([])
    k=next(j for j,q in enumerate(r.v.coeffs())if q)
    assert r.val()>=lo,(lo,r)
    z=Series(r.u.coeffs(),prec=k+hi+1)/Series(r.v.coeffs()[k:],prec=k+hi+1)
    return P([z[j+k]if j+k>=0 else 0 for j in range(lo,hi+1)])
@lru_cache(100000)
def betaR(i,j,a,d):
    return poch(i+1,a)*poch(j+1,d)/poch(i+j+2,a+d)
@lru_cache(100000)
def betaP(i,j,a,d):
    return poly(betaR(i,j,a,d),-1,5)
@cache
def betaG(a,d):
    return tuple(a**n+d**n-(a+d)**n for n in range(2,7))
def byxy(V):
    T=defaultdict(list)
    for h,q in V.terms():
        x,y,n=map(int,h);t=T[x,y]
        if len(t)<=n:t.extend([Q(0)]*(n+1-len(t)))
        t[n]=q
    return {k:P(v)for k,v in T.items()}
def record(T,c,W,low,G,hi=-1):
    # Rational Laurent series W, times an Euler-constant-free regular factor.
    for j,q in enumerate(W.coeffs()):
        if not q:continue
        if j+low>hi:break
        t=sp.Rational(int(q.p),int(q.q))
        if j+low<-5:raise ValueError((c,j+low,q))
        for n in range(hi-low-j+1):
            w=reg(G)[n]if n>=2 else (1-n)
            if w:addto(T,(c,low+j+n),t*w)
def beta_value(data,h,hi=-1):
    T={}
    for c,k,p,rows in data:
        X,Y,A,D=(a+h*t for a,t in zip(k,(1,1,2,2)))
        g=combine(common,betaG(X,A),betaG(Y,D))
        u,v,s,t=p
        W=sum((P0*betaP(i+u,s,X,A)*betaP(j+v,t,Y,D)for(i,j),P0 in rows.items()),P([]))
        record(T,c,W*poly(norm()[0],0,6),LO-2,g,hi)
    return T
def simplify(T):
    return {k:sp.expand(v) for k,v in T.items()if sp.expand(v)}
def rational_samples(data):
    # Per endpoint the only slopes are chi,2chi,chi+1 or 2chi+1.
    # A simultaneous pair on the same interval has at most one chi=0 pole.
    # For fixed power b^r, each coefficient times W has degree <= 6+r+2
    # after cancellation to the physical b^{-2} one-loop pole.
    def W(x):return x*x*(1+x)**2*(1+2*x)**2
    nodes=list(sorted(data))
    keys=set(k for T in data.values()for k in T)
    out={}
    for c,r in sorted(keys):
        n=max(1,6+r+2+1)
        assert len(nodes)>n
        poly0=0
        for h in nodes[:n]:
            a=W(h)*data[h].get((c,r),0)
            if a:poly0+=a*prod((chi-j)/(h-j)for j in nodes[:n]if j!=h)
        poly0=sp.expand(poly0)
        for h in nodes[n:]:
            assert not sp.expand(poly0.subs(chi,h)-W(h)*data[h].get((c,r),0)),(c,r,h,poly0)
        # Outer 1/(chi b) restores the t residue in the supplied convention.
        trunc=sp.expand(poly0*(1-6*chi+23*chi**2))
        for j in range(3):addto(out,(c,r-1,j-3),trunc.coeff(chi,j))
    return simplify(out)
def pack(T):
    return [[*k,str(v)]for k,v in sorted(simplify(T).items())]
def runbeta(path=betapath):
    data=[(c,k,p,byxy(V))for c,k,p,V in readbeta(path)]
    t0=time.monotonic()
    T={}
    for h in range(2,12):
        T[h]=simplify(beta_value(data,h))
        print(h,round(time.monotonic()-t0,3),usage(),flush=True)
    return T
def writeout(T,name):
    (results/('v20backr1t_'+name+'.json')).write_text(json.dumps(
        {k:pack(v)for k,v in T.items()},indent=1),encoding='utf8')
def readout(name):
    J=json.loads((results/('v20backr1t_'+name+'.json')).read_text(encoding='utf8'))
    return {int(k):{(c,r):sp.sympify(t)for c,r,t in rows}for k,rows in J.items()}
if __name__=='__main__':
    T=runbeta();writeout(T,'beta_eval')
    print(pack(rational_samples(T)),flush=True)
