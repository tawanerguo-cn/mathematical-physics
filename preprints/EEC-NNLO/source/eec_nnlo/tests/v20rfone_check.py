"""Small independent tests of integer shifts and all six-logarithm simplex sectors."""
from v20rfone_data import source,results,degree,alive,json,Q
from v20rfone_triple import compile_rows,reduce_one,outer_mono,outer,moment
from v20rfone_pair import energy,split,gamma_ratio,terms,mult
from v20jetpair_check import tensor
from v20rv_fuchs import B,gauss
from v20jetone_numeric import trial,C,ctx
from v20jet4 import series
from flint import fmpq_series as Rat
from functools import lru_cache
from collections import defaultdict
from mpmath import mp
import sympy as sy
import sys,time
from math import comb

def previous():
    def rows():
        for i,(I,J,P)in enumerate(series()):yield i,tuple(I),tuple(J),P
    tables,counts=compile_rows(rows())
    refs=json.loads((results/'v20jetone_rows.json').read_text(encoding='utf8'))
    g=defaultdict(dict)
    for i,c,a,j,k,s in refs['rows']:g[a][(i,c),j,k]=Rat([Q(x)for x in s],prec=7)
    for a,T in tables.items():
        q=reduce_one(a,T,cap=7)
        assert q.keys()==g[a].keys()
        assert all(not(q[k]-g[a][k]) for k in q)
    return dict(compared_rows=sum(map(len,g.values())),verified_exact=True)

def circle(n=14,r='.002',N=84):
    ctx.prec=245
    rows=json.loads((results/'v20rfone_native_rows.json').read_text(encoding='utf8'))['rows']
    ans=defaultdict(lambda:[0]*6)
    for j in range(n//2+1):
        b=C(r)*(C(0,2*j)*C.pi()/n).exp() if j not in (0,n//2)else C(r)*(1 if j==0 else -1)
        v=trial(b,N,rows)
        for key,value in v.items():
            assert value.is_finite()
            for k in range(6):ans[key][k]+=(value*b**(5-k)).real*(1 if j in (0,n//2)else 2)/n
    ref=json.loads((results/'v20rfone_native_triple.json').read_text(encoding='utf8'))
    errs=[]
    for i,c,V in ref['by_group']:
        for k,p in enumerate(V):
            y=C(str(sy.sympify(p).evalf(55)))
            errs.append((float(abs(ans[i,c][k]-y)/(1+abs(y))),i,c,k-5))
    assert len(ans)==len(ref['by_group'])
    assert max(errs)[0]<2e-12,max(errs)
    return dict(rows=len(rows),groups=len(ans),nodes=n,radius=r,N=N,worst=sorted(errs,reverse=True)[:3])

def pair_checks():
    ctx.prec=250
    b=C('.00001');points={}
    for i,I,J,T in source():
        if I:continue
        for c,j,X,D,m,d in T:
            if not alive(I,D):continue
            L=tuple(v+2+(l<2)for l,v in enumerate(X))
            points.setdefault(J,set()).add(L)
    def val(j):return j[0]+b*j[1]
    errors=[]
    for J,L in sorted(points.items()):
        for X in set((min(L),max(L))):
            F,W=split(J,X)
            u=C(1)
            for a,d in F:u*=B(val(a),val(d))
            if W:
                i,t,j,s,G=W
                T=None
                for v,p,w,q,l in G:
                    h=v+p*b;g=w+q*b
                    u*=B(h,g)
                    new=gauss(l,h,h+g)
                    T=new if T is None else tensor(T,new)
                u*=T.beta(i+t*b,j+s*b,126)
            (a,c),V=energy(J,X)
            z=mult(terms(V,6),gamma_ratio(a,c))
            ref=sum(C(str(x.evalf(50)))*b**l for l,x in enumerate(z))
            err=float(abs(ref-u*b**3)/(1+abs(ref)))
            errors.append((err,J,X))
    assert max(errors)[0]<2e-17,max(errors)
    return dict(samples=len(errors),worst=sorted(errors,reverse=True)[:3])

def mpr(q):return mp.mpf(int(q.p))/int(q.q)
def exact_coeff(p,b):return mp.fsum(mpr(w)*b**i for i,w in enumerate(p.coeffs()))
def shifts():
    from sympy import symbols
    mp.dps=63
    b=mp.mpf('.00001');h=1+b
    x=mp.mpf('.277');y=mp.mpf('.322');r=1-x-y
    def vec(x,y):return [x,y,r,1-x,1-y,1-r]
    def H(t):return mp.hyp2f1(1,6*b,1+8*b,t)
    P=vec(x,y);hs=[H(t)for t in P]+[1]
    def prod(z,X):return mp.fprod(t**n for t,n in zip(z,X))
    @lru_cache(None)
    def frac(A,B,J):
        w=0
        for j,m,O,sign in outer_mono(J):
            for a,ex,c in outer(A,B,j,m):
                w+=sign*prod(P,O)*prod(P,ex)*exact_coeff(c,b)*hs[a]
        f=mp.beta(A+6*b,B+2*b)/mp.beta(6*b,1+2*b)/(1-y)**J.count(5)
        D=[(j,J.count(i))for j,i in [(1-y,6),(r,7),(x,14)]if i in J]
        a=A+6*b;d=B+2*b
        if len(D)==1:f*=mp.hyp2f1(a,D[0][1],a+d,D[0][0])
        elif len(D)==2:f*=mp.appellf1(a,D[0][1],D[1][1],a+d,D[0][0],D[1][0])
        else:assert not D
        return float(abs(f-w)/(1+abs(f)))
    @lru_cache(None)
    def basis(x,y):
        l=r*(1-r);mu=x*y/(r*(1-r)**2)
        C=y*(1-y)/l;z=(y/(1-r))**2/C
        return 2*mp.gamma(h)**2/mp.gamma(1+2*b),mu**b,C**b*mp.hyp2f1(1-b,b,1+b,z)
    @lru_cache(None)
    def L(l):
        return mp.gamma(h)*mp.gamma(l-2*b)*mp.gamma(1+2*b-l)*mp.gamma(b)/(mp.gamma(l-b)*mp.gamma(1+3*b-l))
    @lru_cache(None)
    def pole(m,z=False):
        X,Y=(y,x)if z else (x,y)
        lam=r*(1-r);C=Y*(1-Y)/lam
        p=Y/(1-r)
        return mp.gamma(1+m-h)*mp.gamma(h-m)*C**(h-m-1)*mp.hyp2f1(1+m-h,h-m,h,p*p/C)/lam
    @lru_cache(None)
    def angular(d,e):
        if not e:return pole(-d)
        if not d:return pole(-e,True)
        if e>0:return -x/r*angular(d,e-1)-x/y*angular(d+1,e-1)
        if d>0:return -y/r*angular(d-1,e)-y/x*angular(d-1,e+1)
        assert d==e==-1
        bubble=mp.gamma(h)*mp.gamma(2-h)*mp.gamma(h-1)**2/mp.gamma(2*h-2)
        return (bubble-x*r*pole(1,True)-y*r*pole(1))/(x*y)
    @lru_cache(None)
    def numer(f):
        a,t,u=sy.symbols('a t u')
        m=(1+t-u)/2
        mean=1+a*t-(1+a)*m
        v=(t-m**2)*(4*a-(1+a)**2)
        y0=sum(comb(f,2*j)*mean**(f-2*j)*v**j*sy.Rational(str(mp.rf(.5,j)/mp.rf(.5+b,j)))for j in range(f//2+1))
        return sy.Poly(y0,a,t,u).terms()
    @lru_cache(None)
    def cross(u,v,f,m):
        ref=0
        for (a,t,l),coef in numer(f):
            ref+=mp.mpf(int(coef.p))/int(coef.q)*angular(v+t,m+l)*L(-u-v-m-a)
        val=0
        for (z,i,t),p in moment(u,v,f,m,1).items():
            X,Y=(y,x)if z else (x,y)
            val+=basis(X,Y)[i]*prod(vec(X,Y),t)*exact_coeff(p,b)
        val*=mp.gamma(b)*mp.gamma(1-b)*L(1)/h
        return float(abs(ref-val)*b*b/(1+abs(ref)*b*b))
    V={};U={}
    for i,I,J,T in source():
        if I!=(13,):continue
        for c,j,X,D,m,d in T:
            if not alive(I,D):continue
            a,w,p,q=X
            A=2+sum(t not in (5,13)for t in J)-w-degree(I,J,X)
            B=3+w
            U[A,B,J]=frac(A,B,J)
            l,v,e,f,n=D
            if f==-1:l,v,f=v,l,e
            V[l,v,f,n]=cross(l,v,f,n)
    assert max(U.values())<1e-19,sorted(U.items(),key=lambda t:t[1])[-1]
    assert max(V.values())<1e-20,sorted(V.items(),key=lambda t:t[1])[-1]
    return dict(b=str(b),outer_cases=len(U),outer_max=max(U.values()),angular_cases=len(V),angular_max=max(V.values()))

if __name__=='__main__':
    out={}
    for name,fn in [('angular',shifts),('pair',pair_checks),('N0',previous),('circle',circle)]:
        if len(sys.argv)>1 and name not in sys.argv:continue
        v=fn();out[name]=v
        print(name,v,flush=True)
        if len(sys.argv)==1:(results/'v20rfone_check.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')

