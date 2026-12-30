"""Exact energy-fibre integration. Variables, normalizations and limits in derivations/v7energy.md.
The outer integrations and Laurent continuation of their boundaries are NOT performed here.
Python-flint arithmetic. No truncation of propagators or eps polynomials in the tree kernels.
"""
from flint import fmpq as Q, fmpq_poly as P, fmpq_mpoly_ctx
from math import prod,lcm
from collections import Counter,defaultdict
from itertools import combinations
from functools import lru_cache
from pathlib import Path
from mpmath import mp
import time,json,sys
v=P([0,1]);one=P([1]);U=v*(1-v)
C=fmpq_mpoly_ctx.get(('v',))
root=Path(__file__).resolve().parents[1]
def real(a):
    return mp.mpf(int(a.p))/int(a.q) if isinstance(a,Q) else mp.mpf(a)
def polynomial(q):
    return P([q[i] for i in range(len(q))])
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def sample(n=5,z=Q(3,5),extra=False):
    # K rest frame. Measured unit directions and energy-normalized spectator null vectors.
    sp=[(3,3,0,0,0),(4,0,4,0,0),(5,-3,-4,0,0)] if n==5 else [(6,6,0,0,0),(6,-6,0,0,0)]
    a=[Q(x,13) for x in (3,4,12,0)]
    b=[Q(x,15) for x in (-4,8,8,9)] if extra else [Q(x,13) for x in (-12,3,4,0)]
    assert dot(a,a)==dot(b,b)==1
    T=(1-dot(a,b))/2
    r=[(e-dot(a,p))/12 for e,*p in sp]
    q=[(e-dot(b,p))/12 for e,*p in sp]
    h=[Q(e*f-dot(p,l),72) for (e,*p),(f,*l) in combinations(sp,2)]
    return z,T*(1-z)/(z*(1-T)),r,q,h
class Fibre:
    def __init__(self,pair,z,S,r,q,h):
        self.z=z=Q(z); self.S=S=Q(S)
        assert 0<z<1 and 0<S<1 and sum(r)==sum(q)==sum(h)==1 and min([*r,*q,*h])>0
        n=self.n=len(r)+2
        self.pair=pair
        i,j=pair;leg=[i,j]+[k for k in range(n) if k not in pair]
        L=self.L=1-S
        H=self.H=1-z*L*(1-v)
        a=L*v*H; b=L*(1-v)*(1-z*L); c=z*L**2*U
        tab={(0,1):c}
        for k in range(n-2):tab[0,k+2]=a*r[k];tab[1,k+2]=b*q[k]
        for (k,l),w in zip(combinations(range(2,n),2),h,strict=True):tab[k,l]=S*H*w
        self.edges=list(combinations(range(n),2))
        self.s={tuple(sorted((leg[k],leg[l]))):m for (k,l),m in tab.items()}
        assert sum(self.s.values())==H
        assert self.mass(-(1<<i))==L*v and self.mass(-(1<<j))==L*(1-v)*H
        f=self.scale=lcm(*(int(p.denom()) for p in self.s.values()))
        self.polys=[C.from_dict({(k,):w*f for k,w in enumerate(self.s[e].coeffs()) if w}) for e in self.edges]
        self.masslist={m:self.mass(m) for m in range(1<<n) if m.bit_count()>=2}
        assert all(p(0)>=0 and p(1)>=0 and p.discriminant()>=0 for p in self.masslist.values())
    def mass(self,m):
        if m<0:return sum(x for (i,j),x in self.s.items() if -m in (1<<i,1<<j))
        return sum((x for (i,j),x in self.s.items() if m>>i&1 and m>>j&1),P())
    def outer(self,eps):
        # includes b_h, dxdy->dSdv, energy weight, normalized spectator phase, no spin/coupling
        h=1-eps;z=real(self.z);S=real(self.S)
        return (z*(1-z))**(-eps)/mp.beta(h,h)*real(self.L)**(1+4*h)*S**((self.n-3)*h-1)/2*mp.beta(2*h,h)**(self.n-4)
    def tree(self,blocks,verify=False):
        # polynomials in epsilon represented as lists of v polynomials
        tab=defaultdict(lambda:defaultdict(P))
        D=self.scale
        test=Q(7,13)
        if verify:
            s=[self.s[e](test)/self.H(test) for e in self.edges]
            mass={m:p(test)/self.H(test) for m,p in self.masslist.items()}
            check=defaultdict(Q)
        for c,w,ext,A in blocks:
            t=A.compose(*self.polys)
            power=len(ext)-(self.n-3)
            num=[0]*(2*power+1)
            for (k,),a in t.terms():num[int(k)]=a
            num=P(num)/D**power
            for k,b in enumerate(w.coeffs()):
                if b:tab[c,tuple(sorted(ext))][k]+=num*b
            if verify:check[c]+=A(*s)*w(Q(-1,3))/prod(mass[m] for m in ext)
        out=defaultdict(lambda:defaultdict(P))
        for (c,ext),num in tab.items():
            # common H^(n-3) from the rational matrix element
            den=self.H**(6-self.n)*prod(self.masslist[m] for m in ext)
            addfrac(out[c],{k:x*U**2 for k,x in num.items()},den)
        if verify:
            for c,y in out.items():
                assert value(y,test,Q(-1,3))==U(test)**2/self.H(test)**3*check[c]
        return out
def terms(n):return combinations(range(n),2)
def key(p):return tuple(p.coeffs())
def addfrac(out,nums,den):
    # rational CRT, no floating point roots
    facts=den.factor()[1]
    pieces=[]
    for f,m in facts:
        d=f**m
        g,x,_=(den//d).xgcd(d)
        assert g==one
        pieces.append((f,m,d,x))
    for k,a in nums.items():
        if not a:continue
        b,r=divmod(a,den)
        if b:out[(),0,k]+=b
        for f,m,d,x in pieces:
            rem=(x*r)%d
            for j in range(m,0,-1):
                rem,t=divmod(rem,f)
                if t:out[key(f),j,k]+=t
def value(y,t,e):
    return sum(a(t)*e**k/(P(list(f))(t)**j if j else 1) for (f,j,k),a in y.items() if a)
def encode(y):
    return [[list(map(str,f)),j,k,list(map(str,a.coeffs()))] for (f,j,k),a in sorted(y.items()) if a]
def decode(lines):
    return {(tuple(map(Q,f)),j,k):P(list(map(Q,a))) for f,j,k,a in lines}
def mpval(a,t):return mp.polyval(list(map(real,reversed(a.coeffs()))),t)
def roots(f):
    if len(f)==2:return [-real(f[0])/real(f[1])]
    a,b,c=map(real,f)
    assert b*b-4*a*c>0
    u=(-b-mp.sign(b or 1)*mp.sqrt(b*b-4*a*c))/2
    return [u/c,a/u]
def aggregate(y,e):
    a=defaultdict(P)
    for (f,j,k),t in y.items():a[f,j]+=t*e**k
    return {i:t for i,t in a.items() if t}
def poleparts(y,e,unit=True):
    # rational CRT -> linear poles (conjugate real algebraic roots)
    poly=P();out=defaultdict(lambda:mp.zero)
    for (f,j),a in aggregate(y,e).items():
        if not j:poly=a;continue
        rr=roots(f)
        assert not unit or all(r<0 or r>1 for r in rr), (f,j,a)
        if len(rr)==1:out[rr[0],j]+=real(a[0])/real(f[1])**j
        else:
            for r,s in [rr,rr[::-1]]:
                for l in range(j):
                    m=mp.fsum(real(c)*mp.binomial(-j,l-k)*(r-s)**(k-l-j)
                              for k,c in enumerate([a[0],a[1]]) if k<=l and k==1)
                    m+=mpval(a,r)*mp.binomial(-j,l)*(r-s)**(-j-l)
                    out[r,j-l]+=m/real(f[2])**j
    return poly,out
def fred(y,H,e=Q(0)):
    """All-eps scalar answer by Euler/Appell functions. e rational, interior shape.
    mp.appellf1 is used for convergent arguments. Change charts at poles left of 0."""
    poly,poles=poleparts(y,e);e=real(e)
    A=1-2*e
    assert A>0
    theta=real(H[1])
    # H=1-theta*(1-v)
    @lru_cache(None)
    def mom(k):return mp.beta(A+k,A)*mp.hyp2f1(-2*e,A,2*A+k,theta)
    s=mp.fsum(real(x)*mom(j) for j,x in enumerate(poly.coeffs()))
    for (r,j),m in poles.items():
        # r<0 use u=1-v; r>1 use u=v and transform H to the positive origin
        if not e:
            val=mp.log1p(-1/r) if j==1 else ((1-r)**(1-j)-(-r)**(1-j))/(1-j)
        elif r<0:
            t=1/(1-r)
            if abs(t-theta)<mp.eps*50:
                val=t**j*mp.beta(A,A)*mp.hyp2f1(j-2*e,A,2*A,t)
            else:val=t**j*mp.beta(A,A)*mp.appellf1(A,-2*e,j,2*A,theta,t)
        else:
            val=(-r)**(-j)*(1-theta)**(2*e)*mp.beta(A,A)*mp.appellf1(A,-2*e,j,2*A,-theta/(1-theta),1/r)
        s+=m*val
    return s
def integral(y,H,e=Q(0)):
    """Direct rational quadrature over v before any pole reduction, for checking."""
    a=aggregate(y,e);er=real(e)
    den=one
    for f,j in a:
        if j:den=den*(P(list(f))**j)//den.gcd(P(list(f))**j)
    num=sum(t*(den//(P(list(f))**j) if j else den) for (f,j),t in a.items())
    return mp.quad(lambda x: mpval(num,x)/mpval(den,x)*(x*(1-x)/mpval(H,x))**(-2*er),[0,mp.mpf('.5'),1])
def collect(src,verify=True):
    from v4moments import rrblocks
    n=4 if src=='UV' else 5
    start=time.time()
    blocks=list(rrblocks(src))
    print('source',src,len(blocks),'read',round(time.time()-start,2),flush=True)
    data={'src':src,'blocks':len(blocks),'fibre':list(map(str,sample(n)[:2])),'pairs':{}}
    for p in terms(n):
        F=Fibre(p,*sample(n));out=F.tree(blocks,verify)
        data['pairs']['%d%d'%p]={c:encode(y) for c,y in out.items()}
        print(src,p,round(time.time()-start,2),{c:(len(encode(y)),max(j for (f,j,k),t in y.items() if t),[(f,j) for (f,j,k),t in y.items() if t and j and (not f[0] or not sum(f))][:1]) for c,y in out.items()},flush=True)
    import gzip
    dest=root/('results/v7energy_'+src+'.json.gz')
    with dest.open('wb') as fp,gzip.GzipFile(filename='',fileobj=fp,mode='wb',mtime=0) as f:f.write(json.dumps(data,separators=(',',':'),sort_keys=True).encode())
    return data
if __name__=='__main__':
    for src in sys.argv[1:]:collect(src)
