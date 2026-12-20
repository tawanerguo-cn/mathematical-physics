"""CDR bare one-loop RV graph integration. See derivations/v4loop.md.
None for L allowed for exact polynomial F powers when h>=4 integral, also
for h=1 after *stripping* Gamma(epsilon) (local UV, no IR continuation).
"""
from collections import defaultdict,Counter
from functools import lru_cache
from itertools import combinations,permutations
from math import factorial,prod
from flint import fmpq_mpoly_ctx
from cdr_phase import F,mp,ROOT,rat,ctx,Projection,rise,dump,read
import json,gzip,time,sys,hashlib
C=ctx(4)
edges=list(combinations(range(4),2))
S=C.gens()
zero=C.constant(0)
one=C.constant(1)
colors='FFF FFA FAA FFf FAf Fff S'.split()
@lru_cache(None)
def mass(mask):
    if mask<0:return sum(s for s,(i,j) in zip(S,edges) if (1<<i)==-mask or (1<<j)==-mask)
    return sum((s for s,(i,j) in zip(S,edges) if mask>>i&1 and mask>>j&1),zero)
@lru_cache(None)
def prop(i,J):
    if i==15:return one
    m=mass(i)
    assert m
    return sum((1-m)**j for j in range(J))
def poch(e,j):
    return rise(e,j) if j>=0 else 1/rise(e+j,-j)
def simplex(poly,n):
    d=defaultdict(F)
    for e,c in poly.terms():
        b=tuple(map(int,e[6:6+n]))
        d[tuple(e[:6])]+=c*F(prod(factorial(i) for i in b),factorial(sum(b)+n-1))
    return C.from_dict(dict(d))
def lower(E,H):
    a,*b=E
    if a:yield (a-1,*b),a*(a-1+H+sum(b))
    for s,(i,j) in zip(S,edges):
        if b[i]*b[j]:
            u=b.copy();u[i]-=1;u[j]-=1
            yield (a,*u),b[i]*b[j]*s
def power(A,Fpoly,L):
    """A=N-H-m. Replace F^(-A) by the Taylor polynomial at F=1."""
    if A<=0 and A.q==1 and (L is None or -int(A)<L):return Fpoly**(-int(A))
    if not L: raise ValueError('nonpolynomial power requires L')
    return sum(rise(A,k)/factorial(k)*(1-Fpoly)**k for k in range(L))
class Sector:
    def __init__(self,masks,D,L):
        self.D=F(D);self.H=self.D/2;self.ep=2-self.H
        self.n=n=len(masks);self.L=L
        assert masks[0]==0 and all(i&j==i for i,j in zip(masks,masks[1:]))
        cc=fmpq_mpoly_ctx.get(tuple(map(str,S))+tuple('a%d'%i for i in range(n)))
        s=cc.gens()[:6];a=cc.gens()[6:]
        Fp=sum((a[i]*a[j]*mass(masks[i]^masks[j]).compose(*s) for i,j in combinations(range(n),2)),cc.constant(0))
        self.Fp=Fp
        self.u=sum(a[i]*mass(mask).compose(*s) for i,mask in enumerate(masks))-Fp
        self.v=tuple(-sum((a[k]*r for r,(i,j) in zip(s,edges) if l in (i,j) for k,t in enumerate(masks) if t>>(i+j-l)&1),cc.constant(0)) for l in range(4))
        self.tab={};self.w={};self.cc=cc
    def weight(self,m):
        if m not in self.w:
            a=self.n-2-m
            g=poch(self.ep,a)
            self.w[m]=g*power(a+self.ep,self.Fp,self.L) if g else self.cc.constant(0)
        return self.w[m]
    def moment(self,E,m=0):
        key=E,m
        if key in self.tab:return self.tab[key]
        w=self.weight(m)
        val=zero
        if w:
            shifted=w*self.u**E[0]
            for v,b in zip(self.v,E[1:]):
                if b:shifted*=v**b
            val=simplex(shifted,self.n)
        for e,f in lower(E,self.H):val+=self.moment(e,m+1)*f/(m+1)
        self.tab[key]=val
        return val
def unpack(t):
    if len(t)==4:p,q,d,e=t
    else:p,q,d,*e=t
    assert len(e)==11
    return F(p,q),d,tuple(e[:6]),tuple(e[6:])
def load(path):
    p=ROOT/'results'/path
    return json.load(gzip.open(p,'rt') if p.suffix=='.gz' else open(p))
def reduced(obj,D,J,L,which=None,verbose=False):
    D=F(D)
    if J<1:raise ValueError()
    scale=F(*obj.get('multiplier',[1,1]))
    groups=defaultdict(list)
    for col,ext,masks,terms in obj['rows']:
        if which and col not in which:continue
        groups[tuple(masks)].append((col,ext,terms))
    out=defaultdict(lambda:zero)
    for masks,rows in groups.items():
        sec=Sector(masks,D,L)
        if not sec.Fp:continue
        comb=defaultdict(lambda:zero)
        for col,ext,terms in rows:
            factor=prod((prop(i,J) for i in ext),start=one)
            data=defaultdict(lambda:defaultdict(F))
            for t in terms:
                q,d,e,E=unpack(t)
                data[E][e]+=q*D**d
            for E,g in data.items():comb[col,E]+=C.from_dict(dict(g))*factor
        for (col,E),pol in comb.items():
            if pol:out[col]+=scale*pol*sec.moment(E)
        if verbose:print(masks,len(sec.tab),len(comb),flush=True)
    return dict(out)
@lru_cache(None)
def relab():
    return [tuple(edges.index(tuple(sorted((p[i],p[j])))) for i,j in edges) for p in permutations(range(4))]
@lru_cache(100000)
def rep(e):
    return min(tuple(e[i] for i in p) for p in relab())
def fold(P):
    d=defaultdict(F)
    for e,w in P.terms():d[rep(tuple(e))]+=w
    return C.from_dict(dict(d))
def proj(P,op):
    p=fold(P);r=op.sum(p)
    return dict(full=len(P),folded=len(p),degree=int(P.total_degree()),inc=str(op.inclusive(p)),terms=dump(r))
def norm(D):
    eps=2-mp.mpf(D)/2
    return mp.exp(mp.euler*eps)*mp.cospi(eps)*mp.gamma(eps)*Projection(D,4).norm()
def project(file,D,J,L,label,which=None):
    start=time.monotonic()
    op=Projection(D,4)
    ans=dict(input=file,sha=hashlib.sha256((ROOT/'results'/file).read_bytes()).hexdigest(),
             stripped='Gamma(eps) cos(pi eps) exp(gamma eps)*Projection(D,4).norm()',D=str(D),J=J,L=L,cuts={})
    p=reduced(load(file),D,J,L,which)
    print(file,D,J,L,'loop time',time.monotonic()-start,flush=True)
    for col in colors:
        if col in p:
            v=proj(p[col],op)
            ans['cuts'][col]=v
            print(col,v['full'],v['folded'],v['degree'],len(v['terms']),v['inc'],time.monotonic()-start,flush=True)
    (ROOT/'results'/('v4loop_'+label+'.json')).write_text(json.dumps(ans,separators=(',',':'))+'\n')
if __name__=='__main__':
    file,D,J,L,label,*which=sys.argv[1:]
    project(file,F(D),int(J),int(L) or None,label,which)
