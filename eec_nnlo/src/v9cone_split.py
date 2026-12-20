"""Exact symbolic single-collinear identity. All parent flavors, spin average, epsilon kept."""
from v9cone_rows import *
from flint import fmpq_mpoly_ctx
from functools import cache
from math import prod
import v4b_tree as four
T=fmpq_mpoly_ctx.get(('x','H','U','V','a','b','c','e','r','d','f'))
x,H,U,V,a,b,c,e,r,d,f=T.gens()
h=1-e
D=2+2*h
O=T.constant(0)
I=T.constant(1)
X=x*(1-x)
full=[H*r,H*x,x*U+(1-x)*r*a+d,x*V+(1-x)*r*b+f,(1-x)*H,(1-x)*U+x*r*a-d,(1-x)*V+x*r*b-f,a,b,c]
face=[y.subs({8:0,9:0,10:0})for y in full]
@cache
def mass(m):
    return sum(s for (i,j),s in zip(edges,face)if (m>>i)&1 and (m>>j)&1)
@cache
def term(k):
    F=prod(z**int(v) for z,v in zip(full,k)if v)
    y=O
    for p,w in F.terms():
        m=p[8:]
        q={(1,0,0):h,(0,2,0):2*X*U*a,(0,0,2):2*X*V*b,(0,1,1):X*(U*b+V*a-H*c)}.get(m)
        if q is not None:y+=T.term(w,p[:8]+(0,0,0))*q
    return y
def evaluate(tab):
    out=defaultdict(lambda:defaultdict(lambda:O))
    for (C0,k,F),p in tab.items():
        cnt=F.count(3)
        E=tuple(j for j in F if j!=3)
        assert cnt in (1,2)
        w=p.compose(*face)
        if cnt==2:
            assert all(m&3 in (0,3) for m in E)
            u=sum((term(t)*v for t,v in p.terms()),O)
            for m in E:
                ch=sum(s for (i,j),s in zip(edges,full)if m>>i&1 and m>>j&1).derivative(8)
                if ch:out[C0][tuple(sorted(E+(m,)))]-=w*ch*h*e**k
        else:u=w*h*H
        if u:out[C0][E]+=u*e**k
    return out
def parent():
    out=defaultdict(lambda:defaultdict(lambda:O))
    for perm in permutations(range(4)):
        maps=[[H,U,V,a,b,c][four.pairs.index(tuple(sorted((perm[i],perm[j]))))]for i,j in four.pairs]
        masks=[sum(1<<(perm[i]+1) for i in range(4) if m>>i&1) for m in range(16)]
        for tag,F,n,p in four.rows():
            E=tuple(sorted(masks[m]|int(masks[m]&2!=0)for m in F))
            gluon=perm.index(0)>=2 and tag<=2
            split={'A':2*(1-X)**2*h,'f':X*(2*h-4*X)} if gluon else {'F':(2-X*(3+e))*h}
            basis=[('FF',1)] if tag==0 else [('FA',1)]if tag<=2 else [('Ff',1)]if tag==3 else [('FF',1),('FA',Q(-1,2))]
            P=p.compose(*maps)*D**n/12
            for col,t in basis:
                for g,v in split.items():out[''.join(sorted(col+g,key='FAf'.index))][E]+=P*t*v
    return out
def reduce(z):
    for n in sorted({i for E in z for i in E},key=lambda n:len(mass(n)),reverse=True):
        t=defaultdict(lambda:defaultdict(lambda:O))
        for E,N in z.items():
            if N:t[tuple(k for k in E if k!=n)][E.count(n)]+=N
        z={}
        for E,r0 in t.items():
            j=max(r0);v=sum((q*mass(n)**(j-k) for k,q in r0.items()),O)
            if not v:continue
            while j and not v%mass(n):j-=1;v=v/mass(n)
            z[tuple(sorted(E+(n,)*j))]=v
    return {E:N for E,N in z.items() if N}
def canon(lhs,rhs,k):
 l=reduce(lhs[k]);u=reduce(rhs[k]);z=defaultdict(lambda:O)
 spec=[13,14,21,22,25,26,29,30]
 for E,N in l.items():
  d=[m for m in E if m in (5,6,9,10,17,18)]
  n=sum(m&1 for m in d);j=len(d)-n
  assert max(n,j)<=1
  z[tuple(sorted(m|3 if m in d else m for m in E))]+=N*x**(1-n)*(1-x)**(1-j)
 for E,N in u.items():z[E]-=N*H
 return reduce(z)
def cert(z,m):
 idx={13:4,14:4,21:5,22:5,25:6,26:6,29:6,30:6}[m]
 args=list(T.gens());args[idx]-=mass(m)
 assert not mass(m).compose(*args)
 scale={i:mass(i).compose(*args)for E in z if m in E for i in E if i!=m}
 u={tuple(k for k in E if k!=m):N.compose(*args)for E,N in z.items()if m in E}
 for j in sorted(scale,key=lambda i:len(scale[i])):
  w=defaultdict(lambda:O)
  deg=max((E.count(j)for E in u),default=0)
  for E,N in u.items():
   if N:w[tuple(i for i in E if i!=j)]+=N*scale[j]**(deg-E.count(j))
  u=w
 assert not u.get((),O)
def sample(z,t):
    B={i:mass(i).subs({0:t})for E in z for i in E}
    B[31]=H+U+V+a+b+c
    u=defaultdict(lambda:O)
    for E,N in z.items():
        m=tuple(sorted(next((j for j in B if B[j]==B[i]),i) for i in E))
        u[m]+=N.subs({0:t})
    peak=0
    for j in sorted(B,key=lambda i:len(B[i])):
        w=defaultdict(lambda:O)
        deg=max((E.count(j)for E in u),default=0)
        if not deg:continue
        for E,N in u.items():
            if N:w[tuple(i for i in E if i!=j)]+=N*B[j]**(deg-E.count(j))
        u=w;peak=max(peak,sum(map(len,u.values())))
    assert not u.get((),O)
    return peak
def test():
    tab=saved();log('loaded',len(tab))
    lhs=evaluate(tab);log('evaluated')
    rhs=parent();log('parent')
    doc={}
    spec=(13,14,21,22,25,26,29,30)
    for k in sorted(set(lhs)|set(rhs)):
        z=canon(lhs,rhs,k)
        deg=max((int(N.degrees()[0])-sum(j in spec for j in E)for E,N in z.items()),default=-1)
        assert all(E.count(m)<=1 for E in z for m in spec)
        assert all((int(mass(m).degrees()[0])==int(m in spec)) for E in z for m in E)
        log(k,len(z),deg)
        for m in spec:cert(z,m)
        log(k,'residues ok')
        peaks=[]
        for t in [0,1,Q(1,2),-1,2,-2,3][:deg+1]:
            peaks.append(sample(z,t));log(k,t,peaks[-1])
        assert len(peaks)>=deg+1
        doc[k]=dict(raw=sum(g==k for g,j,F in tab),reduced=len(z),nlinear=len(spec),degree=deg,peak=peaks)
    (root/'results/v9cone_split.json').write_text(json.dumps(doc,indent=1)+'\n')
if __name__=='__main__':test()
