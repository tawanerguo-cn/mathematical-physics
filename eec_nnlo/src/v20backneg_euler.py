"""Euler reduction and independent-regulator endpoint moments for negative twist."""
from functools import cache
from itertools import product
from collections import defaultdict
from fractions import Fraction
import sympy as sy
from v20rvjet_rat import Q,R,P,put,b,reg,combine
from v20vseries_uvint import mon
from v20vseries_half import mzv,normal,mul,plus
from v20backuv_int import partial
from math import factorial

@cache
def euler(kind,i,j,k):
    """I_i,j,k over x. Output slot=J,K, powers of z and 1-z, rational coefficient."""
    A,B,C=((0,1,0),(1,0,1))[kind]
    assert (i>=0 or A)and(j>=0 or B),(kind,i,j,k)
    out={}
    def add(a,d=1,r=0,t=0):
        if not d:return
        for (l,g,h),v in euler(kind,*a).items():put(out,(l,r+g,t+h),v*d)
    def end(d,r=0,t=0):
        put(out,(0,r,t),d)
        if C:put(out,(1,r,t),-d*C)
    if i<0 and k<0:
        add((i,j,k+1));add((i+1,j,k),1,1)
    elif j<0 and k<0:
        add((i,j,k+1),1,0,-1);add((i,j+1,k),-1,1,-1)
    elif k>0:
        add((i,j,k-1));add((i+1,j,k-1),-1,1)
    elif j>0:
        add((i,j-1,k));add((i+1,j-1,k),-1)
    elif i>0 and j<0:
        add((i-1,j,k));add((i-1,j+1,k),-1)
    elif i>0 and k<0:
        add((i-1,j,k),1,-1);add((i-1,j,k+1),-1,-1)
    elif i<0:
        if i==-1:put(out,(0,0,0),1/b)
        else:
            h=1/(i+1+b)
            end(h);add((i+1,0,-1),C*b*h,1)
    elif j<0:
        end(1/(j+1+b))
    elif k<0:
        if k==-1:put(out,(1,-1,0),1/b)
        else:
            h=1/(k+1+C*b)
            if not A:put(out,(0,-1,0),h)
            if not B:end(-h,-1,k+1)
            add((-1,0,k+1),A*b*h,-1);add((0,-1,k+1),-B*b*h,-1)
    else:
        h=1/(i+1+(A+B+C)*b)
        end(h);put(out,(1,-i-1,0),C*h)
        for u in range(i):
            add((u,0,0),-B*b*h);add((u,0,0),-C*b*h,u-i)
    return {s:v for s,v in out.items()if v}

Z=(sy.S.One,sy.zeta(2),sy.zeta(3),sy.zeta(2)**2,sy.zeta(5),sy.zeta(2)*sy.zeta(3))
X=P([0,1])
@cache
def pf(i,j):
    p=X**max(i,0)*(1-X)**max(j,0)
    d=X**max(-i,0)*(1-X)**max(-j,0)
    return [(a,m,sy.Rational(t.numerator,t.denominator))for a,m,t in partial('B',p,d)]
@cache
def const(a,m,w):
    v={}
    for h,q in mon(w,a,m).items():plus(v,mzv(h),q)
    return sy.expand(sum((sy.Rational(t)*Z[j]for j,t in normal(v).items()),sy.S.Zero))
@cache
def matrices(kind,A,B):
    return (((A,-kind),(0,A-1)),((B,0),(-1,B+1)))
def act(M,v):
    return (M[0][0]*v[0]+M[0][1]*v[1],M[1][0]*v[0]+M[1][1]*v[1])
@cache
def coeff(kind,A,B,w):
    if not w:return 1,0
    return act(matrices(kind,A,B)[w[0]],coeff(kind,A,B,w[1:]))
@cache
def branches(kind,side):
    if not side:return ((0,(1,0),(0,)*5),)
    g=tuple(2-2**n for n in range(2,7))
    h=tuple(1+(-1)**n for n in range(2,7))
    return ((0,(1,1),g if kind else (0,)*5),(1,(0,-1),(0,)*5 if kind else h))
@cache
def frobenius(kind,A,B,e,j,m,k):
    rate,v,_=branches(kind,e)[j]
    if not m:return v if not k else (0,0)
    if not k:return (0,0)
    M=matrices(kind,A,B)
    l=rate+(B if e else A)
    y=frobenius(kind,A,B,e,j,m,k-1)
    x=[frobenius(kind,A,B,e,j,t,k-1)for t in range(m)]
    s=tuple(map(sum,zip(*x)))
    return tuple((a-l*t-h)*sy.Rational(1,m)for a,t,h in zip(act(M[e],y),y,act(M[1-e],s)))
@cache
def edge(kind,A,B,e,j,m,k,slot):
    g=branches(kind,e)[j][2]
    return sy.expand(sum(reg(g)[k-l]*frobenius(kind,A,B,e,j,m,l)[slot]for l in range(k+1)))
@cache
def fp(kind,slot,a,n,rates,top):
    A,B,Q,D=rates
    out=defaultdict(lambda:sy.S.Zero)
    for k in range(top+1):
        for w in product((0,1),repeat=k):
            if (m:=coeff(kind,A,B,w)[slot]):out[0,k]+=m*const(a,n,w)
    if a in (0,1)and n<0:
        m=-1-n;e=a
        s=(-1)**abs(e*n)
        for j,(l,_,_)in enumerate(branches(kind,e)):
            L=l+(B if e else A)
            for k in range(top+2):
                v=s*edge(kind,A,B,e,j,m,k,slot)
                if L:out[0,k-1]+=v/sy.Integer(L)
                else:
                    h=sy.Rational(1,D if e else Q)
                    out[-1,k-1]+=h*v
                    if k and m:
                        out[0,k-1]-=s*(Q if e else D)*h*sum(
                            edge(kind,A,B,e,j,m-r,k-1,slot)/sy.Integer(r)for r in range(1,m+1))
    return dict(out)
@cache
def integrate(kind,slot,powers,rates,top=3):
    out=defaultdict(lambda:sy.S.Zero)
    for a,n,w in pf(*powers):
        for k,v in fp(kind,slot,a,n,rates,top).items():out[k]+=w*v
    return {k:sy.expand(v)for k,v in out.items()if sy.expand(v)}

@cache
def dcoeff(kind,A,B,Q,D,w):
    # A scalar twist q times a dlog identity differentiates by deleting that letter.
    return tuple(sum((Q if t==0 else D)*coeff(kind,A,B,w[:i]+w[i+1:])[j]
                     for i,t in enumerate(w))for j in (0,1))
@cache
def dfp(kind,slot,a,n,rates,top):
    A,B,Q,D=rates
    out=defaultdict(lambda:sy.S.Zero)
    for k in range(1,top+1):
        for w in product((0,1),repeat=k):
            if (m:=dcoeff(kind,A,B,Q,D,w)[slot]):out[k]+=m*const(a,n,w)
    if a in (0,1)and n<0:
        m=-1-n;e=a
        s=(-1)**abs(e*n)
        g,j0=(D,Q)if e else (Q,D)
        for j,(l,_,_)in enumerate(branches(kind,e)):
            L=l+(B if e else A)
            for k in range(top+2):
                if L:
                    h=sy.Rational(s,L)
                    out[k-1]-=h*sy.Rational(g,L)*edge(kind,A,B,e,j,m,k,slot)
                    if k and m:
                        out[k-1]-=h*j0*sum(edge(kind,A,B,e,j,m-r,k-1,slot)/sy.Integer(r)
                                             for r in range(1,m+1))
                elif k>=2 and m>=2:
                    out[k-1]+=sy.Rational(s*j0*j0,g)*sum(
                        sy.harmonic(r-1)*edge(kind,A,B,e,j,m-r,k-2,slot)/r for r in range(2,m+1))
    return dict(out)
@cache
def expanded(kind,slot,powers,rates,top=3):
    """q^-1, q^0 and q^1 Laurent terms of the free axis, same keys as integrate."""
    d=defaultdict(lambda:sy.S.Zero,integrate(kind,slot,powers,rates,top))
    for a,n,w in pf(*powers):
        for k,v in dfp(kind,slot,a,n,rates,top).items():d[1,k]+=w*v
    return {k:sy.expand(v)for k,v in d.items()if sy.expand(v)}

