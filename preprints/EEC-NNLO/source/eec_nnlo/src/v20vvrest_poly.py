# SPDX-License-Identifier: GPL-3.0-or-later
"""Invariant-polynomial series, independent of angular nodes.

Read the scalar formulas of v20virt_az in a private arithmetic environment.
Each argument may be a polynomial or a number.
"""
from fractions import Fraction as Q
from functools import lru_cache
from math import prod
from types import FunctionType
from flint import fmpq,fmpq_mpoly_ctx
import gzip,json
import numpy as np
from v20virt_blocks import orbit,letters,pairs
from v20virt_az import formula,chart
from v20vvrest_fast import path
from v20vvrest_inv import polynomial

R=fmpq_mpoly_ctx.get(tuple('s'+p for p in pairs))
def inv(x,n):
    w=1
    for i in range(n-1):w=1+(1-x)*w
    return w
def logp(x,n,q):
    w=0
    for i in range(n,0,-1):w=(1-x)*(q(Q(-1,i))+w)
    return w
def lip(x,n,q):
    w=0
    for i in range(n,0,-1):w=x*(q(Q(1,i*i))+w)
    return w
def tri(a,c,n,q):
    old,t=0,1
    l=logp(c,n,q)
    u=0
    for i in range(1,n+1):
        u+=t*(q(Q(2,i*i))-l*q(Q(1,i)))
        old,t=t,(1+c-a)*t-c*old
    return u
def poch(x,a,n,q):
    y=1
    for i in range(n-1,0,-1):y=1+(1-x)*q((a+i-1)/i)*y
    return y

def regulator(vals,a,n,q):
    """Returns prefactor base and polynomial, i.e. base**a * poly."""
    assert 0<a<1
    E=prod(vals)
    R=0
    for i in range(6):R+=4*prod(x for j,x in enumerate(vals)if j!=i)
    for leg in '1234':
        for p in pairs:
            if leg in p:continue
            omit={''.join(sorted(leg+j))for j in p}
            R+=vals[pairs.index(p)]*prod(x for k,x in zip(pairs,vals)if k not in omit)
    e=E*46656;d=R*q(Q(3125,72))
    return Q(3125,36*46656),e*poch(e,1-a,n,q)*poch(d,a,n,q)

def filter_variables(vals):
    m=dict(zip(pairs,vals))
    legs={i:sum(v for k,v in m.items()if i in k)for i in '1234'}
    H=[legs[i]*legs[j]-m[i+j]for i,j in pairs]
    G=[(1-m[a]-m[b])**2-4*m[a]*m[b]for a,b in zip(pairs[:3],pairs[::-1])]
    return list(vals)+H+G
def auxiliary(vals,L,power=48):
    return prod(1-(1-x)**L for x in filter_variables(vals))**power

def arithmetic(vals,n,q,zeta2,sector):
    """Truncated form factors with polynomialised positive inverses."""
    D={k:sum(x for h,x in zip(pairs,vals)if set(h)<=set(k))for k in letters}
    D['1234']=1
    def scalar(v):
        if isinstance(v,(int,Q,fmpq)):return q(Q(str(v)))
        if isinstance(v,Node):return v.x
        return v
    class Node:
        def __init__(self,v=0):self.x=scalar(v)
        def degree(self):return 0   # no independent azimuth variable
        def __neg__(self):return Node(-self.x)
        def __add__(self,v):return Node(self.x+scalar(v))
        __radd__=__add__
        def __sub__(self,v):return Node(self.x-scalar(v))
        def __rsub__(self,v):return Node(scalar(v)-self.x)
        def __mul__(self,v):return Node(self.x*scalar(v))
        __rmul__=__mul__
        def __pow__(self,m):
            assert m>=0
            return Node(self.x**m)
        def __truediv__(self,v):
            if not isinstance(v,Node):return Node(self.x*q(1/Q(str(v))))
            u=q(Q(1,10))
            return Node(self.x*u*inv(v.x*u,n))
        def __rtruediv__(self,v):return Node(v)/self
    T={k:Node(v)for k,v in D.items()}
    @lru_cache(None)
    def marker(f,*args):
        if f=='L':return Node(logp(T[args[0]].x,n,q))
        if f=='D':
            i,j=args
            return Node(lip(1-T[i].x*inv(T[j].x,n),n,q))
        if f=='z2':return Node(zeta2)
        assert f=='i3m'
        other=''.join(sorted(set('1234')-set(sector)))
        # The i3m marker is the negative of the positive divided difference.
        return Node(-tri(D[sector],D[other],n,q))
    env={**formula.__globals__,'Line':Node,'Q':Q,'marker':marker}
    return FunctionType(formula.__code__,env)(T)

def rational(q):return fmpq(q.numerator,q.denominator)

def scalar_moment(z,label,n,e=(0,)*6):
    """Exact moment of a selected truncated form times a monomial.

    r0 + l0*log(1-z) + zeta(2)*(r1 + l1*log(1-z)).
    Omits the common filter and R4. High ranks have large support.
    """
    vals=R.gens()
    def component(zet):
        f=arithmetic(vals,n,rational,zet,chart(label))
        t=(R.constant(0)+f(*label).x)*prod(x**i for x,i in zip(vals,e))
        return polynomial(Q(z),dict(t.terms()))
    a,b=component(0);c,d=component(1)
    return (a,b),(c-a,d-b)

def rows(vals,n,q,zeta2):
    """Yield the six-colour polynomial by orbit. All powers nonnegative."""
    tab=json.loads(gzip.decompress(path.read_bytes()))
    block={ch:arithmetic(vals,n,q,zeta2,ch)for ch in ('12','13','14')}
    mass=[sum(v for p,v in zip(pairs,vals)if set(p)<=set(k))for k in letters[:-1]]
    @lru_cache(None)
    def power(j,k):
        return mass[j]**k if k>=0 else inv(mass[j],n)**(-k)
    for key,data in tab['tab']:
        for label,seq in orbit(tuple(key)).items():
            p=seq[0]
            v=[0]*6
            for e,co in data:
                t=prod(power(j,e[i])for j,i in enumerate(p[:10])if e[i])
                for k,c in enumerate(co):
                    if c:v[k]+=t*c
            f=block[chart(label)](*label).x*q(Q(1,tab['divisor']))
            yield label,tuple(f*x for x in v)

def check_point(vals,n):
    f=list(rows(list(map(float,vals)),n,float,np.pi**2/6))
    assert len(f)==410
    return np.asarray([v for k,v in f]).sum(axis=0)
def mellin_weights(level):
    """Order-four finite difference for the Laurent constant at a=0."""
    from math import comb
    if level<1:raise ValueError('positive level')
    return [(Q(j+1,2**(level+3)),Q((-1)**j*comb(4,j)*(j+1)**4,24))for j in range(5)]
