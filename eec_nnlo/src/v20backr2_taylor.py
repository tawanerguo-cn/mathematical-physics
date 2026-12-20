"""Finite W Taylor series of hard-loop m=2. The two-dimensional transverse
integral is in units of pi^{-h}; X=t^2, Y=(e-t)^2, f=P*(X/x+Y/y)-1,
G=(1+P)*(X/x+Y/y)-1, P=x+y, W=|k2+k3|^2.
"""
from v20backr2_source import *
from v20rvjet_rat import R,b,poch,P as Poly
from operator import add
from functools import lru_cache
from math import factorial as fac,prod
from v20kernel import colors
from collections import defaultdict,Counter
def plus(a,b):return tuple(map(add,a,b))
def neg(a):return tuple(-x for x in a)
def times(a,k):return tuple(k*x for x in a)
def power(s='',d=''):return tuple(s.count(i)-d.count(i)for i in'xyBCPSXYfG')
def merge(T,k,z):
    if z:T[k]=T.get(k,0)+z

E0=(3,5,9,6,10,12,7,11,13,14)
ZERO=power()
d0={i:power(s,d)for i,s,d in ((3,'',''),(5,'x',''),(9,'Y','y'),(6,'X','x'),(10,'y',''),(12,'xy',''),(7,'B',''),(11,'C',''),(13,'xC',''),(14,'yB',''))}
t0={i:power(s,d)for i,s,d in ((3,'',''),(5,'x',''),(9,'y',''),(6,'X','x'),(10,'Y','y'),(12,'f',''),(7,'B',''),(11,'C',''),(13,'P',''),(14,'G',''))}

def increments(kind,j):
    if j&6==6:yield power('X','x'),1
    if kind=='T':
        if j&10==10:yield power('Y','y'),1
        if j&12==12:yield power('f'),1
    else:
        if j&9==9:yield power('Y','y'),1
        if j&12==12:
            yield power('X'),1
            yield power('Y'),1
            yield power(),-1

@cache
def groups():
    T=defaultdict(list)
    for i,g in axes().items():
        for j,kind,N,*_ in g:T[kind,N].append((i,j))
    return dict(sorted(T.items(),key=lambda q:(len(q[0][1]),q[0])))

def raw(kind,N,allow=None):
    S=set(groups()[kind,N])
    T=defaultdict(Poly)
    for i in sorted({i for i,j in S}):
        if allow is not None and i not in allow:continue
        for j,t,n,e,c,h,k,A,m,v,q in read(i):
            if (i,j)not in S:continue
            p=tuple((m[l]if l<6 else 0)-e.count(s)for l,s in enumerate(E0))
            T[c,k,p[1:],A,v]+=Poly([0]*h+[q])
    return {k:v for k,v in T.items()if v}

@lru_cache(25000)
def taylor(kind,N,k,p):
    table=d0 if kind=='D'else t0
    start=power('',('BC'if kind=='D'else'S')*(3-k))
    for i,n in zip(E0[1:],p):
        if n:start=plus(start,times(table[i],n))
    h0=(0,)*len(N)
    yield0=(k,start[:-4],start[-4:],h0,0,Poly([1]))
    if not k:return (yield0,)
    assert k==-1
    out=[yield0]
    # At n=0 q0^(-3-3b), including q1/q0 from the measure.
    shift=plus(start,power('BC'if kind=='D'else'S'))
    Z=defaultdict(Poly)
    for i,n in zip(E0[1:],p):
        if not n:continue
        if kind=='D'and i not in(7,11,12,13,14):continue
        if kind=='T'and i not in(7,11,13):continue
        for h,c in increments(kind,i):
            Z[plus(h,neg(table[i])),h0,0]+=Poly([n*c])
    Z[power('X','xC'if kind=='D'else'x'),h0,0]+=Poly([-3,-3])
    Z[power('Y','yB'if kind=='D'else'y'),h0,0]+=Poly([-3,-3])
    for i,j in combinations(range(len(N)),2):
        t=tuple(int(l in (i,j))for l in range(len(N)))
        for h,c in increments(kind,N[i]^N[j]):
            Z[h,t,1]-=Poly([c])
    for (h,t,l),q in Z.items():
        g=plus(h,shift)
        if q:out.append((0,g[:-4],g[-4:],t,l,q))
    return tuple(out)

@cache
def reduce_angle(i,j,k,l):
    # Decompose X^i Y^j f^k G^l using f=P A-1, G=S A-1.
    # Returns (tag,integer powers of X or Y and the 2nd propagator,
    #          extra xyBCPS exponents, integer coefficient).
    def rec(xs):
        t=Counter()
        for a,e,I,J,K,L in xs:
            for tag,p,q,h,w in reduce_angle(I,J,K,L):
                t[tag,p,q,plus(h,e[:6])]+=a*w
        return tuple((*key,a)for key,a in t.items()if a)
    if k<0 and l<0:
        # PG-Sf=1
        return rec([(1,power('P'),i,j,k,l+1),(-1,power('S'),i,j,k+1,l)])
    if k>0 or l>0 or (min(i,j)<0 and max(i,j)<0 and (k or l)):
        # For positive powers use D=Z(X/x+Y/y)-1; otherwise 1=Z(X/x+Y/y)-D.
        f=k>0 or (k<0 and l<=0);z='P'if f else'S'
        d=int(k>0 or l>0)
        K=k-int(f)*d;L=l-int(not f)*d
        return rec([(1,power(z,'x'),i+1,j,K,L),(1,power(z,'y'),i,j+1,K,L),
                    (-1,ZERO,i,j,K+int(f),L+int(not f))if not d else(-1,ZERO,i,j,K,L)])
    if not k and not l:
        return (('XY',i,j,ZERO[:6],1),)if max(i,j)<0 else ()
    z='P'if k else'S';K=k+int(bool(k));L=l+int(bool(l))
    if j>0:
        return rec([(1,power('y',z),i,j-1,k,l),(1,power('y',z),i,j-1,K,L),(-1,power('y','x'),i+1,j-1,k,l)])
    if i>0 and j<0:
        return rec([(1,power('x',z),i-1,j,k,l),(1,power('x',z),i-1,j,K,L),(-1,power('x','y'),i-1,j+1,k,l)])
    tag='Y'if j<0 else'X'
    m=j if j<0 else i
    if k and m>=0:return ()
    return ((tag+('f'if k else'G'),m,k+l,ZERO[:6],1),)

@cache
def angular(tag,i,j):
    """Return (type, energy shifts xyBCPS, lambda exponents, R factor).
    Overall factors for massless: Gamma(1+b)^2 Gamma(1-b)/Gamma(1+2b);
    for massive: Gamma(1-b). No Jacobian for energy variables included.
    """
    out=[]
    if tag in ('XY','Xf','Yf'):
        assert max(i,j)<0
        q=(poch(1+i,1)*poch(1+j,1)*poch(-1-i-j,-1)/
           (fac(-i-1)*fac(-j-1)*poch(2+i+j,2)))
        d=ZERO
        if tag!='XY':
            x='x'if tag=='Xf'else'y'
            d=plus(times(power('PP','xy'),j),times(power(x,'P'),2*(1+i+j)))
        out.append((tag,d[:6],(),q))
    else:
        assert tag in('XG','YG')
        x,y,B=('x','y','B')if tag=='XG'else('y','x','C')
        c=-j
        base=times(power('xy','SP'),c)
        assert c>0
        if i>=0:
            for m in range(i+1):
                # Gaussian tensor moments give binom(i,m)*(h+i-m)_m.
                q=poch(c-1-m,-1)*Q(fac(i),fac(c-1)*fac(m)*fac(i-m))
                q*=prod((1+i-m+t+b for t in range(m)),start=R(1))
                d=plus(base,plus(times(power(x,'P'),2*(i-m)),times(power('xy','SPP'),1+m-c)))
                out.append(('G',d[:6],(),q))
        else:
            a=-i
            q=poch(a+c-1,-1)/(fac(a-1)*fac(c-1))
            d=plus(base,times(power(x,'SPP'),1-a-c))
            out.append((tag,d[:6],(a-1,a+c-2,1-a-c),q))
    return tuple(out)
