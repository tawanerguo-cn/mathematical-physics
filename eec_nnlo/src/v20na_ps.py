"""Rational PS decomposition before angular averaging."""
from flint import fmpq_mpoly_ctx,fmpq
import v20na_direct as base
from collections import Counter
from functools import lru_cache
from math import comb,prod
# X=2a.R, R=b+g, B=2R.K, F=2R.(Q-Qbar)
T=fmpq_mpoly_ctx.get(('x','y','G','X','A','B','s','v','C','F'))
x,y,G,X,A,B,s,v,C,F=T.gens()
o=T.constant(0);one=T.constant(1)
z=(X-x,A,B-y,s,y,x,v,C,F-G,G)
D={i:t.compose(*z)for i,t in base.LINES.items()}
def cf(P,key):
    j=T.gens().index(key)
    out=[{}for i in range(int(P.degrees()[j])+1)]
    for r,c in P.terms():
        w=list(map(int,r));i=w[j];w[j]=0
        out[i][tuple(w)]=c
    return [T.from_dict(a)for a in out]
def ev(P,k,t):
    return sum((p*t**j for j,p in enumerate(cf(P,k))),o)
@lru_cache(None)
def joined():
    L=Counter()
    tab=base.load()
    for d in tab:L|=Counter(d)
    a,b=o,o
    for d,(p,q)in tab.items():
        m=prod(D[i]for i in (L-Counter(d)).elements())
        a+=p.compose(*z)*m
        b+=q.compose(*z)*m
    d=prod(D[i]for i in L.elements())
    bp=cf(b,G)
    c=sum((p*y**i for i,p in enumerate(bp[::2])for i in (2*i,)),o)
    f=sum((p*y**i for i,p in enumerate(bp[1::2])for i in (2*i,)),o)
    a+=(b-c-G*f)//(y*y-G*G)
    return (a,d),(c-y*f,2*y*d),L

def reduce_x(P):
    # P/(x*(h+x)^2) with h=s+A+y.
    h=s+A+y
    p0=P.subs({0:0});q=ev(P,x,-h);D=ev(P.derivative(0),x,-h)
    n=P*h*h-(h+x)**2*p0+x*(h+x)*(q+h*D)+x*h*q
    p=n//(x*(h+x)**2)
    assert p*(x*(h+x)**2)==n
    return p,p0,-q-h*D,-q*h
ROOTS=[o,-s,B+s,-s-A]
def ypartial(P,factors):
    R=prod((y-r)**k for r,k in zip(ROOTS,factors))
    Q,rem=divmod(P,R)
    # y is the second variable, make polynomial division explicit.
    if rem and rem.degrees()[1]>=sum(factors):
        M=cf(P,y)
        Q=o
        for i in range(len(M)-1,sum(factors)-1,-1):
            c=cf(P,y)[-1]if i==int(P.degrees()[1])else o
            t0=c*y**(i-sum(factors))
            Q+=t0;P-=t0*R
        rem=P
    if Q:yield 0,0,Q,one
    for i,(r,n)in enumerate(zip(ROOTS,factors)):
        if not n:continue
        q=R//((y-r)**n)
        L=ev(rem,y,r);D=ev(q,y,r)
        sg=-1 if i==2 else 1
        if L:yield i+1,n,L*sg**n,D
        if n==2:
            N=D*ev(rem.derivative(1),y,r)-L*ev(q.derivative(1),y,r)
            if N:yield i+1,1,N*sg,D**2
@lru_cache(None)
def parts():
    a,p,L=joined()
    records={}
    for mode,(q,d)in enumerate((a,p)):
        gcd=d.gcd(q)
        for j,ps in enumerate(reduce_x(q//gcd)):
            h=s+A+y
            g=(d//gcd)*h*h//(x*(x+h)**2)
            div=g.gcd(ps)
            ps//=div;g//=div
            k=[0]*4
            for i,r in enumerate(ROOTS):
                while True:
                    q0,r0=divmod(g,y-r)
                    if r0:break
                    g=q0;k[i]+=1
            assert g.degrees()[1]==0
            for l,n,num,den in ypartial(ps,k):
                D=den*g
                G0=num.gcd(D)
                records[(mode,j,l,n)]=(num//G0,D//G0)
    return records
if __name__=='__main__':
    a,p,L=joined()
    print(L)
    for i,(q,d)in enumerate((a,p)):
        g=d.gcd(q)
        print('P',i,'gcd',g.factor(),'den',(d//g).factor(),'num',len(q//g),(q//g).degrees())
        for n,r in enumerate(reduce_x(q//g)):
            print(i,n,len(r),r.degrees(),r.gcd(d//g*(s+A+y)**2).factor())
