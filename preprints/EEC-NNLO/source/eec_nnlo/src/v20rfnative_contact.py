"""Common Q^(-rho) continuation for W-free 012 x 023, any Taylor order.

Only the coefficient of rho in the massless w bubble contributes. Every
other Taylor factor may be set to rho=0. The bound j>=0 is checked termwise.
"""
from collections import defaultdict, Counter
from functools import lru_cache
from itertools import product
from math import comb
from v20rfnative import Q,b,series,cap,one,ratio,clean,degree
from v20jetr import ring
from v20rayform import Mat,Set,add,eye
from v20treecalc import action,mzv
from v20jetone_exact import mult
from v20jetdbl_stage import gamma_ratio

def choose(v,k):
    x=one
    for i in range(k):x=x*(v-i)/(i+1)
    return x

@lru_cache(None)
def moment(i,j):
    """Average (v.e)^i (w.e)^j modulo (v-w)^2, returning V and W powers."""
    assert (i+j)%2==0
    n=(i+j)//2
    return [(u,n-u,ratio(n,2)*comb(n,u)*comb(n,i-u)/comb(2*n,i))
            for u in range(max(0,i-n),min(n,i)+1)]

@lru_cache(None)
def shifted(m,s):
    """[lambda^s](1-2 lambda x/X+lambda^2/X)^m."""
    return [(s-2*i,s-i,choose(m,s-i)*comb(s-i,i)*(-2)**(s-2*i))
            for i in range(s//2+1)]

@lru_cache(None)
def alpha(n,p,j):
    """Both continued bubbles, relative to V^0 W^0/A."""
    assert j>=0 and p>0
    v=one*(-1)**(n%2)
    for t in range(1,j+1):v=v*t/(t+2*b)
    for t in range(1,p):v=v*(t-1-2*b-n)/t
    return v

@lru_cache(None)
def polar(a,l,e,m,h):
    """[lambda^(2h)] of the angular factors after removing Z and scaleless terms.
    Output powers R, S, 1+R, on top of common (R^(X1+2), S^X3)."""
    T=defaultdict(series)
    for q in range(h+1): # 1/F13 up to Z times a single-centre term
        d=2*(h-q)
        for i in range(d+1):
            for j in range(d-i+1):
                for ((x,u,X),(y,v,Y),(z,k,Z)) in product(
                    shifted(e,i),shifted(m,j),shifted(-1,d-i-j)):
                    c=(-1)**q*X*Y*Z
                    if not c:continue
                    for I,J,g in moment(x+z,y):
                        w=l+m-1-v+J-q
                        n=a+e-u+I+q+w
                        T[n,-q,-1-n]+=c*g*alpha(n,k+1,w)
                        # R^k from the A Taylor series cancels R^(-k)
                        # in the second bubble with A^(-k-1).
    return clean(T)

@lru_cache(None)
def radial(h,delta,n7,n13):
    return [(i,j,h-i-j,choose(-n7,i)*choose(-n13,j)*choose(delta-5-8*b,h-i-j))
            for i in range(h+1)for j in range(h-i+1)
            if (not i or n7)and(not j or n13)]

def moments(rows):
    T=defaultdict(series);count=Counter()
    for c,X,d,J,delta,v in rows:
        a,l,e,m,k=d
        if k>=0:continue
        assert k==-1 and set(J)<={7,13}
        h=sum(d)-X[2]-1
        if h<0:continue
        count[h]+=1
        assert l+m-1>=h,(X,d,h)
        n7,n13=J.count(7),J.count(13)
        for h0 in range(h+1):
            for (r,s,u),z in polar(a,l,e,m,h0).items():
                for i,j,y,f in radial(h-h0,delta,n7,n13):
                    T[X[1]+2+r,X[3]+s,u-n7-i,-n13-j,delta-5-y]+=v*z*f
    return clean(T),count

def form(T):
    R,S=ring().gens()[:2]
    D={};F=(R,S,1+R,1+S,1+R+S)
    for f,n in zip(F,(4,2,-2,0,-8)):add(D,f,eye(1),n)
    K=Set(D)
    A={}
    for e,v in T.items():
        p,u=K.product(tuple(zip(F,e)))
        assert v.prec>=cap and u not in A
        A[u]=Mat([[v[j]*p]for j in range(cap)])
    return D,A

def evaluate(rows,check=True):
    T,count=moments(rows)
    D,A=form(T)
    pref=mult(gamma_ratio((-1,-2),(),cap-1),[4*(-1)**j for j in range(cap)])
    def one_path(path):return mult(pref,action(D,A,path,mzv(cap-1),cap-1))
    val=one_path((0,1))
    if check:assert val==one_path((1,0))
    return dict(b=dict(zip(range(-5,cap-5),val)),powers=dict(count),terms=len(T))

