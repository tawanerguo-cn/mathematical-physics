"""Euler reduction on the balanced four-body face. b=-epsilon."""
from collections import Counter,defaultdict
from functools import lru_cache as cache0
from functools import cache
from math import comb
from v20rvjet_rat import Q,P,R,b,put,combine,gamma,reg,ctx,norm
from v20input import edges,colors,results
ctx.threads=1

# Eight factors X,Y,1-X,1-Y,t,1-t,C,D with C=1-X*t-Y*(1-t).
F0=(0,)*8
POWERS=(0,0,2,2,0,0,0,0)
RATES=(1,1,2,2,1,1,0,0)
INDEX={3:(2,3),5:(2,1,5),9:(2,1,4),6:(3,0,4),10:(3,0,5),
       12:(0,1),7:(7,),11:(6,),13:(1,),14:(0,),15:()}
MASK=tuple((1<<i)+(1<<j)for i,j in edges)
def plus(p,t):
    return tuple(i+j for i,j in zip(p,t))
def masks(m):
    out=[0]*8
    for i,k in m.items():
        for j in INDEX[i]:out[j]+=k
    return tuple(out)
def flip(p):
    x,y,c,d,t,h,u,v=p
    return y,x,d,c,h,t,u,v

def tree():
    import v20kernel as ker
    r,g=gamma((),((1,1),(1,1)))
    r/=2*(1+b)
    for i,(e,rows)in enumerate(ker.routes('UV')):
        for c,j,row,_,n,w in ker.family('UV',i).tree_terms():
            h=Counter(dict(zip(MASK,row)))
            h.subtract(e)
            yield c,plus(POWERS,masks(h)),RATES,g,w*r*b**j

def bubbles(cols=(5,),pair_only=True):
    import v20kernel as ker
    r,g=norm()
    for i,(e,M,rows)in enumerate(ker.routes('RV')):
        if len(M)!=2 or pair_only and M[-1].bit_count()!=2:continue
        F=M[-1]
        for col in sorted(set(t[-1]for t in rows).intersection(cols)):
            for c,j,row,U,n,w in ker.family('RV',i).loop_terms(col):
                lap=(n-sum(U))//2
                h=Counter(dict(zip(MASK,row)))
                h.subtract(e)
                h[F]+=lap
                a,d=U
                t,G=gamma(((-lap,-1),(1+a+lap,1),(1+d+lap,1)),
                          ((2+a+d+2*lap,2),))
                yield c,plus(POWERS,masks(h)),plus(RATES,masks({F:1})),combine(g,G),w*r*t*b**j

# I(i,j,k)=integral_0^1 s^i(1-s)^j(1-ws)^k f(s) ds,
# f=s^(A b)(1-s)^(B b)(1-w s)^(C b). Output terms
# J or K times w^r(1-w)^t times rational b, where
# J=A*b*I(-1,0,0), K=b*w*I(0,0,-1).
@cache
def euler(rates,p):
    A,B,C=rates
    i,j,k=p
    out={}
    def add(a,c=1,r=0,t=0):
        for (v,u,h),x in euler(rates,a).items():
            put(out,(v,u+r,h+t),x*c)
    if i<0 and j<0:
        add((i+1,j,k));add((i,j+1,k))
    elif i<0 and k<0:
        add((i,j,k+1));add((i+1,j,k),1,1)
    elif j<0 and k<0:
        # 1-ws = (1-w)+w(1-s)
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
        if i==-1:put(out,(0,0,0),1/(A*b))
        else:
            h=b/(-i-1-A*b)
            add((i+1,-1,0),-B*h)
            if C:add((i+1,0,-1),-C*h,1)
    elif j<0:
        if j==-1:
            put(out,(0,0,0),1/(B*b));put(out,(1,0,0),-C/(B*b))
        else:
            h=b/(-j-1-B*b)
            add((-1,j+1,0),-A*h)
            if C:add((0,j+1,-1),C*h,1)
    elif k<0:
        if k==-1:put(out,(1,-1,0),1/b)
        else:
            h=b/(-k-1-C*b)
            add((-1,0,k+1),-A*h,-1)
            add((0,-1,k+1),B*h,-1)
    else:
        h=1/(i+1+(A+B+C)*b)
        put(out,(0,0,0),h);put(out,(1,0,0),-C*h)
        put(out,(1,-i-1,0),C*h)
        for u in range(i):
            add((u,0,0),-B*b*h)
            if C:add((u,0,0),-C*b*h,u-i)
    return {key:x for key,x in out.items()if x}

@cache
def angular(rates,t,h,a,d):
    # C/v=1-(1-u)t, D/v=1-(1-u)(1-t).
    # Partial fractions remove simultaneous C and D.
    out={}
    if a and d:
        if a<0 and d<0:
            args=[(a+1,d,-1,1),(a,d+1,-1,1)]
        elif a>0:
            args=[(a-1,d,1,1),(a-1,d+1,0,-1)]
        else:
            args=[(a,d-1,1,1),(a+1,d-1,0,-1)]
        for j,k,l,m in args:
            for (q,n,r,s,p),x in angular(rates,t,h,j,k).items():
                put(out,(q,n,r,s,p+l),x*m)
    else:
        if d:rates,t,h,a=rates[::-1],h,t,d
        for (n,r,s),x in euler((*rates,0),(t,h,a)).items():
            put(out,(rates,n,s,r,0),x)
    return {key:q for key,q in out.items()if q}

def chart(p,r):
    x,y,a,d,t,h,c,f=p
    X,Y,A,D,T,H,C,F=r
    assert C==F==0
    # 1-Xphys=u v, 1-Yphys=v, with Jacobian v.
    va=(A+D,Y,X)
    for (i,l,k),w in euler(va,(a+d+c+f+1,y,x)).items():
        for (ta,j,m,n,s),q in angular((T,H),t,h,c,f).items():
            yield (va,ta,A), (i,j), (a+l+m,k+n,s),w*q

def terms(records):
    reduce={}
    for col,p,r,g,weight in records:
        for power,slopes in ((p,r),(flip(p),flip(r))):
            put(reduce,(col,power,slopes,g),weight)
    out={}
    for (col,p,r,g),weight in reduce.items():
        if not weight:continue
        for system,idx,key,x in chart(p,r):
            put(out,(col,system,idx,key,g),x*weight)
    return {k:q for k,q in out.items() if q}
