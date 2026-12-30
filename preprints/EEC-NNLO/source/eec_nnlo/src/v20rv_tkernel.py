"""Analytic 1+3 RV triangles. Dirichlet transform -> one Mellin variable -> Fuchs recurrences."""
from math import comb,prod
from collections import defaultdict
from functools import lru_cache
import time
from v20rv_mellin import grouped,read,Mat,Sys,eye,C,P,half,ctx,stack
from v20rv import norm

def poly_data(b,key,tt,d,poles,deg):
    kind,x,y=key
    # Shift Gamma(c+s) upward to ensure all numerator polynomials have degree < rank.
    adj=max(0,deg-sum(poles.values())-1)
    enlarged=poles.copy()
    for i in range(adj):enlarged[i-1,y-3]+=1
    c=-1+(y-3)*b+adj
    e=(-1+x+y)*b
    D=d+(x+5)*b
    @lru_cache(None)
    def factor(k):
        i,j=k
        return P([C(i)+b*j,1])
    Q=prod(factor(k)**m for k,m in enlarged.items())
    @lru_cache(None)
    def polynomial(n,vars):
        a=prod(P([D+i,-1])for i in range(n))
        cnt=poles.copy()
        cnt.update(dict(vars))
        assert all(v>=0 for v in cnt.values())
        return prod((factor(k)**v for k,v in cnt.items() if v),start=a)
    A=defaultdict(lambda:P([]))
    for col,t,Z,w in tt:
        A[col]+=polynomial(t-d,tuple(sorted((k,i) for k,i in Z.items() if i)))*w
    assert max(v.degree() for v in A.values())<Q.degree()+2
    return c,e,D,Q,A

def anchor(c,e,D,Q,N):
    # u=1/2 -> y=1. Apply the Euler transformation to the alternating infinity solution.
    m=Q.degree()+2
    vals=[C(0)for _ in range(m)]
    w=D.gamma()*(D+c).gamma()*(D+e).rgamma()
    total=2**N
    for j in range(N):
        total-=comb(N,j)
        t=D+j
        x=w*total/Q(t)
        for i in range(m):
            vals[i]+=x
            x*=t
        w=-w*t*(t+c)/((j+1)*(t+e))
    return Mat([[v/2**N] for v in vals]).mid()

def MB(c,e,D,Q,N):
    # System for the vector theta^j H(y), theta = -y d/dy, y>0.
    L=Q*P([0,c,1])
    R=Q*P([e-1,1])*P([D,-1])
    m=Q.degree()+2
    A=Mat(m,m); B=Mat(m,m)
    for i in range(m-1):A[i,i+1]=-1
    for i in range(m):
        A[m-1,i]=L[i]
        B[m-1,i]=-R[i]-L[i]
    return Sys(A.mid(),B.mid(),anchor(c,e,D,Q,N+28))

def split(x):
    L=x.tolist();n=len(L)//2
    return Mat(L[:n]),Mat(L[n:])

def solve(b,item,N,verbose=False):
    key,*other=item
    t0=time.time()
    c,e,D,Q,A=poly_data(b,key,*other)
    t1=time.time()
    Y=MB(c,e,D,Q,N)
    assert Y.v[0,0].is_finite()
    t2=time.time()
    kind=key[0]
    h=1+b
    eta=2*h+1
    mu=2-3*h
    L=4*h-2+int(kind==0)
    H=h+int(kind!=1)
    a=mu+int(kind==2)
    # Born measurement factor left outside. W=(1+y)^(-a)*Y, y=1 at this stage.
    W=Sys(Y.A,Y.B-eye(Y.A.nrows())*a,Y.v*half**a)
    T=W.euler(L,H,N,negative=True)
    # y=(1-u)/u
    V=Sys(-T.A-T.B,T.A,T.v).wt(0,int(kind==0))
    t3=time.time()
    # f(u)=(1-u)^delta V(u), outer power u^(-eta-delta)
    p=-eta-int(kind==0)
    K=Q.degree()+2
    I=eye(K)
    def sv(a,rhs):
        # V.A=-(T.A+T.B). Subtract the two block rows first.
        r,s=split(rhs)
        v=(s-r)/(a+L)
        u=(I*a-W.A-W.B).solve(r+W.B*v)
        return stack(u,u+v)
    delta=half**(3*N//5)
    a0=eta+p+delta
    b0=4*h-1
    Z=V.euler(a0,b0,N,solver=sv)
    def left(a,rhs):
        r,s=split(rhs)
        v=s/(a+1-a0-b0)
        return stack(sv(a,r-V.B*v),v)
    def right(a,rhs):
        r,s=split(rhs)
        u=r/a
        r1,s1=split(s-(V.A+eye(2*K)*a0)*u)
        v0=a+b0-1+int(kind==0)
        v=s1/(v0+1-L-H)
        t=(I*v0+W.A).solve(r1-W.B*v)
        return stack(u,stack(t,v))
    t4=time.time()
    G=Mat([[row[i]for i in range(K)]+[C(0)]*(Z.A.nrows()-K) for row in A.values()])
    if verbose:print(key,K,[round(w,3)for w in (t1-t0,t2-t1,t3-t2,t4-t3)],flush=True)
    return (h if kind==1 else -1 if kind==2 else 1),Z,p,G,list(A),left,right

def evaluated(b,T,N,angles,verbose=False,sector='tri'):
    data=defaultdict(lambda:defaultdict(lambda:C(0)))
    for item in grouped(T,b,sector):
        w,Y,p,G,cols,left,right=solve(b,item,N,verbose)
        vec=Y.values([s for s in angles if s!='C_parameter'],N,vector=True)
        if 'C_parameter' in angles:
            a=2+b+p;d=2+b
            vec['C_parameter']=(Y.left(a,d,N+32,left)+Y.flip().left(d,a,N+32,right))*6
        for s,val in vec.items():
            v=G*val*(w if s=='C_parameter' else w*C(s)**p)
            for j,c in enumerate(cols):data[s][c]+=v[j,0]
    g=(-b).gamma()*(1+b).gamma()**2*(2+2*b).rgamma()*norm(b)
    return {s:{c:u*g*(1 if s=='C_parameter' else (C(s)*(1-C(s)))**b) for c,u in row.items()}for s,row in data.items()}

if __name__=='__main__':
    ctx.prec=272
    T=read()
    for N in [60,90]:
        start=time.time()
        X=evaluated(C('.018'),T,N,['0.5'],True)
        print(N,time.time()-start,{c:v.str(26)for c,v in X['0.5'].items()},flush=True)

