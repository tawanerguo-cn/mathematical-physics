"""Boundary for H4(r/v) and H4(-r/x), using a scaled w integral at 1."""
from v20jric_last import *
from v20rvjet_period import moments
from v20rvjet_ibnd import seed as oldseed

def multi(a,b):
    return [s.expand(sum(a[i]*b[k-i]for i in range(k+1)))for k in range(N+1)]
def vx(n):return [s.zeros(n,1)for _ in range(N+1)]
def compare(v,w,name):
    assert len(v)==len(w)
    for i,(a,t)in enumerate(zip(v,w)):
        hh=(a-t).applyfunc(s.expand)
        for j,x in enumerate(hh):
            if x:raise ValueError(name,'level',i,'entry',j,x,a[j],t[j])
@lru_cache(None)
def psi(j,D,bubble=False):
    # xi=(1-w)/(omega-1), z=xi/(1+xi). Kernels K=H-1.
    X=s.Matrix([[0,0],[-4,0]]);Y=s.Matrix([[0,0],[4,4]])
    if j==1:
        ci=[s.S.Zero,s.S.Zero]+[(-4)**i*s.zeta(i) for i in range(2,N+1)]
        ci=[-v for v in ci]
    else:
        X,Y=Y,X
        ci=reg(gamma(((1,4),(1,-4)))[1]).copy();ci[0]=s.S.Zero
    W=[s.Matrix([int(i==0),v])for i,v in enumerate(ci)]
    if bubble:
        V=sinfac(2)
        W=[sum((kron(s.Matrix([V[i],0]),W[k-i])for i in range(k+1)),s.zeros(4,1)).applyfunc(s.expand)for k in range(N+1)]
        X=kron(s.Matrix([[0,1],[0,-1]]),s.eye(2))+kron(s.eye(2),X)
        Y=kron(s.Matrix([[0,0],[-6,-4]]),s.eye(2))+kron(s.eye(2),Y)
    X+=s.eye(X.rows)*D
    M=moments(X,-X-Y,W)
    n=X.rows
    A=[(v[n:,:]-v[:n,:]).applyfunc(s.expand)for v in M]
    B=[v[n:,:]for v in M]
    return A,B

def angularbulk(j,upper):
    a,c,A,C,r=slope_i(j);m=3 if j==1 else 2
    alpha=1+c;beta=r+C+a
    def be(rho):
        return [(-1 if upper else 1)*f for f in gamma_series(((int(upper),alpha),(int(not upper),beta+rho)),((1,alpha+beta+rho),))]
    H=reg(gamma(((1,2),(1,-1)),((1,1),))[1])
    U=be(0);V=multi(H,be(1))
    direction=s.Matrix([1,-1,-1][:m])
    return [kron(direction,s.Matrix([p,p,2*p-q,0,0,0]))for p,q in zip(U,V)]
def uzerocoll():
    c=-3
    I=im(1,0,c,0);J=im(1,0,c,-1);E=im(1,1,c,-1)
    return tensor([s.Matrix([i,-i,j0-e])for i,j0,e in zip(I,J,E)])
def u3coll(L,h):
    # b times U integration gives V, -V and -V-(2/3)*theta V/b.
    q=psi(1,1,True)[L]
    return tensor([s.Matrix([x[h],-x[h],-x[h]-s.Rational(2,3)*x[2+h]])for x in q])
def addcol(V,Q,f):return addv(V,timesv(Q,f))
@lru_cache(None)
def wk(j,h):
    a,c,A,C,r=slope_i(j);m=3 if j==1 else 2
    v=[]
    bulk0=angularbulk(j,False);bulk1=angularbulk(j,True)
    for iw in range(3):
        if not iw:
            v.append([vx(6*m)for k in range(4)])
            continue
        L=iw-1
        pref=[x[h]for x in psi(j,C)[L]]
        B0=timesv(bulk0,pref);B1=timesv(bulk1,pref)
        Z=vx(6*m)
        if j==1:
            U0=addcol(B0,uzerocoll(),[x[h]for x in psi(j,1+C+c)[L]])
            U3=addv(B0,u3coll(L,h))
        else:
            U0=B0;U3=Z
        v.append([U0,B1,Z,U3])
    return [vstack(*(a[i]for a in v))for i in range(4 if j==1 else 3)]

def paircols(old,new):
    V=[]
    for x,y in zip(old,new):
        assert x.rows==y.rows and x.rows%6==0
        vec=[]
        for i in range(0,x.rows,6):vec+=list(x[i:i+6,0])+list(y[i:i+6,0])
        V.append(s.Matrix(vec))
    return V

def vboundary(j):
    a,T=oldseed(j,True)
    # Check collision differences for 1 against every pre-existing W_omega-W_1.
    verify=wk(j,0)
    d=a[0].rows//len(verify);m=d//3
    for i,row in enumerate(verify):
        diffs=[v[d*i+2*m:d*i+3*m,:]-v[d*i+m:d*i+2*m,:]for v in T]
        calc=[v[2*m:3*m,:]-v[m:2*m,:]for v in row]
        compare(diffs,calc,('Womega-W1',j,i))
    new=vstack(*wk(j,1))
    return a,paircols(T,new)
if __name__=='__main__':
    for j in (2,1):
        F,T=vboundary(j);print(j,T[0].rows,flush=True)
