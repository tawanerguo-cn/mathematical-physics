"""Explicit x=0 tangential branches. Real Fuchs system obtained by descending s^2."""
import v20recoil367_push as H
from v20rv_fuchs import Mat,C,B,eye,Sys,ctx,half
from functools import lru_cache
from flint import fmpq_mat as Rat,arb
from contextlib import redirect_stdout
import io
@lru_cache(None)
def sys0(m):
    with redirect_stdout(io.StringIO()):return H.trial(m)
def cv(p):
    return Mat(p.tolist())
def near(A,Y,sig,threshold='1e-28'):
    err=max(abs(w)for w in (A*Y-Y*sig).entries())
    assert err<arb(threshold),(err,sig,A.str(5),Y.str(5))
def propagate(A,B0,seed,N):
    I=eye(A.nrows())
    out=0*seed[0][1]
    for s,Y in seed:
        near(A,Y,s)
        y=Y*half**s
        out+=y
        for n in range(1,2*N):
            y=(((n+s)*I-A).solve((((n+s-1)*I-A-B0)*y)/2)).mid()
            out+=y
    return Sys(A,B0,out)
def rdata(m,b):
    # tuple (x power /b,t power /b,y power /b,vector)
    R,Y,T=sys0(m)
    p=1+2*(m%2)
    a=next(i for i,x in enumerate(R.poles)if x==1+H.r)
    k=next(i for i,x in enumerate(R.poles)if x==H.D or x==-H.D)
    def unit(idx):
        return Mat([[int(i==R.offset[idx])]for i in range(R.d)])
    first=b*B(b,b+1)
    second=b*B(1-b,b)
    yield 0,0,p,unit(a)*first
    yield 1,0,p,unit(k)*second
    if m>=2:
        j,=[t for t in range(1,len(R.M))if t not in (a,k)]
        yield 1,1,p+m-2,(unit(j)-2*unit(k)-2*unit(a))*(b*B(1-b,3*b))
def ytseed(m,b,N):
    R,Y,T=sys0(m)
    A=cv(T.M[0])*b
    V=-cv(sum(T.M,Rat(T.n,T.n)))*b
    L=T.J[0]
    M=T.M[0]*L
    left=cv((M.transpose()*M).inv()*M.transpose())
    seed=[]
    for i in range(2):
        start=[]
        for xp,tp,yp,d in rdata(m,b):
            if xp!=i:continue
            near(cv(Y.M[0]),d,yp)
            z=cv(Y.B[0])*d/yp
            y=Mat(z.tolist()+[[0]]*(T.n-z.nrows()))
            start.append((tp*b,y))
        Z=propagate(A,V,start,N)
        W=(Z.left(1,0,N)+Z.flip().left(0,1,N))*b
        left0=start[0][1]
        assert start[0][0].is_zero()
        val=left*(-left0+(A+V)*W/b)
        col=Mat(val.tolist()+[row for e in T.B[1:]for row in (cv(e)*W).tolist()])
        seed.append((i*b,col))
    return seed
@lru_cache(None)
def transform(m):
    R,Y,T=sys0(m)
    n=T.d
    M={str(H.P[k]):v for k,v in T.next.items()}
    A=M['d'];S=M['d - 1']+M['d + 1'];D=M['d - 1']-M['d + 1']
    W=H.eye(n)
    odd=set()
    if m==2:
        i=T.poles.index(H.t+1+H.z)
        j=T.poles.index(H.t+1-H.z)
        assert T.B[i]==T.B[j]
        for k in range(T.B[i].nrows()):
            u=T.offset[i]+k;v=T.offset[j]+k
            W[u,v]=1;W[v,u]=1;W[v,v]=-1
            odd.add(v)
    G=W.inv()
    A=G*A*W;S=G*S*W;D=G*D*W
    for i in range(n):
        for j in range(n):
            if (i in odd)==(j in odd):assert not D[i,j]
            else:assert not A[i,j]and not S[i,j]
    return W,G,A,S,D,odd
def basis(m,b,N):
    W,G,A,S,D,odd=transform(m)
    n=A.ncols()
    M0=cv(A)*b;Mx=cv(S+D)*b
    for i in odd:
        M0[i,i]-=1
        for j in range(n):M0[i,j]-=b*C(D[i,j])
    start=ytseed(m,b,N)
    src=[]
    for sig,v in start:
        u=cv(G)*v
        for i in odd:
            assert max(abs(u[i,0]),arb(0))<arb('1e-20')
            assert not any(A[i,j]for j in odd if i!=j)
            u[i,0]=(M0*u)[i,0]/(2*sig-M0[i,i])
        src.append((sig,u))
    return propagate(M0/2,-(M0+Mx)/2,src,N)
if __name__=='__main__':
    ctx.prec=480
    for i in range(4):
        b=C('0.043')
        f=basis(i,b,95)
        print(i,f.A.nrows(),[u.str(10)for u in f.v.entries()],flush=True)
