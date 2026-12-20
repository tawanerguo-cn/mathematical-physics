"""Finite positive b origin for the independent inclusive test, by endpoint Frobenius transport."""
from v20pure281 import start,order,Stage,mzv,unpack_matrix
from v20pure281_outer import ac,cached,Mat,C,ctx,eye
from v20ray import projector,eye as qeye,pivot
from v20rayform import zero
from math import factorial
from time import perf_counter


def decompose(A):
    n=A.nrows()
    out=[]
    for f,k in A.minpoly().factor()[1]:
        assert f.degree()==1
        l=-f[0]/f[1]
        M=A-qeye(n)*l
        P,T,d=projector(M)
        out.append((int(l),P,d,M))
    assert sum((p for i,p,d,m in out),zero(n))==qeye(n)
    return out


def endpoint(A,B,b,F,N):
    n=A.nrows()
    a=ac(A)*b
    r=ac(B)*b
    I=eye(n)
    z=0*F
    y=z;u=z;v=z
    L=-C(2).log()
    _,inv,_=projector(A)
    groups=decompose(A)
    if not any(l==0 for l,p,d,m in groups):
        groups.append((0,zero(n),0,A))
    for l,P,k,M in groups:
        U=ac(P)*F
        Y=(ac(inv)*U) if l else -(ac(inv)*F)
        w=b*l
        p=[];d=[];e=[]
        for j in range(k+1):
            if not any(U.entries()) and not any(Y.entries()):break
            p.append(U);d.append(Y);e.append(z)
            Y=b*U-w*Y
            U=ac(M)*U*b
        if not p:continue
        prefix=[z]*len(p)
        power=[(w*L).exp()*L**j/factorial(j) for j in range(len(p))]
        for i in range(N):
            if i:
                h=w+i
                T=(I*h-a).inv()
                px=dx=ex=z
                for j in reversed(range(len(p))):
                    s=((prefix[j]+p[j])/2).mid()
                    prefix[j]=s
                    px=(T*(-r*s-px)).mid()
                    dx=((b*px-dx)/h).mid()
                    ex=((-b*s-ex)/h).mid()
                    p[j],d[j],e[j]=px,dx,ex
            for j,c in enumerate(power):
                y+=p[j]*c;u+=d[j]*c;v+=e[j]*c
    return y.mid(),u.mid(),v.mid()


def integrals(A,B,F,b,N):
    if not A and not B:return F,[0*F,0*F]
    P,Q,R=endpoint(A,B,b,F,N)
    I=eye(A.nrows())
    W,H,J=endpoint(B,A,b,I,N)
    y=W.solve(P)
    U,V=Q-J*y,R-H*y
    delta=y-F-ac(A)*U-ac(B)*V
    assert max(map(abs,delta.entries()))<2.**(-N+20),max(map(abs,delta.entries()))
    return y.mid(),[U.mid(),V.mid()]


def boundary(L,C0,b,N):
    n=L.n
    F=C0
    out=[0*F for _ in range(L.s)]
    past={0}
    def layers(ids):
        return sum((L.M[j]for j in ids),zero(n))
    for group in L.flags:
        assert all(t==1 for _,t in group)
        after=past|{i+1 for i,t in group}
        F,W=integrals(layers(past),-layers(after),F,b,N)
        for i in past:out[i]+=W[0]
        for i in after:out[i]-=W[1]
        past=after
    out[0]+=ac(L.D0)*C0
    h=ac(L.D1)*F
    return Mat([row for block in [y-h for y in out]+([ac(L.P1)*F]if L.r1 else [])for row in block.tolist()])


def full(b,N,verbose=False):
    Z=mzv(8)
    D=start()
    F=Mat([[1]])
    H=Z.base
    t=perf_counter()
    for i,j in enumerate(order[1:-1]):
        L=Stage(D,order[i+1:])
        if verbose:print(j,L.n,L.flags,round(perf_counter()-t,2),flush=True)
        D,H=L.advance(H,Z,j in (4,5))
        C0=boundary(L,F,b,N)
        k=pivot(L.E.transpose(),L.E.ncols())
        F=Mat([C0.tolist()[i]for i in k])
        if j in (4,5):
            assert max(map(abs,(ac(L.E)*F-C0).entries()[L.n:]))<C('1e-29').real
        else:
            assert max(map(abs,(ac(L.E)*F-C0).entries()))<C('1e-29').real
    return ac(unpack_matrix(cached((2,0))['basis']))*F


if __name__=='__main__':
    from v20pure281_outer import first
    ctx.prec=320
    b=C('.043')
    V=full(b,162,True)
    c=unpack_matrix(cached((2,0))['C'])
    print(V)
    print((V-first(1+b,c)))
