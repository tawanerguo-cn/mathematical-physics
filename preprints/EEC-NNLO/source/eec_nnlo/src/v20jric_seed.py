"""Tangential seeds of the X,Y,h,c Euler systems for detector 12."""
from v20jric_d import *
from v20jpent_seed import axis,project,plus,passage,local,split,clean,column,solve,dpseudo,axes,start0,recombine
from v20rvjet_push import Mat,mat,chain,sym
from v20rvjet_rat import N
from v20input import results
from functools import lru_cache
import json

def closedX(xp):
    # Every nonzero root tends to -1 and the two powers of (1+X) are -6b,-7b.
    assert xp.name=='X' and xp.n==2
    assert all(k is None or k[0]==(0,)*4 and k[1]==-1 for k in axes(xp,'achYX'))
    assert sym(sum(xp.M[1:],Mat(2,2)))==s.diag(-6,-7)
    W=[]
    for i in range(2):
        q=5+i
        gamma0=gamma(((1,1),(1,q)),((1,q+1),))[1]
        if i:gamma0=combine(gamma0,gamma(((1,2),(1,-1)),((1,1),))[1])
        W.append([x/(q*(1+i))for x in reg(gamma0)])
    out=[]
    for x in zip(*W):
        col=[]
        for i,B0 in enumerate(xp.B):
            if B0 is None:continue
            v=s.Matrix(x)
            if i==0:v=s.diag(6,7)*v
            col+=list((sym(B0)*v).applyfunc(s.expand))
        out.append(s.Matrix(col))
    return out
def cmp(A,B):
    assert len(A)==len(B)
    for u,v in zip(A,B):
        assert (u-v).applyfunc(s.expand).is_zero_matrix
def bulk(E):
    S=seed()
    for e in E:
        T=axis(e,S,order='achYX')
        if e.name=='X':cmp(T,closedX(e))
        S=T
    return S
def full(reverse=True):
    from v20rvjet_push import Push
    U=Push(system(),'X',[(1+X,None)])
    V=Push(U.next,'Y')
    out=bulk([U,V])
    if reverse:
        B=axis(U,seed(),order='YhcaX')
        cmp(B,closedX(U))
        cmp(out,axis(V,B,order='hcaY'))
    return U,V,out
def relative(e,W,delta):
    basis=[]
    for k,x in enumerate(delta):
        z=column(e.n);entries=[]
        for M,B,Q0 in zip(e.M,e.B,W):
            y=column(B.nrows()if B is not None else 0)
            for c0,q in Q0[k].items():
                z[c0]+=M*q
                if B is not None:y[c0]+=B*q
            if B is not None:entries+=recombine(y,B.nrows())
        plus(z,x,-1)
        assert not clean(z),(e.name,k,list(clean(z))[:2])
        assert len(entries)==e.d
        basis.append(s.Matrix(entries))
    return basis
def topH(e,T,order='ach'):
    W,L,R,A=start0(e,T,order=order)
    assert all(not e.M[0]*x for v in L for x in v.values())
    assert A.rank()==A.nrows()
    IR=A.inv()
    for k,t in enumerate(R):
        for c0,x in t.items():
            y=IR*x
            for q in W:q[k][c0]-=y
    return relative(e,W,[{c0:-x for c0,x in v.items()}for v in L])
def hpole(V):
    from v20rvjet_push import P,names
    from types import SimpleNamespace
    roots=[(P[i],M)for i,M in V.next.items()if P[i].derivative(names.index('h'))]
    roots.sort(key=lambda k:(k[0]!=h,str(k[0])))
    return SimpleNamespace(n=V.d,name='h',poles=[v for v,m in roots],M=[m for v,m in roots])
def projection(M,W):
    p=dpseudo(M)
    out=[]
    for w in W:
        d={}
        for c,x in w.items():
            t=Mat(x.nrows(),1)
            for q in reversed(p):t=M*t+x*q
            z=x-M*t
            if z:d[c]=z
        out.append(d)
    return out
def topC(e,T):
    # c=.0, +a, 1+a, -1-1/a, -a-a*a, 1
    poles=[c,a-c,a-c+1,a*c+a+1,a*a+a+c,c-1]
    assert sorted(map(str,e.poles))==sorted(map(str,poles)),e.poles
    ids=[e.poles.index(q)for q in poles]
    P0,Pp,Pe,Px,Pm,P1=[e.M[i]for i in ids]
    Y=[split(q)for q in T]
    W=[[column(e.n)for k in Y]for _ in e.poles]
    def adv(i,V,f=1):
        for w,t in zip(W[ids[i]],V):plus(w,t,f)
    # c=a xi, followed by the regular distance region.
    Z,J=local(P0,{1:Pp,-1:Pm},Y)
    adv(0,J[0]);adv(1,J[1]);adv(4,J[-1])
    M={0:P0+Pp+Pm,1:P1+Pe}
    R,J=passage(M,Z)
    for i in (0,1,4):adv(i,J[0])
    for i in (2,5):adv(i,J[1])
    # 1-c=a xi, with reversed integration orientation.
    E,_=passage({0:P1,1:-P1-Pe},R,True)
    check,J=local(P1,{-1:Pe},E)
    assert check==R
    adv(2,J[-1],-1);adv(5,J[0],-1)
    left=dpseudo(P0);right=P1.inv()
    final=[]
    for k in range(len(Y)):
        for u,x in E[k].items():W[ids[5]][k][u]-=right*x
        out=column(e.n)
        for u,x in Y[k].items():
            v=Mat(e.n,1)
            for q in reversed(left):v=P0*v+x*q
            W[ids[0]][k][u]+=v
            z=x-P0*v
            assert not P0*z
            out[u]-=z
        final.append(clean(out))
    return relative(e,W,final)
def initialX(reverse=True):
    from v20rvjet_push import Push
    U,V,T=full(reverse)
    J=Push(V.next,'h',endpoint=0)
    Q0=topH(J,T)
    if reverse:cmp(Q0,topH(J,T,'cah'))
    E=Push(J.next,'c',endpoint=0)
    return (U,V,J,E),topC(E,Q0)
if __name__=='__main__':
    from v20jpent_seed import start0
    U,V,T=full()
    e=hpole(V)
    W,Y,Z,A1=start0(e,T,order='achYX')
    for M,w in [(e.M[0],Y),(A1,Z)]:
        p=projection(M,w)
        print('projection',M.minpoly(),list(map(len,p)),flush=True)
        for k,d in enumerate(p):
            if d:print(k,next(iter(d.items())));break
