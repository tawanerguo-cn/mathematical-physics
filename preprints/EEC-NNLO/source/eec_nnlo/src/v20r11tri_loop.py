"""Higher powers of Lambda15 and shifted beta indices for the two-mass triangle."""
import v20jrrot as lp
from v20rvjet_lambda import (R,b,Q,I,T,R0,Tm,Rm,PT,PR,O,C0,D0,g0,g1,L,Y,Cw,base,
    rational,vec,vecadd,move,shift,mix,times,add,invtri,sign,comb,lam_scalar)
from functools import lru_cache
from collections import defaultdict


@lru_cache(None)
def hyper(h,c,v):
    """2F1(v,h+b;h+c+2b;1-z) in z^i(1-z)^(-k) [H(z),1]."""
    if (h,c,v)==(0,1,1):return {(0,0):(R(1),R())}
    if (h,c,v)==(1,0,1):return {(-1,0):(R(-1),R(2))}
    assert h>=0 and c>=0 and h+c>=2
    T=defaultdict(lambda:(R(),R()))
    def add2(i,k,p,q):
        u,w=T[i,k];T[i,k]=u+p,w+q
    if v>1:
        # H_v -> H_(v+1) = [1+(z-1) d/dz / v] H_v.
        n=v-1
        for (i,k),(p,q) in hyper(h,c,n).items():
            a=R(n+i-k)/n
            add2(i,k,p*(a-b/n),q*a)
            add2(i-1,k,-p*(i+b)/n,(-i*q+2*b*p)/n)
    elif c and h:
        n=(h+c-1+2*b)/(h-1+b)
        for (i,k),(p,q) in hyper(h-1,c,1).items():
            add2(i,k+1,p*n,q*n)
        add2(0,1,R(),-n)
    elif c:
        n=(c-1+2*b)/(c-1+b)
        for (i,k),(p,q) in hyper(h,c-1,1).items():
            add2(i+1,k+1,-p*n,-q*n)
        add2(0,1,R(),n)
    else:
        n=(h-1+2*b)/(h-1+b)
        for (i,k),(p,q) in hyper(h-1,c,1).items():
            add2(i,k+1,p*n,q*n)
        add2(0,1,R(),-n)
    return {k:(p,q)for k,(p,q)in T.items()if p or q}


@lru_cache(None)
def regular(n):
    """lambda^n coefficient of the exponent-zero branch at lambda=0."""
    if n==0:return g0
    Y=[move(vec(F,regular(n-j)),times(X,j),-b) for j in range(1,n+1)
         for X,F in ((T,I),(R0,D0))]
    return vec(invtri(n-b,2*b,R(n)),vecadd(*Y))


@lru_cache(None)
def J(n,A,k):
    """Integrals of lambda^n (1-t lambda)^(-A) (1-r lambda)^(-k) g(lambda)."""
    if A<0:return vecadd(J(n,A+1,k),move(J(n+1,A+1,k),T,-1))
    if A and k:return vecadd(move(J(n,A,k-1),PT),move(J(n,A-1,k),PR,-1))
    if n>=0 and k<=2:return rational(n,A,k)
    if not A and not k:
        if n==-1:
            # The H-2 combination is known. Track the as yet unknown scalar
            # finite part explicitly and require cancellation in the physical row.
            return vecadd(rational(-1,0,0),[shift(base(6),c=2),base(6)])
        assert n<-1
        W=vecadd(g1,move(regular(-1-n),O,-1),move(J(n+1,1,0),T,b),
                 move(vec(D0,J(n+1,0,1)),R0,b))
        return vec(invtri(n+1+b,-2*b,R(n+1)),W)
    X=T if A else R0
    a,d=(A-1,k)if A else (A,k-1)
    if n<0:return vecadd(J(n,a,d),move(J(n+1,A,k),X))
    if n>0:return move(vecadd(J(n-1,A,k),move(J(n-1,a,d),O,-1)),times(X,-1))
    assert k>=3 and A==0
    W=vecadd(move(g1,times(Rm,1-k)),move(g0,O,-1),
             move(vec(C0,J(-1,0,k-1)),O,-b),move(J(0,1,k-1),T,b))
    return move(vec(invtri(k-1+2*b,-2*b,R(k-1)),W),times(R0,-1))


@lru_cache(None)
def loop(M,A,nu,eta):
    c=1+nu[0]-A
    l,m=1+nu[1],1+nu[2]
    h=l+m-A
    pieces=[]
    if not eta:
        return lp.loop(M,A,nu,eta)
    v=1+sum(eta)
    if M[1]==1:
        h-=v
        for n in range(m):
            pieces.append(shift(J(l+n-1,A,v)[1],c=sign(n)*comb(m-1,n)))
    else:
        for (i,k),(p,q) in hyper(h,c,v).items():
            for n in range(m):
                U,V=J(l+n+i-1,A,k)
                Y=mix(shift(U,c=p),shift(V,c=q))
                pieces.append(shift(Y,times(R0,i),sign(n)*comb(m-1,n)))
    Y=mix(*pieces)
    assert not any(i==6 for key,i in Y),(M,A,nu,eta)
    g,G=lp.gamma(((A,-1),(c,1),(h,1)),((c+h,2),))
    return g,G,Y


if __name__=='__main__':
    from v20r11tri_data import read
    S=sorted({(M,d,nu,eta)for c,M,j,m,W,Z,d,nu,eta,p in read()})
    for key in S:
        g,G,W=loop(*key)
        print(key,len(W),min(q.val()for q in W.values()),flush=True)
