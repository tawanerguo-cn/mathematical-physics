"""i=2, g=0, bare N=013715. Direct inverse-chart Gaussian integral."""
from v20jpent_xr import *
from v20jpent_full import gaussian
from v20jpent_finala import Integrals
from v20rvjet_rat import beta,gamma
from functools import lru_cache

LIST=((3,9,11),(3,11),(3,10,11))

def form(det):
    n=1 if det==2 else 2
    I=s.eye(n)
    out=[(X,(1 if det==2 else 4)*I),(Y,(1 if det==1 else 4)*I),(S,-8*I),(1+a,-I)]
    if det==2:return out+[(D0,2*I),(Ly,-3*I)]
    A=s.Matrix([[0,0],[1,-1]])
    if det==0:
        # H=2F1(1,3b;1+b;X/((X+Y)*Ly)).
        B=s.Matrix([[0,0],[-1,-2]])
        out.extend([(X,A),(Y,B),(D0,2*I+B),(X+Y,-3*I-A-B),(Ly,-A-B)])
    else:
        # H=2F1(b,3b;1+b;-(1+a)^2 X Y/D0).
        B=s.diag(-3,0)
        out.extend([(X,A),(Y,A),(1+a,2*A),(D0,-I-A-B),(Lx,B),(Ly,3*I+B)])
    return out

def terms0(c0,E,j):
    T=defaultdict(R)
    for pw,nu,eta,m,val in gaussian(c0,E,2):
        p,q,f,k,l,i,v,w,d,g=map(int,pw)
        if 5 in E and 13 in E:p,q,l,i,w,d=q,p,i,l,d,w
        assert (p,q,f,g,eta,m)==(-1,0,0,0,0,0)
        h,r,t=map(int,nu)
        assert not h
        weight=norm()[0]*val*beta((t,1),(r,1))[0]/b
        if j==2:weight*=Q(-1,2)
        power=(i+1-int(j==2),l+1-int(j==1),-3-i-l-k-v-w-d,r,-r,-1,-1,v,d,w)
        T[power]+=weight
    return [(tuple((z,n)for z,n in zip((X,Y,S,a,1+a,D0,Ly,X+Y,1+Y,1+X),pw)if n),
             int(j!=2),v)for pw,v in T.items()if v]

@lru_cache(None)
def setup(j,reverse=False):
    order='aXY' if reverse else 'aYX'
    extra=[(D0,None)]
    if reverse:
        extra.append((1+Y,None))
        if j==1:extra.append((Y,None))
    U=Push(form(j),order[2],extra)
    roots=[]
    if reverse:
        if j!=2:roots.append(((1+a)*X-a,None))
        if j==1:roots.append((Lx,None))
        if j==2:roots.append((X,None))
    else:
        roots.append((1+Y,None))
        if j==1:roots.append((Y,None))
        if j==2:roots.append((Ly,None))
    V=Push(U.next,order[1],roots,endpoint=0)
    return U,V,order

@lru_cache(None)
def basis(j,reverse=False):
    U,V,order=setup(j,reverse)
    Gk=reg(gamma_key())
    W=[s.Matrix([int(k==0)]*U.n)for k in range(len(Gk))]
    if j==0 and reverse:
        G0=reg(gamma(((1,1),(1,2)),((1,3),))[1])
        for k in range(1,len(W)):W[k][1]=s.Rational(3,2)*G0[k]
    W=axis(U,W,order=order)
    post,L0,R1,Rsum=start0(V,W,order=order)
    addL,unused=endpoint(V.M[0],L0)
    addR,unusedR=endpoint(Rsum,R1)
    assert not any(unusedR)
    for k in range(len(W)):
        plus(post[0][k],addL[k])
        for x0 in post:plus(x0[k],addR[k],-1)
    W=project(V,post,unused)
    if reverse and j!=2:
        from v20rvjet_push import ident
        V.next.setdefault(ident(a-1),Mat(V.d,V.d))
    return Integrals([U,V],W)

def direct(E,j,c0='FFF',reverse=False):
    if 5 in E and 13 in E:j=(0,2,1)[j]
    T=pack(terms0(c0,E,j),3)
    U,V,order=setup(j,reverse)
    for e in [U,V]:
        op=(FastEuler if e is U else Taylor)(e)
        T=op.run(T)
        print('after',e.name,shape(T),flush=True)
    if not shape(T)[1]:
        from v20jric_lastseven import extend
        extend()
    I=basis(j,reverse)
    t=I.contract(T)
    Gk=reg(gamma_key())
    ans={k:s.expand(sum(Gk[i]*t[k-i]for i in range(min(k+7,len(Gk)))))for k in range(-6,2)}
    print('result',j,E,ans,flush=True)
    return ans

if __name__=='__main__':
    import sys
    j=int(sys.argv[1])
    for E in LIST:
        direct(E,j,reverse='rev'in sys.argv)











