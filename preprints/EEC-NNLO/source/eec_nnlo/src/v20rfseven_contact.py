"""Projective finite parts in the uniform Q^(-rho) continuation, rho=b*xi."""
from v20rfseven_raw import *
from v20rayform import Mat,deg,zero,join,Stage,eye
from v20treecalc import normalise,vectors,mzv
from v20jseven_forward import fast
from v20jetdbl_general import close
from v20jetdbl_general_prepare import terminal
from v20rayform import mul,power
import math
ctx.cap=14
def beta_tilt():
    x,y,r,s,u=ring().gens()[:5]
    K={}
    for P,v in [((1+u)*(x+y+s)+r,2),(1+u,-2),(x+y,1),(x,-1),(y,-1),((1+u)*(x+y)+r+s,-1)]:expand(K,P,identity(1),v)
    return {p:int(exact(w)[0,0])for p,w in K.items()}

def face(D,E,E1,dq,axis=4):
    t=ring().gens()[axis]
    Z=Set(D)
    first={};kdata=[]
    S=sorted(set(dq)|set(D))
    for f in S:
        n=deg(f)[axis]
        assert n<=1
        v=pp(f);l=int(D[f][0,0])if f in D else 0
        r=dq.get(f,0)
        a=v.derivative(axis)if n else v
        c=v-t*a if n else t*0
        M=Mat([[l,0],[r,l]])
        for P,m in [(a,1)]:
            _,z=P.factor()
            for g,h in z:
                if g.leading_coefficient()<0:g=-g
                w=fkey(g)
                first[w]=first.get(w,zero(2))+M*int(h)
        kdata.append((Z.lookup.get(f),n,a,c,l,r))
    assert sum(n*l for _,n,a,c,l,r in kdata)==0
    assert sum(n*r for _,n,a,c,l,r in kdata)==-1
    G=Set(first)
    shape=[G.product([(a,1)])for _,_,a,*_ in kdata]
    shifts={}
    for k,(_,n,a,c,*_)in enumerate(kdata):
        if not c:continue
        shifts[k]=[G.product([(ring().from_dict({m:v}),1),(a,-1)])for m,v in c.terms()]
    w=defaultdict(Rat);v=defaultdict(Rat);maxord=-1
    R0=Rat([])
    for key in set(E)|set(E1):
        m=tuple(key[i] if i is not None else 0 for i,*_ in kdata)
        ord0=1+sum(j*n for j,(_,n,*_)in zip(m,kdata))
        if ord0<0:continue
        maxord=max(maxord,ord0)
        pre=G.one
        for j,k in zip(m,shape):
            if j:pre=mul(pre,power(k,j))
        a=E.get(key,R0)*pre[0];c=E1.get(key,R0)*pre[0]
        if ord0>2:
            # For higher angular powers use the full product of truncated
            # binomial series. Both entries carry the xi=b^{-1} rho jet.
            state={(0,pre[1]):(a,c)}
            for i,T in shifts.items():
                next0=defaultdict(lambda:[Rat([]),Rat([])])
                row={G.one[1]:Q(1)}
                B=one;B1=R0
                for j in range(ord0+1):
                    for (h,u),(r0,r1)in state.items():
                        if h+j>ord0:continue
                        F0,F1=r0*B,r0*B1+r1*B
                        for x,z in row.items():
                            term=next0[h+j,plus(u,x)]
                            term[0]+=F0*z;term[1]+=F1*z
                    f=Rat([m[i]-j,kdata[i][4]])
                    B,B1=B*f/(j+1),(B1*f+B*b*kdata[i][5])/(j+1)
                    if not (B or B1):break
                    new=defaultdict(Q)
                    for x,z in row.items():
                        for y,t0 in T:new[plus(x,t0)]+=z*y
                    row=new
                state={k:pair for k,pair in next0.items()if any(pair)}
            for (h,u),(r0,r1)in state.items():
                if h==ord0:w[u]+=r0;v[u]+=r1
            continue
        if ord0==0:
            w[pre[1]]+=a;v[pre[1]]+=c
            continue
        for i,T in shifts.items():
            f=Rat([m[i],kdata[i][4]])
            f1=b*kdata[i][5]
            if not f and not f1:continue
            for q,h in T:
                u=plus(h,pre[1])
                if ord0==1:
                    w[u]+=q*f*a
                    v[u]+=q*(f*c+f1*a)
                    continue
                for j,U in shifts.items():
                    if j>i:continue
                    g=Rat([m[j]-int(i==j),kdata[j][4]])
                    g1=b*kdata[j][5]
                    if not g and not g1:continue
                    for z,d in U:
                        t=plus(d,u)
                        sf=q*z/(1+int(i==j))
                        w[t]+=sf*(a*f*g)
                        v[t]+=sf*(c*f*g+a*(f1*g+f*g1))
    return first,{k:p for k,p in w.items()if p},{k:p for k,p in v.items()if p},maxord
def corr_int(F,W,H,order,n,show=False):
    # Two channels: (1,0) multiplies xi^0. (0,1) selects d/dxi
    # of the period, including log(leading Q) but excluding log u.
    a=n+1
    Z=mzv(a);C=join(Z.base,zero(1,Z.r))
    D=F
    A={}
    for k in set(W)|set(H):
        u=W.get(k,Rat([]));v=H.get(k,Rat([]))
        A[k]=Mat([[v[i],u[i]] for i in range(a+1)])
    if not A:return {}
    for i,j in enumerate(order):
        L=Stage(D,order[i:])
        if show:print('corr',j,L.n,len(A),L.s,L.flags,flush=True)
        if i+1==len(order):
            L.E=eye(L.dim);L.out=zero(L.dim,1)
            L.outconn={f:None for f in D if not deg(f)[j]}
            h=terminal(A,L)
            return normalise(close(L,C,Z,h,show=show),n)
        assert all(t==1 for g in L.flags for _,t in g)
        k=Set(D).lookup.get(L.x0)
        drop=k is None or all(x[k]>=0 for x in A)
        D,C=L.advance(C,Z,drop)
        A=fast(A,L)
        if not A:return {}
def report(name,N,c=None):
    M=manifest(N)['groups'][name]
    R=Raw(tuple(M['p']),tuple(M['K']))
    v=tuple(range(5))
    _,X=data(name,N,bool(N))
    for i,Y in X.items():
        if c is not None and i!=c:continue
        D,E,E1,var=R.plus4(Y)
        U,W,H,m=face(D,E,E1,beta_tilt())
        T={k:Mat([[A[0,0]]])for k,A in U.items()}
        order=paths(T,tuple(range(4)))[0][1]
        print('chart',i,name,len(E),len(E1),m,len(W),len(H),order,check(T,W,order),flush=True)
        if W:
            S=Solver(use_left=True).integral(T,W,order,extra=1)
            print('residue',S,flush=True)
        V=corr_int(U,W,H,order,5,True)
        print('correction',V,flush=True)
if __name__=='__main__':report(sys.argv[1],int(sys.argv[2]),int(sys.argv[3]))

