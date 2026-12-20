"""Compressed two-edge 23+02/12 coordinates."""
from v20rfseven_four import *
from v20raychoose import firsts
def setup(R):
    x,y,r,s,u=ring().gens()[:5]
    c,w=ring().gens()[7+R.p[0]],ring().gens()[11]
    v,z,_,h,d,a,t=ring().gens()[:7]
    S=1+z
    C=1+S*d
    X=1+(1+d)*h
    Y=(1+d)*(1+h)
    A=Y+t*X
    U=1+d+a*A
    F=v*S*U+a*z*(1+h)*(1+t)
    rev=R.p[0]==0
    small,large=(x,y) if rev else (y,x)
    L=[(small,[(v,1),(1+v,-1)]),(large,[(1+v,-1)]),
       (r,[(z,1),(C,-1)]),(s,[(z,1),(S,1),(d,1),(C,-1)]),(u,[(C,1),(h,1)]),
       (x+y,[]),(x+y+r+s,[(S,1)]),(x+y+r,[(S,1),(1+d,1),(C,-1)]),
       (r+s,[(z,1)]),(x+r+s,[((v*(1+z)+z)if rev else (1+z*(1+v)),1),(1+v,-1)]),
       (w,[(S,1),(X,1),(z,-1),(1+h,-1),(t,1)]),
       (c,[(C,1),(X,1),(1+t,1),(1+h,1),(v,-1),(1+v,1),(a,1),(1+d,-1)]),
       (R.U,[(S,1),(X,1),(1+t,1),(U,1),(1+d,-1)]),
       (R.F,[(S,1),(X,2),(1+t,1),(v,-1),(F,1),(1+d,-1)])]
    M={fkey(f):g for f,g in L}
    jac=[(1+v,-1),(v,-1),(S,2),(X,2),(1+t,1),(1+d,-1)]
    extra=[(1+v,2),(S,2),(U,1),(X,-1),(F,-1)]
    return M,jac,extra,(0,1,3,4,5,6)
def explore(p,K):
    R=Raw(p,K)
    M,jac,L,var=setup(R)
    F={fkey(P) for f in R.D for P,i in M[f] if len(P)>1}
    from v20lastpath import search0
    from v20raychoose import reduce1
    M0=frozenset(F)
    A=firsts(M0,tuple(sorted(var+(2,))),False,5000)
    print('path',p,K,len(A),[q[:2]for q in A if set(q[1])==set(var)][:2],flush=True)
    for i in (5,6,3,4,0,1):
        if any(deg(f)[i]>1 for f in M0):print('nonlinear',i,[str(pp(f))for f in M0 if deg(f)[i]>1],flush=True);break
        M0=reduce1(M0,i)
        print(i,len(M0),[str(pp(k))for k in M0 if any(c<0 for x,c in k)][:3],flush=True)
def reduce_pair(R,X):
    M,jac,L,var=setup(R)
    T,W=R.expression(X,True)
    for A in (T,W):A.setdefault((-1,)*len(R.D),Rat([]))
    D,E=change(R.D,T,M.__getitem__,jac,var)
    _,G=change(R.D,W,M.__getitem__,jac,var)
    tilt={}
    for a,c in L:expand(tilt,a,identity(1),c)
    return D,E,G,{k:int(exact(w)[0,0])for k,w in tilt.items()},var

def demo(name,N,c):
    m=manifest(N)['groups'][name]
    R=Raw(tuple(m['p']),tuple(m['K']))
    X=data(name,N,bool(N))[1][c]
    D,E,G,dq,var=reduce_pair(R,X)
    order=(5,6,3,4,0,1)
    print('basis',len(E),len(G),check(D,E,order),flush=True)
    M,W,H,m=face(D,E,G,dq,4)
    print('surface',len(W),len(H),m,flush=True)
    from v20raychoose import reduce1,flags,split
    H0=frozenset(f for f in D if len(f)>1)
    for i,j in enumerate(order):
        A=[p for p in H0 if deg(p)[j]]
        assert all(deg(f)[j]==1 for f in A)
        print(j,len(A),flags(tuple(split(f,j) for f in A),order[i+1:]),flush=True)
        H0=reduce1(H0,j)

if __name__=='__main__':demo(sys.argv[1],int(sys.argv[2]),int(sys.argv[3]))

