"""The 23-edge subchart as a chain of four positive linear pairs."""
from v20rfseven_contact import *
from v20rfseven_run import expected
from v20rfamix_base import denominator

def reduce4(R,X):
    # Projective gauge x+y=1; v=y/x, z=r+s, d=s/(r*(1+z)), h=u/[1+(1+z)d].
    x,y,r,s,u=ring().gens()[:5]
    v,z,d,h=x,y,r,s
    C=1+(1+z)*d;B=1+(1+d)*h
    rel={fkey(x):[(1+v,-1)],fkey(y):[(v,1),(1+v,-1)],fkey(r):[(z,1),(C,-1)],
         fkey(s):[(z,1),(1+z,1),(d,1),(C,-1)],fkey(u):[(C,1),(h,1)],
         fkey(x+y):[],fkey(x+y+r+s):[(1+z,1)],fkey(x+y+r):[(1+z,1),(1+d,1),(C,-1)],
         fkey(r+s):[(z,1)],fkey(x+r+s):[(1+z*(1+v),1),(1+v,-1)],
         fkey((1+u)*r+s):[(z,1),(1+h,1)],
         fkey((1+u)*(x+y+r)+s):[(1+z,1),(B,1)]}
    T=rel
    jac=[(1+v,-2),(z,1),(1+z,1),(C,-1)]
    var=(0,1,2,3)
    data=R.expression(X,True)
    E=[]
    for q in data:
        H,M=R.collapse4(q)
        M.setdefault((-1,)*len(H),Rat([]))
        D,G=change(H,M,T.__getitem__,jac,var)
        E.append(G)
    W={}
    for f,w in [(1+z,1),(1+v,2),(v,-1),(B,-1)]:expand(W,f,identity(1),w)
    tilt={f:int(exact(w)[0,0])for f,w in W.items()}
    return D,E[0],E[1],tilt,var
def solve4(R,X,show=False):
    t0=time.time()
    if R.p==(4,):
        D,E,G,Q0,var=reduce4(R,X)
        order=(3,2,1,0);axis=2;extra=1
    else:
        from v20rfseven_pair import reduce_pair
        D,E,G,Q0,var=reduce_pair(R,X)
        order=(5,6,3,4,0,1);axis=4;extra=0
    a=check(D,E,order)
    if show:print('base',len(E),len(G),a,time.time()-t0,flush=True)
    assert all(t[0]==[-int(i==axis)for i in order]for t in a['bad']),a
    M,W,H,m=face(D,E,G,Q0,axis)
    assert not any(deg(f)[axis]for f in M)
    V={k:Mat([[v[0,0]]])for k,v in M.items()}
    no=tuple(i for i in order if i!=axis)
    if show:print('face',m,len(W),len(H),time.time()-t0,flush=True)
    if W:
        assert not check(V,W,no)['bad']
        pole=Solver(use_left=True).integral(V,W,no,extra)
    else:pole={}
    n=len(order)+extra
    corr=corr_int(M,W,H,no,n,show) if W or H else {}
    if show:print('surface',pole,corr,time.time()-t0,flush=True)
    main=Solver(use_left=True).integral(D,E,order,extra-1,show)
    c={p:sy.expand(main.get(p+1,0)+corr.get(p,0)-sum((2**(j-1))*sy.zeta(j)*pole.get(p-j+1,0)for j in range(2,n+2)))for p in range(-n-1,1)}
    return c,{p:t for p,t in pole.items()if t},a
if __name__=='__main__':
    name,N,c=sys.argv[1],int(sys.argv[2]),int(sys.argv[3])
    m=manifest(N)['groups'][name]
    R=Raw(tuple(m['p']),tuple(m['K']))
    _,U=data(name,N,bool(N))
    out,pole,a=solve4(R,U[c],True)
    print('answer',out,pole,flush=True)
    if not N:
        ref=expected(name,c)
        print('delta',{j:sy.expand(t-ref[j])for j,t in out.items()})

