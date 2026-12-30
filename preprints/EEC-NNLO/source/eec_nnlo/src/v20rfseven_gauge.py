"""Gauge z0=1, then replace s,w=s+r by a=s/r,w and use U=(s+L)*u."""
from v20rfseven_leaf import *
def gauge13(R,E):
    assert R.p==(1,)and R.K==(13,)
    x,y,r,s,u=ring().gens()[:5]
    L=ring().gens()[8]
    v,w,a,h,t=y,r,s,u,L
    K=t*(1+a)+w*a*(1+t)
    H=K+h*(1+a)*(1+t)
    F=1+w+h
    C=1+w+v
    V=[(x,[(1+t,-1)]),(L,[(t,1),(1+t,-1)]),(y,[(v,1)]),
       (r,[(w,1),(1+a,-1)]),(s,[(w,1),(a,1),(1+a,-1)]),
       (x+L,[]),(x+y+L,[(1+v,1)]),
       (s+L,[(K,1),(1+t,-1),(1+a,-1)]),
       (u,[(h,1),(K,-1),(1+a,1),(1+t,1)]),
       (1+u,[(H,1),(K,-1)]),
       (x+y+r+s+L,[(C,1)]),
       (x+y+r+s+L+u*(s+L),[(F+v,1)]),
       (x+r+s+L+u*(s+L),[(F,1)])]
    jac=[(w,1),(K,-1),(1+a,-1),(1+t,-1)]
    axis=(1,2,3,4,8)
    D=R.R.D
    V={fkey(f):e for f,e in V}
    return change(D,E,V.__getitem__,jac,axis)
def measure(branch,name,ids=None,show=True,order=(1,8,3,2,4),compare=False):
    p=tuple(info(branch)['groups'][name]['p'])
    nums,W=source(name,branch)
    V=archive(branch)
    if ids is None:ids=[i for i in sorted(W)if compare or name+'.'+str(i)not in V]
    if not ids:return
    R=Chart((1,2)if p==(1,2)else(1,),(13,));L=Chart((0,1),(13,))
    data0=[];cert=[]
    print('gauge',branch,name,ids,flush=True)
    for i in ids:
        Y=trim(W[i])
        if p==(0,1):u=blend(L,R,L.expression(Y))
        else:
            assert p in ((1,),(1,2))
            u=R.expression(Y)
        if p==(1,2):
            # The unconstrained U coordinate can create a ray on which the
            # affine tilt is zero. Eliminate the two measured leaf shares
            # first, keeping the original Schwinger parameter unshifted.
            from v20rfbeam_extra_axis import ratio as rescale
            D,E,var=R.lean(u)
            D,E=rescale(D,E,var,1,9)
            D,E=rescale(D,E,var,0,8)
            order=(9,4,3,8,0,1)
        else:D,E=gauge13(R,u)
        a=check(D,E,order)
        if data0:assert D==D0
        D0=D
        print('input',i,len(E),a,flush=True)
        assert not a['bad']
        data0.append(E)
        cert.append(dict(method='shares'if p==(1,2)else'z0',order=order,**a))
    M=advance(D,data0,order,len(p)+4,show,limit=6)
    for i,U,v in zip(ids,M,cert):
        key=name+'.'+str(i)
        Y={str(k):t for k,t in U.items()}
        if key in V:
            Δ={j:sy.expand(t-sy.sympify(V[key]['b'].get(j,0)))for j,t in Y.items()}
            assert all(not sy.expand(Y.get(str(j),0)-sy.sympify(V[key]['b'].get(str(j),0)))for j in range(-7,1)),Δ
        else:
            assert not compare
            V[key]=dict(name=name,c=i,b=U,rho_minus1={},audit=v,counts=dict(nums[i]))
    if not compare:save(branch,V)
    print('end gauge',branch,name,ids,flush=True)
if __name__=='__main__':
    from v20rfseven_guard import install
    install()
    measure(sys.argv[1],sys.argv[2],list(map(int,sys.argv[3:]))or None)

