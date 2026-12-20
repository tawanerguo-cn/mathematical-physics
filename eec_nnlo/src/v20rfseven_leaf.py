"""A beta push for the fixed-detector leaf not cut by any recoil letter."""
from v20rfseven_vector import *
from math import comb
@lru_cache(None)
def beta_shift(a,h):
    assert h>=0
    n=Rat([0,factorial(h)])
    for j in range(a+1,a+h+2):
        if j:n/=Rat([j,2])
        else:n=Rat(n.coeffs()[1:])/2
    return n

def blend(R,Q0,E):
    # x+L_2 = t, x=t*(1-z), L_2=t*z; w_2 unchanged.
    K=R.R.K;V=Q0.R.K
    x,y,r,s=ring().gens()[:4];m=ring().gens()[7]
    a,h,u=(K.lookup[fkey(t)]for t in (x,m,r+m))
    ix,ir=(V.lookup[fkey(t)]for t in (x,r))
    fixed=[]
    diff={}
    for i,f in enumerate(K.keys):
        if i in (h,u):assert not R.R.D[f];continue
        P=pp(f)
        if i!=a:assert P.derivative(0)==P.derivative(7),(i,P)
        w=fkey(ring().from_dict({t:v for t,v in f if not t[7]}))
        j=V.lookup[w]
        fixed.append((i,j))
        diff[w]=diff.get(w,0)+int(R.R.D[f][0,0])
    assert all(int(Q0.R.D[f][0,0])==diff.get(f,0)for f in V.keys)
    T=defaultdict(Rat)
    for k,w in E.items():
        assert k[u]>=0,(k[u],k)
        q=[0]*V.n
        for i,j in fixed:q[j]+=k[i]
        for t in range(k[u]+1):
            l=q[:];l[ix]+=k[h]+t+1;l[ir]+=k[u]-t
            T[tuple(l)]+=w*(comb(k[u],t)*beta_shift(k[a],k[h]+t))
    return {k:t for k,t in T.items()if t}
def collapse(group,show=False,pack=5):
    R=Chart((0,1),(13,));Q0=Chart((1,),(13,))
    w=[blend(R,Q0,R.expression(g))for g in group]
    Y=set().union(*(t.keys()for t in w))
    E=[]
    for t in w:
        for k in Y-t.keys():t[k]=Rat([])
        D,X,var=Q0.lean(t);E.append(X)
    options=paths(D,var)
    if show:print('leaf',len(Y),[len(e)for e in E],options[:2],flush=True)
    order=options[0][1]
    cert=[]
    for B in E:
        a=check(D,B,order)
        assert not a['bad']
        cert.append(dict(**a,order=order,method='leaf'))
    T=advance(D,E,order,len(order)+1,show,limit=pack)
    return [(t,{},a)for a,t in zip(cert,T)]
def solve(chosen=None,show=True):
    branch,name='direct','e01_j13'
    nums,U=source(name,branch)
    V=archive(branch)
    ids=chosen or [i for i in sorted(U)if name+'.'+str(i)not in V]
    if not ids:return
    out=collapse([trim(U[i])for i in ids],show)
    for i,(T,P,a)in zip(ids,out):
        vals,res=scale_values(branch,T,P)
        key=name+'.'+str(i)
        if key in V:
            assert all(not sy.expand(vals.get(j,0)-sy.sympify(V[key]['b'].get(str(j),0)))for j in range(-7,1))
        else:
            V[key]=dict(name=name,c=i,b=vals,rho_minus1=res,audit=a,counts=dict(nums[i]))
    save(branch,V)
    print('saved',ids,flush=True)
if __name__=='__main__':
    from v20rfseven_guard import install
    install()
    solve([int(v)for v in sys.argv[1:]])
