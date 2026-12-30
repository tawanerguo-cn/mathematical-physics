"""Transfer the spectator leaf before integrating the remaining Schwinger triangle."""
if __name__=='__main__':
    from v20rffin_guard import limit
    limit()
from v20rffin import *
from v20jfull_ratio import ratio,paths0


def hmix(k,U,cols,ch):
    I,p,J=k
    a,V=gaussian(k,U,cols,strip=False)
    D,maps,v0=hybrid_D(p,J,ch)
    assert len(a)==len(maps)
    @lru_cache(None)
    def item(i,m):
        return power(maps[i],m)
    T=defaultdict(Poly)
    for e,t in V.items():
        v=v0
        for i,m in enumerate(e):
            if m:v=mul(v,item(i,m))
        T[v[1]]+=t*v[0]
    return clean(D,{k:v for k,v in T.items()if v})


def split_leaf(D,E,J):
    K=Set(D);x,y,r,s,u,v,t,a,d,z,e,w=ring().gens()
    i=K.lookup.get(fkey(s+d))
    if i is None:return [(D,E)]
    for j0 in J:
        if not j0&8:continue
        j=K.lookup.get(fkey(s+d+sum((x,y,r)[i]for i in range(3)if j0>>i&1)))
        if j is None:continue
        try:R=pfrac(D,E,i,j)
        except (KeyError,ValueError,AssertionError):continue
        return [clean(D,{u:q for u,q in R.items()if (u[i]<0)==m})
                for m in (False,True)if any((u[i]<0)==m for u in R)]
    return [(D,E)]


def hybrid_plan(k,U,cols):
    I,p,J=k
    assert p==(0,1,2)
    D,E=hmix(k,U,cols,((3,(8,)),))
    out=[];mode='hybrid'
    for D,E in split_leaf(D,E,J):
        V=poss(D,p)
        if V:out.append((D,E,V[0][-2]));continue
        if 10 in J:
            mode='hybrid_ratio'
            D,E=ratio(D,E,0,1,2,p)
            V0=[v for v in paths0([pp(f)for f in D],m=(0,1,3,7,8,9))if not v[0]and(not v[1]or v[3][-1]==2)]
            if not V0:raise ValueError(('ratio',k,[str(pp(f))for f in D]))
            out.append((D,E,V0[0][-2]))
        else:out.extend(parts(D,E,p))
    return mode,out


def inspect(N=1):
    for k,(U,c)in db(N).items():
        if len(k[1])!=3:continue
        t=time.monotonic()
        try:
            method,V=hybrid_plan(k,U,sorted(c))
            print(k,len(U),[(len(E),o)for D,E,o in V],round(time.monotonic()-t,2),flush=True)
        except Exception as e:print('fail',k,repr(e),flush=True)


if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument('--check',action='store_true')
    p.add_argument('--show',action='store_true')
    p.add_argument('--N',type=int,default=1)
    args=p.parse_args()
    if args.check:inspect(args.N)
    else:
        from v20rffin_low import run_low
        run_low(N=args.N,show=args.show)
