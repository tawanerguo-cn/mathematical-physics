"""Factor out the two energy powers before forming Gamma ratios and divided differences."""
from collections import defaultdict
from functools import lru_cache
from math import factorial
import v20rthree_zero as Z
from v20rthree_blocks import bucket

R,E,P,Q=Z.R,Z.E,Z.P,Z.Q


def use_H(e,sums,verify=False):
    """Replace one common mass by H - 1 - sum(other common masses).
    The spare polynomial variable of index 10 now denotes H. The map is
    used on numerators only, before taking each Mellin mass power."""
    shared=E.group(e)[2]
    if not shared:
        return sums
    g=list(E.ring().gens())
    pos={m:2+i for i,m in enumerate(sorted(set(e)))}
    h=pos[shared[0]]
    rest=1+sum(g[pos[t]] for t in shared[1:])
    back=list(g)
    back[10]=g[h]+rest
    g[h]=g[10]-rest
    out={k:p.compose(*g)for k,p in sums.items()}
    if verify:
        assert all(q.compose(*back)==sums[k] for k,q in out.items())
    return out


def cached_expression(obj,knot,sums,L,limit):
    """Memoize by mass exponents only. Neither energy power nor colour
    affects the Gamma functions or the shifts from divided differences."""
    pos=[obj.K.lookup[E.fkey(x)] for x in E.ring().gens()[:2]]
    unit=(obj.units if knot else obj.unit)[0]
    scale=(obj.units[3 if obj.fused else 4]if knot else obj.unit[4])
    one=P([1])
    out=defaultdict(lambda:defaultdict(P))
    smax=0
    count=0

    @lru_cache(None)
    def weight(a,b,d,m):
        if knot:
            assert min(a,b)>0
        terms,s=obj.expression({((a,b,d),(0,0,*m)):one})
        assert 0<=s<=2
        return s,[(k,v.left_shift(2-s).truncate(limit+2))for k,v in terms.items()]

    @lru_cache(None)
    def weighth(a,b,d,m,h,extra):
        s,block=weight(a,b,d,m)
        if not h and not extra:
            return s,block
        c,v=E.mul(E.power(unit,-h),E.power(scale,extra))
        return s,[(E.plus(k,v),p*c)for k,p in block]

    i,j=pos
    for c,h,a,b,d,m,p in Z.rows_poly(sums):
        count+=1
        k,r=weighth(a,b,d,tuple(map(int,m[2:L])),h,int(m[10]))
        if k>smax:
            smax=k
        u,v=map(int,m[:2])
        T=out[c]
        for shift,t in r:
            w=list(shift)
            w[i]+=u
            w[j]+=v
            T[tuple(w)]+=t*p
    hit=weight.cache_info()
    weight.cache_clear()
    weighth.cache_clear()
    return out,smax,dict(monomials=count,mass_weights=hit.misses)


def cached_branch(polys,branch,show=False,normalize=True):
    from v20rthree_adj import planned
    knot=tuple(branch.get("knots",()))
    D=None
    smax=0
    stats=[]
    allrows=defaultdict(lambda:defaultdict(P))
    limit=len(branch["order"])+3
    for e,S in polys.items():
        obj=planned(e,branch)
        if D is None:
            D=obj.D
        assert D==obj.D
        if normalize:
            S=use_H(e,S)
        block,s,t=cached_expression(obj,knot,S,2+len(set(e)),limit)
        stats.append(dict(masks=e,**t))
        smax=max(smax,s)
        for c,A in block.items():
            for k,v in A.items():
                allrows[c][k]+=v
    S={c:{m:v for m,q in B.items() if (v:=q.right_shift(2-smax).truncate(limit))}
       for c,B in allrows.items()}
    return D,S,smax,tuple(branch["order"]),bool(knot and obj.fused),stats


def beta_step(tab,L,N,nc,show=False):
    """Replace one-root, scalar mass steps by a direct rational ratio to
    the simple pole. All exponents of the mass itself must be nonnegative."""
    F=Z.F
    cap=(N+1)*nc
    A=F.Reduction(L,N)
    a=A.powers[1]
    c=A.y.product([(L.F[1][1],1)])
    i,j=A.act
    r=L.M[1][0,0]
    assert r and not L.M[0] and abs(r)<=10
    assert A.E[1].nrows()==1 and A.E[1].ncols()==1

    @lru_cache(None)
    def factor(p,n):
        coef,shift=E.mul(E.power(a,-1-p),E.power(c,n+1+p))
        numerator=P([factorial(p)*coef*A.E[1][0,0]])
        denom=P([1])
        for h in range(1,p+2):
            if h!=-n:
                denom*=P([-n-h,-r])
        if not 1<=-n<=p+1:
            numerator*=P([0,-r])
        y=R.Rat(numerator.coeffs())/R.Rat(denom.coeffs())
        W=sum((F.jump(t*nc,cap)*y[t]for t in range(N+1) if y[t]),F.zero(cap))
        return shift,W

    out={}
    for v,M in tab.items():
        p=0 if i is None else v[i]
        n=v[j]
        assert p>=0
        z,W=factor(p,n)
        d=list(z)
        for k,h in A.hold:
            d[h]+=v[k]
        F.add0(out,tuple(d),W*M)
    factor.cache_clear()
    if show:
        print("beta",L.j,len(tab),len(out),flush=True)
    return {k:v for k,v in out.items() if v},len(tab)


def fast_step(tab,L,N,nc,show=False,verify=False,consume=False):
    packed=isinstance(next(iter(tab.values()),None),bytes)
    if not packed and L.n==1 and L.s==2 and not L.M[0] and L.M[1] and L.E.ncols()==1:
        i=E.Set(L.D).lookup.get(L.x0)
        if i is None or all(v[i]>=0 for v in tab):
            V=beta_step(tab,L,N,nc,show)
            if verify:
                X=Z.F.transfer(tab,L,N,nc,False)
                assert V[0]==X[0],L.j
            return V
    from v20rthree_native import native,path
    if path.exists() and (packed or len(tab)>4000 or (len(tab)>180 and L.s>=3)):
        try:
            return native(tab,L,N,nc,show,consume=consume)
        except OverflowError as error:
            # An uncleared rational coefficient takes the full matrix path.
            if show:
                print("rational fallback",L.j,str(error)[:130],flush=True)
    return bucket(tab,L,N,nc,show)


def verify_beta(key):
    raw,meta=Z.prepare([key])
    R.ctx.cap=max(R.ctx.cap,18)
    def step(*args,**kwargs):
        return fast_step(*args,**kwargs,verify=True)
    polys=Z.create_polys(raw[key])
    V=cached_branch(polys,Z.orbits()[key]["paths"][0])
    y,prof=Z.F.cautious(*V[:5],True,step)
    ref=Z.current(key)["b"]
    for c in set(y)|set(map(int,ref)):
        a=y.get(c,{})
        b=ref.get(str(c),{})
        for i in set(a)|set(map(int,b)):
            assert Z.sy.expand(a.get(i,0)-Z.sy.sympify(b.get(str(i),"0")))==0,(key,c,i)
    print("verified beta",key,prof,flush=True)
    return dict(key=key,profile=prof,b=ref)


def check(key,rows_per_mask=0):
    import time
    R.ctx.cap=max(R.ctx.cap,18)
    raw,meta=Z.prepare([key])
    source=raw[key]
    if rows_per_mask:
        source={e:L[:rows_per_mask] for e,L in source.items()}
    polys=Z.create_polys(source)
    rec=[]
    for branch in Z.orbits()[key]["paths"]:
        t=time.monotonic()
        D,S,s,order,fused,stats=cached_branch(polys,branch,normalize=False)
        t1=time.monotonic()
        D0,T,l,order0,fused0,_=Z.compute_branch(polys,branch)
        t2=time.monotonic()
        assert D==D0 and order==order0 and fused==fused0
        n=len(order)+max(s,l)+1
        for c in set(S)|set(T):
            A,B=S.get(c,{}),T.get(c,{})
            for m in set(A)|set(B):
                assert A.get(m,P()).left_shift(max(s,l)-s).truncate(n)==B.get(m,P()).left_shift(max(s,l)-l).truncate(n),(key,c,m)
        print("cache verified",key,branch.get("knots"),stats,round(t1-t,3),round(t2-t1,3),flush=True)
        rec.append(dict(knots=branch.get("knots",[]),stats=stats,through=n-1))
    return dict(key=key,rows_per_mask=rows_per_mask,checks=rec)


if __name__=="__main__":
    import sys
    check(*map(int,sys.argv[1:]))
