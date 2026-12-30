"""All RR mask-3 x^0 groups. Group by the detector/energy relabeling orbits.
The v3 gamma prefactor times falling exponent is exactly (-1)^k/k!.
"""
from collections import Counter,defaultdict
from functools import lru_cache
from math import prod,factorial
from pathlib import Path
import json,os,time,sys,gc
import sympy as sy
import v20rthree as R
import v20rhard_batch as O
import v20rhard_fast as F
from v20rhard_tidy import tidy

E,Q,P=R.E,R.Q,R.Poly


@lru_cache(None)
def orbits():
    tab=R.plans()
    rep=defaultdict(list)
    for i,o in tab.items():
        rep[O.reduced(tuple(o["reduced"]))[0]].append(int(i))
    out={}
    for ids in rep.values():
        cost,i=min((sum(p["cost"] for p in tab[str(i)]["paths"]),i) for i in ids)
        base=E.compressed(tab[str(i)]["reduced"])
        members={}
        for j in ids:
            h=tab[str(j)]
            e,p=min((O.permute(h["masks"],v),v) for v in O.PERMS
                 if E.compressed(O.permute(h["reduced"],v))==base)
            members[j]=e,p
        out[min(ids)]=dict(seed=i,cost=cost,paths=tab[str(i)]["paths"],members=members)
    return out


def prepare(keys):
    orb=orbits()
    which={i:k for k in keys for i in orb[k]["members"]}
    tab=defaultdict(lambda:defaultdict(list))
    info=defaultdict(list)
    if not which:
        return tab,info
    for i,e,L in E.data(which):
        key=which[i]
        e1,p=orb[key]["members"][i]
        k=e.count(3)
        assert e1==O.permute(e,p)
        pos=O.positions(p)
        cnt=Counter()
        for c,j,m,a,b in L:
            if int(m[0])<=k:
                cnt[c]+=1
                tab[key][e1].append((c,j,tuple(int(m[r]) for r in pos),a,b))
        info[key].append(dict(i=i,masks=e,p=p,records=len(L),used=dict(cnt)))
    return tab,info


def source(ext,rows):
    """Specialize x^0, absorbing all sigma_01 powers before all other derivatives."""
    e=tuple(j for j in ext if j!=3)
    k=ext.count(3)
    norm=prod(factorial(j-1) for j in Counter(e).values())
    A,B,D,V=E.scaled(e,4,True)
    g=E.ring().gens()
    b=g[-1]
    zero,one=E.ring().constant(0),E.ring().constant(1)
    fixed=defaultdict(lambda:zero)
    for c,j,m,p,q in rows:
        z=k-m[0]
        assert 0<=z<=2
        # (d/dsigma01)^m0 V^k -> k!/(k-m0)! * (R^2 D)^m0 V^(k-m0).
        w=Q((-1)**(k+sum(m))*prod(map(factorial,m[1:]))*p,q*factorial(z)*norm)
        fixed[c,z,(0,)+m[1:]]+=w*b**j

    @lru_cache(None)
    def dv(m,z):
        if z==0:
            return zero if any(m) else one
        if z==1:
            return V.get(m,zero)
        return sum((V[t]*V[E.sub(m,t)] for t in E.parts(m)
                    if t in V and E.sub(m,t) in V),zero)

    @lru_cache(None)
    def dd(m,l):
        if not l:
            return zero if any(m) else one
        if l==1:
            return D.get(m,zero) if any(m) else zero
        return sum((D[t]*dd(E.sub(m,t),l-1) for t in E.parts(m) if t in D and any(t)),zero)

    @lru_cache(None)
    def attach(m,z):
        i,j=sum(m[1:4]),sum(m[4:7])
        q=(0,)*7+m[7:]
        p=prod((A[tuple(int(u==w) for w in range(10))]**m[u] for u in [1,2,3] if m[u]),start=one)
        p*=prod((B[tuple(int(u==w) for w in range(10))]**m[u] for u in [4,5,6] if m[u]),start=one)
        p*=Q(1,prod(map(factorial,m[1:7])))
        p*=prod((-3-2*b-h for t in (i,j) for h in range(t)),start=one)
        ans=[]
        for l in range((sum(q)+1)//2,sum(q)+1):
            v=dd(q,l)
            if v:
                ans.append((i+3,j+3,1+z+l,p*v*prod((-1-z-b-h for h in range(l)),start=one)*Q(1,factorial(l))))
        return ans

    sums=defaultdict(lambda:zero)
    for (c,z,m),p in fixed.items():
        if not p:
            continue
        for q in (E.parts(m) if z else [E.ZERO]):
            v=dv(q,z)
            if v:
                for i,j,l,w in attach(E.sub(m,q),z):
                    if A[E.ZERO]==B[E.ZERO]:
                        i,j=i+j-3,3
                    sums[c,z,i,j,l]+=p*w*v
    dv.cache_clear();dd.cache_clear();attach.cache_clear()
    factors=[A[E.ZERO],B[E.ZERO],D[E.ZERO],1+g[0]+g[1]]
    return factors,{key:u for key,u in sums.items() if u}


def peel(factors,sums):
    """Remove globally divisible denominator factors before monomial enumeration."""
    S=defaultdict(lambda:E.ring().constant(0))
    for (c,z,a,b,d),p in sums.items():
        if not p:
            continue
        w=[a,b,d,2*z]
        for i,f in enumerate(factors):
            while w[i]>0 and not p%f:
                p=p//f
                w[i]-=1
        # A and B have integer parts >=1 in the input. Negative ones are
        # allowed in analytic Gamma continuation; denominators use slope 2.
        S[c,w[3],w[0],w[1],w[2]]+=p
    return S


def rows_poly(sums):
    for (c,h,a,b,d),f in sums.items():
        if not f:
            continue
        prev=None
        val=[]
        for m,p in f.terms():
            if prev is not None and m[:-1]!=prev:
                yield c,h,a,b,d,prev,P(val)
                val=[]
            prev=m[:-1]
            j=int(m[-1])
            if j>=len(val):
                val.extend([0]*(j+1-len(val)))
            val[j]=p
        if prev is not None:
            yield c,h,a,b,d,prev,P(val)


def create_polys(raw):
    generated={}
    for ext,rows in raw.items():
        e=tuple(h for h in ext if h!=3)
        factors,sums=source(ext,rows)
        block=generated.setdefault(e,defaultdict(lambda:E.ring().constant(0)))
        for term,poly in peel(factors,sums).items():
            block[term]+=poly
    return generated


def compute_branch(polys,branch,show=False):
    knot=tuple(branch.get("knots",()))
    D=None
    terms=[]
    smax=0
    stats=[]
    for e,S in polys.items():
        obj=R.K.Folded(e,knot) if knot else E.Ordinary(e)
        if D is None:
            D=obj.D
        assert D==obj.D
        L=2+len(set(e))
        unit=(obj.units if knot else obj.unit)[0]
        tabs=defaultdict(dict)
        for c,h,a,b,d,m,p in rows_poly(S):
            tabs[c,h][(a,b,d),tuple(map(int,m[:L]))]=p
        stats.append(dict(masks=e,monomials=sum(map(len,tabs.values()))))
        for (c,h),T in tabs.items():
            H,s=obj.expression(T)
            if H:
                smax=max(smax,s)
                terms.append((c,s,E.power(unit,-h),H))
    allrows=defaultdict(lambda:defaultdict(P))
    for c,s,(f,v),H in terms:
        for m,q in H.items():
            allrows[c][E.plus(m,v)]+=q.left_shift(smax-s)*f
    S={c:{m:q for m,q in B.items() if q} for c,B in allrows.items()}
    return D,S,smax,tuple(branch["order"]),bool(knot and obj.fused),stats


def path(key):
    if key==58 and os.environ.get("V20RTHREE_COLOUR"):
        c=int(os.environ["V20RTHREE_COLOUR"])
        assert c in (1,6)
        if os.environ.get("V20RTHREE_TIP"):
            assert c==1
            return R.results.parent/"build"/"v20rthree_tip_58_1.json"
        return R.results.parent/"build"/f"v20rthree_colour_58_{c}.json"
    return R.results/f"v20rthree_zero_{key:03d}.json"


def current(key):
    p=path(key)
    if p.exists():
        obj=json.loads(p.read_bytes())
        # Schema 2 predates the merge of different k with identical reduced
        # masks. It is valid only on orbits where that map was one-to-one.
        full={e for e,p in orbits()[key]["members"].values()}
        if obj.get("schema")==3 or (obj.get("schema")==2 and
                len(full)==len({tuple(x for x in e if x!=3) for e in full})):
            return obj
    return None


def save(p,obj):
    part=p.with_suffix(".part")
    part.write_text(json.dumps(obj,separators=(",",":"))+"\n",encoding="utf8")
    os.replace(part,p)


def choose_order(key,branch):
    # Same root counts and positive alphabet as r,w,h,s. The common
    # mass h gives the simple first resultant w*R.
    if key==159 and tuple(branch.get("knots",()))==(13,23):
        return (4,5,2,3,1,0)
    if key==58:
        return (4,2,5,3,1,0)
    if key==131 and "pair" not in branch:
        return (2,5,3,6,4,1,0)
    # The Schwinger ratio has root difference equal to a single
    # spectator pair sum times one nonnegative mass.
    if key in (105,107,155) and branch.get("cost")==16:
        return (4,)+tuple(i for i in branch["order"] if i!=4)
    return tuple(branch["order"])


def compute(key,raw,info,show=False):
    if key in (58,131,159):
        from v20rthree_isolate import run
        run(key)
        return current(key)
    from v20rthree_push import cached_branch,fast_step
    from v20rthree_adj import plan_paths,audit
    R.ctx.cap=max(R.ctx.cap,15)
    plan=orbits()[key]
    p=path(key)
    result=current(key)
    if result is not None:
        if result["complete"]:
            return result
    else:
        result=dict(schema=3,key=key,seed=plan["seed"],members=info,branches=[],b={},complete=False,seconds=0.)
    t=time.monotonic()
    table=create_polys(raw)
    if show:
        print("source",key,sum(len(p) for S in table.values() for p in S.values()),round(time.monotonic()-t,2),flush=True)
    paths=plan_paths(key,result)
    for num,branch in enumerate(paths):
        if num<len(result["branches"]):
            continue
        if table is None:
            table=create_polys(raw)
        D,S,s,order,fused,stats=cached_branch(table,branch,show)
        order=choose_order(key,branch)
        if num+1==len(paths) or F._process.memory_info().rss>(225<<20):
            table=None
            gc.collect()
        extra={}
        if "pair" in branch:
            extra=dict(pair=branch["pair"],endpoint=branch["endpoint"],audit=audit(D,S,order))
        if key==23:
            from v20rthree_joint import strip
            D,S,s,order,fused=strip(D,S,s,order,fused)
            extra=dict(decoupled=True,audit=audit(D,S,order))
        if show:
            print("branch",key,num,stats,[len(t) for t in S.values()],round(time.monotonic()-t,2),flush=True)
        if sum(map(len,S.values()))>80000 and len(order)>=4:
            chunks=[[c]for c in sorted(S)]
        elif sum(map(len,S.values()))>40000 and len(S)>2:
            chunks=[sorted(S)[j:j+2]for j in range(0,len(S),2)]
        else:
            chunks=[sorted(S)]
        part=result.setdefault("partial",dict(done=[],profile=[]))
        for cols in chunks:
            sub={c:S.pop(c)for c in cols if c not in part["done"]}
            if not sub:
                continue
            val,layer=F.cautious(D,sub,s,order,fused,show,fast_step)
            for c,d in val.items():
                dest=result["b"].setdefault(str(c),{})
                for j,q in d.items():
                    dest[str(j)]=str(sy.expand(q+sy.sympify(dest.get(str(j),"0"))))
            part["done"].extend(sub)
            part["profile"].extend(layer)
            del sub
            if len(chunks)>1:
                result["seconds"]=round(result["seconds"]+time.monotonic()-t,3)
                t=time.monotonic()
                save(p,result)
                print("colour checkpoint",key,num,part["done"],flush=True)
        profile=result.pop("partial")["profile"]
        del S
        result["branches"].append(dict(knots=branch.get("knots",()),order=order,
                                       shifts=s,profile=profile,stats=stats,**extra))
        result["complete"]=len(result["branches"])==len(paths)
        result["seconds"]=round(result["seconds"]+time.monotonic()-t,3)
        t=time.monotonic()
        save(p,result)
        if len(paths)>1:
            print("branch checkpoint",key,num,result["seconds"],flush=True)
    return result


def batch(keys=None,show=False):
    plans=orbits()
    if keys is None:
        keys=sorted(plans,key=lambda i:(plans[i]["cost"],len(plans[i]["members"]),i))
    keys=[i for i in keys if not (current(i) or {}).get("complete")]
    raw,meta=prepare(keys)
    print("pending",len(keys),sum(len(t)for t in meta.values()),flush=True)
    t=time.monotonic()
    failed=[]
    for key in keys:
        try:
            result=compute(key,raw.pop(key),meta[key],show)
        except F.DenseStage as exc:
            print("deferred dense",key,exc,flush=True)
            failed.append(key)
            O.cacheclear();gc.collect()
            continue
        print("orbit",key,len(result["members"]),result["seconds"],round(time.monotonic()-t,2),flush=True)
        O.cacheclear();gc.collect()
    if failed:
        raise ArithmeticError(("pending",failed))


if __name__=="__main__":
    batch([int(i) for i in sys.argv[1:]] or None,show=bool(sys.argv[1:]))
