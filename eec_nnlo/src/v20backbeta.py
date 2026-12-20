from v20backjet import *
import itertools
from v20backweight import projection,coeff,weight,partial

def answers(d=5,rg=None):
    if d==6:
        yield from json.loads(gzip.decompress((results/f'v20backjet_0_5_{d}_{d}_0_630.json.gz').read_bytes()))['rows']
    else:
        for lo,hi in (rg or ((0,330),(330,470),(470,630))):
            with gzip.open(results/f'v20backjet_0_5_{d}_{d}_{lo}_{hi}.jsonl.gz','rb')as stream:
                for l in stream:yield json.loads(l)

def typ(A):
    return tuple(sorted(len(f)for f,n in A.factor()[1]if len(f)>1))
def compact(A):
    return tuple(tuple(tuple(v) for v in sorted(map(tuple,p.keys())))for p in A)
def init(x):
    R=Ctx.get(tuple('t'+str(i)for i in range(len(x['cols']))))
    return R,[readpoly(R,l)for l in x['init']]

# Translating a Laurent monomial sets an arbitrary exponent in each remaining variable.
# Represent linear forms as tuples of integer coefficients on those exponents and
# on the powers of the (possibly reducible) input polynomials.
def scale(x,a):return tuple(a*j for j in x)
def axpy(x,y,a=1):
    if a==1:return plus(x,y)
    if a==-1:return minus(x,y)
    return tuple(i+a*j for i,j in zip(x,y))
def fuse(A):
    """Factor out leading monomials, normalize leading constants, collect common factors."""
    out={}
    for p,v in A:
        if not any(v):continue
        c,t=p.factor()
        if c!=1:return None
        for r,j in t:
            k=str(r)
            if k in out:out[k]=r,axpy(out[k][1],v,j)
            else:out[k]=r,scale(v,j)
    return [(p,v)for p,v in out.values()if any(v)]
def fixed_groups(A):
    c=fuse(A)
    if c is None:raise ValueError(A)
    return c

@lru_cache(None)
def choices(k,n):
    rows=[q for q in itertools.product(range(-n,n+1),repeat=k)
             if 1 in tuple(map(abs,q))and next((i for i in q if i),1)>0]
    return sorted(rows,key=lambda r:(sum(map(abs,r)),max(map(abs,r))))
def beta_chain(polys,nmax=1):
    """Output the entire list of beta arguments as linear forms. Exact or None."""
    ring=polys[0].context()
    k=ring.nvars();nu=k+len(polys);unit=np.identity(nu,dtype=int).tolist()
    p0=list(zip(list(ring.gens())+list(polys),map(tuple,unit)))
    seen=set()
    def rec(entries,d):
        if not d:
            return (1,()) if all(p==1 for p,v in entries)else None
        A=fuse(entries)
        if A is None:return None
        key=tuple(sorted(str(p)for p,v in A))
        if key in seen:return None
        seen.add(key)
        tabs=[[(tokey(m),int(c))for m,c in p.terms()]for p,v in A]
        dirs=choices(d,nmax)
        acceptable=[]
        V=np.array(dirs,dtype=np.int64)
        scales=np.array([np.ptp(V@np.array([m for m,c in tab]).T,axis=1)for tab in tabs]).T
        for h in np.flatnonzero(np.sum(scales!=0,axis=1)==1):
            i=int(np.argmax(scales[h]));q=dirs[h]
            pd=sorted(set(sum(x*y for x,y in zip(q,m))for m,c in tabs[i]))
            if len(pd)==2:
                acceptable.append((pd[1]-pd[0],len(tabs[i]),sum(map(abs,q)),i,q))
        if not acceptable:return None
        target=Ctx.get(tuple('u'+str(i)for i in range(d-1)))if d>1 else None
        for width,_,_,piv,q in sorted(acceptable):
            j=next(i for i,g in enumerate(q)if abs(g)==1)
            power=(0,)*nu
            left=[];special=None
            for i,((p,v),tab)in enumerate(zip(A,tabs)):
                mval=[sum(x*y for x,y in zip(q,m))for m,c in tab]
                m0=min(mval)
                power=axpy(power,v,m0)
                T=[{},{}]
                for deg,(m,c)in zip(mval,tab):
                    t=m[:j]+m[j+1:]
                    assert t not in T[int(deg!=m0)]
                    T[int(deg!=m0)][t]=c
                if i==piv:special=T,v
                elif d>1:left.append((target.from_dict(T[0]),v))
                elif T[0]!={():1}:break
            else:
                (u,w),v=special
                if width>1:power=scale(power,Q(1,width))
                cot=scale(plus(power,v),-1)
                if not any(power) or not any(cot):continue
                if d>1:
                    left.append((target.from_dict(u),scale(cot,-1)))
                    left.append((target.from_dict(w),scale(power,-1)))
                elif u!={():1}or w!={():1}:continue
                subchain=rec(left,d-1)
                if subchain is not None:return (width*subchain[0],((power,cot),)+subchain[1])
        return None
    return rec(p0,k)

def head5():
    for lo,hi in ((0,330),(330,470),(470,630)):
        with gzip.open(results/f'v20backjet_0_5_5_5_{lo}_{hi}.jsonl.gz','rb')as stream:
            for l in stream:yield json.loads(l.split(b',"rows":',1)[0]+b'}')
def process():
    ct=Counter();fails={};seen={};skipped=[];t0=time.perf_counter()
    for d,rows in ((6,answers(6)),(5,head5())):
        for j,x in enumerate(rows):
            R,p=init(x)
            key=tuple(str(q) for q in p)
            if key not in seen:
                a=beta_chain(p)
                b=beta_chain([p[0],p[-1]])if a is None else a
                c=beta_chain([p[-1]])if b is None else b
                seen[key]=1 if a is not None else 2 if b is not None else 3 if c is not None else 4
            v=seen[key]
            ct[d,v]+=1
            if v>1:
                fails.setdefault(key,(x['i'],x['r'],v))
                if beta_chain(p,nmax=2) is None:
                    assert d==5
                    skipped.append([x['i'],x['r'],x['order']])
            if j%300==299:print(d,j+1,len(seen),ct,time.perf_counter()-t0,flush=True)
        print(ct,len(fails),time.perf_counter()-t0,flush=True)
    out=[[k,*v]for k,v in fails.items()]
    (results/'v20backbeta_profiles.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
    assert len(skipped)==37
    (results/'v20backbeta_exc.json').write_text(json.dumps(skipped,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':process()
