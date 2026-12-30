"""Residue summation using a d-dimensional generic slice and exact beta moments."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(875)
from v20backfan_samejet import *
from v20backgamma import factor_prim,matrix,beta_chain
from v20backweight import independent
from v20sector import full
from random import Random
from flint import fmpq_mat
from v20input import colors
from itertools import groupby
from math import factorial
from functools import lru_cache

one=P([1]);var=P([0,1])
def readjets(d0=4,d1=5,lo=0,hi=541):
    return map(json.loads,gzip.open(results/f'v20backfan_samejet_{d0}_{d1}_{lo}_{hi}.jsonl.gz'))
def geom():
    return map(json.loads,gzip.open(results/'v20backfan_samegeom.jsonl.gz'))
@lru_cache(None)
def slice0(n,d,seed):
    rng=Random(seed+1234567*n)
    return fmpq_mat([[rng.randint(-10007,10007) for _ in range(d)]for j in range(n)])
def projection(V,S,T,d,seed):
    ids=independent(V,d)
    M=fmpq_mat(V.tolist());B=fmpq_mat([[a,b]for a,b in zip(S,T)])
    A=fmpq_mat([V[j].tolist() for j in ids]);C=fmpq_mat([[S[j],T[j]]for j in ids])
    R=slice0(V.shape[1],d,seed)
    x=R*(A*R).solve(-C)
    assert M*x+B==fmpq_mat(len(V),2)
    return [P([x[j,0],x[j,1]])for j in range(V.shape[1])]
def numerator(P0,d,V,S,T,cols):
    # A local pulling triangulation needs no enumeration of top-dimensional cones.
    def pieces():
        if len(V)==d:
            yield list(range(d));return
        F=Faces(V,P0)
        tests=set()
        for j in bits(F.all):
            t=sum(1<<i for i,z in enumerate(F.A)if z>>j&1)
            if t:tests.add(t)
        def rec(mask,h):
            if mask.bit_count()==h:
                yield list(bits(mask));return
            p=mask&-mask
            g=full((mask&t for t in tests if not t&p),h-1)
            assert g
            for t in g:
                for v in rec(t,h-1):yield [p.bit_length()-1]+v
        yield from rec((1<<len(V))-1,d)
        F.closure.cache_clear()
    pivot=[i for i in range(V.shape[1]) if i not in cols]
    fac=[P([s,t])for s,t in zip(S,T)]
    r=P([]);q=prod(fac,start=one)
    for j in pieces():
        z=abs(int(fmpz_mat(V[j][:,pivot].tolist()).det()))
        assert z
        r+=z*prod((f for k,f in enumerate(fac)if k not in j),start=one)
    return r,q

@lru_cache(8192)
def chain0(k,polys):
    R=ctx.get(tuple('t'+str(j)for j in range(k)))
    A=[R.from_dict({m:Q(p,q)for m,p,q in h})for h in polys]
    if not A:return None
    chain=beta_chain(A)
    if chain is None and k<=4:chain=beta_chain(A,2)
    if chain is None:return None
    w,C=chain;X,sign=matrix(w,C)
    return w,X.tolist(),sign
def primitives0(P0,n,E):
    sb,st=units(E)
    rates=[P([])for i in range(n)];factors={};q=defaultdict(lambda:P([]))
    for a,s,t in zip(P0,sb,st):
        c,mon,h=factor_prim(a)
        assert c==1,(a,c)
        x=P([s,t])
        rates=[u+x*m for u,m in zip(rates,mon)]
        for k,(p,v)in h.items():factors[k]=p;q[k]+=v*x
    keys=tuple(sorted(factors))
    H=tuple(tuple((tuple(m),x,y)for m,x,y in poly(factors[k]))for k in keys)
    return keys,H,rates+[q[k]for k in keys]

def ynums(R,rows,keys,X,w):
    out=defaultdict(Q)
    for k,c,b,t,f,den in rows:
        a,mon,h=factor_prim(readpoly(R,den))
        assert not set(h)-set(keys)
        p0=tuple(-i for i in mon)+tuple(-h[u][1]if u in h else 0 for u in keys)
        dx=[sum(j*y for j,y in zip(v,p0))for v in X]
        for m,p,q in f:
            r=tuple(u+sum(j*y for j,y in zip(v,m))for v,u in zip(X,dx))
            if w!=1:
                assert all(j%w==0 for j in r)
                r=tuple(j//w for j in r)
            out[k,c,b,t,r]+=Q(p,q*w)/a
    return [(k,c,b,t,r,v)for (k,c,b,t,r),v in out.items()if v]
def quotient(f,g):
    d=next(j for j,z in enumerate(g.coeffs())if z)
    out=[]
    for j in range(d+1):
        out.append((f[j]-sum(out[j-i]*g[d+i]for i in range(1,j+1)))/g[d])
    return [(j-d,w)for j,w in enumerate(out)if w]
def gamma_units(L,h):
    # Each entry is the coefficient polynomial multiplying the named transcendental.
    r=[{'1':one},{}, {}, {}, {}]
    if h>=2:r[2]['z2']=sum(((x*x if j%3!=2 else -x*x)for j,x in enumerate(L)),P([]))/2
    if h>=3:r[3]['z3']=sum(((-x**3 if j%3!=2 else x**3)for j,x in enumerate(L)),P([]))/3
    if h>=4:r[4]['z22']=sum(((x**4 if j%3!=2 else -x**4)for j,x in enumerate(L)),P([]))/10+r[2]['z2']**2/2
    assert h<=4
    return r
def beta_series(nums,L,sign,b,weight):
    j0=b-sum(s for j,s in zip(nums,sign)if j<=0)
    if j0>0:return ()
    v=[P([weight])]+[P([])for _ in range(-j0)]
    # Common denominator of the gamma poles is the product of all + slopes.
    z=one
    for i,(n,s,u)in enumerate(zip(nums,sign,L)):
        if s>0 and n>0 or s<0 and n<=0:z=z*u
        if n>0:indices=range(1,n);order=s
        else:indices=range(n,0);order=-s
        for j in indices:
            if order>0:
                for a in range(-j0,0,-1):v[a]=v[a]*j+v[a-1]*u
                v[0]*=j
            else:
                v[0]/=j
                for a in range(1,1-j0):v[a]=(v[a]-v[a-1]*u)/j
    return [(j+j0,x*z)for j,x in enumerate(v)if x and z]
def evalface(item,base0,V,S,T,seeds,check=False):
    i,r,d,cols,t,rows=item
    R=ctx.get(tuple('t'+str(j)for j in range(len(cols))))
    init=[readpoly(R,x)for x in t]
    E=(0,)*(len(t)-3)
    keys,H,slopes=primitives0(init,len(cols),E)
    if cols:
        chain=chain0(len(cols),H)
        if not chain:return None
        w,X,sign=chain
    else:w,X,sign=1,[],()
    Y=ynums(R,rows,keys,X,w)
    V=V[r];S=[S[j]for j in r];T=[T[j]for j in r]
    u,v=numerator(base0,d,V,S,T,cols)
    out=[]
    for seed in seeds:
        h=projection(V,S,T,d,seed)if cols else []
        a=[x+P([1,1])+h[cols[j]]if j<len(cols)and cols[j]<3 else (x+h[cols[j]]if j<len(cols)else x)for j,x in enumerate(slopes)]
        L=[sum((x*n for x,n in zip(a,r0)if n),P([]))/w for r0 in X]
        g=prod((x for x,s in zip(L,sign)if s>0),start=one)
        assert g,(i,r,L)
        tab=defaultdict(lambda:P([]))
        for k,c,b,t,nums,coef in Y:
            for e,f in beta_series(nums,L,sign,b,coef):tab[k,c,e]+=f*var**t
        fmin=min([e for (_,_,e),f in tab.items()if f]or[0])
        assert fmin>=d-5,(i,r,d,fmin)
        G=gamma_units(L,-fmin)
        ans=defaultdict(Q)
        for (k,c,e),f in tab.items():
            if not f:continue
            for j,H0 in enumerate(G[:1-e]):
                for tag,a in H0.items():
                    for p,y in quotient(f*a*u,g*v):ans[k,c,e+j-d,p,tag]+=y
        out.append({k:v for k,v in ans.items()if v})
    return out
def run(d0=4,d1=5,lo=0,hi=541,seeds=(11,137)):
    t=time.perf_counter();done=Counter();miss=[];diff=[];total=[defaultdict(Q)for _ in seeds]
    src=geom();g=-1
    for i,seq in groupby(readjets(d0,d1,lo,hi),lambda x:x[0]):
        while g<i:g,V,S,T,_,_=next(src)
        assert g==i
        V=np.array(V,dtype=np.int64)
        # Only needed for non-simplicial cones. Read the Schwinger masks lazily.
        if i==lo or 'indices'not in locals():
            indices=[(A,E)for i0,A,E,q in load()]
        P0=build(*indices[i])
        part=[defaultdict(Q)for _ in seeds]
        for item in seq:
            i,r,d,cols,t0,rows=item
            try:z=evalface(item,P0,V,S,T,seeds)
            except Exception:print('failure',i,r,d,cols,flush=True);raise
            if z is None:
                miss.append([i,r,d]);continue
            done[d,len(cols)]+=1
            for j,y in enumerate(z):
                for key,v in y.items():part[j][d,*key]+=v
        p0={k:v for k,v in part[0].items()if v}
        for j,p in enumerate(part):
            if any((d,*q)not in p0 or p0[d,*q]!=v for (d,*q),v in p.items()if v)or any(p[k]!=v for k,v in p0.items()):diff.append([i,j])
            for key,val in p.items():total[j][key]+=val
        if i%40==0:print(i,done,len(miss),len(diff),round(time.perf_counter()-t,2),flush=True)
    data=[[[*k,str(v)]for k,v in sorted(y.items())if v]for y in total]
    print('done',done,len(miss),len(diff),round(time.perf_counter()-t,2),flush=True)
    result=dict(seeds=seeds,rows=data,miss=miss,diff=diff)
    (results/f'v20backfan_samebeta_{d0}_{d1}_{lo}_{hi}.json').write_text(json.dumps(result,indent=1)+'\n',encoding='utf8')
    return result
if __name__=='__main__':run(*map(int,sys.argv[1:]))
