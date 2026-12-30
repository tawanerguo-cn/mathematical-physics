"""Unexpanded rational coefficients for all connected large RV topologies."""
from v20vvbulk_cube import *
from v20vvbulk_fan import tight
from math import comb
path=root/'results/v20vvbulk_atlas.json.gz'
paired={(1,1,1),(1,2,1)}
@cache
def descend(E):
    n=6
    todo={(E,(0,)*n):Poly([1])}
    m=0;out=[]
    while todo:
        nxt=defaultdict(Poly)
        for (t,p),v in todo.items():
            if not v:continue
            out.append((m,t,p,v))
            e,*B=t
            if e:nxt[(e-1,*B),p]+=v*e*Poly([e+1+sum(B),1])/(m+1)
            for j,(a,b)in enumerate(edges):
                if B[a] and B[b]:
                    h=B.copy();h[a]-=1;h[b]-=1;r=list(p);r[j]+=1
                    nxt[(e,*h),tuple(r)]+=v*B[a]*B[b]/(m+1)
        todo=nxt;m+=1
    return out
@cache
def rawperm(inv):
    return next(p for p in permutations(range(4))if tuple(mapperm(p).index(i)for i in range(10))==inv)
@cache
def mapped(h):
    p=rawperm(h)
    return tuple(p.index(i)for i in range(4))
def raw_table():
    data=defaultdict(Poly);ids=defaultdict(list)
    for src,i,col,ext,M,tt,k,scale in connected():
        k=min(k,k[::-1])
        if k not in family:continue
        ids[k].append((src,i,col))
        h,rev=assignments(M,k)[0]
        inv=mapped(h);delta=tuple(ext.count(masks[j])for j in h)
        c=labels.index(col)
        coeff=defaultdict(Q)
        for entry in tt:
            if len(entry)==4:p,q,d,v=entry
            else:p,q,d,*v=entry
            e=tuple((v[h[j]]if j<6 else 0)-delta[j]for j in range(10))
            E=(v[6],*(v[7+r]for r in inv))
            coeff[e,E,d]+=Q(p,q)
        for (e,E,d),w in coeff.items():
            if w:data[k,c,rev,e,E]+=w*scale*Poly([4,2])**d/4
    return ids,{k:v for k,v in data.items()if v}
def atlas(raw):
    out=defaultdict(Poly)
    for (k,c,rev,p,E),v in raw.items():
        for m,t,q,y in descend(E):
            w=tuple(p[j]+q[j]if j<6 else p[j]for j in range(10))
            out[k,c,rev,w,t,m]+=v*y
    return {key:v*fac(len(key[0])+1,key[5],0)for key,v in out.items()if v}
def write():
    t=time.time();ids,raw=raw_table()
    print('raw',len(raw),time.time()-t,flush=True)
    terms=atlas(raw)
    assert sum(map(len,ids.values()))==722
    print('descended',len(terms),time.time()-t,flush=True)
    with gzip.open(path,'wt',encoding='utf-8')as f:
        json.dump(dict(ids={name(k):v for k,v in ids.items()},terms=[(*key,list(map(str,v.coeffs())))for key,v in sorted(terms.items())]),f)
    print(Counter(k for k,c,r,p,t,m in terms),flush=True)
def readatlas(only=None):
    with gzip.open(path,'rt',encoding='utf-8')as f:
        return {(tuple(k),c,rev,tuple(p),tuple(t),m):Poly(list(map(Q,w)))
                for k,c,rev,p,t,m,w in json.load(f)['terms']if only is None or tuple(k)==only}

@cache
def beta_factor(i,j,u,stop):
    """B(2+i-u+b,2+j-u+b) / (Gamma(1+b)^2/Gamma(1+2b)) * b."""
    b=Poly([0,1]);p=b;q=Poly([1])
    for g in (2+i-u,2+j-u):
        assert g>=0
        if g==0:q*=b
        for x in range(1,g):p*=x+b
    v=4+i+j-2*u
    if v==0:p*=2*b
    for x in range(1,v):q*=x+2*b
    while not q[0]:
        assert not p[0]
        p=p.right_shift(1);q=q.right_shift(1)
    coeff=[]
    for n in range(stop+1):
        coeff.append((p[n]-sum(coeff[h]*q[n-h]for h in range(n)))/q[0])
    return Poly(coeff)
def LUV(M,a,x):
    C=[sum(d for d,m in zip(a,M)if m>>i&1)for i in range(4)]
    U=sum(C[i]*C[j]*s for (i,j),s in zip(edges,x))
    V=[-sum(x[j]*C[l+r-i]for j,(l,r)in enumerate(edges)if i in (l,r))for i in range(4)]
    return U,*V
def tau_coeff(M,a,x,E):
    """Bernstein expansion in tau, returned as ordinary coefficients of t=tau/(1-tau)."""
    L=LUV(M,(*a[:2],0,0),x);R=LUV(M,(0,0,*a[2:]),x)
    C=LUV(M,a,x)
    U=Poly([R[0],C[0]-L[0]-R[0],L[0]])
    p=U**E[0]
    for i,t in enumerate(E[1:],1):
        if t:p*=Poly([R[i],L[i]])**t
    return p,2*E[0]+sum(E[1:])
def integrand(k,data,e,a,stop=8,at_b=None):
    """Exact rational b-polynomial at rational masses and alpha ratios.

    e has 10 entries in canonical labeling, a is normalized globally, or within
    each pair for the two beta-reduced boxes. The chart Jacobian, F^b, Delta^b,
    Gamma functions and explicit b^(-1 - paired) are outside.
    """
    K=chain(k);N=len(K)
    F=sum(a[i]*a[j]*(e[masks.index(r)]if r!=15 else 1)
          for i,j in combinations(range(N),2)for r in [K[i]^K[j]] if r.bit_count()>=2)
    out=defaultdict(Poly if at_b is None else Q)
    for h,mirror in assignments(K,k):
        p=rawperm(h)
        y=[e[t]for t in mapperm(p)]
        @cache
        def mass_term(z):
            return prod(t**s for t,s in zip(y,z)if s)
        @cache
        def loop_term(rev,E,m):
            M=reflect(K)if rev else K
            alpha=a[::-1]if mirror!=rev else a
            u=N-2-m
            if k not in paired:
                return prod(v**j for v,j in zip(LUV(M,alpha,y),E)if j)*F**(-u)
            P,r=tau_coeff(M,alpha,y,E)
            if at_b is not None:
                # At a positive integer, b times the reduced Beta factor is exact.
                b=at_b
                return sum(
                    w*Q(b*factorial(2*b)*factorial(1+i-u+b)*factorial(1+r-i-u+b),
                        factorial(b)**2*factorial(3+r-2*u+2*b))
                    for i,w in enumerate(P.coeffs())if w)*F**(-u)
            return sum((w*beta_factor(i,r-i,u,stop)for i,w in enumerate(P.coeffs())if w),Poly([]))*F**(-u)
        for (kind,c,rev,z,E,m),w in data.items():
            if k==kind:out[c]+=mass_term(z)*loop_term(rev,E,m)*(w if at_b is None else w(at_b))
    if at_b is not None:return F,{labels[c]:v for c,v in out.items()}
    return F,{labels[c]:Poly([v[j] for j in range(stop+1)])for c,v in out.items()}
if __name__=='__main__':write()
