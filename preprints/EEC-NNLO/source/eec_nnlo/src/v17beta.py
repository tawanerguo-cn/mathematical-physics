"""Exact torus integration. Keep angular Euler variable until the last step."""
from v17face import *
def layers(f,w,j,Y):
    T=defaultdict(dict)
    for a,c in f.terms():
        a=tuple(map(int,a));d=sum(i*k for i,k in zip(a,w))
        T[d][a[:j]+a[j+1:]]=c
    return {d:Y.from_dict(t)for d,t in T.items()}
@lru_cache(None)
def dirs(n,y,m):
    a=[]
    for w in product(range(-m,m+1),repeat=n):
        if not any(w)or (y>=0 and w[y]):continue
        if next(i for i in w if i<0 or i>0)<0:continue
        a.append(w)
    return np.array(sorted(a,key=lambda w:sum(map(abs,w))))
def step(N,F,y):
    X=N.context();n=len(X.gens())-1
    for m in (1,2):
        W=dirs(n,y,m)
        if not len(W):return
        A=[W@np.array(supp(u)).T for u,i in F]
        rng=np.stack([np.ptp(a,axis=1)for a in A],axis=1)
        idx=np.where(rng.sum(1)==1)[0]
        if len(idx):
            t=idx[0];w=tuple(map(int,W[t]));k=int(rng[t].argmax())
            break
    else:return
    j=next(i for i,u in enumerate(w)if u)
    Y=ctx.get(tuple('t'+str(i)for i in range(n-1))+('z',))
    T=layers(N,w,j,Y);fac=[];base=0
    for i,(f,q)in enumerate(F):
        v=layers(f,w,j,Y);r=min(v);base+=q*r
        if i==k:a,b,p=v[r],v[r+1],q
        else:fac.append((v[r],q))
    lo,hi=min(T)-base,max(T)-base
    assert 0<lo<=hi<p,(N,F,lo,hi,p)
    fac.extend([(a,p-lo),(b,hi)])
    H=Y.constant(0)
    for l,P in T.items():
        i=l-base
        H+=Q(abs(w[j])*factorial(i-1)*factorial(p-i-1),factorial(p-1))*P*a**(i-lo)*b**(hi-i)
    if not H:return 0
    return (*reduce_frac(H,fac),y-int(0<=j<y))
def process(row):
    e,ids,free,M=row
    X=ctx.get(tuple('t'+str(i)for i in range(len(free)))+('z',))
    out={}
    for c,(N,D)in M.items():
        P=unpack(X,N);F=[(unpack(X,f),q)for f,q in D]
        y=free.index(2)if 2 in free else -1
        v=None
        while len(P.context().gens())>2:
            v=step(P,F,y)
            if not v:break
            P,F,y=v
        if v!=0:out[c]=[pack(P),[[pack(f),q]for f,q in F],y]
    return [e,ids,out]
def run(label=''):
    data=json.load(gzip.open(root/('results/v17'+(label or 'res')+'.json.gz')))
    jobs=[(e,ids,free,M)for e,L in data for ids,free,M in L if M]
    with Pool(4)as pool:out=list(pool.imap(process,jobs))
    print(len(jobs),Counter((len(ids),len(N[0][0])-1,y)for e,ids,M in out for N,D,y in M.values()))
    with gzip.open(root/('results/v17'+label+'beta.json.gz'),'wt')as f:json.dump(out,f)
if __name__=='__main__':run(*sys.argv[1:])
