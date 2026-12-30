"""Rational subtraction directly on the triple residues of the Schwinger fan."""
from v19qaudit import *
def primitive(V,ids,free,widx):
    n=V.shape[1];H=fmpq_mat(np.vstack([V[ids],np.eye(n,dtype=int)[free]]).tolist()).inv()
    p=fmpq_mat([V[widx].tolist()])*H
    j=next(j for j in range(len(free)) if p[0,j+3])
    K=[H[i,j+3]/p[0,j+3]for i in range(n)]
    assert all(sum(r*v for r,v in zip(K,V[i]))==int(i==widx)for i in ids+[widx])
    return K,j,p[0,j+3]
def initial(f,w,h=0):
    D=[(tuple(map(int,m)),v)for m,v in f.terms()]
    S=[sum(i*j for i,j in zip(m,w))for m,v in D];k=min(S)
    return f.context().from_dict({m:v for (m,v),s in zip(D,S)if s==k+h})
def minus(N,D,T,F):
    x=N.context()
    num=N*prod(f**n for f,n in F)-T*prod(f**n for f,n in D)
    if not num:return x.constant(0),[]
    return reduce_frac(num,D+F)

def correction(d,e,ids,free,M):
    V=np.array(d['rays']);m=len(free)
    fixed=[i for i in range(V.shape[1])if i not in free]
    p=list([1,1,2]+[0]*(V.shape[1]-3));facs=[]
    for widx in ids:
        T=[i for i in ids if i!=widx];J,_=gauge(V[T]);K,j,a=primitive(V,T,J,widx)
        p=[x-d['slope'][widx]*y for x,y in zip(p,K)]
    X=ctx.get(tuple('t'+str(i)for i in range(m))+('z',))
    S=V[ids].sum(0)
    for f,g in zip(orig(e),[-3,-4,1,-2]):
        G=initial(f,S);A=defaultdict(int)
        for r,v in G.terms():
            A[tuple(int(r[i])for i in free)+tuple([int(r[-1])])]+=v
        F=X.from_dict(dict(A));c,T=F.factor()
        assert c==1 or c==-1
        for a,b in T:facs.append([pack(a),int(b*g)])
    for j in ids:
        assert not sum(v*int(u)for v,u in zip(p,V[j]))+sum(g*int((P@V[j]).min())for P,g in zip(arr(e),[-3,-4,1,-2]))
    return [list(map(str,(p[i]for i in free))),facs]
@lru_cache(None)
def orig(e):return factors(e,False)

@lru_cache(None)
def arr(e):return [np.array(supp(f))for f in orig(e)]
def run():
    D={tuple(d['masks']):d for d in json.load(open(root/'results/v16all.json'))}
    out=[];counts=Counter()
    for e,S in json.load(gzip.open(root/'results/v17res.json.gz')):
        for ids,free,M in S:
            if not M:continue
            p,F=correction(D[tuple(e)],tuple(e),ids,free,M)
            out.append([e,ids,free,p,F])
            V=np.array(D[tuple(e)]['rays'])
            for j in ids:
                T=[k for k in ids if k!=j]
                counts[str(primitive(V,T,gauge(V[T])[0],j)[2])]+=1
    print('log correction',len(out),counts,flush=True)
    (root/'results/v19qcut.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
if __name__=='__main__':run()

def regular(d,R,ids,free,c,data):
    """Return the subtracted triple density as signed rational terms on its full positive torus."""
    N,D=data[c];rest,W,q=dimension(d,R,ids,free)
    U=degrees(N,D,W);assert min(U)>=-q and len(ids)==3
    X=ctx.get(tuple('t'+str(i)for i in range(len(free)))+('z',))
    P=unpack(X,N);F=[(unpack(X,f),k)for f,k in D]
    terms=[(P,F)]
    for i in np.where(U<=0)[0]:
        w=W[i]
        K,j,a=primitive(np.array(d['rays']),ids,free,rest[i])
        assert abs(a)==1
        G=[(initial(f,w),k)for f,k in F]
        psi=X.gen(j) if a<0 else X.constant(1)
        H=G+[(1+X.gen(j),1)]
        p=initial(P,w)
        if U[i]==0:terms.append((-psi*p,H));continue
        assert U[i]==-q
        p1=initial(P,w,q)
        if p1:terms.append((-psi*p1,H))
        for (g,k),(f,_) in zip(G,F):
            dg=initial(f,w,q)
            if dg:terms.append((k*psi*p*dg,H+[(g,1)]))
    for i in np.where(U<0)[0]:
        assert not any(W[i]%q)
        w=W[i]//q;new=[]
        for t in (-1,0,1):
            gens=[g*Q(2)**int(t*u)for g,u in zip(X.gens(),[*w,0])]
            for p,G in terms:new.append(((5 if t==0 else -2)*p.compose(*gens),[(f.compose(*gens),k)for f,k in G]))
        terms=new
    yield from terms
def logder(X,F,p):
    from mpmath import mp
    x,x0=X[:-1],X[-1]
    def mpoly(L):
        return mp.fsum(mp.mpf(v)*mp.fprod(t**k for t,k in zip(X,u)) for u,v in L)
    return (-4+mp.log(x0*(1-x0))+mp.fsum(mp.mpf(v)*mp.log(t) for v,t in zip(p,x))+
            mp.fsum(k*mp.log(abs(mpoly(P)))for P,k in F))
