"""Check resonant rapidity faces including soft and collinear direction changes."""
from v20rfseven_guard import install
if __name__=='__main__':install(870)
from v20backrad_rv import *
from v20fan import dd

def geom(H,soft,col):
    # (d0,d1 or angular rho,d2,xi_soft,beta_1,...,beta_n-1)
    m=len(H)+3
    O=(0,)*m
    D0,U,D2,S=tuple(eps(m,i)for i in range(4))
    D1=O if col else U
    D=plus(D0,D1,D2)
    B=[O]+[eps(m,i)for i in range(4,m)]
    edges={}
    for i,j in E:
        G=plus(*(t if p else O for t,p in zip((D0,D1,D2),deg(i,j))))
        if soft in (i,j):G=plus(G,S)
        if col and (i,j)==(1,2):G=plus(G,U,U)
        edges[i,j]=G
    A=(O,edges[1,3],edges[2,3])
    C=(O,edges[0,1],edges[0,2])
    def sup(q):return [e for ij,e in edges.items()if q&mask(*ij)==mask(*ij)]
    F=[plus(B[i],B[j],e)for i,j,f,d in chord(H)for e in sup(f)]
    parts=[A,C,B,F]+[sup(l)for l in (7,11,13,14,15)]
    parts=[np.array(sorted(set(t)),dtype=np.int64)for t in parts]
    return m,parts,np.array(D),np.array(plus(S,S,U,U)if col else plus(S,S)),U,S

def fan(H,soft,col):
    m,P,D,V,U,S=geom(H,soft,col)
    eye=np.eye(len(P),dtype=np.int64)
    constraints=np.vstack([np.c_[p,np.tile(eye[i],(len(p),1))]for i,p in enumerate(P)]+[
        np.c_[np.array([U,S]),np.zeros((2,len(P)),dtype=np.int64)]])
    W=dd(constraints)
    R=W[np.any(W[:,:m],axis=1),:m]
    T=[R@p.T for p in P]
    A,C,B,F=[t.min(axis=1)for t in T[:4]]
    alpha=R@D-A-C
    assert alpha.min()>=0
    assert np.array_equal(W[np.any(W[:,:m],axis=1),m:],-np.stack([t.min(axis=1) for t in T],axis=1))
    charge=R@V+F-2*B-2*A-2*C-R@D
    r=np.flatnonzero((charge==0)&(alpha>0))
    support=[t[r]==t[r].min(axis=1,keepdims=True)for t in T]
    def match(inds):
        return all(np.any(np.all(z[list(inds)],axis=0))for z in support)
    rows=[]
    for ids in combinations(range(len(r)),3):
        if not match(ids):continue
        sel=r[list(ids)]
        M=R[sel,:]
        if rank(M.tolist())<3:continue
        eq=[a for a in (U,S)if not any(M@a)]
        for p,s in zip(P,support):
            a=p[np.all(s[list(ids)],axis=0)]
            eq.extend((a[1:]-a[0]).tolist())
        dim=m-rank(eq)
        if dim>3:
            others=np.all(R@np.array(eq).T==0,axis=1)
            for t,s in zip(T,support):
                ind=np.flatnonzero(np.all(s[list(ids)],axis=0))[0]
                others&=(t[:,ind]==t.min(1))
            assert np.any(others & (charge!=0)),(H,soft,col,M,R[others])
            rows.append(('large'+str(dim),M.tolist(),[]));continue
        assert np.array_equal(np.sort(M[:,:3],axis=0),np.sort(np.eye(3,dtype=np.int64),axis=0))
        U0=np.c_[np.zeros(3,dtype=np.int64),M[:,4:]]-B[sel,None]
        if col or M[:,3].any() or np.any(M[:,:3]<0) or rank(M[:,:3].tolist())<3:
            rows.append(('extra',M.tolist(),U0.tolist()))
            continue
        found=0
        for V0,S0,T0 in joint(H):
            X=np.array(V0,dtype=np.int64)
            if np.array_equal(M[:,:3]@X.T,2*U0):found+=1
        rows.append(('ok'if found==1 else 'unknown',M.tolist(),U0.tolist()))
    return len(R),len(r),rows
def run():
    keys=sorted({H for e,M,R in getlines('RV')for H in permM(tuple(M))})
    T=Counter();ex=[];tm=time.monotonic()
    for i,H in enumerate(keys):
        for col,soft in product((0,1),(1,2)):
            n,k,rows=fan(H,soft,col)
            assert sum(a=='ok'for a,x,y in rows)==(0 if col else len(joint(H))),(H,soft,col,rows,joint(H))
            T['rays']+=n;T['resonant']+=k
            for a,b,c in rows:
                T[a]+=1
                if a in ('extra','unknown'):ex.append((H,col,soft,a,b,c))
        if i%20==0:print(i,round(time.monotonic()-tm,1),T,flush=True)
    assert not ex
    print(T,ex[:4])
    (results/'v20backrad_fullfan.json').write_text(json.dumps(dict(chains=len(keys),counts=T,extra=ex))+'\n',encoding='utf8')
if __name__=='__main__':run()
