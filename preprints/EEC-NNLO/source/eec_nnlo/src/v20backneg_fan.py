"""Normal-fan audit of two and three simultaneous chi=-1 poles."""
from v20backneg_plan import *
if __name__=='__main__':install(865)
from v20fan import dd
from math import prod
@cache
def fan(H,corner):
    n=len(H);m=n+2
    B=[(0,)*m]+[eps(m,i)for i in range(3,m)]
    axis=[eps(m,h)for h in range(3)]
    rate=np.array([1+corner[0],1+corner[1],1])
    pairs={q:tuple(int((k if corner[h]==0 else (2,3,5)[h])in INDEX[q])for h,k in enumerate(SLOTS))+(0,)*(m-3)for q in MASK}
    def sup(q):return [v for j,v in pairs.items()if j&q==j]
    F=[plus(B[i],B[j],v)for i,j,q,_ in chord(H)for v in sup(q)]
    P=[np.array(sorted(set(a)),dtype=np.int64)for a in [B,F,sup(7),sup(11)]]
    eye=np.eye(len(P),dtype=np.int64)
    W=dd(np.vstack([np.c_[p,np.tile(eye[i],(len(p),1))]for i,p in enumerate(P)]+
                   [np.c_[np.array(axis),np.zeros((3,len(P)),dtype=np.int64)]]))
    R=W[np.any(W[:,:m],axis=1),:m]
    L=[R@p.T for p in P]
    V=[t.min(axis=1)for t in L]
    assert np.array_equal(W[np.any(W[:,:m],axis=1),m:],-np.stack(V,axis=1))
    shift=R[:,:3]@rate
    chi=V[1]-2*V[0]-shift
    r=np.flatnonzero((chi==0)&(shift>0))
    H0=np.c_[np.zeros(len(R),dtype=np.int64),R[:,3:]]-V[0][:,None]
    T=[t==v[:,None]for t,v in zip(L,V)]
    status=Counter();extra=[];seen=Counter()
    for p in range(2,min(4,len(r))+1):
        for S in combinations(r,p):
            inds=list(S)
            A=R[inds]
            common=[np.all(t[inds],axis=0)for t in T]
            if not all(np.any(v)for v in common)or rank(A.tolist())<p:continue
            eq=[e for e in axis if not any(A@e)]
            hold=np.ones(len(R),dtype=bool)
            for h in range(3):
                if not any(A[:,h]):hold&=R[:,h]==0
            for D,u,t in zip(P,common,T):
                g=D[u]
                eq.extend((g[1:]-g[0]).tolist())
                hold&=np.all(t[:,u],axis=1)
            dim=m-rank(eq)
            if dim>p and np.any(chi[hold]!=0):status[p,'large']+=1;continue
            r0=A[:,:3]
            U=H0[inds,:]
            if dim>p or np.any(r0.sum(axis=1)!=1)or rank(r0.tolist())<p or np.any(U>1):
                label='skew'
            elif np.any(r0[:,:2]@np.array(corner[:2])):label='upper'
            else:label='normal'
            status[p,label]+=1
            if label!='normal':
                extra.append((tuple(map(tuple,r0.tolist())),tuple(map(tuple,U.tolist()))))
            else:
                u=3 if p==3 else next(j for j in range(3)if not any(r0[:,j]))
                mapped=tuple(map(tuple,(r0.T@U).T.tolist()))
                assert any(mapped==k for k,S,F in regions(H,u)),(H,corner,u,mapped,regions(H,u))
                seen[u]+=1
    for u in range(4):
        if any(corner[h]for h in range(2)if h!=u):continue
        assert seen[u]==len(regions(H,u)),(H,corner,u,seen[u],len(regions(H,u)))
    return len(R),len(r),status,extra
def run():
    chains=sorted({tuple(move(k,FLIP[s])for k in M)for e,M,T in getlines('RV')for s in (0,1)})
    c=Counter();extra=[];lim=0
    for H,k in product(chains,product(range(2),repeat=2)):
        s,t,a,e=fan(H,(*k,0))
        c.update(a);c['rays']+=s;c['hits']+=t
        if e:extra.extend([[H,k,*x]for x in e])
    print(len(chains),c,len(extra),extra[:2],flush=True)
    ans=dict(chains=len(chains),stats=[[k,v]for k,v in c.items()],extra=extra)
    (results/'v20backneg_fan.json').write_text(json.dumps(ans,separators=(',',':'))+'\n',encoding='utf8')
if __name__=='__main__':run()

