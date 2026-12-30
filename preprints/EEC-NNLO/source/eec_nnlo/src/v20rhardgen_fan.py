"""Certify compact positive-ray contours for the two-sided RR m=1 generating function."""
from v20rfseven_guard import install
if __name__=='__main__':install(920)
from v20rhardgen import *
from v20fan import rays,supp
from v20sector import Pull
from flint import fmpz_mpoly_ctx
import numpy as np
fanfile=results/'v20rhardgen_fan.json'
def fan(plan,kr):
    """Use last dummy variable for the v16geom.supp interface."""
    dim=plan['d'];ctx=fmpz_mpoly_ctx.get(tuple('x'+str(i)for i in range(dim+1)))
    g=ctx.gens();o=ctx.constant(1)
    r={2:g[0],3:g[1],4:o};t=dict(zip(plan['rest'],g[2:-1]))
    U,V=plan['U'],plan['V'];m=len(U);s=len(V)+m
    z=massmap(plan,kr,t,[0]*s)
    R=sum(r.values())
    def w(i,j):return sum((val for key,val in z.items() if key>>i&1 and key>>j&1),ctx.constant(0))
    A,B=[R+sum(r[i]*w(a,i) for i in r)for a in (0,1)]
    # U is the shorter side, hence need not be physical detector zero.
    side=lambda pairs: ((pairs[0][0]^pairs[0][1])&3)if pairs else None
    if side(U)==2 or side(V)==1:
        A,B=B,A
    D=sum(r[i]*prod(1+w(i,j)for j in r if i!=j)for i in r)
    E=[sum(r[i]for i in r if h>>i&1)for l,h in U+V]
    fs=[R,A,B,D,*E]
    v=rays(fs)
    de=np.array([np.min(v@np.array(supp(f)).T,axis=1)for f in fs])
    slope=v[:,0]+v[:,1]+2*de[0]-2*de[1]-2*de[2]-de[3]
    neutral=v[slope==0].tolist()
    assert slope.min()>=0
    assert sorted(neutral)==sorted(np.eye(dim,dtype=np.int64)[2:].tolist())
    pull=Pull(v,fs);cones=pull.matrix()
    def full(*indices):
        masses=massmap(plan,kr,t,[int(i in indices)for i in range(s)])
        return angular(r,masses,(0,)*10)[1:]
    T0,base=full();points=[full(i)for i in range(s)]
    unit=[v-base for a,v in points]
    assert T0==D*A*B
    for i,(a,_)in enumerate(points):assert a-T0==D*E[i]*(B if i<m else A)
    # The four types of constant coefficients are D*A*B, D*Ei*B, D*A*Ej, D*Ei*Ej.
    factors=[(base,1,2)]
    factors.extend((u,4+i if i<m else 1,2 if i<m else 4+i)for i,u in enumerate(unit))
    for i in range(m):
        for j in range(m,s):
            a,vij=full(i,j)
            assert a-points[i][0]-points[j][0]+T0==D*E[i]*E[j]
            factors.append((vij-base-unit[i]-unit[j],4+i,4+j))
    # Use a common closing circle of radius 1/(2*norm) in each positive slope axis.
    # All terms using a circle are small, the other terms are positive real.
    norm=max(sum(int(c)for q,c in f.terms())for f in fs)
    assert all(c>0 for f in fs for q,c in f.terms())
    radius_inverse=2*norm
    bound=1;loss=0;bad=set()
    for f,i,j in factors:
        if not f:continue
        assert all(c>0 for q,c in f.terms())
        e=de[3]+de[i]+de[j]-np.min(v@np.array(supp(f)).T,axis=1)
        assert not np.any(e[slope==0]>0)
        bad.update(map(int,np.flatnonzero(e>0)))
        power=int(np.maximum(e,0)[cones].sum(axis=1).max())
        fbound=8*sum(int(c)for q,c in f.terms())*radius_inverse**power
        loss=max(power,loss);bound=max(fbound,bound)
    return v,cones,slope,dict(rays=len(v),neutral=len(neutral),cones=len(cones),positive_circles=int((slope[cones]>0).sum(axis=1).max()),
                              tau_inverse=radius_inverse,loss=loss,W_bound=bound,unbounded=len(bad))
def coefftest(g):
    masks=tuple(sorted(set(g['masks'])-{3}))
    ctx=fmpz_mpoly_ctx.get(tuple('p'+str(i)for i in range(2+len(masks))))
    V=ctx.gens();r={2:V[0],3:V[1],4:ctx.constant(1)}
    D,T,X=angular(r,dict(zip(masks,V[2:])),(0,)*10)
    assert all(c>0 for e,c in X.terms())
    if not X:return 'zero',0
    if all(c>=0 for e,c in (T-X).terms()):return 'dominates',0
    # Exhibit a divergence of V/T at a binary spectator scaling.
    subsets=(4,8,16,12,20,24)
    W=np.array([[(z>>j&1)-(z>>4&1)for j in (2,3)]+[-int((t&28)&~z==0)for t in masks]for z in subsets])
    def low(f):return (W@np.array([list(map(int,e))for e,c in f.terms()]).T).min(axis=1)
    excess=low(T)-low(X)
    assert excess.max()==1
    return 'outside',subsets[excess.argmax()]
def collect():
    rows=[];G=Counter();peak=Counter();bounded=[];classes=defaultdict(list);witness={}
    for g in data():
        pl=match(g['masks']);z={}
        for k in kernels(pl):
            ch=k['chosen']
            if ch not in z:z[ch]=fan(pl,k)[3]
        if all(not t['unbounded']for t in z.values()):bounded.append(g['id'])
        cls,bit=coefftest(g);classes[cls].append(g['id'])
        if bit:witness[g['id']]=bit
        for t in z.values():
            for key,b in t.items():G[key]+=b;peak[key]=max(peak[key],b)
        rows.append([g['id'],[[list(k),w]for k,w in z.items()]])
        if len(rows)%100==0:print(len(rows),G['cones'],flush=True)
    assert len(rows)==630
    summary=dict(groups=len(rows),branches=sum(len(t)for i,t in rows),rays=G['rays'],neutral=G['neutral'],cones=G['cones'],
                 maxima=peak,rho_inverse=16*peak['W_bound'],bounded_groups=len(bounded))
    summary['coefficient_classes']={a:len(L)for a,L in classes.items()}
    summary['bounded_not_dominated']=len(set(bounded)&set(classes['outside']))
    assert set(bounded)==set(classes['zero'])|set(classes['dominates'])
    save(fanfile,dict(plan_sha256=sha(target),summary=summary,bounded=bounded,classes=classes,witness=witness,rows=rows))
    print(json.dumps(summary,indent=1),flush=True)
if __name__=='__main__':collect()
