"""Exact exponent bounds for all Mellin families, before splitting z."""
from v20mfan import *
from v18rv_geom import costs,mincost,inventory
from v20kernel import jets
from v20input import results,ROOT
from v20kernel import sectors_rr,sectors_rv
import v18rv_geom as rv
def table4():
    Q=polynomials(())
    return [np.array([(*a[2:-1],*a[:2],0)for a,c in p.terms()],int)for p in [Q[2],one(Q[3])]]
@lru_cache(None)
def template_mellin(moment):
    assert not moment
    return table4()
def rv_bound(e,M,P,V,B,groups,central=False):
    # v18 edge linear valuation. Swap only the formal K polynomial support.
    N=len(M);K=tuple(e),tuple(M)
    g,t,w=rvsetup(K)
    orig=rv.template
    if not central:rv.template=template_mellin
    try:D=costs(w,V,B,False)
    finally:rv.template=orig
    E=V@np.array([1,3]+[e.count(i)for i in sorted(set(e))]+[1]*N)+B@np.array([-1,-3,2,-3,N-4])
    U=V[:,-N:].T-B[:,4]
    worst=np.full(len(V),100000)
    for rows,p,rev in groups[K]:
        W=U[::-1] if rev else U
        masks=[M[-1]^m for m in M[::-1]]if rev else M
        L=np.array([np.min([v for v,m in zip(W,masks)if m>>i&1],axis=0) if M[-1]>>i&1 else np.full(len(V),1000)for i in range(4)])
        H=np.array([D[edges.index(tuple(sorted((p[i],p[j]))))]for i,j in edges])
        G=np.array([mincost(i,D,L)for i in p])
        C=np.min([D[j]+L[i]+L[k]for j,(i,k)in enumerate(edges)],axis=0)
        mat=np.vstack([H,C,G,-2*B[:,4]])
        worst=np.minimum(worst,(rows@mat).min(0)+E)
    return worst
def tree_bound(cut,e,P,V,B,raw,central=False):
    n=V.shape[1];jetmap={}
    R=factors(e,True)if cut=='RR' else polynomials(e)
    for j in (2,3):
        table=defaultdict(list)
        for m,v in (R[j] if central else one(R[j])).terms():
            if any(m[n:-1]):table[m[n:-1]].append(m[:n])
        for key,x in table.items():
            a=(V@np.array(x,dtype=int).T).min(1)-B[:,j]
            jetmap[key]=np.minimum(a,jetmap[key])if key in jetmap else a
    @lru_cache(None)
    def dp(a):
        if not any(a):return np.zeros(len(V),int)
        return np.minimum.reduce([d+dp(tuple(x-y for x,y in zip(a,s))) for s,d in jetmap.items()
                                  if all(x>=y for x,y in zip(a,s))])
    n1=2 if cut=='RR' else 1
    v=V@np.array([1]*n1+[3]+[e.count(i)for i in sorted(set(e))])-B@[1,3,-2,3]
    return v+np.minimum.reduce([dp(tuple(map(int,m)))for m in set(row[2] for row in raw)])
def audit(cut,central=False,save=True,limit=0):
    tm=time.perf_counter();groups=inventory() if cut=='RV' else None
    if central:
        if cut=='RV':old_rv=json.loads((results/'v18rv_geom.json').read_text(encoding='utf8'))
        if cut=='RR':rays_it=((v['masks'],[],v['rays'])for v in sectors_rr())
        elif cut=='RV':rays_it=iter(sectors_rv())
        else:rays_it=((e,[],fast_rays(bare4(e)))for e,_ in getlines('UV'))
    else:rays_it=getlines('M'+cut)
    summary=Counter();low=Counter();x=[];keep=[];units=[]
    for i,(raw,(e,M,r)) in enumerate(zip(getlines(cut),rays_it,strict=True)):
        assert raw[0]==e and (not M or M==raw[1])
        v=np.asarray(r,dtype=np.int64)
        if central:
            p=factors(e,False) if cut=='RR' else rvsetup((e,M))[0] if M else bare4(e)
        else:p=base(cut,e,M)
        B,S,w=info(cut,v,e,M,p)
        L=rv_bound(e,M,p,v,B,groups,central)if M else tree_bound(cut,e,p,v,B,raw[-1],central)
        if central:S=S+w
        assert np.all(L[S==0]>0),(cut,i,L[S==0],v[S==0].tolist())
        if not central:
            assert np.all((S>=0)|(w==0)),(cut,i)
        if central and cut=='RR':
            assert np.all(L>=np.array(sectors_rr()[i]['lower'])),i
        if central and cut=='RV':
            ref=old_rv[i]
            assert [[v[j].tolist(),int(L[j]),int(S[j])]for j in range(len(L))if L[j]<=0 or S[j]<0]==ref[2],i
        for l,s,h in zip(L,S,w):
            key=int(h)
            low[key,int(l),int(s)]+=1
            summary['rays']+=1
            summary['zero_slope']+=int(s==0)
            summary['nonpositive']+=int(l<=0)
            if h>0 and l<=0:x.append([i,key,int(l),int(s)])
        summary['families']+=1
        # At z=1/2 or after stripping the z-dependence.
        def mass(a):return int(sum(2*val if (not central or not m[-1])else val for m,val in a.terms()))
        units.append(max(map(mass,p)))
        keep.append([L.tolist(),S.tolist()])
        if (i+1)%200==0:print(cut,i+1,round(time.perf_counter()-tm,2),flush=True)
        if limit and i+1==limit:break
    out=dict(summary=dict(summary),powers=sorted([*k,count]for k,count in low.items()),
             w_positive_bad=x,twice_largest_mass=max(units),
             range_by_w={str(k):[min(l for w,l,s in low if w==k),max(l for w,l,s in low if w==k)]for k in sorted(set(w for w,l,s in low))})
    print(cut,central,out['summary'],out['range_by_w'],x[:3],flush=True)
    if save and not limit:
        title='v20degrees_'+('point_'if central else 'mellin_')+cut
        (results/(title+'.json')).write_text(json.dumps(out,separators=(',',':'))+'\n',encoding='utf8')
        (results/(title+'.json.gz')).write_bytes(gzip.compress(json.dumps(keep,separators=(',',':')).encode('utf8'),mtime=0))
    return out
if __name__=='__main__':
    for tag in sys.argv[1:]or ['UV','RR','RV']:audit(tag.removeprefix('point_'),tag.startswith('point_'))
