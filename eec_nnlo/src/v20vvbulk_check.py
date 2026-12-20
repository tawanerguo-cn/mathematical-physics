"""Verify powers before expanding tensor numerators of high-rank one-loop graphs."""
from v20vvbulk_cube import *
from v18rv_geom import lower

def supports():
    # Translate to the canonical attachment order, retaining both orientations.
    # No .F shifts or Laplacians are expanded into alpha monomials here.
    basis=defaultdict(set);ids=defaultdict(list)
    for src,i,col,ext,M,tt,k,scale in connected():
        k=min(k,k[::-1])
        if k not in family:continue
        ids[k].append((src,i,col))
        inv,rev=assignments(M,k)[0]
        z=tuple(j for j in range(4))
        pp=next(p for p in permutations(z) if tuple(mapperm(p).index(i)for i in range(10))==inv)
        for t in tt:
            h=t[3]if len(t)==4 else t[3:]
            e=tuple((h[j]if j<6 else 0)-ext.count(masks[j])for j in inv)
            E=(h[6],*(h[7+pp.index(i)]for i in range(4)))
            basis[k,rev].add((e,E))
    for k in family:
        data=[]
        for rev in (False,True):
            out=set()
            for e,E in basis[k,rev]:
                for p,F,m in lower(e,E):out.add((*p,*F,m))
            if out:
                data.append((rev,np.array(sorted(out),dtype=np.int16)))
            lower.cache_clear()
        yield k,ids[k],data

@cache
def canon_maps(k):
    ret=[]
    for h,rev in assignments(chain(k),k):
        p=next(p for p in permutations(range(4))if tuple(mapperm(p).index(i)for i in range(10))==h)
        ret.append((list(mapperm(p)),p,rev))
    return ret

def compare(k,data,paired=False,fan=None):
    K=chain(k);N=len(K)
    cost={}
    def low(h,a,f):
        ix=tuple(h)+tuple(a)+(f,)
        if ix in cost:return cost[ix]
        best=10000
        for s,q,reflect1 in canon_maps(k):
            y=h[s]
            for rev,E in data:
                M=reflect(K)if rev else K
                x=a[::-1]if reflect1!=rev else a
                # In the reversed original orientation p_i occur in reverse blocks,
                # and the primary parameter axis is reversed, independently of the stabilizer.
                L=[
                    min([int(t)for t,m in zip(x,M) if m>>i&1]or [500])
                    for i in range(4)]
                U=min(int(d)+L[i]+L[j]for (i,j),d in zip(edges,y))
                V=[min(int(y[r])+L[i+j-l]for r,(i,j)in enumerate(edges)if l in (i,j))for l in range(4)]
                z=np.array([*y,U,*V,f],dtype=np.int16)
                best=min(best,int((E@z).min()))
        cost[ix]=best
        return best
    stats=Counter();examples={};mx=0;large=0
    for d,R,det,H,A,F,W,V in cones(k,paired,fan):
        lowp=np.array([low(h,a,f)for h,a,f in zip(H.T,A.T,F)])+W-(N-2)*F
        key=tuple(sorted(int(t)for t in lowp if t<=0))
        assert np.all(V[lowp<=0]>0)
        stats[key]+=1
        mx=max(mx,int(V.max()))
        large=max(large,int(R.max()))
        if key not in examples:examples[key]=[d,R.tolist(),lowp.tolist(),V.tolist()]
    return dict(k=k,paired=paired,support=[(r,len(E))for r,E in data],cone_count=sum(stats.values()),distinct_slopes=len(cost),
                max_slope=mx,max_ray_entry=large,low_groups={str(key):n for key,n in stats.items()},
                examples={str(key):val for key,val in examples.items()})
if __name__=='__main__':
    start=time.time();report=[]
    for k,ids,data in supports():
        print(k,len(ids),[len(x)for r,x in data],round(time.time()-start,1),flush=True)
        rec=compare(k,data,k in [family[1],family[3]])
        print(rec['cone_count'],rec['low_groups'],round(time.time()-start,1),flush=True)
        rec['ids']=ids;report.append(rec)
        (root/'results/v20vvbulk_cube_check.json').write_text(json.dumps(report)+'\n',encoding='utf-8')
