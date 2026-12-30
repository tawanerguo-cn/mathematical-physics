"""Mellin normal cones at alpha=2. Select faces with negative, or horizontal, radial slope."""
from v20cones import geometries,base,Pull,bits,results,getlines,json,gzip,np,Counter,time,sys,supp
from v20sector import full
from functools import lru_cache
from collections import defaultdict
from itertools import combinations
def degrees(cut):
    return json.loads(gzip.decompress((results/('v20degrees_mellin_'+cut+'.json.gz')).read_bytes()))
def faces(V,p,L,s,k,axis):
    w=V[:,axis]
    m=sum(1<<int(i)for i in np.flatnonzero((w<=0)&(L<=0)))
    a=sum(1<<int(i)for i in np.flatnonzero((w<0)&(L<=0)))
    if m.bit_count()<k or not a:return []
    # The facets of each normal cone are exactly the maximal proper intersections
    # with sets exposing one monomial. No rank test or triangulation needed.
    t=Pull(V,p)
    best={}
    def step(z,d):
        if (z&m).bit_count()<k or not z&a:return
        if z in best:
            assert best[z]==d
            return
        best[z]=d
        if d==k:return
        if z&m!=z:
            # Every wanted face excludes the bad ray and is on a facet excluding it.
            pivot=(z&~m)&-(z&~m)
            sub=full((z&y for y in t.tests if not y&pivot),d-1)
        else:
            sub=full((z&y for y in t.tests if z&y!=z),d-1)
        for q in sub:step(q,d-1)
    for z in t.maximal:step(z,t.n)
    return [(d,tuple(bits(z)))for z,d in best.items() if z&m==z]
def run(cut,n=0,k=5):
    t=time.perf_counter()
    answer=[];tally=Counter()
    for i,((e,M,V),(L,s)) in enumerate(zip(geometries('mellin',cut),degrees(cut),strict=True)):
        V=np.array(V)
        j=1+int(cut=='RR')
        w=V[:,j];L=np.array(L)+n*w
        if np.sum(L<=0)<k or not np.any((L<=0)&(w<0)):continue
        p=base(cut,e,M)
        fs=faces(V,p,L,s,k,j)
        for d,r in fs:tally[V.shape[1],d,len(r)]+=1
        if fs:answer.append([i,sorted(fs)])
        if i%100==99:print(cut,i+1,len(answer),sum(tally.values()),time.perf_counter()-t,flush=True)
    print(cut,n,'output',len(answer),sorted(tally.items()),flush=True)
    out=dict(cut=cut,n=n,threshold=k,count=sum(tally.values()),inputs=answer)
    (results/('v20backface_'+cut+'_'+str(n)+'_'+str(k)+'.json')).write_text(json.dumps(out,separators=(',',':'))+'\n',encoding='utf8')
    return out
if __name__=='__main__':
    run(sys.argv[1]if len(sys.argv)>1 else 'RR',*map(int,sys.argv[2:]))
