"""Tighten the positive-angle valuation on RV rays at alpha=2."""
from v20backrv_faces import *
from v20backrv_jet import *

def inspect():
    out=[];counts=Counter()
    for i,((e,M,V),(L,S))in enumerate(zip(geometries('mellin','RV'),degrees('RV'))):
        V=np.array(V);L=np.array(L);r=np.flatnonzero((V[:,1]>0)&(L<=0))
        if not len(r):continue
        g=[(1,[int(k)])for k in r]
        f,V=mfamily('RV',i)
        b,B,cost,_=tests(f,V,g,source(f))
        bounds=np.full(len(r),100,dtype=np.int64)
        best=defaultdict(list)
        nr=0
        for c,j,m,v,d,w in f.loop_terms():
            nr+=1
            l=(b+B@(*v,d)+cost(m))[:len(r)]
            bounds=np.minimum(l,bounds)
            for q in np.flatnonzero(l<=0):
                best[int(q)].append((c,j,m,v,d,w))
        nonzero=[]
        for q,k in enumerate(r):
            a=best[q]
            if a:nonzero.append([int(k),len(a),dict(Counter(j for c,j,m,v,d,w in a))])
            counts[int(bounds[q])]+=1
        out.append([i,r.tolist(),nr,bounds.tolist(),list(map(len,best.values())),nonzero])
        print(i,bounds.tolist(),nr,sum(map(len,best.values())),nonzero,flush=True)
        gc.collect()
    print(counts,flush=True)
    filename('forward.json').write_text(json.dumps(out,separators=(',',':'))+'\n',encoding='utf8')
if __name__=='__main__':
    guard(800)
    inspect()
