"""Estimate high-order source counts without constructing any N=5 Laurent table."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(930)
from v20rpair_schur import *
from v20rpair_orbit import canonical
from v20rpair_fast import build
from v20rfseven_guard import usage
from v20input import colors
import json,gc
def sizes(w=4):
    D=[sum((X**k*q for k,j,q in units()if j==i),F.constant(0))for i in (0,1)]
    counts=[0]*(w+1)
    for i in range(w+1):
        for l in range(i+1):
            V=D[0]**l*D[1]**(i-l)
            low=tuple([0]*11)
            minpow={}
            for m,c in V.terms():
                d=int(m[0])
                if d>w:continue
                sig=bytes(map(int,m[1:]))
                if minpow.get(sig,w+1)>d:minpow[sig]=d
            for d,q in Counter(minpow.values()).items():
                for k in range(d,w+1):counts[k]+=(k-d+1)*q
    return counts
def orbits(n,c):
    D={}
    for i,g,k in rays():
        if k>n:continue
        for E,w,C0,m,z0 in source_rows(i,g,n,col=c):
            e,x=cancel(E,m)
            if 7 not in e and not (5 in e and 6 in e):continue
            # Combine before adding all hard-pair translations.
            e,x,_,w=canonical(e,x,(0,0,0),w)
            plus(D,(e,x,w),z0)
    bins=Counter();Ebins=Counter()
    for (e,x,w),v in D.items():
        if not v:continue
        seen=set()
        for xx,sh,w0,u in shifted(w,e,x,False):
            key=canonical(e,xx,sh,w0)
            if key in seen:continue
            seen.add(key)
            bins[w0]+=1
            Ebins[e,w0]+=1
    return bins,Ebins
def table():
    t0=time.time()
    counts=sizes(4)
    print('weights',counts,usage(),flush=True)
    assert counts[:4]==[1,143,3725,44569]
    result={'stencil':counts,'colors':{}}
    for c,h in enumerate(colors):
        A={}
        for n in (4,5):
            bins,L=orbits(n,c)
            rows=[bins[i]for i in range(n)]
            A[n]=dict(source=rows,total=sum(rows),
                      raw=sum(q*w for q,w in zip(rows,counts)),
                      family=sum(counts[i]for e,i in L))
            shifted.cache_clear();gc.collect()
        result['colors'][h]=A
        print(h,A,round(time.time()-t0,1),usage(),flush=True)
    (results/'v20rpair_cost.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf8')
if __name__=='__main__':table()
