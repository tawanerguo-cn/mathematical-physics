"""m=3 RV. Keep the two active collinear charts before radial expansion."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(930)
from v20backm5_source import read,write,results,family,Q,P,usage,colors,edges
from collections import defaultdict,Counter
from itertools import islice
from functools import lru_cache
import numpy as np
import sys,time
K=(3,5,9,6,10,12)
def val(T,m):
    return int(m in ((6,10,12,14)if T else(6,9)))
def relabel(p,x):
    return sum(1<<p[i]for i in range(4)if x>>i&1)

def canonical(i,j,lo,p,e,M,v,T):
    J=[a for a,q in enumerate(v)if q==-1]
    U=[a for a,q in enumerate(v)if q==1]
    assert len(J)+len(U)==len(M)
    choices=[]
    for q in (p,tuple(x^int(not T or x>=2)for x in p)):
        chain=tuple(relabel(q,g)for g in M)
        E=tuple(sorted(relabel(q,g)for g in e))
        for R in (J,J[::-1]):
            A=tuple(chain[t]^chain[R[0]]for t in R)
            if not T and A[-1]!=6:continue
            assert (A[-1]&1)==0 and all(z|A[-1]==A[-1]for z in A)
            B=tuple(sorted(U,key=lambda t:chain[t]^chain[R[0]]))
            X=tuple(chain[t]^chain[R[0]]for t in B)
            choices.append((A,X,E,tuple(q),tuple(R)+B))
    A,X,E,q,order=min(choices)
    perm=tuple(K.index(relabel(q,m))for m in K)
    ip=tuple(perm.index(r)for r in range(6))
    return i,j,lo,int(T),q[0],A,X,E,order,ip

@lru_cache(None)
def plan():
    raw=read(results/'v20backfan_raw_RV.json.gz')
    pat=read(results/'v20backfan_patterns_RV.json')
    out=defaultdict(list)
    for m,lo,h,count,ex,rows in pat:
        if m!=3:continue
        assert h in ([0,0,0,2,2,2],[0,0,2,2,0,0])
        T=h[2]==0
        for i,j,p in rows:
            e,M,V,w,s,l=raw[i]
            assert w[j]==2 and s[j]==6 and l[j]==2*lo
            out[i].append(canonical(i,j,lo,tuple(p),e,M,V[j][-len(M):],T))
    return dict(sorted(out.items()))

def path(i):return results/'v20backr3_source'/f'{i:04}.json.gz'
def source(start=0,stop=1016):
    ti=time.perf_counter();C=Counter()
    for i,rows in plan().items():
        if i<start or i>=stop or path(i).exists():continue
        fn=family('RV',i)
        D=[defaultdict(P)for t in rows]
        count=0
        for col in sorted({row[-1]for row in fn.rows}):
            gen=fn.loop_terms(col)
            while raw:=list(islice(gen,7500)):
                count+=len(raw);C['raw']+=len(raw)
                m=np.array([r[2]for r in raw],dtype=np.int16)
                v=np.array([r[3]for r in raw],dtype=np.int16)
                A0=len(fn.M)-2-(np.array([r[4]for r in raw],dtype=np.int16)-v.sum(1))//2
                for r,(_,j,lo,T,swap,A,X,E,order,ip)in enumerate(rows):
                    B=order[len(A):]
                    k=A0-len(B)-v[:,B].sum(1)
                    n=1-sum(val(T,g)for g in E)+m[:,ip]@np.array([val(T,g)for g in K])-k
                    assert min(n)>=lo,(i,j,lo,min(n))
                    t=D[r]
                    for u in np.flatnonzero(n<=0):
                        c,l,a,z,_,w=raw[u]
                        t[c,int(n[u]),int(k[u]),*(a[q]for q in ip),*(z[q]for q in order)]+=P([0]*l+[w])
        ans=[]
        for rr,d in zip(rows,D):
            h=[[*k,list(map(str,w.coeffs()))]for k,w in d.items()if w]
            C[rr[3]]+=len(h);ans.append([rr,h])
        write(path(i),dict(raw=count,rows=ans))
        if i%20==0 or count>130000:print(i,count,C,round(time.perf_counter()-ti,1),round(usage()[1]),flush=True)
    print('end',C,round(time.perf_counter()-ti,1))

def stats():
    C=Counter();raw=Counter();shape=Counter()
    for i,rows in plan().items():
        if not path(i).exists():continue
        obj=read(path(i))
        raw['raw']+=obj['raw']
        for (_,j,lo,T,sw,A,X,E,order,ip),d in obj['rows']:
            raw['lanes']+=1
            if d:raw['active']+=1
            for c,n,k,*z in d:
                C[T,n]+=1
                shape[T,sw,tuple(A),tuple(X),tuple(E)]+=1
    print(len(plan()),raw,C,len(shape),shape.most_common(4))
if __name__=='__main__':
    if sys.argv[1]=='run':source(*map(int,sys.argv[2:]))
    else:stats()
