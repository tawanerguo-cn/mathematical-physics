"""All three unmeasured legs on one side, selecting a single rapidity gap."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(875)
from collections import Counter,defaultdict
from functools import lru_cache
from itertools import combinations
from v20input import getlines,results,save_lines
from v20backrad_three import E,shift,mask
from flint import fmpq as Q,fmpq_poly as P
import numpy as np,time,sys
edges=tuple(mask(i,j)for i,j in combinations(range(4),2))
angular=tuple(i for i in range(3,16)if i.bit_count()>1)
energy=tuple(i for i in range(2,16))
mu=angular+tuple(i+16 for i in energy)
idx={j:i for i,j in enumerate(mu)}
# V_0=1 and t0=0. C_ij is the angular invariant itself, X_i below is t_i^2/v_i.
def basis(e):return tuple(int(m==e)for m in mu)
def add(*args):return tuple(map(sum,zip(*args)))
whole=basis(31)
def source(limit=0):
    tm=time.time()
    n=Counter()
    Z=defaultdict(lambda:P([0]))
    eta=P([0,0]) # bookkeeping for the single (1+U) derivative
    for i,(e,R)in enumerate(getlines('RR')):
        # Preserve the canonical 2,3,4 order and both choices of longitudinal direction.
        terms=tuple(dict.fromkeys(row[2]for row in R))
        m=np.frombuffer(''.join(terms).encode(),dtype=np.uint8).reshape(-1,10).astype(np.int16)-48
        S=defaultdict(lambda:P([0]))
        for c,j,t,u,v in R:S[t,c]+=P([0]*j+[Q(u,v)])
        tab=defaultdict(list)
        for (t,c),q in S.items():
            if q:tab[t].append((c,q))
        for mirror in (False,True):
            a,f=shift(e,(2,3,4),mirror)
            w=m[:,a]
            W=sum(i<16 for i in f)-w@np.array([int(j!=4)for i,j in E])
            den=Counter(f)
            for j in np.flatnonzero(W>=2):
                q=int(W[j]);n[q]+=1
                assert q<=3,(i,e,mirror,q)
                t=Counter({mask(*u):int(l)for u,l in zip(E,w[j])if l});t.subtract(den)
                exp=tuple(t[v]for v in mu)
                for c,d in tab[terms[j]]:
                    Z[q,c,0,exp]+=d
                if q==2:continue
                # Taylor coefficient of each mixed invariant to next-to-leading power.
                for u,l in den.items():
                    if u<16 or u-16 not in angular:continue
                    z=list(exp);z[idx[u]]-=1;z[idx[u-16]]+=1
                    for c,d in tab[terms[j]]:Z[2,c,0,tuple(z)]-=d*l
                for u in (3,5,9):
                    z=add(exp,basis(u))
                    for c,d in tab[terms[j]]:
                        Z[2,c,0,z]-=d*P([3,2])
                        Z[2,c,1,z]-=d*2
        if (i+1)%150==0:print('source',i+1,len(Z),n,round(time.time()-tm,2),flush=True)
        if limit and i+1==limit:break
    H=Counter();groups=Counter();density=Counter()
    for (k,c,h,v),w in Z.items():
        if not w:continue
        a=v[:len(angular)]
        S=tuple(m for m,h in zip(angular,a)if h<0)
        H[k,len(S)]+=1
        groups[k,S]+=1
        density[k,tuple(m for m in S if m.bit_count()>=3)]+=1
        assert sum(a)==-k
    print('done',len(Z),sum(H.values()),len(groups),H,round(time.time()-tm,1),flush=True)
    print(density.most_common(15),flush=True)
    if not limit:
        save_lines(results/'v20backfan_same.jsonl.gz',([k,c,h,v,list(map(str,w.coeffs()))]for (k,c,h,v),w in sorted(Z.items())if w))
    return Z
if __name__=='__main__':source(int(sys.argv[1])if len(sys.argv)>1 else 0)
