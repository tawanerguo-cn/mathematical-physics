"""Four-parton bare RV: three detectors within each 1+3 denominator partition."""
import gzip
import json
from collections import Counter, defaultdict
from itertools import combinations
from math import prod
from flint import fmpq_mpoly_ctx as ctx, fmpq as Q
from v19rv import valid, unpack, edges, root

tablepath = root/'results/v20rv_table.json.gz'
def build():
    groups = defaultdict(lambda: defaultdict(lambda:defaultdict(Q)))
    count = Counter()
    for src, i, col, e, M, tt, gg in valid():
        weight = Q(-1,512) if src == 'RVg' else Q(1)
        assert src != 'RVs'
        delta = [a^b for a,b in zip(M,M[1:])]
        k = tuple(s.bit_count() for s in delta)
        count[col,k] += 1
        p = [j for s in delta for j in range(4) if s>>j&1]
        p += sorted(gg[1]-set(p)) + list(gg[0])
        ee = [edges.index(tuple(sorted((p[i],p[j])))) for i,j in edges]
        ext = tuple(e.count((1<<p[i])+(1<<p[j])) for i,j in edges if j<3)
        g = sum(v.bit_count()==3 for v in e)
        assert sum(ext)+g==len(e)
        tab = groups[col,k,ext,g]
        for t in tt:
            w,d,s,E = unpack(t)
            G = (E[0],) + tuple(E[j+1] for j in p)
            tab[G][tuple(s[j] for j in ee)+(d,)] += w*weight
    R = ctx.get(('p','r','u','q','v','w','D','a','b','c','d'))
    *s,D,a,b,c,d=R.gens()
    ans=defaultdict(Q)
    for (col,k,ext,g),row in sorted(groups.items()):
        cuts=[sum(k[:j]) for j in range(1,len(k)+1)]
        L=[sum(t for t,end in zip([b,c,d],cuts) if i<end) for i in range(4)]
        U=sum(y*L[i]*L[j] for y,(i,j) in zip(s,edges))
        V=[-sum(y*L[i+j-l] for y,(i,j) in zip(s,edges) if l in (i,j)) for l in range(4)]
        tab={G:R.from_dict({e+(0,0,0,0):w for e,w in vals.items() if w}) for G,vals in row.items()}
        m=0
        while tab:
            new=defaultdict(lambda:R.constant(0))
            v=R.constant(0)
            for G,t in tab.items():
                e,*b0=G
                v+=t*U**e*prod(x**j for x,j in zip(V,b0))
                if e:new[(e-1,*b0)]+=t*e*(e-1+D/2+sum(b0))/(m+1)
                for x,(i,j) in zip(s,edges):
                    if b0[i]*b0[j]:
                        B=b0.copy(); B[i]-=1; B[j]-=1
                        new[(e,*B)]+=t*x*b0[i]*b0[j]/(m+1)
            for u,w in v.terms():
                p,r,i,q,j,l,deg,*alpha = map(int,u)
                assert i+j+l==1
                t=(i,j,l).index(1)
                power=(ext[0]-p,ext[1]-r,ext[2]-q)
                assert sum(power)+g+len(k)-1-m==2
                ans[col,k,m,tuple(alpha),power,t,g,deg]+=w
            tab=new; m+=1
    return [(*key,str(w)) for key,w in ans.items() if w],count

def read():
    with gzip.open(tablepath,'rt',encoding='utf-8') as f:
        return [(c,tuple(k),m,tuple(a),tuple(p),t,g,d,Q(w)) for c,k,m,a,p,t,g,d,w in json.load(f)]
def simple(k):
    return k in ((2,),(1,1),(3,))
if __name__=='__main__':
    tab,count=build()
    print('summed terms',len(tab),'1+3 rows',sum(count.values()),'single scale',sum(n for (c,k),n in count.items() if simple(k)))
    print('single-scale terms',Counter((k,g)for c,k,m,a,p,t,g,d,w in tab if simple(k)))
    print('single-scale powers',sorted(set((k,m,p)for c,k,m,a,p,t,g,d,w in tab if simple(k))))
    with gzip.open(tablepath,'wt',encoding='utf-8') as f:json.dump(tab,f)

