"""Exact checks of triple and mixed scaling on the universal RR tree."""
from v8ideal import *
from itertools import permutations
from functools import lru_cache
import gzip
def data():
    file=root/'build/v9lim.gz'
    if file.exists():
        with gzip.open(file,'rt') as f:return {(c,j,tuple(E)):C.from_dict({tuple(map(int,e)):Q(a) for a,e in terms}) for c,j,E,terms in map(json.loads,f)}
    raw=defaultdict(lambda:C.constant(0))
    for src in ('RRg','RRi','RRq','RRs'):
        for c,w,E,p in rrblocks(src):
            for k,b in enumerate(w.coeffs()):
                if b:raw[c,k,tuple(sorted(E))]+=b*p/12
        log(src,len(raw))
    joint=defaultdict(lambda:C.constant(0))
    for perm in permutations(range(5)):
        masks=[sum(1<<perm[j] for j in range(5) if m>>j&1) for m in range(32)]
        maps=[C.gen(edge(perm[i],perm[j])) for i,j in edges]
        for (c,j,E),p in raw.items():
            F=tuple(sorted(masks[m] for m in E))
            if not p:continue
            assert sum(m in (3,5,6,7,10,18) for m in F)<=4
            if sum(m<=7 for m in F)>=3 or sum(m in (3,5,6,7,10,18) for m in F)==4:
                joint[c,j,F]+=p.compose(*maps)
    out={k:p for k,p in joint.items() if p}
    log(len(out),sum(map(len,out.values())))
    with gzip.open(file,'wt',compresslevel=1) as f:
        for (c,j,F),p in out.items():
            f.write(json.dumps([c,j,F,[[str(a),''.join(map(str,e))] for e,a in p.terms()]])+'\n')
    return out
L=fmpq_mpoly_ctx.get(('a','b','c','u','v','x','y','H','J','K'))
a,b,c,u,v,x,y,H,J,K=L.gens()
O=L.constant(0);I=L.constant(1)
def weight(r):return 2*sum(r[:3])+r[3]+r[4]
def truncate(z,n):
    return L.from_dict({e:w for e,w in z.terms() if weight(e)<n})
def check(raw,mixed):
    if mixed:
        # k=0 parallel i=2 and l=1 soft. u,v first jets of s03,s04.
        # 1-3 and 1-4 are independent small, treated as formal scale denominators only.
        args=(a,b,x*H+u,x*J+v,c,O,O,(1-x)*H-u,(1-x)*J-v,K)
        small=(3,5,6,7,10,18)
    else:
        args=(a,b,x*H,x*J+u,c,y*H,y*J+v,(1-x-y)*H,(1-x-y)*J-u-v,K)
        small=(3,5,6,7)
    @lru_cache(None)
    def mass(m):
        if mixed and m in (10,18):return y if m==10 else K # extra symbols resolved below
        return sum(w for (i,j),w in zip(edges,args) if m>>i&1 and m>>j&1)
    terms=Counter()
    groups=defaultdict(lambda:defaultdict(lambda:O))
    for (col,j,E),p in raw.items():
        F=tuple(m for m in E if m in small)
        n=2*(len(F)-(3 if mixed else 2))
        if n<=0:continue
        terms[len(F)]+=1
        z=truncate(p.compose(*args),n)
        if not z:continue
        groups[col,j,F][tuple(m for m in E if m not in small)]+=z
    log('faces',mixed,terms,len(groups),sum(map(len,groups.values())))
    for (co,j,F),r in groups.items():
        n=2*(len(F)-(3 if mixed else 2))
        M=Counter()
        for E,z in r.items():
            if z:M|=Counter(E)
        for m,k in sorted(M.items(),key=lambda x:len(mass(x[0]))):
            dd=defaultdict(lambda:O)
            for E,z in r.items():
                if z:dd[tuple(l for l in E if l!=m)]+=truncate(z*mass(m)**(k-E.count(m)),n)
            r=dd
        z=r.get((),O)
        assert not z,(co,j,F,len(z),min(weight(e) for e,w in z.terms()))
    return {'groups_checked':len(groups),'rows':dict(terms)}
if __name__=='__main__':
    tab=data()
    (root/'results/v9limits.json').write_text(json.dumps(dict(mixed=check(tab,True),triple=check(tab,False)),indent=1)+'\n')
