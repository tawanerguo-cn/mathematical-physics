"""Exact checks of triple and mixed scaling on the universal RR tree."""
from v8ideal import *
from itertools import permutations
from functools import lru_cache
import gzip
def data():
    file=root/'build/v9face.gz'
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
            if sum(m<=7 for m in F)>=2 or sum(m in (3,5,6,7,10,18) for m in F)>=3:
                joint[c,j,F]+=p.compose(*maps)
    out={k:p for k,p in joint.items() if p}
    log(len(out),sum(map(len,out.values())))
    with gzip.open(file,'wt',compresslevel=1) as f:
        for (c,j,F),p in out.items():
            f.write(json.dumps([c,j,F,[[str(a),''.join(map(str,e))] for e,a in p.terms()]])+'\n')
    return out
