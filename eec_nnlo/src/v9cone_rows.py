"""All five-body tree sources, symmetrized as in v8trace. Keep terms singular at edge 0,1."""
from v8ideal import rrblocks,edges,C,Q,Counter,defaultdict,combinations,root,json,log
from itertools import permutations
import gzip
def rows():
    tab=defaultdict(lambda:C.constant(0))
    for src in ('RRs','RRq','RRi','RRg'):
        raw=defaultdict(lambda:C.constant(0))
        for c,w,F,p in rrblocks(src):
            if not any(m.bit_count()==2 for m in F):continue
            for j,b in enumerate(w.coeffs()):
                if b:raw[c,j,tuple(sorted(F))]+=p*b/12
        log('raw',src,len(raw))
        for perm in permutations(range(5)):
            masks=[sum(1<<perm[i] for i in range(5) if m>>i&1) for m in range(32)]
            maps=[C.gen(edges.index(tuple(sorted((perm[i],perm[j]))))) for i,j in edges]
            a=masks.index(3)
            for (c,j,F),p in raw.items():
                if p and a in F:tab[c,j,tuple(sorted(masks[m] for m in F))]+=p.compose(*maps)
        log('merged',src,len(tab))
    return {k:p for k,p in tab.items() if p}
def saved():
    file=root/'build/cone9/r.gz'
    file.parent.mkdir(parents=True,exist_ok=True)
    if not file.exists():
        data=rows()
        with gzip.open(file,'wt',compresslevel=1) as f:
            for (c,j,F),p in data.items():
                f.write(json.dumps([c,j,F,[[str(a),''.join(map(str,e))] for e,a in p.terms()]])+'\n')
        return data
    with gzip.open(file,'rt') as f:return {(c,j,tuple(E)):C.from_dict({tuple(map(int,e)):Q(a) for a,e in terms}) for c,j,E,terms in map(json.loads,f)}
if __name__=='__main__':log('total',len(saved()))
