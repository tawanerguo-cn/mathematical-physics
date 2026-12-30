from v18separate import *
def reduce(R):
    P=defaultdict(zero)
    for (c,k,e),N in R.items():
        A,B=components(e)
        if len(A)!=1:continue
        assert A==(4,)
        assert all(sum(m[i]for i,(a,b)in enumerate(edges)if b==4)==1 for m,v in N.terms())
        g=[s if j!=4 else sum(G[edges.index(tuple(sorted((i,l))))] for l in range(4)if i!=l)/2 for s,(i,j)in zip(G,edges)]
        P[c,k,e]+=N.compose(*g)
    import v16group as g
    g.maps5=tuple((m,y)for m,y in maps5 if m[16]==16)
    g.stabilizer.cache_clear();g.canonical.cache_clear()
    try:return reduce_table(P)
    finally:
        g.maps5=maps5;g.stabilizer.cache_clear();g.canonical.cache_clear()
def run():
    R=raw();T=reduce(R)
    print(Counter(e for c,k,e in T),stats(T),flush=True)
    with gzip.open(root/'results/v18quartet.json.gz','wt')as f:
        for (c,k,e),N in T.items():f.write(json.dumps([c,k,e,[[''.join(map(str,m)),str(v)]for m,v in N.terms()]])+'\n')
if __name__=='__main__':run()
