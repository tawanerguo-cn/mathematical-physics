"""Routing and exact numerator weights for the analytic EEC sum.
b=-epsilon. Detector pair 01 includes the full sum over measured pairs.
"""
from collections import defaultdict,Counter
from itertools import combinations,permutations
from functools import lru_cache
from pathlib import Path
from math import comb,factorial,prod
import time,json,gzip,sys
from flint import fmpq as Q, fmpq_poly as Poly, fmpq_mpoly_ctx as Ctx
from v4moments import files,load,unpack
from v4loop import colors
from v18rv_geom import orbits,edges
from v20fan import ROOT
results=ROOT/'results'
perms=list(permutations(range(4)))
def save_lines(path,rows):
    with open(path,'wb') as f,gzip.GzipFile('',mode='wb',fileobj=f,mtime=0,compresslevel=6) as fp:
        for row in rows:
            fp.write((json.dumps(row,separators=(',',':'))+'\n').encode('utf8'))
def getlines(name):
    with gzip.open(results/('v20_'+name+'.jsonl.gz'),'rt',encoding='utf8') as f:
        for line in f:yield json.loads(line)
def rr_table():
    from v17face import traces2
    G=[tuple(d['masks']) for d in json.loads((results/'v16all.json').read_text(encoding='utf8'))]
    tab=traces2(set(G),full=True)
    assert set(tab)==set(G)
    for e in G:
        rows=[]
        for (c,j),p in sorted(tab[e].items()):
            for m,v in sorted(p.items()):
                assert sum(m)==len(e)-2
                rows.append([colors.index(c),j,''.join(map(str,m)),int(v.p),int(v.q)])
        assert rows
        yield [e,rows]
def edge_relabel(p):
    return tuple(edges.index(tuple(sorted((p[i],p[j]))))for i,j in edges)
def uv_table():
    # T4 before multiplying beta0/b. Slots 0,1,2 denote FF,FA,Ff.
    tab=defaultdict(lambda:defaultdict(int))
    obj=json.loads((ROOT/'data/v4b_tree.json').read_text(encoding='utf8'))
    for tag,n,e,P in obj['rows']:
        weights=[(0,2)]if tag==0 else [(1,2)]if tag in (1,2)else [(2,2)]if tag==3 else[(0,2),(1,-1)]
        for det,((d,_),p,rev) in orbits(tuple(e),(0,15)).items():
            ind=edge_relabel(p)
            for a,w in P:
                m=''.join(str(a[ind.index(i)]) for i in range(6))
                for c,v in weights:
                    for j in range(n+1):
                        tab[d][c,j,m]+=v*w*comb(n,j)*4**(n-j)*2**j
    for e,row in sorted(tab.items()):
        terms=[]
        for (c,j,m),v in sorted(row.items()):
            if v:
                w=Q(v,256)
                assert sum(map(int,m))==len(e)-1
                terms.append([c,j,m,int(w.p),int(w.q)])
        if terms:yield [e,terms]
def routes_rv():
    G=json.loads((results/'v18rv_geom.json').read_text(encoding='utf8'))
    raw=Counter();nterms=Counter();tab=defaultdict(list)
    for src in files:
        obj=load(files[src])
        for i,(c,e,M,P) in enumerate(obj['rows']):
            if M[-1].bit_count()<2:continue
            raw[src]+=1;nterms[src]+=len(P)
            maps=orbits(tuple(e),tuple(M))
            assert len(maps)==6
            for det,(key,p,rev) in maps.items():
                tab[key].append((src,i,perms.index(p),int(rev),colors.index(c)))
        del obj
    print('RV input',raw,nterms,flush=True)
    assert len(tab)==len(G)
    assert sum(map(len,tab.values()))==10002
    for e,M,*_ in G:
        L=tab[tuple(e),tuple(M)]
        assert L
        yield [e,M,sorted(L)]
def build(what):
    t=time.perf_counter()
    make={'RR':rr_table,'UV':uv_table,'RV':routes_rv}[what]
    cnt=Counter()
    def rows():
        for r in make():
            cnt['families']+=1;cnt['records']+=len(r[-1])
            yield r
    save_lines(results/('v20_'+what+'.jsonl.gz'),rows())
    print(what,dict(cnt),round(time.perf_counter()-t,2),flush=True)
if __name__=='__main__':
    for kind in sys.argv[1:]or ['UV','RR','RV']: build(kind)
