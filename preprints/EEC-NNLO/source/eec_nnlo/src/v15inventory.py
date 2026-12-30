"""Count labelled numerator blocks, not independent masters or gauge invariants."""
from v4moments import rrblocks
from collections import Counter
import json,itertools,pathlib
def conn(ext,i,j):
    m=1<<i
    while True:
        k=m
        for a in ext:
            if a&m:m|=a
        if k==m:return bool(m&(1<<j))
def run():
    res={}
    for src in ['RRg','RRi','RRq','RRs']:
        f=Counter()
        for c,u,ext,P in rrblocks(src):
            if not P:continue
            assert {sum(E) for E,t in P.terms()}=={len(ext)-2}
            f[tuple(sorted(ext))]+=1
        d=Counter()
        for ext,n in f.items():
            lam=all(not (i&j) or i&j in (i,j) for i,j in itertools.combinations(ext,2))
            for i,j in itertools.combinations(range(5),2):
                yes=conn(ext,i,j)
                edges={a for a in ext if a.bit_count()==2}
                if not edges:d["no_pair"]+=n
                star=max(sum(bool(a&1<<k) for a in edges) for k in (i,j))
                d[f"star{star}"]+=n
                d['total']+=n
                d['coupled' if yes else 'split']+=n
                if not yes and lam:d['split_laminar']+=n
        print(src,len(f),d,flush=True)
        res[src]=dict(d,denominators=len(f))
    (pathlib.Path('results')/'v15inventory.json').write_text(json.dumps(res,indent=1)+'\n')
if __name__=='__main__':run()
