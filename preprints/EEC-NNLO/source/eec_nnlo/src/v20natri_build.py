"""Charge-labelled FAf triple residue from the unpermuted five-parton current."""
import v9factor as m
from collections import defaultdict
from itertools import permutations
import json
from pathlib import Path
root=Path(__file__).resolve().parents[1]

def raw():
    z=defaultdict(lambda:m.C.constant(0))
    for col,w0,E,p in m.rrblocks('RRq'):
        if col!='FAf':continue
        for k,b in enumerate(w0.coeffs()):
            if b:z[k,tuple(sorted(E))]+=b*p/12
    # labels: original 0,1 hard quarks; 2,3 secondary pair; 4 gluon.
    joint=defaultdict(lambda:m.C.constant(0))
    for a,b in permutations([3,4]):
        for c,d in permutations([0,1]):
            perm=[a,b,c,d,2]
            masks=[sum(1<<perm[i]for i in range(5)if ix>>i&1)for ix in range(32)]
            maps=[m.C.gen(m.edge(perm[i],perm[j]))for i,j in m.edges]
            for (k,E),p in z.items():
                F=tuple(sorted(masks[w]for w in E))
                if sum(i<=7 for i in F)>=2:joint['FAf',k,F]+=3*p.compose(*maps)
    return {k:v for k,v in joint.items()if v}

def build():
    r=raw()
    print('raw',len(r),flush=True)
    t=m.factor(m.extract(r)['FAf'])
    p,d=m.clear(t);g=p.gcd(d);p=p/g;d=d/g
    q,k=m.avg(p);w=d*k;g=q.gcd(w);q=q/g;w=w/g
    print('mean',len(q),len(w),flush=True)
    Q,G=m.factorize(q,w)
    assert not Q[0]
    print('G',len(G[0]),len(G[1]),[(str(f),i)for f,i in G[1].factor()[1]],flush=True)
    (root/'results/v20natri_g.json').write_text(json.dumps(list(map(str,G)))+'\n',encoding='utf8')
if __name__=='__main__':build()

