"""Read-only coverage and colour checks for the permanent triangle archives."""
from collections import Counter,defaultdict
import gzip,json
import re
import sympy as s
from v20r11tri_data import COLORS,CHAINS,results


def check():
    tab=json.loads((results/'v20r11tri_sum.json').read_text(encoding='utf8'))
    counts=Counter()
    with gzip.open(results/'v20rmv_scalar.jsonl.gz','rt',encoding='utf8')as f:
        for line in f:
            c,N,r,key,p=json.loads(line)
            if tuple(i for i in N if i<8)in ((0,1,7),(0,3,7)):
                counts[c,tuple(N),r]+=1
    assert sum(counts.values())==51348
    assert {N for c,N,r in counts}==set(CHAINS)
    assert counts=={(c,tuple(N),r):n for c,N,r,n in tab['scalar']}
    source=json.loads(gzip.decompress((results/'v20r11tri_rows.json.gz').read_bytes()))
    assert source['counts']==tab['scalar']
    assert len(source['rows'])==tab['rows']==18
    assert {(c,j)for c,j,L in source['rows']}=={(c,j)for c in COLORS for j in range(3)}
    powers=set()
    for c,j,L in source['rows']:
        assert len({i for i,g,u in L})==len(L)
        for i,g,u in L:
            assert g==[-9,-9,-45,-33,-189] and u[0]=='0'
            powers.add(next(m for m,v in enumerate(u)if v!='0'))
    assert min(powers)==1
    Y=defaultdict(lambda:s.S.Zero)
    for c,j,n,v in tab['charts']:Y[c,n]+=s.sympify(v)
    for c,p,q,n,v in tab['terms']:
        assert p==q==0 and n in range(-6,1) and c in COLORS
        Y[c,n]-=s.sympify(v)
    assert not any(map(s.expand,Y.values()))
    assert {c for c,p,q,n,v in tab['terms']}==set(COLORS)
    d=results.parent/'derivations/v20r11tri.md'
    for target in re.findall(r'\]\(([^)]+)\)',d.read_text(encoding='utf8')):
        assert (d.parent/target).exists(),target
    print('full coverage',sum(counts.values()),'charts',tab['rows'],'terms',len(tab['terms']))


if __name__=='__main__':check()
