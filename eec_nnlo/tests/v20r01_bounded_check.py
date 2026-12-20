"""Exact term-by-term replay of the lower-memory coefficient extractor."""
from v20rfguard import guard
if __name__=='__main__':guard(550)
import json
from collections import defaultdict
from v20r01_bounded import split,polar,coefficient,path,selected,packed,routes
from v20r01_front import read,folder
from v20input import results
def compare(g,n):
    _,_,E,N,I,_=next(v for v in selected()if v[0]==g)
    known=defaultdict(dict)
    for k,a,d,h,terms in read(g,n,path(n)if n else folder(n)):
        if k[1]!=n:continue
        known[tuple(k),a,d,h].update(terms)
    for c in sorted({r[-1]for r in routes('RV')[g][-1]}):
        for k,a,d,h,F in coefficient(g,E,N,I,n,c,split,polar):
            p={packed(w[:2]+w[3:6]):str(v)for w,v in F.terms()}
            q=known.pop((k,a,d,h))
            assert p==q,(g,n,c,k)
    assert not known
if __name__=='__main__':
    cases=[(6,2),(7,0),(92,0),(71,1),(17,1)]
    for g,n in cases:compare(g,n)
    print(cases)
    (results/'v20r01_bounded_check.json').write_text(json.dumps(dict(cases=cases,mismatches=0),indent=1)+'\n',encoding='utf8')
