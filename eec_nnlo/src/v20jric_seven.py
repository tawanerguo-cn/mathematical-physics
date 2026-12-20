"""Weight seven Euler table for the exceptional angular projection."""
from v20jetone_exact import periods,results
from moments_euler import words,shuffle
from functools import lru_cache
import json,sympy as s
from time import perf_counter
path=results/'v20jric_seven.json'
def generate():
    if path.exists():return
    t=perf_counter()
    G=periods(7)
    print('reduced',perf_counter()-t,flush=True)
    A=[[w,str(G(w))]for k in range(1,8)for w in words(k)]
    path.write_text(json.dumps(A,separators=(',',':'))+'\n',encoding='utf8')
    print('stored',len(A),perf_counter()-t,flush=True)
@lru_cache(None)
def table():
    generate()
    data=json.loads(path.read_text(encoding='utf8'))
    return {tuple(w):v for w,v in data}
@lru_cache(None)
def word(w):
    if not w:return s.S.One
    if len(w)==1 and w[0]!=-1:return s.S.Zero
    if w in table():return s.sympify(table()[w])
    if w[0]==1:D=shuffle((1,),w[1:])
    else:
        assert w[-1]==0
        D=shuffle(w[:-1],(0,))
    return s.expand(-sum(q*word(v)for v,q in D.items()if v!=w)/D[w])
if __name__=='__main__':generate()
