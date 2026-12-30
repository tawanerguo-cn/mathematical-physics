"""Independent six-variable projection of group 57 at n=0, light flavor."""
from v20rfguard import guard
from v20r00_pack import raw,Pack,groups,colors,results
from v20r00_chart import best
from v20r00_fast import push
from v20r00_parts import persist
from v20kernel import raw_loop
import sympy as s
import gc,json
from collections import defaultdict

def check():
    N,E=list(groups())[57]
    _,_,piv,path=best(N,E)
    T=raw(N,E,0)
    T={k:v for k,v in T.items()if k[0]in (3,4)}
    raw_loop.cache_clear();gc.collect()
    U=Pack(N,E,piv,7)
    A=U.packed(T,0)
    saved=json.loads((results/'v20r00_57_0.json').read_text(encoding='utf8'))
    acc=defaultdict(int)
    for (col,n),row in A.items():
        assert n==0
        values,_=push(U.D,row,path)
        for j,v in values.items():acc[colors[col],n,j]+=s.sympify(v)
    for c,n,l,j,v in saved['terms']:
        if c in (colors[3],colors[4]):acc[c,n,j]-=s.sympify(v)
    diff={k:s.expand(v)for k,v in acc.items()if s.expand(v)}
    assert len(acc)==8 and not diff,diff
    out=dict(group=57,n=0,colors=colors[3:5],direct_path=path,overlap=len(acc),difference=[])
    persist(results/'v20r00_diag_n0_check.json',out)
    print(out)

if __name__=='__main__':
    guard(850)
    check()
