"""Combine the equal six-axis terms of 58, 131 and 159 before transporting.
A positive common mass j replaces (alpha+beta)^(-W) on the last knot of 159.
"""
from collections import defaultdict
from functools import lru_cache
import v20rthree_zero as Z
from v20rthree_adj import adjacent_paths,audit
from v20rthree_push import cached_branch
from v20rthree_chart import normalize

group=(58,131,159)


@lru_cache(None)
def plans():
    o=Z.orbits()
    m=adjacent_paths(131)[1]
    k=o[159]["paths"][-1]
    assert m["endpoint"]==13 and tuple(k["knots"])==(13,23)
    return {58:o[58]["paths"][0],131:m,159:dict(k,shifted=True)}


def source():
    raw,meta=Z.prepare(group)
    full={e:rows for t in group for e,rows in raw[t].items()}
    assert len(full)==sum(len(raw[t])for t in group)
    colors={t:sorted({c for L in raw[t].values()for c,j,m,p,q in L})for t in group}
    assert len(set(map(tuple,colors.values())))==1
    return raw,meta,full


def combined(rows,col):
    parts=[]
    matrices=None
    stats=[]
    shifts=0
    for key,branch in plans().items():
        selected={e:[t for t in L if t[0]==col]for e,L in rows[key].items()}
        polys=Z.create_polys(selected)
        e=next(iter(polys))
        D,S,s,p,fused,report=cached_branch(polys,branch)
        del polys,selected
        assert not fused and set(S)<={col}
        X,V,order,m=normalize(key,branch,e,S)
        del S
        assert order==(4,2,5,3,0,1)
        if matrices is None:
            matrices=X
        assert X==matrices
        count=sum(map(len,V.values()))
        stats.append(dict(key=key,normalized=count,shifts=s,chart=m,
                          branch=branch,audit=audit(X,V,order),polynomials=report))
        parts.append((V.get(col,{}),s))
        shifts=max(shifts,s)
    out=defaultdict(Z.P)
    for B,s in parts:
        for k,x in B.items():
            out[k]+=x.left_shift(shifts-s)
    S={col:{k:y for k,x in out.items()if (y:=x.truncate(len(order)+shifts+1))}}
    return (5,7,13,23,29),matrices,S,shifts,order,False,stats


def examine(c):
    from v20rthree_isolate import dependencies
    Z.R.ctx.cap=18
    raw,meta,U=source()
    print("shared source dependencies",dependencies(U),flush=True)
    e,D,S,s,order,fused,stats=combined(raw,c)
    print("shared terms",c,[t["normalized"] for t in stats],len(S[c]),s,audit(D,S,order),flush=True)


if __name__=="__main__":
    import sys
    examine(int(sys.argv[1]))
