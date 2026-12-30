"""Compare both Taylor assembly implementations on actual multivariate input."""
from v20rfbeam_extra_base import split,orientation
from v20rfbeam_extra_axis import detail
from v20rfbeam_pack import taylor,horner
from v20rfpush import vectors,mzv,Set,Stage
from v20rayform import Reduction
from v20rfsplit import packsplit as original
from v20rfour import results
import json

def equal(T,U,D,order):
    if T==U:return True
    from v20rfbeam_compact import compact
    W=dict(T)
    for k,t in U.items():W[k]=W[k]-t if k in W else -t
    W={k:v for k,v in W.items()if v}
    if not W:return True
    V=compact(W,D,order)
    if not any(V.values()):return True
    print('unmatched',len(T),len(U),len(W),len(V),flush=True)
    print('input head',next(iter(W.items())),flush=True)
    return False

def trial():
    g=orientation(split()[1])
    order=(9,2,1,0,4,8)
    D,E,P=detail('12_11',g['12_11'][2])
    assert order in [t[1]for t in P]
    Z=mzv(7);A=vectors(E,7)
    L=Stage(D,order)
    k=Set(D).lookup.get(L.x0)
    drop=k is None or all(u[k]>=0 for u in A)
    L.advance(Z.base,Z,drop)
    R=Reduction(L,7)
    x=original(A,L,R)
    y=taylor(A,L,R)
    assert x==y
    h=horner(A,L,R)
    # Identically zero pole orders may be absent from the sparse tables.
    for k in set(x)|set(h):
        assert equal(x.get(k,{}),h.get(k,{}),L.outconn,order[1:]),k
    from v20rfbeam_compact import compact as narrow
    from v20penraw import compact
    for T in x.values():
        assert equal(narrow(T,L.outconn,order[1:]),compact(T,L.outconn,order[1:]),L.outconn,order[1:])
    obj=dict(input='12_11_2',terms=len(E),b_orders=8,checked_rows=sum(map(len,x.values())),checked_poles=len(x))
    obj['algorithms']=['direct','factorized','Horner']
    print(obj)
    (results/'v20rfbeam_taylor_check.json').write_text(json.dumps(obj,indent=1)+'\n',encoding='utf8')

if __name__=='__main__':trial()

