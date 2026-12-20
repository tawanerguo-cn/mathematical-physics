"""Checks for the truncated rational product and arbitrary detector order."""
from v20rfseven_guard import install
if __name__=='__main__':install(930)
from v20r10_poles import *
from v20r10_any import coefficient
def compare(i,orders):
    full=read(path(i,2));padding=H.pad+2*(max(orders)+1)
    sup=loopfast(full,max(orders),padding)
    for order in orders:
        W=project(full['lane'][4],sup,order,padding)
        D=P.angle(dict(rows=list(coefficient(full,order))))
        def trims(M):return {k:x for k,v in M.items()if (x:=tuple((v.coeffs()+[Q(0)]*cap)[:cap]))and any(x)}
        assert trims(W)==trims(D),(i,order,len(W),len(D))
    H.coeff.cache_clear()
    print('matched',i,orders,flush=True)
if __name__=='__main__':
    local()
    ids=(5,8,21,46,127,202,251,379)
    for i in ids:
        compare(i,[-1,0,1,2])
    write(results/'v20r10_poles_check.json',dict(lanes=ids,orders=[-1,0,1,2],through_b=-2,scope='After transverse integration, equality with the general Lagrange expansion at all rational keys.'))
