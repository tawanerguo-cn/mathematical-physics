"""Reconstruct each mass/angular block and compare rational coordinates."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(930)
from v20r10_table import *

def check(order):
    K=read(results/'v20r10_weight3.json')['kernels']
    T=defaultdict(lambda:defaultdict(Q))
    rows=[]
    for name,A in K.items():
        block=read(destrows(order,name))
        D={((),i,(c,n)):Series([Q(t)for t in w],prec=cap)for i,c,n,w in block}
        V=rational_apply(A,D)
        for key,X in V.items():
            c,n,j=key
            assert n==order and -5<=j<=-2
            for idx,v in X.items():
                if not v:continue
                assert idx==0 or (idx==3 and j>=-3) or (idx==6 and j>=-2),(order,name,key,idx,v)
                T[key][idx]+=v
        computed=final(V)
        if order in (1,2):
            cross=read(destrows(order,'cross_'+name))['coefficients']
            alternate={(colors[c],n,j):sy.sympify(v)for c,n,j,v in cross}
            assert computed==alternate,(order,name)
        rows.append([name,len(D),len(computed)])
    archive=read(results/f'v20r10_n{order}_poles.json')
    exact={(c,n,j):sy.sympify(v)for c,n,_,j,v in archive['terms']}
    assert final(T)==exact
    coordinates0=[[c,n,t,[[j,str(q)]for j,q in sorted(Z.items())if q]]
                  for (c,n,t),Z in sorted(T.items())if any(Z.values())]
    assert coordinates0==archive['rational']
    if order in (-1,0):
        original={(c,n,j):sy.sympify(v)for c,n,_,j,v in read(results/'v20r10_sum.json')['terms']
                  if n==order and j<=-2}
        assert exact==original
    print('order',order,'blocks',len(rows),'nonzero coefficients',len(exact),flush=True)
    return dict(order=order,blocks=rows,nonzero=len(exact),crossed_blocks=order in (1,2))

if __name__=='__main__':
    out=[check(n)for n in (-1,0,1,2)]
    write(results/'v20r10_table_check.json',dict(
        scope='Mass and angular blocks separately obey weight bounds with only rational, zeta(2), zeta(3) coordinates.',
        keys=['mass_angular','nonzero_moments','nonzero_coefficients'],orders=out))
