"""Reassemble each archived finite value by scalar sums without the Mellin helper."""
from v20rfseven_guard import install
if __name__=='__main__':install(930)
from v20ninefa_sum import archive,target,na,json,gzip,path,out
from math import isclose,isfinite,fsum


def near(x,y):
    assert isclose(x,y,rel_tol=2.e-13,abs_tol=2.e-10),(x,y)


def direct(z,t):
    L=na.getrow(z)
    E=na.read('v20natri')['decimal']
    T=fsum(float(E[str(k)])*L['hard_tree'][1-k] for k in (-1,0,1))/2
    u=t['base'];v=t['secondary']
    G=fsum([u['PP'][1][-1],u['PG'][-1],t['ps']['finite'][-1],v['GS'][1],v['SS'][1],
            -L['D'][-1],*(-u['S'][c][1][-1]for c in ('PP','PS','SS'))])
    H5=G+T+L['P_minus_A']
    V=t['virt']
    H4=fsum([d[1]for d in V['cells']]+[-d[1]for d in V['ct']])
    near(H4,V['H4'][1])
    return H5,fsum([L['H3'],H4,H5])


def verify():
    A=json.loads(target.read_text(encoding='utf8'))
    record=json.loads(gzip.decompress(archive.read_bytes()))
    data=record['runs']
    for r in record['secondary_validation']:
        assert max(map(abs,r['diff']['GS']))<2.e-10
        assert max(map(abs,r['diff']['SS']))<2.e-6
    old=na.read('v20na_three')['rows']
    assert [r['z']for r in A['rows']]==[.01,.05,.1,.25,.5,.75,.9,.95,.99]
    err=[]
    for r in A['rows']:
        z=r['z']
        if str(z)in old:
            assert r['total']==old[str(z)]['best']['total']
            b=old[str(z)]['best']
            near(r['total'],fsum([b['H3'],b['H4'],b['H5']]))
            continue
        P=data[str(z)]
        _,l=direct(z,P['lo'])
        h5,h=direct(z,P['hi'])
        near(h5,r['H5']);near(h,r['total']);near(l,r['coarse_total'])
        near(h-l,r['grid_change'])
        assert isfinite(r['diagnostic_scale']) and r['diagnostic_scale']>=r['abs_grid_change']
        err.append(abs(h-r['total']))
    print('six side sums max absolute',max(err),'original three unchanged')
    return max(err)


if __name__=='__main__':verify()
