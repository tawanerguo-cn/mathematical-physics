"""Fast exact certificates and direct five-dimensional quadrature at the shared basis point."""
from v7ward_shared_check import *
def test():
    tab=json.loads((ROOT/'results/v7ward_shared.json').read_text())
    assert [tab[k] for k in ['input_rows','angular_count','energy_shifts','rank']]==[1786,64,1005,8]
    for case in tab['proof']:
        h,z,p=[case[t]for t in ('h','z','p')]
        T=Transfer(h,z,p)
        assert list(map(int,T.nonsingular))==case['dets'] and all(T.nonsingular)
        assert T.integral((3,-7,1,0,0,-1,-1)).rank()==7
    key=(1,6)
    _,ang,rows=a.channel(*key)
    assert key in [tuple(k)for k in tab['classes'][digest(rows)]]
    assert angular_checks(QQ(623,100),ang)<1.e-6
    ref=np.array(tab['comparisons'][-1]['CDR_pred'])
    assert max(abs(direct(6.23,.5,13)/ref-1))<5.e-5
    joined=json.loads((ROOT/'results/v7ward_join.json').read_text())
    assert len(joined['remaining'])==6 and joined['direct_d14_46_at_half']<1.e-11
    assert max(map(float,joined['max_change_all_scaled'][2:]))<1.e-13
    from v7ward_all import initial,ctx,A as acb
    with ctx.workdps(64):
        h=acb('1.017','.015')
        coarse=initial(h,34,7,17)
        fine=initial(h,48,8,22)
        assert max(abs(x-y)/(1+abs(y)) for x,y in zip(coarse.entries(),fine.entries()))<1.e-9
    print('v7ward shared basis OK')
if __name__=='__main__':test()
